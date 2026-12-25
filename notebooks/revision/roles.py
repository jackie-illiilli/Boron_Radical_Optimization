"""Matched ablations of the additions to the six shared molecular descriptors.

Run with main_py3_12. The site, aryl radical, boryl radical and loading columns
are kept fixed. All numbers are retrospective validation results, not BO runs.
"""

from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from catboost import CatBoostRegressor
from sklearn.metrics import r2_score, mean_absolute_error
from . import OUT as PUBLICATION, SEEDS
from .si_data import load_si
import revision_models as rm

OUT = PUBLICATION / "R4_role_check"
THIOL = ["S_Charge_S", "S_Charge_C", "S_Bond_S_C", "S_BV_2A", "S_BV_4A", "S_BV_6A"]
INIT = [
    "Ini_T",
    "Ini_Charge_N",
    "Ini_Charge_C",
    "Ini_Bond_N_C",
    "Ini_BV_2A",
    "Ini_BV_4A",
    "Ini_BV_6A",
]
SOLVENT = ["Sol_x"]
DROP = {
    "full": [],
    "without_thiol_local": THIOL,
    "without_initiator_local_and_T": INIT,
    "without_solvent_ratio": SOLVENT,
    "without_all_three_additions": THIOL + INIT + SOLVENT,
}


def main():
    data = load_si()
    folds = rm.make_splits(data, SEEDS)
    config = rm.load_config()["catboost"]
    matrices = {name: data.features.drop(columns=cols).to_numpy() for name, cols in DROP.items()}
    assert [x.shape[1] for x in matrices.values()] == [82, 76, 75, 81, 68]

    def evaluate(split):
        results, predictions = [], []
        for name, x in matrices.items():
            model = CatBoostRegressor(
                **config, verbose=False, thread_count=1, allow_writing_files=False
            )
            model.fit(x[split.train], data.y[split.train])
            y = data.y[split.test]
            pred = model.predict(x[split.test], thread_count=1)
            key = (name, x.shape[1], split.seed, split.fold)
            results.append((*key, r2_score(y, pred), mean_absolute_error(y, pred)))
            predictions.extend(
                (*key, data.records.record_id.iloc[i], v, p) for i, v, p in zip(split.test, y, pred)
            )
        return results, predictions

    rows, oof = [], []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for i, (metrics, predictions) in enumerate(pool.map(evaluate, folds), 1):
            rows.extend(metrics)
            oof.extend(predictions)
            if i % 5 == 0:
                print(f"{i}/50 folds complete", flush=True)
    keys = ["model", "features", "seed", "fold"]
    scores = pd.DataFrame(rows, columns=keys + ["R2", "MAE_pp"])
    predictions = pd.DataFrame(oof, columns=keys + ["record", "observed", "predicted"])
    assert len(predictions) == len(data.records) * len(SEEDS) * len(DROP)
    assert not predictions.duplicated(["model", "seed", "record"]).any()
    paired = scores.groupby(keys[:3], sort=False)[["R2", "MAE_pp"]].mean().reset_index()
    ref = paired.query('model == "full"').set_index("seed")
    for metric in ("R2", "MAE_pp"):
        paired["delta_" + metric] = paired[metric] - paired.seed.map(ref[metric])
    summary = paired.groupby(keys[:2], sort=False).agg(
        mean_R2=("R2", "mean"),
        sd_R2=("R2", "std"),
        mean_MAE_pp=("MAE_pp", "mean"),
        sd_MAE_pp=("MAE_pp", "std"),
        higher_R2=("delta_R2", lambda delta: (delta > 0).sum()),
        lower_MAE=("delta_MAE_pp", lambda delta: (delta < 0).sum()),
    )
    print(summary.to_string())
    OUT.mkdir(parents=True, exist_ok=True)
    for name, frame in [
        ("folds", scores),
        ("oof", predictions),
        ("paired", paired),
        ("summary", summary.reset_index()),
    ]:
        frame.to_csv(OUT / (name + ".csv"), index=False)


if __name__ == "__main__":
    main()
