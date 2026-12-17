"""Retrospective paired ablation. Run from the repository with main_py3_12."""

from . import OUT as PUBLICATION, SEEDS
from .si_data import load_si
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from sklearn.metrics import r2_score, mean_absolute_error
import revision_models as rm

SIZES = (82, 72, 62, 37)
OUT = PUBLICATION / "R4_feature_check"


def evaluate_fold(data, split):
    x, y = data.features.to_numpy(), data.y
    train, test = split.train, split.test
    stats, ranks, predictions = [], [], []
    order = np.arange(x.shape[1])
    for count in SIZES:
        # Keep original column order for the refit. Ties follow schema order.
        keep = np.sort(order[:count])
        model = CatBoostRegressor(
            **rm.load_config()["catboost"], verbose=False, allow_writing_files=False, thread_count=1
        )
        model.fit(x[train][:, keep], y[train])
        pred = model.predict(x[test][:, keep], thread_count=1)
        if count == 82:
            imp = model.feature_importances_
            order = np.argsort(-imp, kind="stable")
            ranks = [
                (split.seed, split.fold, rank, data.features.columns[k], imp[k])
                for rank, k in enumerate(order, 1)
            ]
        stats.append(
            (
                split.seed,
                split.fold,
                count,
                r2_score(y[test], pred),
                mean_absolute_error(y[test], pred),
            )
        )
        predictions.extend(
            (split.seed, split.fold, count, data.records.record_id.iloc[i], y[i], v)
            for i, v in zip(test, pred)
        )
    return stats, ranks, predictions


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    data = load_si()
    splits = rm.make_splits(data, SEEDS)
    metrics, importance, oof = [], [], []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for i, (s, r, p) in enumerate(pool.map(lambda x: evaluate_fold(data, x), splits), 1):
            metrics.extend(s)
            importance.extend(r)
            oof.extend(p)
            if i % 5 == 0:
                print(f"{i}/50 folds complete", flush=True)
    folds = pd.DataFrame(metrics, columns=["seed", "fold", "features", "R2", "MAE_pp"])
    assert len(folds) == 200 and len(oof) == len(data.records) * len(SEEDS) * len(SIZES)
    by_seed = folds.groupby(["features", "seed"])[["R2", "MAE_pp"]].mean().reset_index()
    ref = by_seed.query("features == 82").set_index("seed")
    for key in ("R2", "MAE_pp"):
        by_seed["delta_" + key] = by_seed[key] - by_seed.seed.map(ref[key])
    summary = (
        by_seed.groupby("features")
        .agg(
            mean_R2=("R2", "mean"),
            sd_R2=("R2", "std"),
            mean_MAE_pp=("MAE_pp", "mean"),
            sd_MAE_pp=("MAE_pp", "std"),
            higher_R2=("delta_R2", lambda v: (v > 0).sum()),
            lower_MAE=("delta_MAE_pp", lambda v: (v < 0).sum()),
        )
        .loc[list(SIZES)]
    )
    print(summary.to_string())
    summary.to_csv(OUT / "summary.csv")
    folds.to_csv(OUT / "folds.csv", index=False)
    by_seed.to_csv(OUT / "paired.csv", index=False)
    pd.DataFrame(importance, columns=["seed", "fold", "rank", "feature", "importance_pct"]).to_csv(
        OUT / "importances.csv", index=False
    )
    pd.DataFrame(
        oof, columns=["seed", "fold", "features", "record", "observed", "predicted"]
    ).to_csv(OUT / "oof.csv", index=False)


if __name__ == "__main__":
    main()
