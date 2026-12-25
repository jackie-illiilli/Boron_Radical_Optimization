"""Audit out-of-fold predictions and rebuild S12 and S13 without model training."""

import json
import numpy as np
import pandas as pd
from sklearn.metrics import mean_absolute_error, r2_score

import revision_models as rm
from . import DATA, DFT, LABELS, OUT, ROOT, SEEDS, STAGES, expected_pairs
from .si_data import INPUT, INPUT_DIGEST, distributions, load_si, records

KEY = ["snapshot", "model", "seed", "fold"]
COLUMNS = KEY + ["record_id", "stage", "observed", "predicted"]
ARCHIVE = DATA / "held_out_predictions.csv.gz"
ABLATION = DATA / "ablation_predictions.csv.gz"
# A training label can change even when the held-out labels are identical.
REFIT_FOLDS = f"folds/{INPUT_DIGEST}"


def expected_records(snapshot):
    data = load_si(snapshot)
    return (
        pd.concat(
            [
                data.records.iloc[s.test][["record_id", "stage"]].assign(
                    observed=data.y[s.test], seed=s.seed, fold=s.fold
                )
                for s in rm.make_splits(data, SEEDS)
            ]
        )
        .sort_values(["seed", "record_id"])
        .reset_index(drop=True)
    )


def audit(rows, pairs):
    """Require exactly one held-out prediction per record, seed and representation."""
    if rows[COLUMNS].isna().any().any() or not np.isfinite(rows.predicted).all():
        raise ValueError("Missing identifiers, labels or predictions")
    actual = set(zip(rows.snapshot, rows.model))
    if actual != set(pairs):
        raise ValueError(
            f"Missing or unexpected snapshot/model combinations: {actual ^ set(pairs)}"
        )
    expected = {i: expected_records(i) for i in sorted(rows.snapshot.unique())}
    for (i, model), frame in rows.groupby(KEY[:2], sort=False):
        ref = expected[i]
        observed = frame[ref.columns].sort_values(["seed", "record_id"]).reset_index(drop=True)
        try:
            pd.testing.assert_frame_equal(observed, ref, check_dtype=False, check_exact=True)
        except AssertionError as error:
            raise ValueError(
                f"Invalid records, labels or fold assignments: {i} / {model}"
            ) from error


def metrics(rows, pairs):
    audit(rows, pairs)
    scores = []
    for key, group in rows.groupby(KEY, sort=False):
        scores.append(
            (
                *key,
                len(group),
                r2_score(group.observed, group.predicted),
                mean_absolute_error(group.observed, group.predicted),
            )
        )
    folds = pd.DataFrame(scores, columns=KEY + ["n_test", "r2", "mae_pp"])
    per_seed = folds.groupby(KEY[:3], as_index=False, sort=False).agg(
        fold_mean_r2=("r2", "mean"), fold_mean_mae_pp=("mae_pp", "mean")
    )
    summary = per_seed.groupby(KEY[:2], as_index=False, sort=False).agg(
        fold_r2_mean=("fold_mean_r2", "mean"),
        fold_r2_sd=("fold_mean_r2", "std"),
        fold_mae_mean=("fold_mean_mae_pp", "mean"),
        fold_mae_sd=("fold_mean_mae_pp", "std"),
    )
    ordered = summary.set_index(KEY[:2]).loc[pairs].reset_index()
    return ordered, per_seed, folds


def display_table(summary, label):
    """Round directly from unrounded statistics, retaining trailing zeros."""

    def column(metric, places):
        return [
            f"{m:.{places}f} ± {s:.{places}f}"
            for m, s in zip(summary[f"fold_{metric}_mean"], summary[f"fold_{metric}_sd"])
        ]

    if label == "Stage (cumulative n)":
        r2, mae = "R² (mean ± SD)", "MAE (pp, mean ± SD)"
    else:
        r2, mae = "Mean R² ± SD", "MAE (pp) ± SD"
    return pd.DataFrame({label: summary[label].tolist(), r2: column("r2", 3), mae: column("mae", 2)})


def publish(rows, output, source):
    summary, per_seed, folds = metrics(rows, expected_pairs())
    final = summary[summary.snapshot == 22].drop(columns="snapshot").copy()
    final.insert(0, "Representation", final.model.map(LABELS))
    endpoints = summary[summary.model == DFT].copy()
    counts = rows.groupby("snapshot").record_id.nunique()
    endpoints.insert(
        0,
        "Stage (cumulative n)",
        [f"{STAGES[i].title()} ({counts[i]})" for i in endpoints.snapshot],
    )
    tables = {
        "SI_benchmarks": final,
        "SI_endpoints": endpoints,
        "Table_S12": display_table(final, "Representation"),
        "Table_S13": display_table(endpoints, "Stage (cumulative n)"),
        "site_distribution": distributions(),
        "per_seed": per_seed,
        "per_fold": folds,
    }
    output.mkdir(parents=True, exist_ok=True)
    load_si().records.to_csv(output / "main_259.csv", index=False)
    records().to_csv(output / "label_audit_270.csv", index=False)
    for stem, table in tables.items():
        table.to_csv(output / f"{stem}.csv", index=False, encoding="utf-8-sig")
    manifest = dict(
        source=source,
        si_input_sha256=rm.sha256(INPUT),
        cumulative_counts={int(k): int(v) for k, v in counts.items()},
        split_seeds=SEEDS,
        training_seed=0,
        representations=len(final),
        folds=len(folds),
        predictions=len(rows),
        models=final.model.tolist(),
        scoring="Raw predictions. Mean over five folds, then mean and sample SD over seeds.",
    )
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
    location = output.relative_to(ROOT).as_posix() if output.is_relative_to(ROOT) else output.name
    print(f"Verified {len(final)} models, {len(folds)} folds and {len(rows)} predictions. {location}")
    return tables


def ablation_scores(rows, reference):
    """Audit §7.1 separately and require the same 2,590 full-model predictions as S12."""
    from .features import SIZES
    from .roles import DROP

    names = [f"n{size}" for size in SIZES] + [name for name in DROP if DROP[name]]
    meta = load_si().records.set_index("record_id").stage
    aligned = rows.assign(snapshot=22, stage=rows.record_id.map(meta))
    result, _, _ = metrics(aligned, [(22, name) for name in names])
    key = ["seed", "fold", "record_id"]
    ref = reference.query("snapshot == 22 and model == @DFT").set_index(key)
    full = aligned.query("model == 'n82'").set_index(key)
    if not np.allclose(full.predicted, ref.loc[full.index, "predicted"], rtol=0, atol=1e-10):
        raise ValueError("The §7.1 full model differs from the S12 predictions")
    return result.drop(columns="snapshot")


def archived():
    rows = pd.read_csv(ARCHIVE, float_precision="round_trip")
    source = {path.name: rm.sha256(path) for path in (ARCHIVE, ABLATION)}
    ablations = ablation_scores(pd.read_csv(ABLATION, float_precision="round_trip"), rows)
    tables = publish(rows, OUT / "archive", source)
    ablations.to_csv(OUT / "archive" / "SI_ablation.csv", index=False)
    tables["SI_ablation"] = ablations
    return tables


def read_folds():
    files = sorted((OUT / "refit" / REFIT_FOLDS).glob("*.csv"))
    if not files:
        raise FileNotFoundError("No refitted folds. Run benchmark.py fit first.")
    return pd.concat(
        [pd.read_csv(f, float_precision="round_trip") for f in files], ignore_index=True
    )


def refitted():
    return publish(read_folds(), OUT / "refit" / "results", "fresh fits")
