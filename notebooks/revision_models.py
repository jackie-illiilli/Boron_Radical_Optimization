"""Shared, deterministic evaluation code for the revision notebooks.

The historical and SI workflows share descriptors and folds. Their labels and
output paths are separate. Neither workflow replays the BO recommendations.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import platform
from pathlib import Path
import pickle
import subprocess
import sys
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from joblib import Parallel, delayed
from sklearn.metrics import (
    accuracy_score,
    confusion_matrix,
    f1_score,
    mean_absolute_error,
    precision_score,
    r2_score,
    recall_score,
)
from sklearn.model_selection import KFold


HERE = Path(__file__).resolve().parent
SCHEMA = json.loads((HERE / "feature_schema.json").read_text(encoding="utf-8"))
FEATURE_NAMES = [row["name"] for row in SCHEMA]
CONDITION_COLUMNS = ["B_Index", "S_Index", "ini_Index", "sol_Index", "eqs", "site_id"]
SITE_STAGE = {"5000:15": "meta", "5001:19": "ortho", "5002:17": "para"}
PACKAGES = [
    "numpy",
    "pandas",
    "openpyxl",
    "scikit-learn",
    "catboost",
    "matplotlib",
    "joblib",
    "nbformat",
    "nbclient",
    "ipykernel",
]


@dataclass
class Dataset:
    records: pd.DataFrame
    features: pd.DataFrame
    excluded: pd.DataFrame
    source: Path
    raw_count: int
    snapshot: int

    @property
    def y(self):
        return self.records["yield"].to_numpy(dtype=float)


@dataclass
class Split:
    protocol: str
    repeat: int
    fold: int
    seed: int | None
    train: np.ndarray
    test: np.ndarray


@dataclass(frozen=True)
class ModelSpec:
    name: str
    estimator: str
    representation: str
    drop_features: tuple[str, ...] = ()


def load_config():
    return json.loads((HERE / "revision_config.json").read_text(encoding="utf-8"))


def snapshot_path(root: Path, snapshot: int) -> Path:
    """Select the archived validation input without changing the live workbooks."""
    name = f"Result_sum_{snapshot:05d}.xlsx"
    if snapshot != 22:
        return root / "Data" / "Iteration" / name
    # The final workbook was subsequently backfilled. Use the exact file
    # recorded in the original benchmark manifest (Git 0f58c00).
    frozen = root / "Data/revision/benchmark_summaries/reference_inputs" / name
    digest = "6ecb35a8c36582e294af9ec814f16a567af8697635c9c572f066c3b6a0918742"
    if sha256(frozen) != digest:
        raise ValueError(f"Archived validation workbook differs from 0f58c00: {frozen}")
    return frozen


def load_dataset(root: Path, snapshot: int = 22) -> Dataset:
    """Preserve the original whole-row dropna and original descriptor order."""
    source = snapshot_path(root, snapshot)
    raw = pd.read_excel(source)
    dataset = dataset_from_frame(root, snapshot, raw, source)
    if snapshot == 22 and dataset.features.shape != (257, 82):
        raise ValueError("The frozen 270/257/82 modelling dataset has changed.")
    return dataset


def dataset_from_frame(root: Path, snapshot: int, raw: pd.DataFrame, source: Path) -> Dataset:
    """Build descriptors in campaign order, preserving scheduled row IDs before filtering."""
    complete = raw.notna().all(axis=1)
    clean = raw.loc[complete].copy()
    excluded = raw.loc[~complete].copy()
    excluded.insert(0, "excel_row", excluded.index + 2)
    excluded.insert(0, "record_id", [f"exp_{i+1:04d}" for i in excluded.index])
    excluded["missing_fields"] = [";".join(raw.columns[raw.loc[i].isna()]) for i in excluded.index]
    with (root / "Data" / "PhysOrgdes_new.pkl").open("rb") as f:
        reagent = pickle.load(f)
    with (root / "Data" / "Cldes_new.pkl").open("rb") as f:
        sites = pickle.load(f)
    has_site = "Cl_Index" in raw.columns
    vectors = []
    for _, row in clean.iterrows():
        vector = []
        if has_site:
            substrate, atom = int(row.Cl_Index), int(row.Cl_Atomid)
            key = (
                f"Cl_{substrate:05d}_Claid_{atom:05d}"
                if substrate in [5001, 5002, 5003, 5004]
                else f"Cl_{substrate:05d}"
            )
            vector.extend(sites[key])
        for col in ["B_Index", "ini_Index", "sol_Index", "S_Index"]:
            vector.extend(reagent[int(row[col])])
        vector.append(float(row.eqs))
        vectors.append(vector)
    names = FEATURE_NAMES if has_site else FEATURE_NAMES[38:]
    features = pd.DataFrame(np.asarray(vectors, dtype=float), columns=names)
    if not np.isfinite(features.to_numpy()).all():
        raise ValueError(f"Non-finite descriptors in {source.name}")
    clean.insert(0, "excel_row", clean.index + 2)
    clean.insert(0, "record_id", [f"exp_{i+1:04d}" for i in clean.index])
    # Early workbooks predate the explicit site columns. Add site identity only
    # to metadata, without changing the historical 44-column feature matrix.
    if not has_site:
        clean["Cl_Index"], clean["Cl_Atomid"] = 5000, 15
    for col in ["B_Index", "S_Index", "ini_Index", "sol_Index", "Cl_Index", "Cl_Atomid"]:
        clean[col] = clean[col].astype(int)
    clean["site_id"] = clean.Cl_Index.astype(str) + ":" + clean.Cl_Atomid.astype(str)
    clean["stage"] = clean.site_id.map(SITE_STAGE)
    if clean.stage.isna().any():
        raise ValueError("Unrecognised substrate/site: define its stage explicitly.")
    clean["condition_id"] = clean[CONDITION_COLUMNS].astype(str).agg("|".join, axis=1)
    clean["snapshot"] = snapshot
    clean = clean.reset_index(drop=True)
    if not np.isfinite(clean["yield"].to_numpy(dtype=float)).all():
        raise ValueError("Non-finite observed yield")
    if len(raw) != 50 + 10 * snapshot:
        raise ValueError("Unexpected snapshot size; review data version.")
    return Dataset(clean, features, excluded.reset_index(drop=True), source, len(raw), snapshot)


def make_splits(data: Dataset, random_seeds=None):
    # The frozen dataset has no duplicate measured conditions. Fail explicitly
    # if a later dataset would leak replicate measurements across random folds.
    if data.records.condition_id.duplicated().any():
        raise ValueError("Duplicate reaction conditions: use replicate-grouped splits.")
    if random_seeds is None:
        random_seeds = load_config()["random_cv_seeds"]
    result = []
    for repeat, seed in enumerate(random_seeds):
        kf = KFold(n_splits=5, shuffle=True, random_state=seed)
        for fold, (train, test) in enumerate(kf.split(data.records)):
            result.append(Split("random_5fold", repeat, fold, seed, train, test))
    for split in result:
        if set(split.train) & set(split.test):
            raise AssertionError("Overlapping training and test records")
    return result


def matrices(data: Dataset, split: Split, spec: ModelSpec):
    """Historical DFT validation. All other representations live in revision.fit."""
    if spec.representation != "dft" or spec.drop_features:
        raise ValueError("Historical validation uses the original DFT features")
    x = data.features.to_numpy()
    return x[split.train], x[split.test], list(data.features)


def score(observed, predicted, threshold=20.0):
    observed, predicted = np.asarray(observed), np.asarray(predicted)
    actual_active, predicted_active = observed > threshold, predicted > threshold
    tn, fp, fn, tp = confusion_matrix(actual_active, predicted_active, labels=[False, True]).ravel()
    return {
        "n_test": len(observed),
        "r2": float(r2_score(observed, predicted)) if len(observed) >= 2 else np.nan,
        "constant_target": bool(np.ptp(observed) == 0),
        "mae_pp": float(mean_absolute_error(observed, predicted)),
        "accuracy": float(accuracy_score(actual_active, predicted_active)),
        "precision": float(precision_score(actual_active, predicted_active, zero_division=0)),
        "recall": float(recall_score(actual_active, predicted_active, zero_division=0)),
        "f1": float(f1_score(actual_active, predicted_active, zero_division=0)),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
    }


def fit_fold(data: Dataset, split: Split, spec: ModelSpec, config):
    started = time.perf_counter()
    x_train, x_test, names = matrices(data, split, spec)
    if spec.estimator == "catboost":
        model = CatBoostRegressor(
            **config["catboost"], verbose=False, allow_writing_files=False, thread_count=1
        )
    else:
        raise ValueError(spec.estimator)
    model.fit(x_train, data.y[split.train])
    predicted = model.predict(x_test)
    meta = {
        "model": spec.name,
        "protocol": split.protocol,
        "repeat": split.repeat,
        "fold": split.fold,
        "seed": split.seed,
        "snapshot": data.snapshot,
    }
    metrics = {
        **meta,
        **score(data.y[split.test], predicted, config["threshold_percent"]),
        "n_train": len(split.train),
        "n_features": len(names),
        "fit_predict_seconds": time.perf_counter() - started,
    }
    predictions = (
        data.records.iloc[split.test][
            ["record_id", "excel_row", "condition_id", "stage", "site_id", "B_Index", "S_Index"]
        ]
        .copy()
        .reset_index(drop=True)
    )
    predictions = predictions.assign(**meta, observed=data.y[split.test], predicted=predicted)
    importance = []
    if spec.name == "CatBoost_DFT":
        importance = [
            {**meta, "feature": name, "importance": float(value)}
            for name, value in zip(names, model.feature_importances_)
        ]
    return metrics, predictions, importance


def evaluate(data: Dataset, splits, specs, config, n_jobs=4):
    all_metrics, all_predictions, all_importance = [], [], []
    for spec in specs:
        print(f"snapshot={data.snapshot:02d} {spec.name}: {len(splits)} fits", flush=True)
        results = Parallel(n_jobs=n_jobs, prefer="threads")(
            delayed(fit_fold)(data, split, spec, config) for split in splits
        )
        for metrics, predictions, importance in results:
            all_metrics.append(metrics)
            all_predictions.append(predictions)
            all_importance.extend(importance)
    return (
        pd.DataFrame(all_metrics),
        pd.concat(all_predictions, ignore_index=True),
        pd.DataFrame(all_importance),
    )


def summarise(folds, predictions, threshold=20.0):
    repeat_rows, stage_rows = [], []
    keys = ["snapshot", "model", "protocol", "repeat"]
    for values, table in predictions.groupby(keys, sort=False):
        if table.record_id.duplicated().any():
            raise AssertionError("More than one OOF prediction per record and repeat")
        meta = dict(zip(keys, values))
        repeat_rows.append({**meta, **score(table.observed, table.predicted, threshold)})
        for stage, subset in table.groupby("stage", sort=False):
            stage_rows.append(
                {**meta, "stage": stage, **score(subset.observed, subset.predicted, threshold)}
            )
    repeats = pd.DataFrame(repeat_rows)
    stages = pd.DataFrame(stage_rows)
    group = ["snapshot", "model", "protocol"]
    summary = (
        folds.groupby(group, sort=False)
        .agg(
            fold_mean_r2=("r2", "mean"),
            fold_sd_r2=("r2", "std"),
            fold_mean_mae_pp=("mae_pp", "mean"),
            fold_sd_mae_pp=("mae_pp", "std"),
            n_fits=("fold", "size"),
        )
        .reset_index()
    )
    pooled = (
        repeats.groupby(group, sort=False)
        .agg(
            mean_oof_r2=("r2", "mean"),
            mean_oof_mae_pp=("mae_pp", "mean"),
            n_records=("n_test", "first"),
            n_repeats=("repeat", "size"),
            mean_oof_accuracy=("accuracy", "mean"),
            mean_oof_f1=("f1", "mean"),
        )
        .reset_index()
    )
    return summary.merge(pooled, on=group, validate="one_to_one"), repeats, stages


def sha256(path: Path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(table, path):
    table.to_csv(path, index=False, encoding="utf-8-sig")


def write_manifest(root, out, config, inputs, started, kind):
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
        status = subprocess.check_output(["git", "status", "--short"], cwd=root, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        commit, status = None, "git unavailable"
    source_files = [
        HERE / "revision_models.py",
        HERE / "feature_schema.json",
        HERE / "revision_config.json",
        HERE / ("revision/si_data.py" if kind.startswith("si_") else "legacy_metrics_reference.json"),
    ]
    relative = lambda p: p.relative_to(root).as_posix()
    manifest = {
        "analysis": kind,
        "started_utc": started,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "git_commit": commit,
        "working_tree_status": status,
        "python": sys.version,
        "platform": platform.platform(),
        "packages": {name: importlib.metadata.version(name) for name in PACKAGES},
        "config": config,
        "inputs_sha256": {relative(p): sha256(p) for p in inputs},
        "code_sha256": {relative(p): sha256(p) for p in source_files},
        "output_sha256": {
            p.name: sha256(p)
            for p in sorted(out.glob("*"))
            if p.is_file() and p.name != "run_manifest.json"
        },
        "scope": "Cumulative cross-validation without BO replay.",
        "preprocessing": "SI yield coding and complete cases" if kind.startswith("si_") else "Historical complete cases",
        "statistics": "Fold SDs are descriptive dispersion, not confidence intervals. No hyperparameter tuning.",
        "threshold_rule": "observed/predicted yield > 20%; exactly 20% is inactive",
    }
    (out / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )


def save_figure(fig, out, stem):
    fig.savefig(out / f"{stem}.png", dpi=180, bbox_inches="tight")
    fig.savefig(out / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_reproduction(summary, predictions, out, *, si):
    source = "Retrospective SI" if si else "Historical"
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True, constrained_layout=True)
    x = summary.raw_experiments
    axes[0].plot(x, summary.fold_mean_r2, "o-", color="#286998")
    axes[0].axhline(0, color="0.6", linewidth=0.8)
    axes[0].set_ylabel("5-fold mean R²")
    axes[0].set_title(f"{source} cumulative five-fold CV")
    axes[1].plot(x, summary.fold_mean_mae_pp, "o-", color="#b54a36")
    axes[1].set_ylabel("5-fold mean MAE (pp)")
    axes[1].set_xlabel("Cumulative scheduled conditions")
    for ax in axes:
        for boundary in [120, 180]:
            ax.axvline(boundary, linestyle=":", color="0.6")
        ax.grid(alpha=0.15)
    save_figure(fig, out, "si_cv" if si else "historical_cv")
    final = predictions[predictions.snapshot == 22]
    fig, ax = plt.subplots(figsize=(6, 6), constrained_layout=True)
    for stage, color in [("meta", "#286998"), ("ortho", "#b54a36"), ("para", "#348357")]:
        rows = final[final.stage == stage]
        ax.scatter(rows.observed, rows.predicted, s=22, alpha=0.7, label=stage, color=color)
    low = min(-5, final.predicted.min() - 2)
    high = max(90, final.predicted.max() + 2)
    ax.plot([low, high], [low, high], "--", color="0.4")
    ax.set(
        xlim=(low, high),
        ylim=(low, high),
        xlabel="Observed yield (%)",
        ylabel="Out-of-fold predicted yield (%)",
        title=f"{source} data ({len(final)} records)",
    )
    ax.legend()
    save_figure(fig, out, "final_oof_predictions")


def run_reproduction(root: Path, out: Path, config=None, n_jobs=4, *, si=False):
    """Evaluate scheduled prefixes in order, using only one source of labels."""
    if si:
        from revision.si_data import load_si
    config = load_config() if config is None else config
    out.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc).isoformat()
    all_folds, all_predictions, sizes, inputs = [], [], [], []
    for snapshot in range(23):
        data = load_si(snapshot) if si else load_dataset(root, snapshot)
        splits = make_splits(data, random_seeds=(1,))
        folds, predictions, _ = evaluate(
            data, splits, [ModelSpec("CatBoost_DFT", "catboost", "dft")], config, n_jobs
        )
        all_folds.append(folds)
        all_predictions.append(predictions)
        sizes.append(
            {
                "snapshot": snapshot,
                "raw_experiments": data.raw_count,
                "complete_records": len(data.records),
                "features": data.features.shape[1],
            }
        )
        inputs.append(data.source)
    folds, predictions = pd.concat(all_folds, ignore_index=True), pd.concat(
        all_predictions, ignore_index=True
    )
    summary, repeats, stages = summarise(folds, predictions, config["threshold_percent"])
    summary = summary.merge(pd.DataFrame(sizes), on="snapshot", validate="one_to_one")
    if not si:
        legacy = pd.read_json(HERE / "legacy_metrics_reference.json")
        summary = summary.merge(legacy, on="snapshot", validate="one_to_one")
        summary["r2_difference"] = summary.fold_mean_r2 - summary.reference_mean_r2
        summary["mae_difference_pp"] = summary.fold_mean_mae_pp - summary.reference_mean_mae_pp
        summary["matches_reference"] = (summary.r2_difference.abs() <= 1e-6) & (
            summary.mae_difference_pp.abs() <= 1e-6
        )
    for name, table in [
        ("reproduction_summary", summary),
        ("fold_metrics", folds),
        ("oof_predictions", predictions),
        ("oof_metrics", repeats),
        ("stage_metrics", stages),
    ]:
        write_csv(table, out / f"{name}.csv")
    final = data  # Last prefix of the chosen series.
    write_csv(final.records, out / "complete_records.csv")
    write_csv(final.excluded, out / "excluded_records.csv")
    write_csv(pd.DataFrame(SCHEMA), out / "feature_dictionary.csv")
    plot_reproduction(summary, predictions, out, si=si)
    inputs.extend([root / "Data" / "PhysOrgdes_new.pkl", root / "Data" / "Cldes_new.pkl"])
    kind = "si_cumulative_random_cv" if si else "historical_cumulative_random_cv"
    write_manifest(root, out, config, sorted(set(inputs)), started, kind)
    if not si and not summary.matches_reference.all():
        raise AssertionError(
            "Some legacy results differ: inspect reproduction_summary.csv; no values were overwritten."
        )
    return summary
