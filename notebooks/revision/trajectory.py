"""Repeated five-fold DFT validation at each cumulative SI checkpoint."""

import json

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import revision_models as rm
from . import DATA, DFT, OUT, SEEDS, STAGES
from .fit import fit_fold
from .si_data import load_si
from .summary import ARCHIVE, COLUMNS, metrics

PREDICTIONS = DATA / "trajectory_predictions.csv.gz"
RESULTS = OUT / "trajectory_10seeds"
PAIRS = [(i, DFT) for i in range(23)]


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def train(jobs, *, seed_one=None, endpoints=None, work=None):
    """Refit all folds, or complete the two existing, verified prediction sets."""
    if jobs < 1:
        raise ValueError("Use a positive number of jobs")
    config = rm.load_config()
    frames = []
    for i, model in PAIRS:
        if endpoints is not None and i in STAGES:
            frames.append(endpoints.loc[endpoints.snapshot.eq(i), COLUMNS])
            continue
        data = load_si(i)
        splits = rm.make_splits(data, SEEDS)
        if seed_one is not None:
            keep = seed_one.loc[seed_one.snapshot.eq(i)].assign(model=model)
            frames.append(keep[COLUMNS])
            splits = [s for s in splits if s.seed != 1]
        print(f"Checkpoint {i:02}: {len(splits)} fits", flush=True)
        tables = Parallel(n_jobs=jobs, require="sharedmem")(
            delayed(fit_fold)(data, s, model, None, config) for s in splits
        )
        fresh = pd.concat(tables, ignore_index=True).assign(snapshot=i)[COLUMNS]
        if work is not None:
            fresh.to_csv(work / f"checkpoint_{i:02}.csv", index=False)
        frames.append(fresh)
    return pd.concat(frames, ignore_index=True).sort_values(["snapshot", "seed", "fold", "record_id"])


def summarize(predictions):
    """Use the S13 scoring convention, including sklearn's finite constant-fold scores."""
    scores, repeats, folds = metrics(predictions, PAIRS)
    constants = predictions.groupby(["snapshot", "seed", "fold"])["observed"].nunique().eq(1)
    folds = folds.join(constants.rename("constant_target"), on=["snapshot", "seed", "fold"])
    grouped = predictions.groupby("snapshot")
    scores.insert(1, "raw_experiments", 50 + scores.snapshot * 10)
    scores.insert(2, "n_records", scores.snapshot.map(grouped.record_id.nunique()))
    scores["n_repeats"] = scores.snapshot.map(grouped.seed.nunique())
    scores["n_fits"] = scores.snapshot.map(folds.groupby("snapshot").size())
    scores["constant_folds"] = scores.snapshot.map(folds.groupby("snapshot").constant_target.sum())
    return scores, repeats, folds


def check_reference(predictions, scores, repeats):
    """The three endpoints share S13 predictions. The first repeat recovers seed 1."""
    keys = ["snapshot", "seed", "fold", "record_id"]
    bench = read(ARCHIVE)
    ref = bench[bench.model == DFT].set_index(keys).sort_index()
    here = predictions[predictions.snapshot.isin(STAGES)].set_index(keys).sort_index()
    if not here.index.equals(ref.index) or not np.allclose(
        here.predicted, ref.predicted, rtol=0, atol=1e-10
    ):
        raise ValueError("Stage-end predictions differ from Table S13")
    first = read(DATA / "SI_trajectory.csv").set_index("snapshot")
    cols = ["fold_mean_r2", "fold_mean_mae_pp"]
    seed = repeats[repeats.seed == 1].set_index("snapshot")
    if not np.allclose(seed.loc[first.index, cols], first[cols], rtol=0, atol=1e-10):
        raise ValueError("First repeat differs from the seed-1 trajectory")
    cols = ["fold_r2_mean", "fold_r2_sd", "fold_mae_mean", "fold_mae_sd"]
    ref = read(DATA / "SI_endpoints.csv").set_index("snapshot")
    if not np.allclose(scores.set_index("snapshot").loc[ref.index, cols], ref[cols],
                       rtol=0, atol=1e-10):
        raise ValueError("Stage-end metrics differ from Table S13")


def run(*, refit=False, jobs=4):
    """Keep fresh fits separate from the archived predictions used for Fig. 3b."""
    from .si_data import INPUT
    from si_figures import manuscript_charts, repeat_spread, stage_table

    output = RESULTS / ("refit" if refit else "archive")
    output.mkdir(parents=True, exist_ok=True)
    predictions = train(jobs) if refit else read(PREDICTIONS)
    scores, repeats, folds = summarize(predictions)
    if refit:
        predictions.to_csv(output / PREDICTIONS.name, index=False)
    else:
        check_reference(predictions, scores, repeats)
    table = stage_table(scores)
    manuscript_charts(table, output)
    repeat_spread(table, repeats, output)
    for name, table in [("SI_trajectory_10seeds", scores), ("per_seed", repeats),
                        ("per_fold", folds)]:
        rm.write_csv(table, output / f"{name}.csv")
    manifest = dict(
        source="fresh fits" if refit else PREDICTIONS.name,
        predictions_sha256=rm.sha256(output / PREDICTIONS.name if refit else PREDICTIONS),
        si_input_sha256=rm.sha256(INPUT),
        split_seeds=SEEDS,
        model=rm.load_config()["catboost"],
        checkpoints=len(scores), folds=len(folds), predictions=len(predictions),
        scoring="Raw predictions. Average five test folds, then report mean and sample SD over ten partitions.",
        constant_targets="sklearn r2_score default: 0 for imperfect, 1 for perfect predictions.",
    )
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
    return scores
