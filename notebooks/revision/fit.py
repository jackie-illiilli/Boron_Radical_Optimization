"""Fit a registered Table S12 family. Checkpoints are shared with S13."""

from pathlib import Path

import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from joblib import Parallel, delayed
from sklearn.preprocessing import OneHotEncoder

import revision_models as rm
from . import CHEM, DFT, GROUPS, OUT, ROOT, SEEDS, STAGES
from .summary import COLUMNS, metrics
from .si_data import load_si

BLOCKS = {
    "site_id": "target_site",
    "B_Index": "borane",
    "ini_Index": "initiator",
    "sol_Index": "solvent",
    "S_Index": "thiol",
}
REAGENTS = {"B_Index", "ini_Index", "S_Index"}
WORK = OUT / "refit"


def matrices(data, split, model, cache=None):
    """Preserve the archived feature order. Fit every encoder on training rows."""
    if model == DFT:
        x = data.features.to_numpy(dtype=float)
        return x[split.train], x[split.test]
    use_fp = model in GROUPS["skfp"] + GROUPS["extended"]
    if model not in GROUPS["base"] and not use_fp:
        raise ValueError(f"Unknown CatBoost representation: {model}")
    if use_fp != (cache is not None):
        raise ValueError(f"Unexpected fingerprint inputs for {model}")
    train, test = [], []
    for column in [*BLOCKS, "eqs"]:
        if use_fp and column in REAGENTS:
            x = np.stack([cache[int(idx)] for idx in data.records[column]])
        elif model == "DFT_onehot_eq" and column != "eqs":
            names = [row["name"] for row in rm.SCHEMA if row["block"] == BLOCKS[column]]
            x = data.features[names].to_numpy(dtype=float)
        else:
            encoder = OneHotEncoder(handle_unknown="ignore", sparse_output=False, dtype=float)
            categories = data.records[[column]]
            train.append(encoder.fit_transform(categories.iloc[split.train]))
            test.append(encoder.transform(categories.iloc[split.test]))
            continue
        train.append(x[split.train])
        test.append(x[split.test])
    return np.concatenate(train, axis=1), np.concatenate(test, axis=1)


def fit_fold(data, split, name, cache, config):
    x, xt = matrices(data, split, name, cache)
    model = CatBoostRegressor(
        **config["catboost"], verbose=False, allow_writing_files=False, thread_count=1
    )
    model.fit(x, data.y[split.train])
    rows = data.records.iloc[split.test][["record_id", "stage"]].copy()
    return rows.assign(
        model=name,
        seed=split.seed,
        fold=split.fold,
        observed=data.y[split.test],
        predicted=model.predict(xt),
    )


def run_group(group, jobs=4, *, work=WORK):
    """Resume completed folds and validate each group before publishing its metrics."""
    if jobs < 1:
        raise ValueError("jobs must be positive")
    if group == "stages":
        pairs = [(i, DFT) for i in STAGES]
    else:
        pairs = [(22, name) for name in GROUPS[group]]
    work = Path(work)
    folder = work / "folds"
    folder.mkdir(parents=True, exist_ok=True)
    config = rm.load_config()
    if config["catboost"]["random_seed"] != 0:
        raise ValueError("The training seed must be zero")
    inputs = {i: load_si(i) for i in sorted({i for i, _ in pairs})}
    caches = {}
    tables = []
    for snapshot, name in pairs:
        data = inputs[snapshot]
        splits = rm.make_splits(data, SEEDS)
        paths = {
            (s.seed, s.fold): folder / f"{snapshot}_{name}_{s.seed}_{s.fold}.csv" for s in splits
        }
        pending = [s for s in splits if not paths[s.seed, s.fold].exists()]
        print(f"{snapshot:05d} {name}: {len(pending)} folds pending", flush=True)
        if pending and group in ("skfp", "extended") and not caches:
            from .fingerprints import prepare

            # Retain the original reagent order for conformer generation only.
            # The model itself never sees an untested borane 17 condition.
            caches = prepare(rm.load_dataset(ROOT), ROOT, work / group, group)
        if pending and name == CHEM:
            from . import graph
            from .structures import structures

            ids, _ = structures(data, ROOT)
            smiles = dict(zip(ids.reagent_id, ids.smiles))
            graph_dir = work / group
            graph_dir.mkdir(exist_ok=True)

        def save(split):
            if name == CHEM:
                _, frame = graph.fit(data, split, smiles, graph_dir, graph.CONFIG)
            else:
                frame = fit_fold(data, split, name, caches.get(name), config)
            path = paths[split.seed, split.fold]
            tmp = path.with_suffix(".tmp")
            frame.assign(snapshot=snapshot)[COLUMNS].to_csv(tmp, index=False)
            tmp.replace(path)

        if pending:
            Parallel(n_jobs=1 if name == CHEM else jobs, require="sharedmem")(
                delayed(save)(s) for s in pending
            )
        for (seed, fold), path in paths.items():
            frame = pd.read_csv(path, float_precision="round_trip")
            if not (
                frame.model.eq(name)
                & frame.snapshot.eq(snapshot)
                & frame.seed.eq(seed)
                & frame.fold.eq(fold)
            ).all():
                raise ValueError(f"Wrong fold metadata in {path}")
            tables.append(frame)
    result, per_seed, folds = metrics(pd.concat(tables, ignore_index=True), pairs)
    for stem, table in [("summary", result), ("per_seed", per_seed), ("per_fold", folds)]:
        table.to_csv(work / f"{group}_{stem}.csv", index=False)
    return result
