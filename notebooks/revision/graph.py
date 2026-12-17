"""Fixed-epoch, outer-CV Chemprop multicomponent benchmark (no test selection)."""

import os

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
import json
import time
import numpy as np
import pandas as pd
import torch
from lightning import pytorch as pl
from sklearn.preprocessing import OneHotEncoder
from chemprop import data as cd, featurizers, nn, models
import revision_models as rm
from . import CHEM as NAME

CONFIG = dict(
    epochs=50,
    batch_size=64,
    hidden_dim=300,
    depth=3,
    ffn_hidden_dim=300,
    ffn_layers=1,
    dropout=0.0,
    batch_norm=False,
    shared=False,
    aggregation="mean",
    model_seed=0,
    warmup_epochs=2,
    init_lr=1e-4,
    max_lr=1e-3,
    final_lr=1e-4,
    accelerator="gpu",
    precision="32-true",
    deterministic=True,
)
OHE_COLUMNS = ["site_id", "sol_Index", "eqs"]
COMPONENTS = ["B_Index", "ini_Index", "S_Index"]


class LossHistory(pl.Callback):
    def __init__(self):
        self.rows = []

    def on_train_epoch_end(self, trainer, module):
        self.rows.append(
            dict(
                epoch=int(trainer.current_epoch) + 1,
                **{
                    k: float(v.detach().cpu())
                    for k, v in trainer.callback_metrics.items()
                    if torch.is_tensor(v) and v.numel() == 1
                },
            )
        )


def dataset(records, y, smiles, extra):
    parts = []
    for j, column in enumerate(COMPONENTS):
        points = [
            cd.MoleculeDatapoint.from_smi(
                smiles[int(idx)],
                y=np.array([target], dtype=np.float32),
                x_d=extra[i] if j == 0 else None,
            )
            for i, (idx, target) in enumerate(zip(records[column], y))
        ]
        part = cd.MoleculeDataset(points, featurizers.SimpleMoleculeMolGraphFeaturizer())
        part.cache = True
        parts.append(part)
    result = cd.MulticomponentDataset(parts)
    assert result.d_xd == extra.shape[1]
    return result


def fit(data, split, smiles, out, config):
    started = time.perf_counter()
    pl.seed_everything(config["model_seed"], workers=True, verbose=False)
    torch.set_num_threads(1)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    enc = OneHotEncoder(handle_unknown="ignore", sparse_output=False, dtype=np.float32)
    train = data.records.iloc[split.train]
    test = data.records.iloc[split.test]
    x = enc.fit_transform(train[OHE_COLUMNS])
    xt = enc.transform(test[OHE_COLUMNS])
    tr = dataset(train, data.y[split.train], smiles, x)
    # No held-out yields enter the prediction dataset or Trainer.
    te = dataset(test, np.zeros(len(test)), smiles, xt)
    scaler = tr.normalize_targets()
    mp = nn.MulticomponentMessagePassing(
        [
            nn.BondMessagePassing(
                d_h=config["hidden_dim"], depth=config["depth"], dropout=config["dropout"]
            )
            for _ in COMPONENTS
        ],
        n_components=3,
        shared=config["shared"],
    )
    predictor = nn.RegressionFFN(
        input_dim=mp.output_dim + x.shape[1],
        hidden_dim=config["ffn_hidden_dim"],
        n_layers=config["ffn_layers"],
        dropout=config["dropout"],
        output_transform=nn.UnscaleTransform.from_standard_scaler(scaler),
    )
    model = models.MulticomponentMPNN(
        mp,
        nn.MeanAggregation(),
        predictor,
        batch_norm=config["batch_norm"],
        warmup_epochs=config["warmup_epochs"],
        init_lr=config["init_lr"],
        max_lr=config["max_lr"],
        final_lr=config["final_lr"],
    )
    history = LossHistory()
    trainer = pl.Trainer(
        accelerator=config["accelerator"],
        devices=1,
        max_epochs=config["epochs"],
        precision=config["precision"],
        deterministic=config["deterministic"],
        logger=False,
        enable_checkpointing=False,
        enable_progress_bar=False,
        enable_model_summary=False,
        num_sanity_val_steps=0,
        limit_val_batches=0,
        callbacks=[history],
    )
    loader = cd.build_dataloader(
        tr, batch_size=config["batch_size"], num_workers=0, shuffle=True, seed=config["model_seed"]
    )
    testloader = cd.build_dataloader(
        te, batch_size=config["batch_size"], num_workers=0, shuffle=False
    )
    trainer.fit(model, loader)
    pred = torch.cat(trainer.predict(model, testloader)).detach().cpu().numpy().reshape(-1)
    assert len(pred) == len(test) and np.isfinite(pred).all()
    folder = out / f"seed_{split.seed}_fold_{split.fold}"
    folder.mkdir(exist_ok=True)
    trainer.save_checkpoint(folder / "model.ckpt", weights_only=True)
    pd.DataFrame(history.rows).to_csv(folder / "training_history.csv", index=False)
    metadata = dict(
        config=config,
        components=COMPONENTS,
        ohe_columns=OHE_COLUMNS,
        ohe_categories=[v.tolist() for v in enc.categories_],
        ohe_feature_names=enc.get_feature_names_out().tolist(),
        target_mean=scaler.mean_.tolist(),
        target_scale=scaler.scale_.tolist(),
        train_ids=train.record_id.tolist(),
        test_ids=test.record_id.tolist(),
        n_parameters=sum(p.numel() for p in model.parameters()),
        final_epoch=int(trainer.current_epoch),
        n_steps=int(trainer.global_step),
    )
    (folder / "preprocessing.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    np.savez_compressed(folder / "test_onehot.npz", X=xt)
    metrics = dict(
        model=NAME,
        seed=split.seed,
        fold=split.fold,
        **rm.score(data.y[split.test], pred),
        n_parameters=metadata["n_parameters"],
        n_onehot_features=x.shape[1],
        seconds=time.perf_counter() - started,
    )
    predictions = (
        test[["record_id", "stage"]]
        .copy()
        .assign(
            model=NAME,
            seed=split.seed,
            fold=split.fold,
            observed=data.y[split.test],
            predicted=pred,
            predicted_nonnegative=np.maximum(pred, 0),
        )
    )
    return metrics, predictions
