"""Reconciled SI labels for retrospective analyses and new fits."""

from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
import re

import numpy as np
import pandas as pd

import revision_models as rm
from . import DATA, ROOT

INPUT = DATA / "reference_inputs/SI_backfill_270.csv"
INPUT_DIGEST = "c8371730879c633fae6239fac7a17648f5fccf3e9977d21c1c278058296890ff"
COUNTS = {7: 111, 13: 169, 22: 259}
CODES = {"trace": 0, "<10%": 0, "<5": 5}
FIELDS = ["B_Index", "eqs", "Cl_Index", "Cl_Atomid", "S_Index", "ini_Index", "sol_name", "sol_Index"]


def label(text, table):
    """Return only quantitative target yields. Keep trace and limit codes separate."""
    if text in ("\\", "trace", "<5", "<10%"):
        return np.nan
    if re.fullmatch(r"\d+%?", text):
        return float(text.rstrip("%"))
    ratio = re.fullmatch(r"(\d+)%\s*\(([\d.]+):([\d.]+)\)", text)
    if table != "S19" or not ratio:
        raise ValueError(f"Unsupported SI yield in {table}: {text!r}")
    total, para, ortho = map(Decimal, ratio.groups())
    return float((total * para / (para + ortho)).quantize(Decimal(1), rounding=ROUND_HALF_UP))


def records():
    """Keep all scheduled rows so that filters do not change record identifiers."""
    # Ignore platform line endings. Fold audits alone cannot catch a changed reagent ID.
    if sha256(INPUT.read_text(encoding="utf8").encode("utf8")).hexdigest() != INPUT_DIGEST:
        raise ValueError("SI source changed. Review the extract before reusing saved predictions.")
    frame = pd.read_csv(INPUT, dtype={"si_text": str}, float_precision="round_trip")
    order = [(t, i + 1) for t, n in (("S10", 50), ("S17", 70), ("S18", 60), ("S19", 90))
             for i in range(n)]
    if list(zip(frame.table, frame.data_row)) != order or frame.record_id.tolist() != [
        f"exp_{i:04d}" for i in range(1, 271)
    ]:
        raise ValueError("SI source order or record identifiers changed")
    if frame[FIELDS].isna().any().any():
        raise ValueError("Incomplete reaction-condition inputs in SI backfill")
    numeric = pd.Series([label(t, s) for t, s in zip(frame.si_text, frame.table)])
    if not numeric.equals(frame.target_rounded_pct):
        raise ValueError("SI target yields disagree with the reported numbers or ratios")
    codes = frame.si_text.map(CODES)
    if frame.loc[codes.notna(), "si_text"].value_counts().to_dict() != {
        "trace": 4, "<10%": 6, "<5": 1
    }:
        raise ValueError("Unexpected trace or limit codes")
    frame["yield"] = numeric.fillna(codes)
    if frame.loc[frame.B_Index == 17, "record_id"].tolist() != ["exp_0126", "exp_0129"] or (
        frame.loc[frame.B_Index.isin([3, 17]), "yield"].notna().any()
    ):
        raise ValueError("Unavailable boranes cannot have training labels")
    return frame


def prefix(snapshot=22):
    """Slice scheduled rows before excluding missing outcomes, preserving experiment IDs."""
    if not isinstance(snapshot, (int, np.integer)) or snapshot not in range(23):
        raise ValueError("Expected a scheduled checkpoint from 0 to 22")
    return records().iloc[:50 + 10 * snapshot].copy()


def load_si(snapshot=22):
    """Use SI results only for conditions scheduled through the requested checkpoint."""
    frame = prefix(snapshot)
    data = rm.dataset_from_frame(ROOT, snapshot, frame[FIELDS + ["yield"]], INPUT)
    expected = COUNTS.get(snapshot, frame["yield"].count())
    if data.features.shape != (expected, 44 if snapshot < 8 else 82):
        raise ValueError("Unexpected SI dataset dimensions")
    meta = frame.set_index("record_id").loc[data.records.record_id]
    if not np.array_equal(meta.stage, data.records.stage):
        raise ValueError("Unexpected target site in SI table")
    for col in ("table", "data_row", "si_text", "label_type"):
        data.records[col] = meta[col].to_numpy()
    return data


def distributions():
    data = load_si()
    fields = pd.concat([data.records[["stage", "yield"]], data.features[["B_spin", "S_BV_4A"]]], axis=1)
    quantiles = fields.groupby("stage", sort=False).quantile([0.25, 0.5, 0.75])
    quantiles.index.names = ["stage", "quantile"]
    return quantiles.reset_index()
