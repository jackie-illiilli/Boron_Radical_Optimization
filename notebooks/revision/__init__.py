"""Fixed study design for Supplementary Tables S12 and S13."""

import csv
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "Data/revision/benchmark_summaries"
OUT = ROOT / "outputs/revision/SI_38/si_259"
STAGES = {7: "meta", 13: "ortho", 22: "para"}
SEEDS = tuple(
    json.loads((HERE.parent / "revision_config.json").read_text("utf8"))["random_cv_seeds"]
)
if SEEDS != tuple(range(1, 11)):
    raise ValueError("Table S12 requires split seeds 1–10")

with (HERE / "catalog.csv").open(encoding="utf8", newline="") as stream:
    CATALOG = tuple(csv.DictReader(stream))
MODELS = tuple(row["model"] for row in CATALOG)
LABELS = {row["model"]: row["representation"] for row in CATALOG}
COUNTS = {"base": 3, "skfp": 7, "extended": 27, "chemprop": 1}
if (
    Counter(row["group"] for row in CATALOG) != COUNTS
    or len(set(MODELS)) != 38
    or len(set(LABELS.values())) != 38
):
    raise ValueError("Expected exactly 38 unique Table S12 representations")
GROUPS = {g: tuple(row["model"] for row in CATALOG if row["group"] == g) for g in COUNTS}
DFT = "Legacy_DFT_numeric_eq"
CHEM = "Chemprop_DMPNN3_OneHot"
if set(GROUPS["base"]) != {DFT, "DFT_onehot_eq", "All_OneHot"} or GROUPS["chemprop"] != (CHEM,):
    raise ValueError("Unexpected reference or graph representation")


def expected_pairs():
    """Two earlier DFT endpoints plus all final representations."""
    return [(i, DFT) for i in STAGES if i != 22] + [(22, name) for name in MODELS]
