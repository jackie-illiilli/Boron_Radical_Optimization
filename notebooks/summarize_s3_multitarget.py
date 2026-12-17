"""Summarize measured para/ortho outcomes for the completed S3 campaign."""
from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "Data/revision/S3_multitarget"
KEYS = ["B_Index", "S_Index", "ini_Index", "sol_Index", "eqs"]
TARGETS = ["yield_para_percent", "yield_ortho_percent"]


def summarize():
    initial = pd.read_csv(DATA / "Revision_MultiTarget_trichloro_initial50.csv", keep_default_na=False)
    assert len(initial) == 50
    batches = [initial.assign(round=0)]
    for number in range(1, 9):
        prefix = DATA / "corrected_UCB" / f"Revision_MultiTarget_S3_round{number:02d}"
        plan, result = [pd.read_csv(f"{prefix}_{kind}.csv", keep_default_na=False)
                        for kind in ("forExp", "Result")]
        identity = ["candidate_id", *KEYS, "Cl_Index", "Cl_Atomid"]
        pd.testing.assert_frame_equal(
            plan.set_index("experiment_id")[identity].sort_index(),
            result.set_index("experiment_id")[identity].sort_index(), check_dtype=False)
        assert len(result) == 10 and result.experiment_id.is_unique
        batches.append(result.assign(round=number))
    df = pd.concat(batches, ignore_index=True)
    assert df.Cl_Index.eq(5002).all() and not df.duplicated(KEYS).any()
    for col in TARGETS:
        s = df[col].astype(str).str.strip().str.lower()
        df[col] = pd.to_numeric(s.mask(s.isin(["trace", "/", ""])).str.removesuffix("%"))
        assert df[col].dropna().between(0, 100).all()
    df["difference"] = df[TARGETS[0]] - df[TARGETS[1]]
    summary = df.groupby("round").agg(scheduled=("experiment_id", "size"),
                                      numeric_pairs=("difference", "count"),
                                      best_para=(TARGETS[0], "max"),
                                      best_difference=("difference", "max"))
    summary["cumulative_best_para"] = summary.best_para.cummax()
    summary["cumulative_best_difference"] = summary.best_difference.cummax()
    return summary, df


if __name__ == "__main__":
    summary, outcomes = summarize()
    print(summary.to_string())
    best = outcomes.difference.eq(outcomes.difference.max())
    print(outcomes.loc[best, ["experiment_id", *TARGETS, "difference"]].to_string(index=False))

    # Compare observed para yields in the eight ten-condition S3 batches.
    # The separate 50-condition S3 initialization appears only in the summary above.
    root = DATA.parents[2]
    hierarchical = pd.read_excel(root / "Data/Iteration/Result_sum_00022.xlsx").iloc[180:260]
    assert len(hierarchical) == 80 and hierarchical.Cl_Index.eq(5002).all()
    comparison = summary.loc[1:, ["best_para"]].copy()
    comparison["S3_direct"] = comparison.pop("best_para").cummax()
    comparison["hierarchical"] = hierarchical.groupby([i // 10 + 1 for i in range(80)])["yield"].max().cummax()
    output = root / "outputs/revision/S3_multitarget_final"
    output.mkdir(exist_ok=True, parents=True)
    summary.to_csv(output / "all_rounds.csv")
    comparison.to_csv(output / "para_batches.csv")
    ax = comparison.plot(marker="o", ylim=(0, 75), xticks=range(1, 9),
                         xlabel="S3 optimization batch (10 conditions per batch)",
                         ylabel="Best observed para yield in batches 1–8 (%)")
    ax.figure.savefig(output / "para_batches.pdf", bbox_inches="tight")
