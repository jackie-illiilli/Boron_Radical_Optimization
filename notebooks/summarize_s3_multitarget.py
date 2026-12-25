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


def compare_batches(summary, output):
    """Plot the observed series in Table S27 without fitting a model."""
    import matplotlib.pyplot as plt

    # Compare observed para yields in the eight ten-condition S3 batches.
    # The separate 50-condition S3 initialization appears only in the summary above.
    from revision.si_data import prefix
    hierarchical = prefix(21).iloc[180:260]
    assert len(hierarchical) == 80 and hierarchical.Cl_Index.eq(5002).all()
    comparison = summary.loc[1:, ["best_para"]].copy()
    comparison["S3_direct"] = comparison.pop("best_para").cummax()
    comparison["hierarchical"] = hierarchical.groupby([i // 10 + 1 for i in range(80)])["yield"].max().cummax()
    output.mkdir(exist_ok=True, parents=True)
    comparison.to_csv(output / "para_batches.csv")
    fig, ax = plt.subplots(figsize=(3.9, 3.66))
    fig.subplots_adjust(left=.17, right=.95, bottom=.19, top=.83)
    ax.set(xlim=(.6, 8.4), ylim=(0, 80), xticks=range(1, 9), yticks=range(0, 81, 20),
           xlabel="Experiment batch", ylabel="Best observed yield (%)")
    ax.set_title("Yield optimization", color="#043680", weight="bold", style="italic", pad=13)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(1.3)
    ax.tick_params(labelsize=8.5, width=1.3)
    for key, label, color, marker, size in [
        ("hierarchical", "Hierarchical", "#104F9D", "^", 7),
        ("S3_direct", "Direct", "#7C99C3", "o", 5.5),
    ]:
        series = comparison[key]
        ax.plot(series.index, series, marker=marker, color=color, ms=size, lw=2,
                mec="white" if key == "S3_direct" else color, label=label)
        ax.annotate(f"{series.iloc[-1]:.0f}%", (8, series.iloc[-1]), xytext=(-11, 5),
                    textcoords="offset points", ha="right", color="white", weight="bold",
                    fontsize=8, bbox=dict(boxstyle="round,pad=.23", fc=color, ec="none"))
    ax.legend(loc="upper left", frameon=False, fontsize=8, borderaxespad=0)
    fig.savefig(output / "para_batches.pdf")
    fig.savefig(output / "para_batches.png", dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    summary, outcomes = summarize()
    print(summary.to_string())
    best = outcomes.difference.eq(outcomes.difference.max())
    print(outcomes.loc[best, ["experiment_id", *TARGETS, "difference"]].to_string(index=False))

    output = DATA.parents[2] / "outputs/revision/S3_multitarget_final"
    compare_batches(summary, output)
    summary.to_csv(output / "all_rounds.csv")
