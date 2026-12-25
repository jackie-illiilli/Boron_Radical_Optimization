"""Draw retrospective figures from the saved SI scores and feature analysis."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

from revision import DATA, ROOT
from revision.si_data import records

STAGES = [
    ("Meta", 0, 8, "#18639A"),
    ("Ortho", 8, 14, "#AC473D"),
    ("Para", 14, 23, "#167357"),
]


def stage_table(scores=None):
    if scores is None:
        scores = pd.read_csv(DATA / "SI_trajectory_10seeds.csv", float_precision="round_trip")
    frame = records()
    if not scores.n_repeats.eq(10).all() or not scores.n_fits.eq(50).all():
        raise ValueError("Expected ten five-fold repeats per checkpoint")
    if scores.snapshot.tolist() != list(range(23)):
        raise ValueError("Expected 23 ordered checkpoints")
    parts = []
    for stage, lo, hi, color in STAGES:
        group = scores.iloc[lo:hi].copy()
        group["Stage"] = stage
        group["Round"] = group.snapshot - (lo - 1 if lo else 0)
        best = []
        for sn, n in zip(group.snapshot, group.n_records):
            prefix = frame.iloc[:50 + 10 * sn]
            if prefix["yield"].count() != n:
                raise ValueError(f"Unexpected SI sample count at checkpoint {sn}")
            best.append(prefix.loc[prefix.stage == stage.lower(), "yield"].max())
        group["Best yield (%)"] = best
        parts.append(group)
    return pd.concat(parts)


def save(fig, dest, dpi=200):
    fig.savefig(dest, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)


PANEL_COLORS = {"Meta": "#17859C", "Ortho": "#BD3038", "Para": "#104F9D"}
MANUSCRIPT_COLORS = {"Meta": "#3D9AA8", "Ortho": "#BF4044", "Para": "#0B4E9E"}
PANEL_MARKERS = {"Meta": "o", "Ortho": "s", "Para": "^"}
CV_LABEL = "Five-fold CV R²"


def draw_panel(fig, table, name, bounds, *, label_yield=True):
    """Plot observed maxima and the ten-repeat mean on a shared batch axis."""
    color = MANUSCRIPT_COLORS[name]
    x = table.Round.to_numpy()
    y = table["Best yield (%)"].to_numpy()
    score = table.fold_r2_mean.to_numpy()
    ax = fig.add_axes(bounds)
    cv = ax.twinx()
    ax.set(xticks=x, xlim=(x[0] - .35, x[-1] + .35), ylim=(0, 100),
           yticks=np.arange(0, 101, 20))
    if name == "Meta":
        cv.set(ylim=(-3, 1), yticks=np.arange(-3, 2))
    else:
        cv.set(ylim=(0, 1), yticks=np.linspace(0, 1, 5))
        cv.yaxis.set_major_formatter("{x:.2f}")
    if score.min() < cv.get_ylim()[0] or score.max() > cv.get_ylim()[1]:
        raise ValueError(f"Update the {name} R² axis before drawing the revised data")
    for axis in (ax, cv):
        axis.spines["top"].set_visible(False)
        axis.tick_params(labelsize=7.35, length=2.8, width=1.15, pad=2.75)
    ax.spines["right"].set_visible(False)
    cv.spines[["left", "bottom"]].set_visible(False)
    ax.set_ylabel("Best observed yield (%)", fontsize=7.8, labelpad=5.1)
    ax.set_xlabel("Experimental batch", fontsize=8.1, labelpad=5.1)
    cv.set_ylabel(CV_LABEL, fontsize=7.8, labelpad=3.2)
    ax.set_title(r"$\mathbfit{" + name + "}$-selectivity", color=color, weight="bold",
                 fontsize=8.55, pad=9.4)
    ax.fill_between(x, 0, y, color=color, alpha=.065)
    # Mark the first batch to reach the stage maximum, including plateaus.
    k = int(y.argmax())
    best, = ax.plot(x, y, color=color, marker=PANEL_MARKERS[name], lw=1.9, ms=5.5,
                    markevery=np.arange(len(x)) != k, label="Best yield")
    line, = cv.plot(x, score, color=color, alpha=.55, ls=(0, (3.8, 2.1)), lw=1.12,
                    marker="D", ms=2.85, mew=1, mfc="white", label=CV_LABEL)
    ax.plot(x[k], y[k], "o", color=color, ms=7.25, mec="white", mew=.9)
    if label_yield:  # In the editable ChemDraw panel these labels are separate objects.
        dx, dy = {"Meta": (1.5, 8.5), "Ortho": (-3.5, 8.5), "Para": (-13.5, -.8)}[name]
        ax.annotate(f"{y[k]:.0f}%", (x[k], y[k]), xytext=(dx, dy), ha="center", va="center",
                    textcoords="offset points", color=color, fontsize=8, weight="bold")
    ax.legend(handles=[best, line], loc="lower right", fontsize=6.1, frameon=False,
              handlelength=1.85, handletextpad=.45, borderaxespad=.42, labelspacing=.35,
              markerscale=.84)


def manuscript_charts(table, folder, *, label_yield=True, vector=False):
    """Render each ChemDraw panel and the complete three-stage Fig. 3b."""
    with plt.rc_context({"font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "mathtext.fontset": "custom", "mathtext.bfit": "sans:bold:italic",
                         "mathtext.cal": "sans:italic",
                         "axes.linewidth": 1.15, "pdf.fonttype": 42}):
        # Keep the original ChemDraw object dimensions. The meta scale has shorter labels.
        full = plt.figure(figsize=(1649 / 180, 514 / 180), dpi=360)
        full.text(47 / 1649, 1 - 68 / 514, "b", fontsize=13.6, weight="bold")
        for j, (name, lo, hi, _) in enumerate(STAGES):
            block = table.iloc[lo:hi]
            width = 323 if j == 0 else 309
            one = plt.figure(figsize=(2.91, 802 / 300), dpi=300)
            draw_panel(one, block, name, (107 / 516, 89 / 474, width / 516, 318 / 474),
                       label_yield=label_yield)
            one.savefig(folder / f"Figure3_{name}.png", facecolor="white")
            plt.close(one)
            draw_panel(full, block, name, ((159 + 516 * j) / 1649, 97 / 514, width / 1649, 318 / 514))
        full.savefig(folder / "Figure3b_SI.png", facecolor="white")
        if vector:
            full.savefig(folder / "Figure3b_SI.pdf")
        plt.close(full)


def repeat_spread(table, repeats, output):
    """Show the spread of the ten five-fold averages, including extreme early scores."""
    fig, axes = plt.subplots(2, 4, figsize=(13, 6.2), width_ratios=[3, 4, 5, 7])
    fig.subplots_adjust(left=.07, right=.98, top=.81, bottom=.13, wspace=.34, hspace=.27)
    fig.text(.027, .935, "Sensitivity to fold assignment", fontsize=16, weight="bold",
             color="#173B54")
    fig.text(.027, .883, "Each point averages five held-out folds. Lines show ten-repeat means and bars show ±1 sample SD. "
             "The vertical scale varies by panel.", color="#415969", fontsize=10)
    for j, (start, end) in enumerate([(0, 3), (3, 8), (8, 14), (14, 23)]):
        subset = table.iloc[start:end]
        name = subset.Stage.iloc[0]
        color = PANEL_COLORS[name]
        axes[0, j].set_title(name + (" · initial" if j == 0 else " · later" if j == 1 else ""),
                             fontsize=11, weight="bold", color=color, pad=9)
        for i, metric in enumerate(["r2", "mae"]):
            ax = axes[i, j]
            for sn, rnd in zip(subset.snapshot, subset.Round):
                vals = repeats[repeats.snapshot == sn].sort_values("seed")
                scores = vals["fold_mean_r2" if i == 0 else "fold_mean_mae_pp"]
                ax.scatter(rnd + np.linspace(-.19, .19, len(vals)), scores, color="#738895",
                           s=13, alpha=.66, edgecolors="none", zorder=2)
            ax.errorbar(subset.Round, subset[f"fold_{metric}_mean"],
                        yerr=subset[f"fold_{metric}_sd"], fmt="o-", color=color,
                        capsize=3, lw=1.45, ms=4.5, zorder=3)
            ax.set_xticks(subset.Round)
            ax.set_xlim(subset.Round.min() - .48, subset.Round.max() + .48)
            ax.margins(y=.14)
            ax.spines[["right", "top", "left"]].set_visible(False)
            ax.spines["bottom"].set_color("#BDD0D7")
            ax.grid(axis="y", color="#E0E7EB", lw=.65)
            ax.tick_params(labelsize=9, length=0, pad=5, colors="#324858")
            if j == 0:
                ax.set_ylabel("R²" if i == 0 else "MAE (pp)", fontsize=11)
            if i == 1:
                ax.set_xlabel("Experimental batch", labelpad=7, fontsize=9)
    save(fig, output / "repeat_spread.png", dpi=180)


def stage_charts(table, folder):
    manuscript_charts(table, folder)
    fig, ax = plt.subplots(figsize=(10.2, 3.3), layout="constrained")
    for name, lo, hi, color in STAGES:
        g = table.iloc[lo:hi]
        y = g["Best yield (%)"]
        ax.plot(g.raw_experiments, y, "o-", color=color, ms=4, label=name)
        if name == "Para":
            f, panel = plt.subplots(figsize=(4.6, 3.7), layout="constrained")
            panel.plot(g.Round, y, "o-", color="#257747", ms=4)
            panel.set(xticks=g.Round, xlabel="Round", ylabel="Best yield (%)",
                      ylim=(20, 85), title="Para optimization")
            save(f, folder / "Para-Optimization.png")
    ax.set(xlabel="Cumulative scheduled conditions", ylabel="Best yield (%)", ylim=(20, 90))
    ax.grid(axis="y", color="#E0E6EA", lw=.7)
    ax.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0))
    save(fig, folder / "Figure2_yield.png")


def descriptors(folder):
    weights = pd.read_csv(ROOT / "Data/Feature_Importance.csv").sort_values("Importance")
    matrix = pd.read_csv(ROOT / "Data/Correlation_matrix.csv", index_col=0)
    if set(weights.Feature) != set(matrix) or list(matrix.index) != list(matrix.columns):
        raise ValueError("Inconsistent descriptor names")
    fig, ax = plt.subplots(figsize=(7, 9.6), layout="constrained")
    bars = ax.barh(weights.Feature, weights.Importance, height=.72, color="#29759A")
    ax.bar_label(bars, fmt="%.2f", fontsize=7, padding=3, color="#203948")
    ax.set_xlabel("CatBoost feature importance (%)")
    ax.set_xlim(0, weights.Importance.max() * 1.14)
    ax.tick_params(axis="y", labelsize=8, length=0)
    ax.grid(axis="x", color="#E2E9ED", lw=.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    save(fig, folder / "Feature_Importance.png")
    fig, ax = plt.subplots(figsize=(10.8, 10.2), layout="constrained")
    palette = LinearSegmentedColormap.from_list("absr", ["#F6FAFC", "#9CCADC", "#23638B", "#122842"])
    mask = np.triu(np.ones(matrix.shape, dtype=bool), k=1)
    im = ax.imshow(np.ma.masked_array(matrix.to_numpy(), mask), cmap=palette, vmin=0, vmax=1)
    ax.set_xticks(range(len(matrix)), matrix.columns, rotation=90)
    ax.set_yticks(range(len(matrix)), matrix.index)
    ax.tick_params(length=0, labelsize=7.5)
    ax.spines[:].set_visible(False)
    ax.set_xticks(np.arange(-.5, len(matrix)), minor=True)
    ax.set_yticks(np.arange(-.5, len(matrix)), minor=True)
    ax.grid(which="minor", color="white", linewidth=.5)
    ax.tick_params(which="minor", length=0)
    cax = ax.inset_axes([.63, .83, .30, .022])
    fig.colorbar(im, cax=cax, orientation="horizontal", label="Absolute Pearson correlation")
    ax.text(.78, .70, "Diagonal shows correlation with yield",
            transform=ax.transAxes, ha="center", fontsize=9)
    save(fig, folder / "Correlation_matrix.png")


if __name__ == "__main__":
    folder = ROOT / "Figure"
    stage_charts(stage_table(), folder)
    descriptors(folder)
