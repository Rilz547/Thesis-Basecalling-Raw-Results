# %% [markdown]
# # D.1 Overlap decode - charts
# Run cell by cell (VS Code "Run Cell", or paste into Jupyter) or all at once: `python3 plot_overlap.py`.
# Reads the two CSVs in this folder; writes PNG + SVG into `charts/` next to this file.
# Mode A (`-o /dev/null`) throughout. Baseline = `ov_off`.

# %% Setup: imports, paths, style
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

# works both as a script and as notebook cells run from the repo root or from this folder
try:
    HERE = Path(__file__).resolve().parent
except NameError:
    HERE = Path.cwd()
for cand in (
    HERE,
    HERE / "D1-overlap",
    HERE / "final-results-for-report" / "D1-overlap",
):
    if (cand / "overlap.csv").exists():
        break
OUT = HERE / "charts"
OUT.mkdir(exist_ok=True)

# colours: one per model (identity), fixed order; text stays in ink colours
FAST, HAC = "#2a78d6", "#eb6834"  # categorical slots 1 and 2
INK, MUTED, GRID = "#1f1f1e", "#6b6a63", "#e6e5e0"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "axes.axisbelow": True,
        "figure.dpi": 120,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
    }
)

LABEL = {
    "dna_fast_1k": "DNA FAST 1k",
    "dna_fast_20k": "DNA FAST 20k",
    "dna_hac_1k": "DNA HAC 1k",
    "dna_hac_20k": "DNA HAC 20k",
    "rna_fast_1k": "RNA FAST 1k",
    "rna_fast_20k": "RNA FAST 20k",
    "rna_hac_1k": "RNA HAC 1k",
    "rna_hac_20k": "RNA HAC 20k",
}


def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"{name}.{ext}")
    print("saved", OUT / f"{name}.png")


# %% Load the data
ov = pd.read_csv(HERE / "overlap.csv")
split = pd.read_csv(HERE / "upstream-to-ovoff-by-commit.csv")
ov["label"] = ov["cell"].map(LABEL)
ov["model"] = ov["cell"].str.contains("fast").map({True: "FAST", False: "HAC"})
ov[
    [
        "label",
        "ov_off_mean_s",
        "ov_on_mean_s",
        "ov_on_n",
        "time_change_pct",
        "speedup_x",
    ]
]

# %% Chart 1: time change from overlap decode, per test
# The headline story: FAST is decode-bound, so hiding decode behind inference helps a lot; HAC is inference-bound.
order = [
    "dna_fast_1k",
    "dna_fast_20k",
    "rna_fast_1k",
    "rna_fast_20k",
    "dna_hac_1k",
    "dna_hac_20k",
    "rna_hac_1k",
    "rna_hac_20k",
]
d = ov.set_index("cell").loc[order].iloc[::-1]  # reversed so the first row is on top

fig, ax = plt.subplots(figsize=(7.5, 4.2))
colors = [FAST if m == "FAST" else HAC for m in d["model"]]
ax.barh(
    d["label"],
    d["time_change_pct"],
    color=colors,
    height=0.6,
    edgecolor="white",
    linewidth=2,
)
for y, (pct, sx, n) in enumerate(
    zip(d["time_change_pct"], d["speedup_x"], d["ov_on_n"])
):
    dagger = " †" if n < 3 else ""
    ax.text(
        pct - 0.4,
        y,
        f"{pct:.1f} %  ({sx:.2f}×){dagger}",
        va="center",
        ha="right",
        color=INK,
        fontsize=9,
    )
ax.axvline(0, color=MUTED, linewidth=1)
ax.set_xlim(min(d["time_change_pct"]) * 1.45, 1)
ax.set_xlabel("time change vs ov_off (%)  ← faster")
ax.grid(axis="y", visible=False)
ax.set_title("Overlap decode: time change against ov_off")
ax.legend(
    handles=[
        plt.Rectangle((0, 0), 1, 1, color=FAST),
        plt.Rectangle((0, 0), 1, 1, color=HAC),
    ],
    labels=["FAST model", "HAC model"],
    frameon=False,
    loc="lower left",
)
fig.text(
    0,
    -0.04,
    "Mode A (/dev/null), mean of 5 runs (1k) or 3 (20k). † n = 2 after the 3 % outlier rule. "
    "RNA ov_off and ov_on measured in the same block after the campaign.",
    color=MUTED,
    fontsize=8,
    ha="left",
)
save(fig, "overlap_time_change")
plt.show()

# %% Chart 2: absolute times, ov_off vs ov_on, one small panel per test (own y-scale each)
fig, axes = plt.subplots(2, 4, figsize=(10, 5))
for ax, cell in zip(
    axes.ravel(),
    [
        "dna_fast_1k",
        "dna_fast_20k",
        "dna_hac_1k",
        "dna_hac_20k",
        "rna_fast_1k",
        "rna_fast_20k",
        "rna_hac_1k",
        "rna_hac_20k",
    ],
):
    r = ov.set_index("cell").loc[cell]
    col = FAST if "fast" in cell else HAC
    means = [r["ov_off_mean_s"], r["ov_on_mean_s"]]
    sds = [r["ov_off_sd_s"], r["ov_on_sd_s"]]
    ax.bar(
        [0, 1],
        means,
        yerr=sds,
        capsize=3,
        width=0.6,
        color=["#c3c2b7", col],
        edgecolor="white",
        linewidth=2,
        error_kw={"ecolor": INK, "elinewidth": 1},
    )
    ax.set_xticks([0, 1], ["ov_off", "ov_on"])
    ax.set_ylim(0, max(means) * 1.18)
    ax.set_title(LABEL[cell], fontsize=10)
    ax.text(
        1,
        means[1] * 1.03,
        f"{r['time_change_pct']:.1f} %",
        ha="center",
        va="bottom",
        fontsize=9,
        color=INK,
    )
    ax.grid(axis="x", visible=False)
for ax in axes[:, 0]:
    ax.set_ylabel("Real time (s)")
fig.suptitle(
    "Overlap decode: run time per test (mean ± 1 sd)",
    x=0.01,
    ha="left",
    fontweight="bold",
)
fig.tight_layout()
save(fig, "overlap_times_by_test")
plt.show()

# %% Chart 3: the step before overlap (upstream -> ov_off), split by commit - NOT credited to the author
steps = split.pivot(
    index="step", columns="cell", values="cumulative_change_vs_upstream_pct"
)
names = split.drop_duplicates("step").set_index("step")["change"]
short = {
    1: "upstream\n(754a74d)",
    2: "+ timing\ninstrumentation",
    3: "+ stream-aware decode\n& fork openfish",
    4: "+ pinned\nbuffers",
    5: "= ov_off",
}

fig, ax = plt.subplots(figsize=(8, 4))
for cell, col, ls in (
    ("dna_fast_1k", FAST, "-"),
    ("dna_fast_20k", FAST, "--"),
    ("dna_hac_1k", HAC, "-"),
):
    ax.plot(
        steps.index,
        steps[cell],
        ls,
        color=col,
        linewidth=2,
        marker="o",
        markersize=7,
        markeredgecolor="white",
        markeredgewidth=1.5,
        label=LABEL[cell],
    )
    ax.text(
        5.1,
        steps[cell].iloc[-1],
        f"{steps[cell].iloc[-1]:.1f} %",
        va="center",
        color=INK,
        fontsize=9,
    )
ax.axhline(0, color=MUTED, linewidth=1)
ax.set_xticks(list(short), [short[i] for i in short], fontsize=8.5)
ax.set_xlim(0.8, 5.6)
ax.set_ylabel("cumulative time change vs upstream (%)")
ax.grid(axis="x", visible=False)
ax.legend(frameon=False, loc="lower left")
ax.set_title("Before overlap: where the upstream → ov_off gain comes from")
fig.text(
    0,
    -0.06,
    "Almost all of it is one commit (e00bada): the maintainers' openfish update plus the decode "
    "restructuring. Not separable, so not credited.",
    color=MUTED,
    fontsize=8,
    ha="left",
)
save(fig, "upstream_to_ovoff_by_commit")
plt.show()
