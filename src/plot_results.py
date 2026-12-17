
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# --------------------------------------------------
# Settings
# --------------------------------------------------

RESULTS = Path("results")
FIGURES = RESULTS / "figures"
FIGURES.mkdir(parents=True, exist_ok=True)

plt.rcParams["figure.dpi"] = 120
plt.rcParams["savefig.dpi"] = 300
plt.rcParams["axes.unicode_minus"] = False


def save_plot(filename):
    plt.tight_layout()
    plt.savefig(FIGURES / filename, bbox_inches="tight")
    plt.close()
    print(f"Saved: {FIGURES / filename}")


# --------------------------------------------------
# 1. Smith-Waterman vs Needleman-Wunsch
# --------------------------------------------------

df = pd.read_csv(RESULTS / "jc_algorithm_summary.csv")

pivot = df.pivot(
    index="condition",
    columns="algorithm",
    values="f1_mean"
)

ax = pivot.plot(
    kind="line",
    marker="o",
    figsize=(13, 6),
    linewidth=2
)

ax.set_title("Smith-Waterman vs Needleman-Wunsch")
ax.set_xlabel("Evolutionary condition")
ax.set_ylabel("Mean F1 score")
ax.set_ylim(0, 1)
ax.grid(axis="y", alpha=0.3)
plt.xticks(rotation=60, ha="right")
ax.legend(title="Algorithm")

save_plot("01_SW_vs_NW.png")


# --------------------------------------------------
# 2. Linear Gap vs Affine Gap
# --------------------------------------------------

df = pd.read_csv(RESULTS / "linear_affine_summary.csv")

pivot = df.pivot(
    index="condition",
    columns="algorithm",
    values="f1_mean"
)

ax = pivot.plot(
    kind="line",
    marker="o",
    figsize=(13, 6),
    linewidth=2
)

ax.set_title("Linear Gap vs Affine Gap")
ax.set_xlabel("Evolutionary condition")
ax.set_ylabel("Mean F1 score")
ax.set_ylim(0, 1)
ax.grid(axis="y", alpha=0.3)
plt.xticks(rotation=60, ha="right")
ax.legend(title="Algorithm")

save_plot("02_Linear_vs_Affine.png")


# --------------------------------------------------
# 3. Scoring parameter comparison
# --------------------------------------------------

df = pd.read_csv(RESULTS / "scoring_parameters_summary.csv")

# Equal-weight mean across the 19 conditions
summary = (
    df.groupby("config")["f1_mean"]
    .mean()
    .sort_values(ascending=True)
)

fig, ax = plt.subplots(figsize=(11, 7))

bars = ax.barh(summary.index, summary.values)

ax.set_title("Scoring Parameter Comparison")
ax.set_xlabel("Mean F1 score across conditions")
ax.set_xlim(0, 1)
ax.grid(axis="x", alpha=0.3)

for bar, value in zip(bars, summary.values):
    ax.text(
        value + 0.005,
        bar.get_y() + bar.get_height() / 2,
        f"{value:.3f}",
        va="center"
    )

save_plot("03_Scoring_Parameters.png")


# --------------------------------------------------
# 4. Independent validation
# --------------------------------------------------

# Condition-level differences: P6 - P0
df = pd.read_csv(RESULTS / "condition_level_differences.csv")

df = df.sort_values("mean_f1_difference")

fig, axes = plt.subplots(
    1, 2,
    figsize=(15, 7),
    gridspec_kw={"width_ratios": [2.2, 1]}
)

# Left: differences across 19 conditions
ax = axes[0]

values = df["mean_f1_difference"]
labels = df["condition"]

ax.barh(labels, values)
ax.axvline(0, linewidth=1)
ax.set_title("P6 - P0 by Condition")
ax.set_xlabel("Mean F1 difference")
ax.set_ylabel("Condition")
ax.grid(axis="x", alpha=0.3)

# Right: overall independent validation
validation = pd.read_csv(
    RESULTS / "independent_validation_summary.csv"
)

validation = validation.set_index("config")

wanted = ["P0_Baseline", "P6_GapOpen5"]
validation = validation.loc[wanted]

ax = axes[1]

bars = ax.bar(
    ["P0 Baseline", "P6 Gap Open 5"],
    validation["f1_mean"]
)

ax.set_title("Independent Validation")
ax.set_ylabel("Mean F1 score")
ax.set_ylim(0, 1)
ax.grid(axis="y", alpha=0.3)
ax.tick_params(axis="x", rotation=15)

for bar, value in zip(bars, validation["f1_mean"]):
    ax.text(
        bar.get_x() + bar.get_width() / 2,
        value + 0.015,
        f"{value:.3f}",
        ha="center"
    )

save_plot("04_Independent_Validation.png")


# --------------------------------------------------
# Finished
# --------------------------------------------------

print("\nAll figures generated successfully.")
print(f"Figure folder: {FIGURES.resolve()}")
