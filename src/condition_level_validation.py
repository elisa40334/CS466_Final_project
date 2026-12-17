
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

df = pd.read_csv(
    "results/independent_validation_samples.csv"
)

pivot = df.pivot(
    index=["condition", "sample"],
    columns="config",
    values="f1"
)

diff = pivot["P6_GapOpen5"] - pivot["P0_Baseline"]

# Calculate mean difference for each condition
condition_diff = diff.groupby(level="condition").mean()

print("=== Condition-Level Validation ===")
print("Number of conditions:", len(condition_diff))
print("Positive conditions:", int((condition_diff > 0).sum()))
print("Negative conditions:", int((condition_diff < 0).sum()))
print("Tied conditions:", int((condition_diff == 0).sum()))
print("Mean condition difference:", condition_diff.mean())
print("Median condition difference:", condition_diff.median())

# Wilcoxon signed-rank test across conditions
test = wilcoxon(
    condition_diff.to_numpy(),
    alternative="two-sided",
    zero_method="wilcox",
    method="exact"
)

print("Wilcoxon statistic:", test.statistic)
print("Wilcoxon p-value:", test.pvalue)

# Cluster bootstrap: resample whole conditions
rng = np.random.default_rng(20271218)
values = condition_diff.to_numpy()

boot = np.array([
    rng.choice(values, size=len(values), replace=True).mean()
    for _ in range(20000)
])

low, high = np.quantile(boot, [0.025, 0.975])

print("Condition-level bootstrap 95% CI:", low, "to", high)

condition_diff.rename(
    "mean_f1_difference"
).to_csv(
    "results/condition_level_differences.csv"
)

print("\nSaved: results/condition_level_differences.csv")
