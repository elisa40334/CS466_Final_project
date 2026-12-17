
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, rankdata

df = pd.read_csv("results/independent_validation_samples.csv")

pivot = df.pivot(
    index=["condition", "sample"],
    columns="config",
    values="f1"
)

p0 = pivot["P0_Baseline"]
p6 = pivot["P6_GapOpen5"]

if pivot.isna().any().any():
    raise ValueError("Missing paired F1 values.")

diff = (p6 - p0).to_numpy()

test = wilcoxon(
    p6.to_numpy(),
    p0.to_numpy(),
    alternative="two-sided",
    zero_method="wilcox",
    method="auto"
)

nonzero = diff[diff != 0]
ranks = rankdata(np.abs(nonzero))

positive = ranks[nonzero > 0].sum()
negative = ranks[nonzero < 0].sum()

effect = (positive - negative) / (positive + negative)

# Stratified paired bootstrap by condition
rng = np.random.default_rng(20271217)

groups = [
    group.to_numpy()
    for _, group in
    (p6 - p0).groupby(level="condition")
]

iterations = 10000
boot = np.empty(iterations)

for i in range(iterations):
    sampled = []
    for group in groups:
        idx = rng.integers(0, len(group), len(group))
        sampled.append(group[idx])
    boot[i] = np.concatenate(sampled).mean()

ci_low, ci_high = np.quantile(boot, [0.025, 0.975])

print("=== Independent Validation Statistical Test ===")
print("Paired samples:", len(pivot))
print("P0 mean F1:", p0.mean())
print("P6 mean F1:", p6.mean())
print("Mean F1 difference:", diff.mean())
print("95% Bootstrap CI:", ci_low, "to", ci_high)
print("Wilcoxon statistic:", test.statistic)
print("Wilcoxon p-value:", test.pvalue)
print("Rank-biserial correlation:", effect)
print("P6 better in samples:", int((diff > 0).sum()))
print("P0 better in samples:", int((diff < 0).sum()))
print("Tied samples:", int((diff == 0).sum()))

print("\nCondition-level differences:")
condition_results = (
    (p6 - p0)
    .groupby(level="condition")
    .mean()
)
print(condition_results.to_string())
