
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import wilcoxon, rankdata

# ==========================================
# 1. Load data
# ==========================================

INPUT = Path("results/scoring_parameters_samples.csv")
OUT = Path("results")

df = pd.read_csv(INPUT)

required = {"condition", "sample", "config", "f1"}
if not required.issubset(df.columns):
    raise ValueError(f"Missing columns: {required - set(df.columns)}")

keys = ["condition", "sample"]

if df.duplicated(keys + ["config"]).any():
    raise ValueError("Duplicate sample/config combinations found.")

pivot = df.pivot(
    index=keys,
    columns="config",
    values="f1"
)

configs = [
    "P0_Baseline",
    "P1_Match1",
    "P2_Match3",
    "P3_Mismatch2",
    "P4_Mismatch3",
    "P5_GapOpen2",
    "P6_GapOpen5",
    "P7_GapExtend05",
    "P8_GapExtend2",
]

pivot = pivot[configs]

if pivot.isna().any().any():
    raise ValueError("Some samples do not have all nine configurations.")

print("Samples:", len(pivot))
print("Configurations:", len(configs))

# ==========================================
# 2. Descriptive statistics
# ==========================================

summary = (
    df.groupby("config")
    .agg(
        samples=("f1", "count"),
        precision_mean=("precision", "mean"),
        recall_mean=("recall", "mean"),
        f1_mean=("f1", "mean"),
        f1_std=("f1", "std"),
        runtime_mean=("runtime_seconds", "mean"),
    )
    .reset_index()
    .sort_values("f1_mean", ascending=False)
)

summary.to_csv(
    OUT / "scoring_statistical_summary.csv",
    index=False
)

print("\n=== Configuration Summary ===")
print(summary.to_string(index=False))

# ==========================================
# 3. Paired bootstrap confidence interval
#    Stratified by evolutionary condition
# ==========================================

def stratified_bootstrap_ci(data, iterations=5000):
    rng = np.random.default_rng(20261217)

    groups = [
        group.to_numpy()
        for _, group in data.groupby(level="condition")
    ]

    estimates = np.empty(iterations)

    for i in range(iterations):
        sampled = []

        for group in groups:
            idx = rng.integers(0, len(group), len(group))
            sampled.append(group[idx])

        estimates[i] = np.concatenate(sampled).mean()

    return (
        float(np.quantile(estimates, 0.025)),
        float(np.quantile(estimates, 0.975))
    )

# ==========================================
# 4. Paired Wilcoxon tests
# ==========================================

baseline = pivot["P0_Baseline"]

results = []

for config in configs:
    if config == "P0_Baseline":
        continue

    comparison = pivot[config]
    differences = comparison - baseline

    # Positive difference means the new configuration
    # has higher F1 than baseline.
    diff = differences.to_numpy()

    if np.allclose(diff, 0):
        statistic = 0.0
        p_value = 1.0
        effect_size = 0.0
    else:
        test = wilcoxon(
            comparison.to_numpy(),
            baseline.to_numpy(),
            alternative="two-sided",
            zero_method="wilcox",
            method="auto"
        )

        statistic = float(test.statistic)
        p_value = float(test.pvalue)

        nonzero = diff[diff != 0]
        ranks = rankdata(np.abs(nonzero))

        positive_rank_sum = ranks[nonzero > 0].sum()
        negative_rank_sum = ranks[nonzero < 0].sum()

        effect_size = float(
            (positive_rank_sum - negative_rank_sum)
            / (positive_rank_sum + negative_rank_sum)
        )

    ci_low, ci_high = stratified_bootstrap_ci(differences)

    results.append({
        "config": config,
        "mean_f1": comparison.mean(),
        "baseline_mean_f1": baseline.mean(),
        "mean_f1_difference": differences.mean(),
        "ci_95_lower": ci_low,
        "ci_95_upper": ci_high,
        "wilcoxon_statistic": statistic,
        "p_value": p_value,
        "rank_biserial_correlation": effect_size,
    })

result_df = pd.DataFrame(results)

# ==========================================
# 5. Holm correction
# ==========================================

p_values = result_df["p_value"].to_numpy()
n = len(p_values)

order = np.argsort(p_values)
adjusted = np.empty(n)

running_max = 0.0

for rank, index in enumerate(order):
    corrected = (n - rank) * p_values[index]
    running_max = max(running_max, corrected)
    adjusted[index] = min(running_max, 1.0)

result_df["holm_adjusted_p"] = adjusted
result_df["significant_0.05"] = (
    result_df["holm_adjusted_p"] < 0.05
)

result_df = result_df.sort_values(
    "mean_f1_difference",
    ascending=False
)

result_df.to_csv(
    OUT / "scoring_paired_tests.csv",
    index=False
)

print("\n=== Paired Wilcoxon Tests vs Baseline ===")
print(result_df.to_string(index=False))

print("\nResults saved:")
print("results/scoring_statistical_summary.csv")
print("results/scoring_paired_tests.csv")
