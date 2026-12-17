
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Read experimental results
input_file = Path("results/batch_test_1000.csv")
df = pd.read_csv(input_file)

# Metrics to analyze
metrics = ["precision", "recall", "f1"]

# Calculate statistics
summary = df[metrics].agg([
    "mean",
    "std",
    "min",
    "max"
]).T

print("===== Overall Results (1000 Samples) =====")
print(summary.round(4))

# Save summary table
summary.to_csv("results/summary_1000.csv")

print("\nSummary saved to results/summary_1000.csv")

# F1-score distribution
plt.figure(figsize=(8, 5))
plt.hist(df["f1"], bins=20, edgecolor="black")
plt.xlabel("F1-score")
plt.ylabel("Number of Samples")
plt.title("F1-score Distribution (1000 Samples)")
plt.tight_layout()

plt.savefig("results/f1_distribution_1000.png", dpi=300)
plt.show()

print("\nFigure saved to results/f1_distribution_1000.png")
