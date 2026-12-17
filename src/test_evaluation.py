
from Bio import SeqIO

from alignment.smith_waterman import smith_waterman
from alignment.evaluation import alignment_to_pairs, calculate_metrics


# =====================================
# 1. Read original unaligned sequences
# =====================================

data_path = (
    r"data\Changing True Dist - JC"
    r"\Data-L001S0005\L001S0005_841-dat2.txt"
)

data_records = list(SeqIO.parse(data_path, "fasta"))

seqA = str(data_records[0].seq)
seqC = str(data_records[1].seq)


# =====================================
# 2. Read true reference alignment
# =====================================

true_path = (
    r"data\Changing True Dist - JC"
    r"\Data-L001S0005\L001S0005_841-true.txt"
)

true_records = list(SeqIO.parse(true_path, "fasta"))

true_seqA = str(
    next(record.seq for record in true_records if record.id == "SeqA")
)

true_seqC = str(
    next(record.seq for record in true_records if record.id == "SeqC")
)


# =====================================
# 3. Verify input sequences
# =====================================

assert true_seqA.replace("-", "") == seqA
assert true_seqC.replace("-", "") == seqC

print("Input sequence verification: PASSED")


# =====================================
# 4. Run Smith-Waterman
# =====================================

result = smith_waterman(
    seqA,
    seqC,
    match=2,
    mismatch=-1,
    gap=-2
)


# =====================================
# 5. Convert alignments into residue pairs
# =====================================

predicted_pairs = alignment_to_pairs(
    result["aligned_seq1"],
    result["aligned_seq2"],
    result["start_seq1"],
    result["start_seq2"]
)

true_pairs = alignment_to_pairs(
    true_seqA,
    true_seqC
)


# =====================================
# 6. Calculate accuracy metrics
# =====================================

metrics = calculate_metrics(predicted_pairs, true_pairs)


# =====================================
# 7. Display results
# =====================================

print("\n===== Smith-Waterman Evaluation =====")

print("Alignment Score:", result["score"])

print("Predicted residue pairs:", len(predicted_pairs))
print("True residue pairs:", len(true_pairs))

print("\nTrue Positive:", metrics["true_positive"])
print("False Positive:", metrics["false_positive"])
print("False Negative:", metrics["false_negative"])

print("\nPrecision: {:.4f}".format(metrics["precision"]))
print("Recall:    {:.4f}".format(metrics["recall"]))
print("F1-score:  {:.4f}".format(metrics["f1"]))


import csv
import os

os.makedirs("results", exist_ok=True)

with open("results/baseline_841.csv", "w", newline="") as f:
    writer = csv.writer(f)

    writer.writerow([
        "sample",
        "algorithm",
        "match",
        "mismatch",
        "gap",
        "score",
        "precision",
        "recall",
        "f1"
    ])

    writer.writerow([
        "L001S0005_841",
        "Smith-Waterman",
        2,
        -1,
        -2,
        result["score"],
        metrics["precision"],
        metrics["recall"],
        metrics["f1"]
    ])

print("\nResults saved to results/baseline_841.csv")