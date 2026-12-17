
from Bio import SeqIO
from alignment.smith_waterman import smith_waterman
from alignment.evaluation import alignment_to_pairs, calculate_metrics

import csv
from pathlib import Path


# =====================================
# 1. Set data folder
# =====================================

data_dir = Path(
    r"data\Changing True Dist - JC\Data-L001S0005"
)

output_dir = Path("results")
output_dir.mkdir(exist_ok=True)


# =====================================
# 2. Find first 10 samples
# =====================================

dat2_files = sorted(data_dir.glob("*-dat2.txt"))[:1000]

print("Samples found:", len(dat2_files))

if not dat2_files:
    raise FileNotFoundError("No dat2 files found.")


# =====================================
# 3. Prepare output
# =====================================

output_file = output_dir / "batch_test_1000.csv"

results = []


# =====================================
# 4. Process samples
# =====================================

for number, dat2_path in enumerate(dat2_files, start=1):

    sample_name = dat2_path.name.replace("-dat2.txt", "")

    true_path = data_dir / f"{sample_name}-true.txt"

    print(f"\nProcessing {number}/1000: {sample_name}")

    if not true_path.exists():
        print("ERROR: True file not found. Skipping.")
        continue

    try:
        # Read unaligned sequences
        data_records = list(SeqIO.parse(dat2_path, "fasta"))

        seqA = str(next(r.seq for r in data_records if r.id == "SeqA"))
        seqC = str(next(r.seq for r in data_records if r.id == "SeqC"))

        # Read true alignment
        true_records = list(SeqIO.parse(true_path, "fasta"))

        true_seqA = str(next(r.seq for r in true_records if r.id == "SeqA"))
        true_seqC = str(next(r.seq for r in true_records if r.id == "SeqC"))

        # Verify original sequences
        assert true_seqA.replace("-", "") == seqA
        assert true_seqC.replace("-", "") == seqC

        # Run Smith-Waterman
        result = smith_waterman(
            seqA,
            seqC,
            match=2,
            mismatch=-1,
            gap=-2
        )

        # Convert alignments to residue pairs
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

        # Calculate metrics
        metrics = calculate_metrics(predicted_pairs, true_pairs)

        results.append([
            sample_name,
            result["score"],
            len(predicted_pairs),
            len(true_pairs),
            metrics["precision"],
            metrics["recall"],
            metrics["f1"]
        ])

        print("F1-score:", round(metrics["f1"], 4))

    except Exception as error:
        print("ERROR:", error)


# =====================================
# 5. Save CSV
# =====================================

with open(output_file, "w", newline="", encoding="utf-8") as f:

    writer = csv.writer(f)

    writer.writerow([
        "sample",
        "score",
        "predicted_pairs",
        "true_pairs",
        "precision",
        "recall",
        "f1"
    ])

    writer.writerows(results)


print("\n=================================")
print("Batch experiment completed.")
print("Successful samples:", len(results))
print("Results saved to:", output_file)
print("=================================")
