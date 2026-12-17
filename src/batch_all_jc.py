
from Bio import SeqIO
from alignment.smith_waterman import smith_waterman
from alignment.evaluation import alignment_to_pairs, calculate_metrics

from pathlib import Path
import csv
import pandas as pd


# =====================================
# 1. Set folders and output files
# =====================================

root_dir = Path("data/Changing True Dist - JC")
output_dir = Path("results")
output_dir.mkdir(exist_ok=True)

sample_output = output_dir / "all_jc_samples.csv"
summary_output = output_dir / "all_jc_summary.csv"
error_output = output_dir / "all_jc_errors.csv"


# =====================================
# 2. Find all condition folders
# =====================================

condition_dirs = sorted(
    folder for folder in root_dir.glob("Data-*")
    if folder.is_dir()
)

print("Condition folders found:", len(condition_dirs))

if not condition_dirs:
    raise FileNotFoundError("No condition folders found.")


# =====================================
# 3. Prepare output CSV files
# =====================================

success_count = 0
error_count = 0

with open(sample_output, "w", newline="", encoding="utf-8") as result_file, \
     open(error_output, "w", newline="", encoding="utf-8") as error_file:

    writer = csv.writer(result_file)
    error_writer = csv.writer(error_file)

    writer.writerow([
        "condition",
        "sample",
        "score",
        "precision",
        "recall",
        "f1"
    ])

    error_writer.writerow([
        "condition",
        "sample",
        "error"
    ])


    # =====================================
    # 4. Process every condition
    # =====================================

    for condition_number, condition_dir in enumerate(
        condition_dirs, start=1
    ):

        dat2_files = sorted(condition_dir.glob("*-dat2.txt"))

        print("\n=================================")
        print(
            f"Condition {condition_number}/{len(condition_dirs)}:",
            condition_dir.name
        )
        print("Samples found:", len(dat2_files))
        print("=================================")

        for sample_number, dat2_path in enumerate(
            dat2_files, start=1
        ):

            sample_name = dat2_path.name.replace(
                "-dat2.txt", ""
            )

            true_path = condition_dir / (
                sample_name + "-true.txt"
            )

            try:

                if not true_path.exists():
                    raise FileNotFoundError(
                        "Matching true file not found"
                    )

                # Read original sequences
                data_records = list(
                    SeqIO.parse(dat2_path, "fasta")
                )

                seqA = str(
                    next(r.seq for r in data_records
                         if r.id == "SeqA")
                )

                seqC = str(
                    next(r.seq for r in data_records
                         if r.id == "SeqC")
                )

                # Read reference alignment
                true_records = list(
                    SeqIO.parse(true_path, "fasta")
                )

                true_seqA = str(
                    next(r.seq for r in true_records
                         if r.id == "SeqA")
                )

                true_seqC = str(
                    next(r.seq for r in true_records
                         if r.id == "SeqC")
                )

                # Verify sequence identity
                if true_seqA.replace("-", "") != seqA:
                    raise ValueError(
                        "SeqA verification failed"
                    )

                if true_seqC.replace("-", "") != seqC:
                    raise ValueError(
                        "SeqC verification failed"
                    )

                # Run Smith-Waterman
                result = smith_waterman(
                    seqA,
                    seqC,
                    match=2,
                    mismatch=-1,
                    gap=-2
                )

                # Convert alignments into residue pairs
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
                metrics = calculate_metrics(
                    predicted_pairs,
                    true_pairs
                )

                writer.writerow([
                    condition_dir.name,
                    sample_name,
                    result["score"],
                    metrics["precision"],
                    metrics["recall"],
                    metrics["f1"]
                ])

                success_count += 1

            except Exception as error:

                error_writer.writerow([
                    condition_dir.name,
                    sample_name,
                    str(error)
                ])

                error_count += 1

            # Show progress every 100 samples
            if sample_number % 100 == 0:
                print(
                    f"Progress: {sample_number}/"
                    f"{len(dat2_files)}"
                )

            # Save progress regularly
            if success_count % 10 == 0:
                result_file.flush()
                error_file.flush()


# =====================================
# 5. Generate condition summary
# =====================================

if success_count > 0:

    df = pd.read_csv(sample_output)

    summary = df.groupby("condition").agg(
        samples=("f1", "count"),
        precision_mean=("precision", "mean"),
        recall_mean=("recall", "mean"),
        f1_mean=("f1", "mean"),
        f1_std=("f1", "std"),
        f1_min=("f1", "min"),
        f1_max=("f1", "max")
    ).reset_index()

    summary.to_csv(
        summary_output,
        index=False,
        float_format="%.6f"
    )

    print("\n===== CONDITION SUMMARY =====")
    print(summary.to_string(index=False))


# =====================================
# 6. Final report
# =====================================

print("\n=================================")
print("JC experiment completed.")
print("Successful samples:", success_count)
print("Failed samples:", error_count)
print("Sample results:", sample_output)
print("Condition summary:", summary_output)
print("Error log:", error_output)
print("=================================")
