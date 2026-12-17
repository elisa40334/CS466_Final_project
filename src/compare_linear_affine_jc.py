
from Bio import SeqIO
from alignment.smith_waterman import smith_waterman
from alignment.smith_waterman_affine import smith_waterman_affine
from alignment.evaluation import alignment_to_pairs, calculate_metrics

from pathlib import Path
import csv
import pandas as pd
import random
import time


# =====================================
# 1. Settings
# =====================================

root_dir = Path("data/Changing True Dist - JC")
output_dir = Path("results")
output_dir.mkdir(exist_ok=True)

sample_output = output_dir / "linear_affine_samples.csv"
summary_output = output_dir / "linear_affine_summary.csv"
error_output = output_dir / "linear_affine_errors.csv"

TARGET_SAMPLES = 3000
RANDOM_SEED = 2026

ALGORITHMS = ["Linear", "Affine"]


# =====================================
# 2. Find condition folders
# =====================================

condition_dirs = sorted(
    folder for folder in root_dir.glob("Data-*")
    if folder.is_dir()
)

if not condition_dirs:
    raise FileNotFoundError("No condition folders found.")

print("Condition folders:", len(condition_dirs))


# =====================================
# 3. Stratified random sampling
# =====================================

rng = random.Random(RANDOM_SEED)

available = {}

for folder in condition_dirs:
    files = sorted(folder.glob("*-dat2.txt"))
    available[folder.name] = files

total_available = sum(len(files) for files in available.values())

if total_available < TARGET_SAMPLES:
    raise ValueError(
        f"Only {total_available} samples available."
    )

base_quota = TARGET_SAMPLES // len(condition_dirs)
remainder = TARGET_SAMPLES % len(condition_dirs)

selected_samples = []

for index, folder in enumerate(condition_dirs):

    files = available[folder.name]

    quota = base_quota + (1 if index < remainder else 0)

    if len(files) < quota:
        raise ValueError(
            f"Not enough samples in {folder.name}"
        )

    selected = rng.sample(files, quota)

    for path in selected:
        selected_samples.append((folder, path))

print("Selected samples:", len(selected_samples))
print("Random seed:", RANDOM_SEED)


# =====================================
# 4. Resume support
# =====================================

completed = set()

if sample_output.exists() and sample_output.stat().st_size > 0:

    with open(
        sample_output,
        "r",
        newline="",
        encoding="utf-8"
    ) as file:

        reader = csv.DictReader(file)

        for row in reader:
            completed.add((
                row["condition"],
                row["sample"],
                row["algorithm"]
            ))

print("Previously completed runs:", len(completed))


# =====================================
# 5. Prepare CSV files
# =====================================

sample_fields = [
    "condition",
    "sample",
    "algorithm",
    "score",
    "precision",
    "recall",
    "f1",
    "runtime_seconds",
    "predicted_pair_count",
    "true_pair_count",
    "paired_pair_ratio",
    "paired_residue_fraction_of_shorter_sequence"
]

error_fields = [
    "condition",
    "sample",
    "algorithm",
    "error"
]

sample_exists = (
    sample_output.exists()
    and sample_output.stat().st_size > 0
)

error_exists = (
    error_output.exists()
    and error_output.stat().st_size > 0
)

success_count = 0
error_count = 0

with open(
    sample_output,
    "a",
    newline="",
    encoding="utf-8"
) as result_file, open(
    error_output,
    "a",
    newline="",
    encoding="utf-8"
) as error_file:

    writer = csv.DictWriter(
        result_file,
        fieldnames=sample_fields
    )

    error_writer = csv.DictWriter(
        error_file,
        fieldnames=error_fields
    )

    if not sample_exists:
        writer.writeheader()

    if not error_exists:
        error_writer.writeheader()

    # =====================================
    # 6. Run both algorithms
    # =====================================

    total_runs = len(selected_samples) * 2
    processed_runs = len(completed)

    for sample_index, (condition_dir, dat2_path) in enumerate(
        selected_samples,
        start=1
    ):

        sample_name = dat2_path.name.replace(
            "-dat2.txt", ""
        )

        true_path = condition_dir / (
            sample_name + "-true.txt"
        )

        # Skip samples whose two algorithms are complete
        sample_keys = [
            (condition_dir.name, sample_name, algorithm)
            for algorithm in ALGORITHMS
        ]

        if all(key in completed for key in sample_keys):
            continue

        print(
            f"\nSample {sample_index}/{TARGET_SAMPLES}:",
            condition_dir.name,
            sample_name
        )

        # Read input files once per sample
        try:

            if not true_path.exists():
                raise FileNotFoundError(
                    "Matching true file not found"
                )

            data_records = list(
                SeqIO.parse(dat2_path, "fasta")
            )

            seqA = str(
                next(r.seq for r in data_records if r.id == "SeqA")
            )

            seqC = str(
                next(r.seq for r in data_records if r.id == "SeqC")
            )

            true_records = list(
                SeqIO.parse(true_path, "fasta")
            )

            true_seqA = str(
                next(r.seq for r in true_records if r.id == "SeqA")
            )

            true_seqC = str(
                next(r.seq for r in true_records if r.id == "SeqC")
            )

            if true_seqA.replace("-", "") != seqA:
                raise ValueError("SeqA verification failed")

            if true_seqC.replace("-", "") != seqC:
                raise ValueError("SeqC verification failed")

            true_pairs = alignment_to_pairs(
                true_seqA,
                true_seqC
            )

        except Exception as error:

            for algorithm_name in ALGORITHMS:

                key = (
                    condition_dir.name,
                    sample_name,
                    algorithm_name
                )

                if key not in completed:

                    error_writer.writerow({
                        "condition": condition_dir.name,
                        "sample": sample_name,
                        "algorithm": algorithm_name,
                        "error": str(error)
                    })

                    error_count += 1

            error_file.flush()
            continue

        # Run Linear and Affine separately
        for algorithm_name in ALGORITHMS:

            key = (
                condition_dir.name,
                sample_name,
                algorithm_name
            )

            if key in completed:
                continue

            try:

                start_time = time.perf_counter()

                if algorithm_name == "Linear":

                    result = smith_waterman(
                        seqA,
                        seqC,
                        match=2,
                        mismatch=-1,
                        gap=-2
                    )

                else:

                    result = smith_waterman_affine(
                        seqA,
                        seqC,
                        match=2,
                        mismatch=-1,
                        gap_open=-3,
                        gap_extend=-1
                    )

                runtime = time.perf_counter() - start_time

                predicted_pairs = alignment_to_pairs(
                    result["aligned_seq1"],
                    result["aligned_seq2"],
                    result["start_seq1"],
                    result["start_seq2"]
                )

                metrics = calculate_metrics(
                    predicted_pairs,
                    true_pairs
                )

                predicted_count = len(predicted_pairs)
                true_count = len(true_pairs)

                pair_ratio = (
                    predicted_count / true_count
                    if true_count > 0 else 0
                )

                shorter_sequence_fraction = (
                    predicted_count / min(len(seqA), len(seqC))
                    if min(len(seqA), len(seqC)) > 0 else 0
                )

                writer.writerow({
                    "condition": condition_dir.name,
                    "sample": sample_name,
                    "algorithm": algorithm_name,
                    "score": result["score"],
                    "precision": metrics["precision"],
                    "recall": metrics["recall"],
                    "f1": metrics["f1"],
                    "runtime_seconds": runtime,
                    "predicted_pair_count": predicted_count,
                    "true_pair_count": true_count,
                    "paired_pair_ratio": pair_ratio,
                    "paired_residue_fraction_of_shorter_sequence":
                        shorter_sequence_fraction
                })

                completed.add(key)
                success_count += 1
                processed_runs += 1

            except Exception as error:

                error_writer.writerow({
                    "condition": condition_dir.name,
                    "sample": sample_name,
                    "algorithm": algorithm_name,
                    "error": str(error)
                })

                error_count += 1

            # Save after each algorithm run
            result_file.flush()
            error_file.flush()

            if processed_runs % 100 == 0:
                print(
                    f"Progress: {processed_runs}/{total_runs}"
                )


# =====================================
# 7. Generate summary
# =====================================

if sample_output.exists():

    df = pd.read_csv(sample_output)

    if not df.empty:

        summary = df.groupby(
            ["condition", "algorithm"]
        ).agg(
            samples=("f1", "count"),
            precision_mean=("precision", "mean"),
            recall_mean=("recall", "mean"),
            f1_mean=("f1", "mean"),
            f1_std=("f1", "std"),
            runtime_mean=("runtime_seconds", "mean"),
            paired_pair_ratio_mean=("paired_pair_ratio", "mean"),
            shorter_sequence_fraction_mean=(
                "paired_residue_fraction_of_shorter_sequence",
                "mean"
            )
        ).reset_index()

        summary.to_csv(
            summary_output,
            index=False,
            float_format="%.6f"
        )

        print("\n===== LINEAR VS AFFINE SUMMARY =====")
        print(summary.to_string(index=False))


# =====================================
# 8. Final report
# =====================================

print("\n=================================")
print("Linear vs Affine experiment finished.")
print("Successful runs this session:", success_count)
print("Failed runs this session:", error_count)
print("Completed runs recorded:", len(completed))
print("Expected runs:", TARGET_SAMPLES * 2)
print("Sample results:", sample_output)
print("Summary:", summary_output)
print("Error log:", error_output)
print("=================================")
