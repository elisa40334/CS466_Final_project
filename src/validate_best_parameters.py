
from Bio import SeqIO
from alignment.smith_waterman_affine import smith_waterman_affine
from alignment.evaluation import alignment_to_pairs, calculate_metrics

from pathlib import Path
import csv
import random
import pandas as pd
import time

# ==========================================
# 1. Settings
# ==========================================

ROOT = Path("data/Changing True Dist - JC")
OUT = Path("results")

SOURCE = OUT / "scoring_parameters_samples.csv"
RESULT = OUT / "independent_validation_samples.csv"
SUMMARY = OUT / "independent_validation_summary.csv"
ERRORS = OUT / "independent_validation_errors.csv"

TARGET = 1000
SEED = 2027

PARAMETERS = [
    {
        "config": "P0_Baseline",
        "match": 2,
        "mismatch": -1,
        "gap_open": -3,
        "gap_extend": -1,
    },
    {
        "config": "P6_GapOpen5",
        "match": 2,
        "mismatch": -1,
        "gap_open": -5,
        "gap_extend": -1,
    },
]

# Prevent accidental overwrite.
if RESULT.exists() or SUMMARY.exists() or ERRORS.exists():
    raise FileExistsError(
        "Validation output already exists. "
        "Rename or move the old validation files first."
    )

# ==========================================
# 2. Load original sample identities
# ==========================================

original = pd.read_csv(SOURCE)

used = set(
    zip(original["condition"], original["sample"])
)

if len(used) != 1000:
    raise ValueError(
        f"Expected 1000 original samples, found {len(used)}"
    )

print("Original samples:", len(used))

# ==========================================
# 3. Select new samples
# ==========================================

condition_dirs = sorted(
    p for p in ROOT.glob("Data-*") if p.is_dir()
)

if len(condition_dirs) != 19:
    raise ValueError(
        f"Expected 19 conditions, found {len(condition_dirs)}"
    )

rng = random.Random(SEED)

base = TARGET // len(condition_dirs)
remainder = TARGET % len(condition_dirs)

selected = []

for i, folder in enumerate(condition_dirs):
    quota = base + (1 if i < remainder else 0)

    candidates = sorted(
        p for p in folder.glob("*-dat2.txt")
        if (folder.name, p.name.replace("-dat2.txt", ""))
        not in used
    )

    if len(candidates) < quota:
        raise ValueError(
            f"Not enough unused samples in {folder.name}"
        )

    chosen = rng.sample(candidates, quota)

    for path in chosen:
        selected.append((folder, path))

if len(selected) != TARGET:
    raise ValueError("Incorrect validation sample count.")

new_keys = {
    (folder.name, path.name.replace("-dat2.txt", ""))
    for folder, path in selected
}

if len(new_keys) != TARGET:
    raise ValueError("Duplicate validation samples found.")

if new_keys & used:
    raise ValueError("Overlap with original samples detected.")

print("Independent samples:", len(selected))
print("Random seed:", SEED)
print("Overlap with original:", len(new_keys & used))
print("Expected algorithm runs:", TARGET * len(PARAMETERS))

# ==========================================
# 4. Run P0 and P6
# ==========================================

sample_fields = [
    "condition", "sample", "config",
    "match", "mismatch", "gap_open", "gap_extend",
    "score", "precision", "recall", "f1",
    "runtime_seconds", "predicted_pair_count",
    "true_pair_count"
]

error_fields = ["condition", "sample", "config", "error"]

success = 0
failure = 0

with open(RESULT, "w", newline="", encoding="utf-8") as rf, \
     open(ERRORS, "w", newline="", encoding="utf-8") as ef:

    writer = csv.DictWriter(rf, fieldnames=sample_fields)
    error_writer = csv.DictWriter(ef, fieldnames=error_fields)

    writer.writeheader()
    error_writer.writeheader()

    for index, (folder, dat2_path) in enumerate(selected, 1):

        sample_name = dat2_path.name.replace("-dat2.txt", "")
        true_path = folder / (sample_name + "-true.txt")

        try:
            records = list(SeqIO.parse(dat2_path, "fasta"))
            true_records = list(SeqIO.parse(true_path, "fasta"))

            seqA = str(next(r.seq for r in records if r.id == "SeqA"))
            seqC = str(next(r.seq for r in records if r.id == "SeqC"))

            true_seqA = str(next(r.seq for r in true_records if r.id == "SeqA"))
            true_seqC = str(next(r.seq for r in true_records if r.id == "SeqC"))

            if true_seqA.replace("-", "") != seqA:
                raise ValueError("SeqA verification failed")

            if true_seqC.replace("-", "") != seqC:
                raise ValueError("SeqC verification failed")

            true_pairs = alignment_to_pairs(true_seqA, true_seqC)

            for params in PARAMETERS:

                start = time.perf_counter()

                result = smith_waterman_affine(
                    seqA,
                    seqC,
                    match=params["match"],
                    mismatch=params["mismatch"],
                    gap_open=params["gap_open"],
                    gap_extend=params["gap_extend"]
                )

                runtime = time.perf_counter() - start

                predicted = alignment_to_pairs(
                    result["aligned_seq1"],
                    result["aligned_seq2"],
                    result["start_seq1"],
                    result["start_seq2"]
                )

                metrics = calculate_metrics(predicted, true_pairs)

                writer.writerow({
                    "condition": folder.name,
                    "sample": sample_name,
                    "config": params["config"],
                    "match": params["match"],
                    "mismatch": params["mismatch"],
                    "gap_open": params["gap_open"],
                    "gap_extend": params["gap_extend"],
                    "score": result["score"],
                    "precision": metrics["precision"],
                    "recall": metrics["recall"],
                    "f1": metrics["f1"],
                    "runtime_seconds": runtime,
                    "predicted_pair_count": len(predicted),
                    "true_pair_count": len(true_pairs)
                })

                success += 1

        except Exception as error:
            failure += len(PARAMETERS)

            for params in PARAMETERS:
                error_writer.writerow({
                    "condition": folder.name,
                    "sample": sample_name,
                    "config": params["config"],
                    "error": str(error)
                })

        rf.flush()
        ef.flush()

        if index % 100 == 0:
            print(f"Progress: {index}/{TARGET}")

# ==========================================
# 5. Summary
# ==========================================

if RESULT.exists() and RESULT.stat().st_size > 0:
    df = pd.read_csv(RESULT)

    summary = df.groupby("config").agg(
        samples=("f1", "count"),
        precision_mean=("precision", "mean"),
        recall_mean=("recall", "mean"),
        f1_mean=("f1", "mean"),
        f1_std=("f1", "std"),
        runtime_mean=("runtime_seconds", "mean")
    ).reset_index()

    summary.to_csv(SUMMARY, index=False)

    print("\n=== Independent Validation Summary ===")
    print(summary.to_string(index=False))

print("\n=== Finished ===")
print("Successful runs:", success)
print("Failed runs:", failure)
print("Expected runs:", TARGET * len(PARAMETERS))
print("Results:", RESULT)
print("Summary:", SUMMARY)
print("Errors:", ERRORS)
