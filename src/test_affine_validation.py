
from Bio.Align import PairwiseAligner
from alignment.smith_waterman_affine import smith_waterman_affine

aligner = PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -3
aligner.extend_gap_score = -1

tests = [
    ("ACGT", "ACGT"),
    ("ACGT", "AGT"),
    ("AAAAACCCCC", "AAAAAGGGCCCCC"),
    ("GATTACA", "GCATGCU"),
    ("ACGTTGCA", "ACTTGCA"),
]

print("Affine Gap validation")
print("=" * 50)

all_passed = True

for seq1, seq2 in tests:
    custom = smith_waterman_affine(seq1, seq2)
    reference = aligner.score(seq1, seq2)

    passed = abs(custom["score"] - reference) < 1e-9

    print("Sequence 1:", seq1)
    print("Sequence 2:", seq2)
    print("Custom score:", custom["score"])
    print("Reference score:", reference)
    print("PASS" if passed else "FAIL")
    print("-" * 50)

    if not passed:
        all_passed = False

print("ALL TESTS PASSED" if all_passed else "VALIDATION FAILED")
