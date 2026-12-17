
from alignment.smith_waterman_affine import smith_waterman_affine

tests = [
    ("ACGT", "ACGT"),
    ("ACGT", "AGT"),
    ("AAAAACCCCC", "AAAAAGGGCCCCC"),
    ("GATTACA", "GCATGCU"),
    ("ACGTTGCA", "ACTTGCA"),
]

for seq1, seq2 in tests:
    result = smith_waterman_affine(seq1, seq2)

    aligned1 = result["aligned_seq1"]
    aligned2 = result["aligned_seq2"]

    assert len(aligned1) == len(aligned2)
    assert aligned1.replace("-", "") == seq1[
        result["start_seq1"]:result["end_seq1"]
    ]
    assert aligned2.replace("-", "") == seq2[
        result["start_seq2"]:result["end_seq2"]
    ]

    print("PASS:", seq1, "/", seq2)
    print("      ", aligned1)
    print("      ", aligned2)

print("\nAll traceback tests passed!")
