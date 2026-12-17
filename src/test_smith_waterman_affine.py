
from alignment.smith_waterman_affine import smith_waterman_affine
from alignment.evaluation import alignment_to_pairs

# Test 1: Identical sequences
result = smith_waterman_affine("ACGT", "ACGT")

assert result["score"] == 8
assert result["aligned_seq1"] == "ACGT"
assert result["aligned_seq2"] == "ACGT"

# Test 2: Local alignment
result = smith_waterman_affine("ACGT", "AGT")

assert result["score"] > 0
assert len(result["aligned_seq1"]) == len(result["aligned_seq2"])
assert result["start_seq1"] < result["end_seq1"]
assert result["start_seq2"] < result["end_seq2"]

# Test 3: Pair conversion
pairs = alignment_to_pairs(
    result["aligned_seq1"],
    result["aligned_seq2"],
    result["start_seq1"],
    result["start_seq2"]
)

assert len(pairs) > 0

# Test 4: Empty alignment
result = smith_waterman_affine("AAAA", "TTTT")

assert result["score"] == 0

print("All basic Affine Gap tests passed!")
