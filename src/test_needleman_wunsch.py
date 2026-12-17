
from alignment.needleman_wunsch import needleman_wunsch

seq1 = "ACGT"
seq2 = "AGT"

result = needleman_wunsch(seq1, seq2)

print("===== Needleman-Wunsch Test =====")
print("Sequence 1:", seq1)
print("Sequence 2:", seq2)
print("Alignment score:", result["score"])
print("Aligned sequence 1:", result["aligned_seq1"])
print("Aligned sequence 2:", result["aligned_seq2"])

assert len(result["aligned_seq1"]) == len(result["aligned_seq2"])
assert result["aligned_seq1"].replace("-", "") == seq1
assert result["aligned_seq2"].replace("-", "") == seq2

print("All tests passed!")
