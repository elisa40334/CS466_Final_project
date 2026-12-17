
from Bio import SeqIO
from alignment.smith_waterman import smith_waterman

# 讀取 FASTA 檔案
file_path = r"data\Changing True Dist - JC\Data-L001S0005\L001S0005_841-dat2.txt"

records = list(SeqIO.parse(file_path, "fasta"))

seqA = str(records[0].seq)
seqC = str(records[1].seq)

# 執行 Smith-Waterman
result = smith_waterman(seqA, seqC)

# 顯示結果
print("===== Smith-Waterman Results =====")
print("Alignment Score:", result["score"])
print("SeqA start:", result["start_seq1"])
print("SeqA end:", result["end_seq1"])
print("SeqC start:", result["start_seq2"])
print("SeqC end:", result["end_seq2"])

print("\nAligned SeqA:")
print(result["aligned_seq1"])

print("\nAligned SeqC:")
print(result["aligned_seq2"])

print("\nAlignment Length:", len(result["aligned_seq1"]))
