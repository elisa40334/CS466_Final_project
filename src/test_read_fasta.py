from Bio import SeqIO

file_path = r"data\Changing True Dist - JC\Data-L001S0005\L001S0005_841-dat2.txt"

records = list(SeqIO.parse(file_path, "fasta"))

print("讀取成功！")
print("序列數量：", len(records))

for record in records:
    print("序列名稱：", record.id)
    print("序列長度：", len(record.seq))
    print("序列內容：", record.seq[:50])
    print()