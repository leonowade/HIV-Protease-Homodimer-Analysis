from Bio import AlignIO

alignment = AlignIO.read("data/alignments/aligned_pr.fasta", "fasta")

dtg_positions = []

for record in alignment:

    seq = str(record.seq)

    idx = seq.find("DTG")

    print(record.id, idx)

    if idx != -1:
        dtg_positions.append(idx)

print("\nSummary:")
print("Unique DTG positions:", set(dtg_positions))