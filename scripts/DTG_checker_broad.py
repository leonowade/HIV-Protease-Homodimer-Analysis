from Bio import AlignIO

alignment = AlignIO.read("data/alignments/aligned_pr.fasta", "fasta")
alignment_length = alignment.get_alignment_length()

motif_positions = []

for i in range(alignment_length - 2):
    # Slice the alignment: all rows, columns i to i+3
    column_triplet = alignment[:, i:i+3]
    
    # Count how many sequences actually have "DTG" at this position
    dtg_count = 0
    total_seqs = len(alignment)
    
    for record in column_triplet:
        if str(record.seq) == "DTG":
            dtg_count += 1
    
    # If more than 95% of sequences have DTG here, it's our active site
    if (dtg_count / total_seqs) > 0.95:
        motif_positions.append(i)

print(f"✅ Found Consensus DTG motif at column index: {motif_positions}")