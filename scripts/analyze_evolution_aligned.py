import os
import subprocess
import math
import pandas as pd
from collections import Counter
from Bio import SeqIO, AlignIO
from Bio.Seq import Seq
from collections import Counter

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

def extract_protease_region(full_seq):
    """
    Extract the 99 AA HIV-1 protease region using the conserved DTG motif.
    """
    motif = "DTG"
    index = full_seq.find(motif)

    if index != -1 and index >= 24:
        start = index - 24
        protease = full_seq[start:start + 99]

        if len(protease) == 99:
            return protease

    return None


def clean_sequence(seq):
    """
    Replace non-standard amino acids with gaps.
    """
    return ''.join([aa if aa in VALID_AA else '-' for aa in seq])


def calculate_entropy(column):
    """
    Shannon entropy ignoring gaps.
    """
    column = [aa for aa in column if aa != '-']

    if len(column) == 0:
        return 0

    counts = Counter(column)
    total = len(column)

    entropy = 0
    for count in counts.values():
        p = count / total
        entropy -= p * math.log2(p)

    return entropy


def calculate_entropy_from_fasta(fasta_path):

    if not os.path.exists(fasta_path):
        print(f"❌ File not found: {fasta_path}")
        return None

    valid_proteases = []

    for record in SeqIO.parse(fasta_path, "fasta"):

        seq_str = str(record.seq).upper()

        if len(seq_str) == 99:
            valid_proteases.append(clean_sequence(seq_str))

        else:
            sliced = extract_protease_region(seq_str)
            if sliced:
                valid_proteases.append(clean_sequence(sliced))

    if len(valid_proteases) == 0:
        print("❌ No valid protease sequences found.")
        return None

    print(f"🧬 Analyzing {len(valid_proteases)} protease sequences.")

    num_res = 99
    entropy_results = []

    for i in range(num_res):

        column = [seq[i] for seq in valid_proteases]

        entropy = calculate_entropy(column)

        entropy_results.append({
            "res_no": i + 1,
            "entropy": entropy
        })

    df = pd.DataFrame(entropy_results)

    # normalize entropy (0 → 1)
    max_entropy = math.log2(20)

    df["normalized_entropy"] = df["entropy"] / max_entropy

    return df


def align_with_muscle(input_fasta, output_aln):
    """Calls MUSCLE to align the extracted protease sequences."""
    print("⏳ Running MUSCLE alignment...")
    # Update 'muscle' to 'muscle.exe' if on Windows and it's in the same folder
    cmd = ["muscle", "-in", input_fasta, "-out", output_aln]
    
    try:
        subprocess.run(cmd, check=True, capture_output=True)
        print(f"✅ Alignment saved to {output_aln}")
        return True
    except FileNotFoundError:
        print("❌ Error: MUSCLE executable not found. Place it in the scripts folder or PATH.")
        return False

def calculate_entropy_from_aligned_file(aln_path):
    alignment = AlignIO.read(aln_path, "fasta")
    num_columns = alignment.get_alignment_length()
    entropy_results = []
    
    for i in range(num_columns):
        column = alignment[:, i]
        # Ignore gaps in entropy calculation
        valid_aa = [aa for aa in column if aa != "-"]
        
        # Standard Shannon Entropy math
        if not valid_aa:
            entropy = 0
        else:
            counts = Counter(valid_aa)
            total = len(valid_aa)
            entropy = -sum((count/total) * math.log2(count/total) for count in counts.values())
        
        entropy_results.append({"res_no": i + 1, "entropy": entropy})
    
    df = pd.DataFrame(entropy_results)
    df["normalized_entropy"] = df["entropy"] / math.log2(20)
    return df

if __name__ == "__main__":
    RAW_FASTA = "data/alignments/hiv1_pr_sequences.fasta"
    TEMP_EXTRACTED = "data/alignments/extracted_pr.fasta"
    ALIGNED_FASTA = "data/alignments/aligned_pr.fasta"

    # 1. Extract sequences (Slicer handles the rough cut)
    valid_seqs = []
    for record in SeqIO.parse(RAW_FASTA, "fasta"):
        sliced = extract_protease_region(str(record.seq).upper())
        if sliced:
            record.seq = Seq(sliced)
            valid_seqs.append(record)
    
    SeqIO.write(valid_seqs, TEMP_EXTRACTED, "fasta")

    # 2. Run MUSCLE
    if align_with_muscle(TEMP_EXTRACTED, ALIGNED_FASTA):
        # 3. Calculate Entropy
        df_entropy = calculate_entropy_from_aligned_file(ALIGNED_FASTA)
        df_entropy.to_csv("results/evolutionary_entropy_muscle.csv", index=False)
        print("✅ MUSCLE-aligned entropy saved to results/evolutionary_entropy_muscle.csv.")