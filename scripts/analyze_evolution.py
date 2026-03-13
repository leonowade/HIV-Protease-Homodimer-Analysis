import os
import math
import pandas as pd
from collections import Counter
from Bio import SeqIO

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


if __name__ == "__main__":

    INPUT_FILE = os.path.join("data", "alignments", "hiv1_pr_sequences.fasta")

    df_entropy = calculate_entropy_from_fasta(INPUT_FILE)

    if df_entropy is not None:

        os.makedirs("results", exist_ok=True)

        output_path = "results/evolutionary_entropy.csv"

        df_entropy.to_csv(output_path, index=False)

        print(f"✅ Evolutionary entropy saved → {output_path}")