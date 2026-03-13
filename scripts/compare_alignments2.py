import pandas as pd
import matplotlib.pyplot as plt

def analyze_alignment_quality():
    slicer_df = pd.read_csv("results/evolutionary_entropy.csv")
    muscle_df = pd.read_csv("results/evolutionary_entropy_muscle.csv")

    # Check if MUSCLE found more than 99 columns
    print(f"📊 Slicer Columns: {len(slicer_df)}")
    print(f"📊 MUSCLE Columns: {len(muscle_df)}")

    # Merge and find the biggest 'troublemakers'
    comp = pd.merge(slicer_df, muscle_df, on="res_no", suffixes=('_slicer', '_muscle'))
    comp['diff'] = comp['entropy_muscle'] - comp['entropy_slicer']
    
    # Sort by where MUSCLE increased entropy the most
    spikes = comp.sort_values(by='diff', ascending=False).head(5)
    
    print("\n--- 🚩 Top 5 Entropy Spikes (MUSCLE vs Slicer) ---")
    print(spikes[['res_no', 'entropy_slicer', 'entropy_muscle', 'diff']])

    # Visualizing the Delta
    plt.figure(figsize=(12, 5))
    plt.stem(comp['res_no'], comp['diff'], markerfmt='ro', linefmt='r-', basefmt='k-')
    plt.title("Net Change in Entropy (MUSCLE minus Slicer)")
    plt.xlabel("Residue Position")
    plt.ylabel("Δ Entropy")
    plt.grid(True, alpha=0.3)
    plt.show()

if __name__ == "__main__":
    analyze_alignment_quality()