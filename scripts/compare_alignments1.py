import pandas as pd
import matplotlib.pyplot as plt

def compare_results():
    # File paths
    slicer_path = "results/evolutionary_entropy.csv"
    muscle_path = "results/evolutionary_entropy_muscle.csv"

    # Check if both exist
    try:
        df_slicer = pd.read_csv(slicer_path)
        df_muscle = pd.read_csv(muscle_path)
    except FileNotFoundError as e:
        print(f"❌ Missing file: {e}. Run both evolution scripts first!")
        return

    # Merge data on residue number
    comparison = pd.merge(df_slicer, df_muscle, on="res_no", suffixes=('_slicer', '_muscle'))
    
    # Calculate Delta (Difference)
    comparison['entropy_diff'] = comparison['entropy_muscle'] - comparison['entropy_slicer']

    # 1. Identify Significant Changes
    significant = comparison[comparison['entropy_diff'].abs() > 0.05]
    
    print("\n--- 🔍 Top Residues with Alignment Shifts ---")
    if significant.empty:
        print("No significant changes found. Your slicer was very accurate!")
    else:
        print(significant[['res_no', 'entropy_slicer', 'entropy_muscle', 'entropy_diff']])

    # 2. Check the Ground Truth: Catalytic Triad (25, 26, 27)
    triad = comparison[comparison['res_no'].isin([25, 26, 27])]
    print("\n--- 🧪 Catalytic Triad (25-27) Status ---")
    print(triad[['res_no', 'entropy_slicer', 'entropy_muscle']])

    # 3. Visualization
    plt.figure(figsize=(12, 6))
    plt.plot(comparison['res_no'], comparison['entropy_slicer'], label='Slicer (Rule-based)', alpha=0.6)
    plt.plot(comparison['res_no'], comparison['entropy_muscle'], label='MUSCLE (Aligned)', color='red', alpha=0.6)
    
    plt.fill_between(comparison['res_no'], comparison['entropy_slicer'], comparison['entropy_muscle'], 
                     color='gray', alpha=0.3, label='Difference')
    
    plt.title("Impact of MUSCLE Alignment on Evolutionary Entropy")
    plt.xlabel("Residue Position")
    plt.ylabel("Shannon Entropy")
    plt.legend()
    plt.grid(True, alpha=0.3)
    
    plt.savefig("results/alignment_comparison_plot.png")
    print("\n✅ Comparison plot saved to results/alignment_comparison_plot.png")
    plt.show()

if __name__ == "__main__":
    compare_results()