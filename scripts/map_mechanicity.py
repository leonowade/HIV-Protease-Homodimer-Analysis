import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os


def normalize(series):
    return (series - series.min()) / (series.max() - series.min())


def generate_mechanicity_plot():

    struct_path = "results/structural_dynamics.csv"
    entropy_path = "results/evolutionary_entropy.csv"

    if not os.path.exists(struct_path) or not os.path.exists(entropy_path):
        print("❌ Missing required input files.")
        return

    struct_df = pd.read_csv(struct_path)
    evolve_df = pd.read_csv(entropy_path)

    struct_df = struct_df[struct_df["chain"] == "A"].copy()

    merged_df = pd.merge(struct_df, evolve_df, on="res_no")

    # Normalize structural flexibility
    merged_df["normalized_b"] = normalize(merged_df["b_factor"])

    # Mechanicity score
    merged_df["mechanicity_score"] = (
        merged_df["normalized_b"] *
        (1 - merged_df["normalized_entropy"])
    )

    os.makedirs("results", exist_ok=True)

    merged_df.to_csv("results/final_mechanicity_analysis.csv", index=False)

    # Identify candidate mechanical residues
    flex_thresh = merged_df["normalized_b"].quantile(0.75)
    entropy_thresh = merged_df["normalized_entropy"].quantile(0.25)

    gears = merged_df[
        (merged_df["normalized_b"] >= flex_thresh) &
        (merged_df["normalized_entropy"] <= entropy_thresh)
    ]

    gears = gears.sort_values("mechanicity_score", ascending=False)

    gears.to_csv("results/top_mechanical_residues.csv", index=False)

    # Plot
    plt.figure(figsize=(11, 7))

    sns.scatterplot(
        data=merged_df,
        x="normalized_entropy",
        y="normalized_b",
        hue="mechanicity_score",
        palette="magma",
        size="mechanicity_score",
        sizes=(20, 200),
        alpha=0.8
    )

    for _, row in gears.iterrows():
        plt.text(
            row["normalized_entropy"] + 0.01,
            row["normalized_b"],
            str(int(row["res_no"])),
            fontsize=8
        )

    plt.axvline(entropy_thresh, linestyle="--", color="grey", alpha=0.5)
    plt.axhline(flex_thresh, linestyle="--", color="grey", alpha=0.5)

    plt.title("HIV-1 Protease Mechanical Constraint Map")
    plt.xlabel("Normalized Evolutionary Entropy")
    plt.ylabel("Normalized Structural Flexibility (B-factor)")

    plot_path = "results/mechanicity_plot.png"

    plt.savefig(plot_path, dpi=300)
    plt.show()

    print("✅ Mechanicity analysis complete.")
    print("📊 Main results → results/final_mechanicity_analysis.csv")
    print("⚙ Top mechanical residues → results/top_mechanical_residues.csv")
    print("🖼 Plot → results/mechanicity_plot.png")


if __name__ == "__main__":
    generate_mechanicity_plot()