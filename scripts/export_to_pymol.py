import pandas as pd

def generate_pymol_script():
    # Load the "Winner" data (Slicer Entropy + Averaged Structure)
    try:
        df_struct = pd.read_csv('results/structural_dynamics.csv')
        df_evol = pd.read_csv('results/evolutionary_entropy.csv')
    except FileNotFoundError:
        print("❌ Error: Run analyze_structure.py and analyze_evolution.py first!")
        return

    # Merge data
    df = pd.merge(df_struct, df_evol, on='res_no')
    
    # Calculate Mechanicity: High B-factor (Structure) * Low Entropy (Evolution)
    # We use (1 - normalized_entropy) to highlight conserved areas
    df['mechanicity'] = df['b_factor'] * (1 - df['normalized_entropy'])

    with open('color_dimer.pml', 'w') as f:
        f.write("load data/pdb/1idb.pdb\n")
        f.write("hide all\n")
        f.write("show cartoon\n")
        f.write("util.cbc\n") # Color by chain initially
        
        # Apply mechanicity to BOTH chains symmetrically
        for _, row in df.iterrows():
            res_no = int(row['res_no'])
            score = row['mechanicity']
            
            # Scale score for B-factor column (0-100 range for PyMOL)
            # Assuming mechanicity ranges from 0 to ~50
            scaled_val = min(score * 2, 100)
            
            # Map to both Chain A and Chain B
            f.write(f"alter (chain A+B and resi {res_no}), b={scaled_val}\n")
        
        f.write("spectrum b, blue_white_red, minimum=0, maximum=100\n")
        f.write("set cartoon_transparency, 0.2\n")
        print("✅ PyMOL script 'scripts/color_dimer.pml' generated.")

if __name__ == "__main__":
    generate_pymol_script()