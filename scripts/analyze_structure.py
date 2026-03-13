import os
import pandas as pd
from Bio.PDB import PDBParser

def extract_b_factors(pdb_id):
    pdb_path = os.path.join('data', 'pdb', f'{pdb_id.lower()}.pdb')
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(pdb_id, pdb_path)
    
    data = []

    # Loop through models, then chains, then residues
    for model in structure:
        for chain in model:
            # We only care about the two protease subunits
            if chain.id in ['A', 'B']:
                for residue in chain:
                    
                    # --- THE HETEROATOM FILTER ---
                    # This ensures we ignore water (W) and ligands (H_...)
                    if residue.get_id()[0] != " ":
                        continue
                    
                    # Get the average B-factor for all atoms in this amino acid
                    b_vals = [atom.get_bfactor() for atom in residue]
                    
                    if b_vals:
                        avg_b = sum(b_vals) / len(b_vals)
                        data.append({
                            'chain': chain.id,
                            'res_no': residue.get_id()[1],
                            'res_name': residue.get_resname(),
                            'b_factor': avg_b
                        })
    
    if not data:
        print("❌ No valid protein residues found!")
        return None

    df = pd.DataFrame(data)
    
    # CRITICAL STEP: Average the B-factors across both chains
    # This cancels out "noise" from the crystal structure
    df_averaged = df.groupby('res_no').agg({
        'b_factor': 'mean',
        'res_name': 'first'
    }).reset_index()
    
    # We add a dummy chain label 'A' so the rest of your pipeline (map_mechanicity) stays happy
    df_averaged['chain'] = 'A' 
    
    return df_averaged

if __name__ == "__main__":
    # Use 1IDB (The Dimer)
    df_struct = extract_b_factors('1IDB')
    
    if df_struct is not None:
        os.makedirs('results', exist_ok=True)
        output_path = 'results/structural_dynamics.csv'
        df_struct.to_csv(output_path, index=False)
        print(f"✅ Success: Structural data (averaged across dimer) saved to {output_path}")