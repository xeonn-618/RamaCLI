from biopandas.pdb import PandasPdb
import numpy as np
import math as m
import matplotlib.pyplot as plt
import argparse

# ~~ Other ~~
plt.style.use('seaborn-v0_8-poster')
# ~~~~~~~~~~~

def fetch(id: str):
    print(f'Fetching PDB ID: {id}')
    
    try:
        db = PandasPdb().fetch_pdb(id)
        print(f"Fetched {id} successfully.")
        return db
    
    except:
        print(f"Could not fetch {id}. Please try again.")

def filter_first_model(df):

    # array of indicies where different models start
    resets = df[df['atom_number'].diff() < 0].index

    # if multiple models exist due to NMR data, select only first
    if len(resets) > 0:
        # select cutoff index
        end_of_model = resets[0]

        # Only select datapoints of first model
        df = df.loc[:end_of_model - 1, :] 

    return df

def calc_phipsi(df):

    # Select only model 1 to avoid redundant NMR data
    df = filter_first_model(df)

    # Select only the first of the AltLoc to prevent duplicate atoms
    df = df[df['alt_loc'].isin(['', 'A'])]

    # Filtering out the main chain atoms C, CA, N
    df = df[df['atom_name'].isin(['C', 'CA', 'N'])]

    # Drop unncessary columns
    df = df.drop(columns=['record_name','blank_1','alt_loc','blank_2','insertion','blank_3',
                            'occupancy', 'b_factor', 'blank_4', 'segment_id', 'charge',
                            'line_idx'])

    # Store phi psi values of all chains
    phipsi_dict = {}

    # Iterate over each chain
    for group_tuple in df.groupby('chain_id'):

        chain_label, group = group_tuple

        # Get coordinate arrays of main chain atoms
        CA_coords = group[group['atom_name'] == 'CA'].loc[:,['x_coord','y_coord','z_coord']].reset_index(drop=True)
        N_coords = group[group['atom_name'] == 'N'].loc[:,['x_coord','y_coord','z_coord']].reset_index(drop=True)
        C_coords = group[group['atom_name'] == 'C'].loc[:,['x_coord','y_coord','z_coord']].reset_index(drop=True)

        p1 = C_coords[:-1].reset_index(drop=True) # Ci-1 
        p2 = N_coords[1:].reset_index(drop=True)# Ni
        p3 = CA_coords[1:].reset_index(drop=True) # CAi
        p4 = C_coords[1:].reset_index(drop=True) # Ci

        # CALCULATE BOND VECTORS

        # b1 -> Ci-1 to Ni / p2 - p1
        # b2 -> Ni to CAi / p3 - p2 
        # b3 -> CAi to Ci / p4 - p3

        b1 = (p2 - p1).to_numpy()
        b2 = (p3 - p2).to_numpy()
        b3 = (p4 - p3).to_numpy()

        # CALCULATE PLANE NORMAL VECTORS

        # n1 -> plane 1 
        # n2 -> plane 2

        n1 = np.cross(b1,b2)
        n2 = np.cross(b2,b3)

        # calculating b2_unit_vector
        b2_cap = b2/np.linalg.norm(b2, axis=1)[:,None]

        # calculating x and y 
        x_phi = np.sum(b2_cap * np.cross(n1, n2), axis=1)
        y_phi = np.sum(n1 * n2, axis=1)

        # Calculate phi values
        phi = np.atan2(x_phi,y_phi)*180//m.pi
        phi = np.insert(phi, 0, np.nan)

        # calculating psi values
        l1 = N_coords[:-1].reset_index(drop=True)   # Ni
        l2 = CA_coords[:-1].reset_index(drop=True)  # CAi
        l3 = C_coords[:-1].reset_index(drop=True)   # Ci
        l4 = N_coords[1:].reset_index(drop=True)    # N(i+1)

        # BOND VECTORS
        j1 = (l2 - l1).to_numpy() # vec N->CA
        j2 = (l3 - l2).to_numpy() # vec CA->C
        j3 = (l4 - l3).to_numpy() # vec C->N+1

        # PLANE VECTORS
        # t1 -> plane 1 
        # t2 -> plane 2
        t1 = np.cross(j1,j2)
        t2 = np.cross(j2,j3)

        # calculating j2_unit_vector
        j2_cap = j2/np.linalg.norm(j2, axis=1)[:,None]

        # calculating x and y 
        x_psi = np.sum(j2_cap * np.cross(t1, t2), axis=1)
        y_psi = np.sum(t1 * t2, axis=1)

        psi = np.atan2(x_psi,y_psi)*180//m.pi
        psi = np.append(psi, np.nan)

        # Add the computed arrays to the dict
        phipsi_dict[chain_label] = {'phi': phi, 'psi': psi}
        
    return(phipsi_dict)

def plot_rc(data: dict, pdb_id: str, save=False):
    fig, ax = plt.subplots(figsize=(8,8))

    for chain_id, values in data.items():
        phi_angles = values['phi']
        psi_angles = values['psi']

        ax.scatter(phi_angles, psi_angles, s=100, alpha=0.7, marker='.', label=f"Chain {chain_id}")

    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_title(f"Ramachandran Plot for {pdb_id}")
    ax.set_xlabel("Phi ($\\phi$) Degrees") 
    ax.set_ylabel("Psi ($\\psi$) Degrees") 

    # crosshairs
    ax.axhline(0, color='black', linewidth=1)
    ax.axvline(0, color='black', linewidth=1)

    # grid
    ax.grid(True, linestyle='--', alpha=0.6)

    #legend 
    ax.legend(loc='upper right', title="Chains")

    fig.tight_layout()
    
    if save:
        print(f"Saving fig {pdb_id}.png")
        fig.savefig(f"{pdb_id}_plot", dpi=300)
        print(f"Plot saved successfully!")

    else:
        plt.show()

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description='Generate a Ramachandaran Plot from a PDB ID')
    parser.add_argument('pdb_id', type=str, help='4-char PDB ID (eg. 1GFL)')
    parser.add_argument('--save', action='store_true', help='Save the plot as a PNG in the current directory instead of displaying it.')

    args = parser.parse_args()

    # Get the PDB ID argument in upper case
    PDB_ID = args.pdb_id.upper()
    
    ppdb = fetch(PDB_ID)

    if ppdb is None:
        quit()

    df = ppdb.df['ATOM'] ## type: ignore
    phi_psi_dict = calc_phipsi(df)

    # Plot the graph
    plot_rc(phi_psi_dict, PDB_ID, save=args.save)