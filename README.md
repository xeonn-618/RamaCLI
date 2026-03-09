# RamaCLI

A command-line tool to generate Ramachandran plots from a PDB protein structure ID. It fetches the structure directly from the RCSB PDB, computes backbone dihedral angles (φ, ψ), and plots them.

---

## Usage

```bash
python RamaCLI.py <PDB_ID> [--save]
```

**Arguments:**
- `PDB_ID` — 4-character RCSB PDB ID (e.g. `1GFL`, `3HTB`)
- `--save` — Save the plot as a PNG in the current directory instead of displaying it

**Examples:**
```bash
# Display plot interactively
python RamaCLI.py 1GFL

# Save plot as PNG
python RamaCLI.py 3HTB --save
```

---

## Functions

### `fetch(id)`
Fetches a PDB structure from RCSB using `biopandas`. Returns a `PandasPdb` object, or `None` if the ID is invalid.

### `filter_first_model(df)`
For NMR structures that contain multiple models, this trims the dataframe to only the first model by detecting where atom numbering resets.

### `calc_phipsi(df)`
Computes φ (phi) and ψ (psi) dihedral angles for every residue in each chain. Returns a dict keyed by chain ID.

**How it works:**

Both φ and ψ are dihedral (torsion) angles along the protein backbone, calculated using the Praxedes-Díaz method via `atan2`.

For **φ** (between residues i−1 and i), the four atoms are **C(i−1) → N(i) → Cα(i) → C(i)**. Bond vectors **b1**, **b2**, **b3** are computed between consecutive atoms, then two plane normals **n1 = b1 × b2** and **n2 = b2 × b3** are found. The angle is:

```
phi = atan2( b2_unit · (n1 × n2),  n1 · n2 )
```

For **ψ** (within residue i), the four atoms are **N(i) → Cα(i) → C(i) → N(i+1)**, and the same formula is applied with the corresponding bond vectors **j1**, **j2**, **j3**.

The first residue has no φ and the last has no ψ — these are set to `NaN`. Angles are returned in degrees.

### `plot_rc(data, pdb_id, save=False)`
Plots a Ramachandran scatter plot (φ vs ψ, −180° to +180°) for all chains. Each chain gets its own scatter series in the legend. If `save=True`, saves as `<PDB_ID>_plot.png` at 300 DPI; otherwise opens an interactive window.

---

## Dependencies

Install with:
```bash
pip install -r requirements.txt
```
