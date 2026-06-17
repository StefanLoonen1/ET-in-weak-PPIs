# Docking

Generates and filters IspG–FldA complex models to obtain electron-transfer
competent starting structures for MD simulation.

## Outputs (Fig. 1D–F)

| Output | Description |
|--------|-------------|
| Fig. 1D | Docking ensemble showing FldA can associate at multiple IspG surface regions |
| Fig. 1E | Three-step filtering funnel (conformation → ET distance → HADDOCK score) |
| Fig. 1F | Selected starting models: ZDOCK open, HDOCK closed |

## Filtering procedure

1. **Conformation filter** — retain only models that preserve the predefined
   open/closed IspG conformation (excludes cofolded models).
2. **ET distance filter** — require FMN–[4Fe–4S] minimum heavy-atom distance ≤ 20 Å
   (electron transfer competence criterion).
3. **HADDOCK3 scoring** — rank remaining models; top-scoring pose per state
   used as MD starting structure.

## Scripts

| Script | Purpose |
|--------|---------|
| `filter_models.py` | Measure FMN–[4Fe–4S] min distance for all docked models; write filtered CSV (Fig. 1E step 2) |
| `get_principal_axes.py` | Compute principal axes of a structure for orientation comparison |
| `plot_csv.py` | Scatter plot of model distances; colour by threshold (Fig. 1E visualisation) |

## Data files

| File | Contents |
|------|---------|
| `fmn_fe4_mindist_HDOCK_open.csv` | FMN–[4Fe–4S] distances for HDOCK open-state models |
| `fmn_fe4_mindist_HDOCK_closed.csv` | FMN–[4Fe–4S] distances for HDOCK closed-state models |
| `N5_fe4_mindist_ZDOCK_open.csv` | N5–[4Fe–4S] distances for ZDOCK open-state models |
| `N5_fe4_mindist_ZDOCK_closed.csv` | N5–[4Fe–4S] distances for ZDOCK closed-state models |
| `fmn_fe4_mindist_Boltz2.csv` | Distances for Boltz-2 cofolding predictions |
| `N5_FE4_mindist_Chai1.csv` | Distances for Chai-1 cofolding predictions |
| `docking_filter.csv` | Master filtered results with HADDOCK3 scores |
| `summary_*.csv` | Per-method summary statistics |

## Usage

```bash
# Run from Docking/

# Measure distances for docked models
python filter_models.py   # reads PDB files; writes distance CSV

# Visualise and export models below threshold
python plot_csv.py fmn_fe4_mindist_HDOCK_open.csv --threshold 20

# Compute principal axes of a single structure
python get_principal_axes.py model_1.pdb --out axes_model_1.csv
```

## Notes

- HDOCK and ZDOCK docking were performed online; raw output PDBs are stored
  in subdirectories per method/state.
- Cofolding methods (Boltz-2, Chai-1, AF3) are included for comparison but were
  excluded after the conformation filter.
- HADDOCK3 scoring was performed externally; scores are in `docking_filter.csv`.
