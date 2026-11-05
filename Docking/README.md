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

All `fmn_fe4_mindist_*` tables give the minimum distance between any FMN heavy atom and the cluster atom FE4, the
inter-cofactor distance used in the paper's 20 Å filter.

| File | Contents |
|------|---------|
| `fmn_fe4_mindist_HDOCK_open.csv` | FMN–FE4 distances for HDOCK open-state models |
| `fmn_fe4_mindist_HDOCK_closed.csv` | FMN–FE4 distances for HDOCK closed-state models |
| `fmn_fe4_mindist_ZDOCK_open.csv` | FMN–FE4 distances for ZDOCK open-state models |
| `fmn_fe4_mindist_ZDOCK_closed.csv` | FMN–FE4 distances for ZDOCK closed-state models |
| `fmn_fe4_mindist_Boltz2.csv` | FMN–FE4 distances for Boltz-2 cofolding predictions (`cofold_fmn_fe4_mindist.py`) |
| `fmn_fe4_mindist_Chai1.csv` | FMN–FE4 distances for Chai-1 cofolding predictions (`cofold_fmn_fe4_mindist.py`) |
| `N5_*_mindist_*.csv` | Earlier tables measured from FMN atom N5 only (ZDOCK, Boltz-2, Chai-1); kept for reference, not used |
| `docking_filter.csv` | Master filtered results with HADDOCK3 scores (all-atom FMN–FE4 distances) |
| `ZDOCK_scoring/haddock_scoring.py` | HADDOCK3 emscoring of the ZDOCK poses (same emscoring weights as the other methods) |
| `summary_*.csv` | Per-method summary statistics |

## Cofolding predictions (`cofolding/`)

The actual IspG–FldA complex predictions from the cofolding methods (Boltz-2,
Chai-1, AF3 — as opposed to the monomer-only predictions in
`Structure generation/IspG/` used for Fig. 1A) are kept here:

```
cofolding/
├── Boltz2/
│   ├── dock_IspG_FldA.yaml        Boltz-2 input config
│   ├── summary.csv                HADDOCK3 scores per model
│   ├── filter_models.py / haddock_scoring.py
│   └── predictions/               5 predicted complexes (.pdb) + confidence (.json)
├── Chai1/
│   ├── pred.rank_0-4.cif          5 predicted complexes
│   └── filter_models.py / haddock_scoring.py / cif_pdb_v2.py
└── AF3/
    ├── fold_ispg_flda_model_0-4.cif  5 predicted complexes
    ├── haddock_scoring.py
    └── haddock3_AF3_results.csv      HADDOCK3 scores per model
```

Only the predicted structures, scoring scripts, and final HADDOCK3 score
tables are kept here. The much larger intermediate data behind them (full
HADDOCK3 run directories, PAE/PDE confidence matrices, and the raw
ZDOCK/HDOCK rigid-body docking pose ensembles) is not included in this
repository due to size (~1.7 GB) and is archived at 4TU (see the root
`README.md` / manuscript Code and data availability).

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

- HDOCK and ZDOCK docking were performed online. The raw pose ensembles
  (100 HDOCK / 10 ZDOCK poses per conformation) are not included in this
  repository due to size — see 4TU archive.
- Cofolding methods (Boltz-2, Chai-1, AF3) are included for comparison but were
  excluded after the conformation filter; their predicted complexes are kept
  in `cofolding/` (see above).
- HADDOCK3 scoring was performed externally; scores are in `docking_filter.csv`.
