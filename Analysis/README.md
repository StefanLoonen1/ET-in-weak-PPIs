# Analysis

Post-processes MD trajectories into observables, reduced representations,
and publication-ready figures for Figs. 1–4.

## Layout

```
Analysis/
├── Figure1/            Fig. 1 notebook — structure benchmarking and docking filter
│   ├── Figure1.ipynb   Jupyter notebook (RMSD across methods, docking distance plots)
│   ├── utils.py        Figure-specific helper functions
│   └── outputs/        Generated PNG/PDF panels
├── Figure2/            Fig. 2 notebook — force-field parameter stability
│   ├── Figure2.ipynb
│   ├── utils.py
│   └── outputs/
├── Figure3/            Fig. 3 notebook — interface contacts and ET coupling
│   ├── Figure3.ipynb
│   ├── utils.py
│   └── outputs/
├── Figure4/            Fig. 4 notebook — redox-state effects on interactions
│   ├── Figure4.ipynb
│   ├── utils.py
│   └── outputs/