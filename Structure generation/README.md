# Structure generation

Provides the input structures for the IspG–FldA system: crystal structures,
homology models, and cofolding predictions used in the structural benchmarking
of Fig. 1A–C.

## Layout

```
Structure generation/
├── FldA/                           FldA flavodoxin structures
│   ├── 1ahn.pdb                    Crystal structure (E. coli FldA, FMN-bound)
│   ├── FldA_FMN_amber.pdb          FMN-bound FldA prepared for Amber
│   └── AF3_prediction_FldA/        AlphaFold3 predictions (5 models)
│       ├── model_*.cif             Predicted structures
│       └── *.json                  Confidence / PAE / PDE scores
│
├── IspG/                           IspG enzyme structures
│   ├── Crystal_structures_IspG/    Reference crystal structures
│   │   ├── 2y0f.pdb                Open conformation (T. thermophilus, apo)
│   │   └── 4g9p.pdb                Closed conformation (T. thermophilus, MEcPP-bound)
│   ├── Homology_modeling_IspG/     Custom MODELLER homology models
│   │   ├── modeller_gridsearch/    Grid search toolkit (gap penalties, feature weights)
│   │   ├── runs/open/              Best open-state models
│   │   ├── runs/closed/            Best closed-state models
│   │   └── results.csv             Grid search DOPE scores and RMSD statistics
│   ├── AlphaFold3/                 AF3 monomer predictions (5 models, open state)
│   ├── Boltz2/                     Boltz-2 IspG–FldA cofolding predictions
│   │   └── <run>/                  MSA, predicted structures, PAE/PDE matrices
│   ├── Chai1/                      ChAI-1 cofolding predictions
│   └── Robetta/                    Robetta RF2 cofolding predictions
│
└── Dimer_building/                 IspG homodimer constructs
    ├── 2y0f.pdb / 4g9p.pdb         Template crystal structures (one chain extracted)
    └── *_dimer.pdb                 Homology-modeled dimers assembled in PyMOL
```

## Workflow

1. **Crystal structures** (`Crystal_structures_IspG/`) provide open (2y0f) and
   closed (4g9p) reference conformations for RMSD benchmarking.

2. **Homology modeling** (`Homology_modeling_IspG/`) uses MODELLER with a grid
   search over gap penalties and feature weights to find the best alignment
   parameters. Single-chain models are then dimerized using the crystal dimer
   symmetry (`symexp` in PyMOL on 4g9p).

3. **Cofolding** (Boltz-2, Chai-1, Robetta, AF3) predicts the full IspG–FldA
   complex. Models are filtered in `Docking/` by conformation and ET distance
   before use.

4. **Dimer building** assembles the best homology-modeled monomer into a dimer
   by aligning to the crystal dimer geometry.

## Homology modeling — quick start

```bash
cd Structure\ generation/IspG/Homology_modeling_IspG/modeller_gridsearch/

python -m modeller_gridsearch.cli \
  --workdir ./runs/open \
  --query_fasta query.fasta \
  --templates 2Y0F:./2y0f_onechain.pdb 4G9P:./4g9p_onechain.pdb \
  --refA ./2y0f_onechain.pdb \
  --refB ./4g9p_onechain.pdb \
  --repeats 3
```

See `Homology_modeling_IspG/README.md` for full grid specification and
post-processing steps.

## Notes

- RMSD benchmarking across all methods (AF3, Boltz-2, Chai-1, Robetta, homology
  modeling) is performed in `Analysis/Figure1/Figure1.ipynb`.
- The selected starting structures for MD (one open, one closed) are passed to
  `Docking/` for complex assembly.
