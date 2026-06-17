# modeller-gridsearch

Integrated MODELLER grid search that:
- builds a base PIR alignment once from query FASTA + 1–2 template PDBs
- optionally refines the alignment per grid point (SALIGN; falls back safely)
- builds N replicate models per grid point
- scores each model with DOPE + best-fit CA RMSD against two reference structures

## Requirements
- MODELLER (installed + license key configured)
- MDAnalysis
- Biopython (required for sequence-based CA mapping used in RMSD)

## Usage

From the repository root:

```bash
python -m modeller_gridsearch.cli \
  --workdir ./runs/test1 \
  --target_code QRY1 \
  --query_fasta ./query.fasta \
  --templates TPL1:./tpl1.pdb TPL2:./tpl2.pdb \
  --refA ./refA.pdb \
  --refB ./refB.pdb \
  --repeats 3
```

# generate models
First adapt the 2Y0F and 4G9P RCSB pdbs to contain one chain only. We will model one chain and dimerize later; 2y0f.pdb -> 2y0f_onechain.pdb / 4g9p.pdb -> 4g9p_onechain.pdb

run homology modeling with:

# ---------------- Grid specification -----------------
GAP_PENALTIES_GRID = [(-450, -50)]
FEATURE_WEIGHTS_GRID = [(1.0, 0.5, 0.5, 0.5, 0.2, 0.0)]
IMPROVE_ALIGNMENT_GRID = [True] 
MD_LEVEL_GRID = ["none"]
MAX_VAR_ITERS_GRID = [300]
DEVIATION_GRID = [9]
REPEATS_DEFAULT = 3
DEFAULT_SELECTION = "name CA and protein"


Use monomer output, based on lowest DOPE score (although the RMSDs to the references barely change), duplicate and align to dimer models from the template crystal models to obtain final dimer models. 

Use symexp on 4g9p to generate dimers from crystal in PyMOL.