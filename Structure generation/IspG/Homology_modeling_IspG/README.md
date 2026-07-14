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

From this directory:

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

## Generating the IspG models

1. Adapt the 2Y0F and 4G9P RCSB PDBs to contain one chain only (we model one
   chain and dimerize later): `2y0f.pdb` → `2y0f_onechain.pdb`,
   `4g9p.pdb` → `4g9p_onechain.pdb`.

2. Run the homology modeling grid search with the following specification
   (used for both the `open` and `closed` states):

   ```python
   # ---------------- Grid specification -----------------
   GAP_PENALTIES_GRID = [(-450, -50)]
   FEATURE_WEIGHTS_GRID = [(1.0, 0.5, 0.5, 0.5, 0.2, 0.0)]
   IMPROVE_ALIGNMENT_GRID = [True]
   MD_LEVEL_GRID = ["none"]
   MAX_VAR_ITERS_GRID = [300]
   DEVIATION_GRID = [9]
   REPEATS_DEFAULT = 3
   DEFAULT_SELECTION = "name CA and protein"
   ```

3. Select the final monomer per state (`runs/open/`, `runs/closed/`) on the
   basis of the lowest DOPE score — RMSD to the references barely changes
   across replicate models, so DOPE is the deciding criterion.

4. Duplicate the selected monomer and align both copies to the corresponding
   crystallographic dimer to obtain the final homodimer model. The
   crystallographic dimer itself is generated from 4G9P via `symexp` in PyMOL.

See the root `Structure generation/README.md` for how this fits into the
broader structure-generation workflow, and `results.csv` in this directory
for the full grid-search DOPE/RMSD statistics.
