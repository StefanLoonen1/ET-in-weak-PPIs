# FeS Parameter Pipeline

This pipeline measures, for the two [4Fe–4S] parameter-validation runs
(`FEO` = [4Fe–4S]<sup>2+</sup>, oxidised; `FER` = [4Fe–4S]<sup>1+</sup>, reduced):

- minimum `SG`-to-`Fe` bond lengths for the coordinating `CM1`, `CM2`, and `CM3`
  cysteines around each `SF4` cluster
- overall backbone RMSD relative to frame 0 for each run
- per-site cluster RMSD relative to the `SF4` coordinates in the reference
  crystal/homology structures (`references/`)

The script supports both residue-naming schemes used across this project's runs:

- `CM1` / `CM2` / `CM3`
- `CYM` for all three coordinating cysteines

## Files

- `fes_parameter_pipeline.py`
  main analysis script (bond lengths, backbone RMSD, cluster-site RMSD)
- `compute_crystal_rmsd.py`
  standalone script computing FeS cluster RMSD vs. a single crystal `SF4`
  reference for one trajectory (Kabsch superposition on the cluster atoms only)
- `run_fes_parameter_pipeline.sh`
  convenience launcher — runs `fes_parameter_pipeline.py` on `FEO/` and `FER/`
- `FEO/`, `FER/`
  the two validation MD runs ([4Fe–4S]<sup>2+</sup> and [4Fe–4S]<sup>1+</sup>)
- `references/`
  `2y0f.pdb`, `2y0f_onechain.pdb`, `4g9p_onechain.pdb` — crystal/homology
  reference structures used for the per-site cluster RMSD

## Expected Python packages

- `MDAnalysis`
- `numpy`
- `matplotlib`

## Run

From this directory, after activating your MD analysis environment:

```bash
chmod +x run_fes_parameter_pipeline.sh
./run_fes_parameter_pipeline.sh
```

If you want to reduce the number of processed frames:

```bash
STRIDE=10 ./run_fes_parameter_pipeline.sh
```

If your environment uses a different Python executable:

```bash
PYTHON_EXE=/path/to/python ./run_fes_parameter_pipeline.sh
```

This is equivalent to calling the pipeline directly:

```bash
python fes_parameter_pipeline.py \
  --run "FEO=FEO" \
  --run "FER=FER" \
  --outdir fes_parameter_analysis \
  --cluster-reference-dir references \
  --stride 10 \
  --format png pdf
```

You can also analyze arbitrary runs by repeating `--run STATE=PATH`, for
example to compare additional validation runs placed elsewhere in this repo:

```bash
python fes_parameter_pipeline.py \
  --run "STATE_A=/path/to/run_a" \
  --run "STATE_B=/path/to/run_b" \
  --outdir fes_parameter_analysis_custom
```

## Output

Results are written to `fes_parameter_analysis/`:

- `csv/bond_lengths_timeseries.csv`
- `csv/bond_lengths_summary.csv`
- `csv/rmsd_timeseries.csv`
- `csv/rmsd_summary.csv`
- `csv/cluster_site_rmsd_timeseries.csv`
  includes `cluster_reference` and `reference_site_id`
- `csv/cluster_site_rmsd_summary.csv`
- `csv/sf4_internal_distance_rmsd_timeseries.csv`
- `csv/sf4_internal_distance_rmsd_summary.csv`
- `csv/sf4_fe_fe_distances_timeseries.csv`
- `csv/sf4_fe_fe_distances_summary.csv`
- `csv/sf4_fe_fe_pairtype_summary.csv`
- `csv/sf4_fe_s_distances_timeseries.csv`
- `csv/sf4_fe_s_distances_summary.csv`
- `csv/sf4_fe_s_pairtype_summary.csv`
- `metadata/bond_site_definitions.json`
- `plots/bond_lengths_timeseries.png/.pdf`
- `plots/bond_lengths_boxplot.png/.pdf`
- `plots/bond_lengths_histogram.png/.pdf`
- `plots/rmsd_timeseries.png/.pdf`
- `plots/rmsd_boxplot.png/.pdf`
- `plots/cluster_site_rmsd_timeseries.png/.pdf`
- `plots/cluster_site_rmsd_boxplot.png/.pdf`
- `plots/sf4_internal_distance_rmsd_timeseries.png/.pdf`
- `plots/sf4_internal_distance_rmsd_boxplot.png/.pdf`
- `plots/sf4_fe_fe_distances_timeseries.png/.pdf`
- `plots/sf4_fe_fe_distances_boxplot.png/.pdf`
- `plots/sf4_fe_fe_pairtypes_boxplot.png/.pdf`
- `plots/sf4_fe_fe_distances_histogram.png/.pdf`
- `plots/sf4_fe_s_distances_timeseries.png/.pdf`
- `plots/sf4_fe_s_distances_boxplot.png/.pdf`
- `plots/sf4_fe_s_pairtypes_boxplot.png/.pdf`
- `plots/sf4_fe_s_distances_histogram.png/.pdf`
- `plots/fes_parameter_summary.png/.pdf`

These feed into `Analysis/Figure2/Figure2.ipynb` (Fig. 2C–E).

## Notes

- Distances are reported in angstrom.
- Time is reported in ns.
- Coordinate-based quantities come from MDAnalysis, which already converts GROMACS coordinates to angstrom internally.
- RMSD is calculated with a best-fit superposition against frame 0 using:

```text
(protein and backbone) or ((resname CM1 CM2 CM3) and name N CA C O)
```

You can change that selection with `--rmsd-selection` if you want a different definition of "general RMSD".

- Cluster-site RMSD is calculated separately for each detected `SF4` site.
- The reference coordinates are taken from the `*_onechain.pdb` reference structures in `references/` when available, with fallback to the crystal structure `Structure generation/IspG/Crystal_structures_IspG/`.
- By default this uses only the 8 `SF4` atoms (`--cluster-rmsd-mode sf4`).
- If you also want to include the coordinating cysteine sulfurs, use `--cluster-rmsd-mode sf4_sg`.
- `sf4_internal_distance_rmsd` is a symmetry-robust metric based on the full vector of internal `Fe-Fe` and inorganic `Fe-S` distances relative to frame 0.
- Internal `Fe-Fe` pairs are also classified from the frame-0 geometry as `edge_like` or `opposite_like`.
- Internal `Fe-S` pairs are classified as `bonded_like` or `nonbonded_like`.
