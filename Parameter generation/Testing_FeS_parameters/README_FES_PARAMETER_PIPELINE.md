# FeS Parameter Pipeline

This pipeline measures:

- minimum `SG`-to-`Fe` bond lengths for the coordinating `CM1`, `CM2`, and `CM3` cysteines around each `SF4` cluster
- overall backbone RMSD relative to frame 0 for each run
- per-site cluster RMSD relative to the `SF4` coordinates in the reference crystal structures `2y0f` and `4g9p`

The script supports both residue-naming schemes currently used in this folder:

- `CM1` / `CM2` / `CM3`
- `CYM` for all three coordinating cysteines

It is set up for:

- `IspG/WP0/Parameter_generation/Testing_FeS_parameters/S1_UB3LYP`
- `IspG/WP0/Parameter_generation/Testing_FeS_parameters/S2_UB3LYP`

## Files

- `fes_parameter_pipeline.py`
  main analysis script
- `run_fes_parameter_pipeline.sh`
  convenience launcher from a Linux terminal
- `run_fes_parameter_pipeline_tendwa.sh`
  convenience launcher for the `Tendwa_oneplus` vs `Tendwa_twoplus` comparison
- `run_fes_parameter_pipeline.ps1`
  convenience launcher from PowerShell

## Expected Python packages

- `MDAnalysis`
- `numpy`
- `matplotlib`

## Run

From a Linux terminal, after activating your MD analysis environment:

```bash
cd IspG/WP0/Parameter_generation/Testing_FeS_parameters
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

For the Tendwa comparison:

```bash
chmod +x run_fes_parameter_pipeline_tendwa.sh
./run_fes_parameter_pipeline_tendwa.sh
```

This writes to:

```text
fes_parameter_analysis_tendwa/
```

From PowerShell:

```powershell
cd IspG\WP0\Parameter_generation\Testing_FeS_parameters
.\run_fes_parameter_pipeline.ps1
```

If you want to reduce the number of processed frames:

```powershell
.\run_fes_parameter_pipeline.ps1 -Stride 10
```

If your environment uses a different Python executable:

```powershell
.\run_fes_parameter_pipeline.ps1 -PythonExe "C:\path\to\python.exe"
```

## Output

Results are written to `fes_parameter_analysis/`:

- `csv/bond_lengths_timeseries.csv`
- `csv/bond_lengths_summary.csv`
- `csv/rmsd_timeseries.csv`
- `csv/rmsd_summary.csv`
- `csv/cluster_site_rmsd_timeseries.csv`
  now includes `cluster_reference` and `reference_site_id`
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
- The reference coordinates are taken from the `*_onechain.pdb` reference structures in `IspG/WP0/Structure_generation/Homology_modeling_IspG/` when available, with fallback to the crystal structures `2y0f.pdb` and `4g9p.pdb`.
- By default this uses only the 8 `SF4` atoms (`--cluster-rmsd-mode sf4`).
- If you also want to include the coordinating cysteine sulfurs, use `--cluster-rmsd-mode sf4_sg`.
- `sf4_internal_distance_rmsd` is a symmetry-robust metric based on the full vector of internal `Fe-Fe` and inorganic `Fe-S` distances relative to frame 0.
- Internal `Fe-Fe` pairs are also classified from the frame-0 geometry as `edge_like` or `opposite_like`.
- Internal `Fe-S` pairs are classified as `bonded_like` or `nonbonded_like`.

You can also analyze arbitrary runs by repeating `--run STATE=PATH`, for example:

```bash
python fes_parameter_pipeline.py \
  --run "Tendwa_oneplus=IspG/WP0/Parameter_generation/Testing_FeS_parameters/Tendwa_oneplus" \
  --run "Tendwa_twoplus=IspG/WP0/Parameter_generation/Testing_FeS_parameters/Tendwa_twoplus" \
  --outdir IspG/WP0/Parameter_generation/Testing_FeS_parameters/fes_parameter_analysis_tendwa
```
