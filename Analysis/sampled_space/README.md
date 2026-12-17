# Sampled FldA space around IspG (Fig. S6)

Scripts and cached data behind Fig. S6, built from the docking poses and the MD cluster medoids. The figure panels are
made by `Analysis/FigureS6/FigureS6.ipynb`, which calls these scripts. `make_all.sh` runs the whole pipeline from the
command line and also writes overview composites that are not part of the paper.

## Run
```
./make_all.sh                 # preview: 1200x900 panels, light antialiasing, 150 dpi composites (~45 s all, ~15 s pooled)
./make_all.sh pooled          # only the pooled docking-vs-MD figure (also: v1)
QUALITY=final ./make_all.sh   # final: 2400x1800 panels, full antialiasing, 300 dpi (~4 min)
REGEN=1 ./make_all.sh         # also re-extract geometry.csv (otherwise reused)
```
1. `extract_geometry.py` writes `geometry.csv` (one row per pose or medoid), `ref_ispg_{open,closed}.pdb` (with the [4Fe-4S] Fe and S) and `fit_residues.txt`.
2. `render_pymol.py --set {dock|md|md_<cond>|pooled} --view {dimer|site_side|site_top} --rep {surface|cartoon} [--ispg-color grey|state] [--draft]` writes `panels/*.png` plus a `.json` file of label anchors.
3. `compose_pooled.py` holds the panel functions for Fig. S6 (docking one colour, MD one colour), which `FigureS6.ipynb` calls; run on its own it writes the same panels to `exports/` plus a side-by-side preview. `compose_figure.py` writes overview composites per method / per condition (`sampled_space_draft_v1.png`, `sampled_space_quant.png`; not in the paper).

4. `probe_depth.py` writes `probe_depth.csv`: how close a spherical probe (radius 1.4–7 Å) can get to the FldA-proximal cluster, coming from the bulk and on the FldA-facing side (`d_face`) or from any side (`d_min`). Structures: the two MD starting structures and the NHQ medoids. NSQ medoids are skipped because the exported NSQ medoid structures lack the cluster-ligand Cys. `probe_depth.py dock` writes `probe_depth_dock.csv` for the 27 filtered docking poses. `PROBE_SPACING=1.0` gives a quick look (about 5 min); the default 0.5 Å takes about 30 min. `compose_pooled.py` then draws panel S6d from it.

All input paths and settings sit at the top of each script. `SAMPLED_FIT_MODE=core|all|site` writes alternative-frame outputs with a suffix.

## Style
As in the Fig. 1 PyMOL renders: `ray_trace_mode 1` outlines (gain 0.01), ambient 0.7 / direct 0.2 / reflect 0.1 / specular 0.2 / shininess 50, fancy helices, loop radius 0.12. IspG open #56B4E9, closed #E69F00 (distal subunit paler); FldA / docking poses #CC79A7; [4Fe-4S] Fe #FF7F00, S #FFE600. IspG is drawn as a grey surface (default `--ispg-color grey`, proximal subunit darker; `state` gives sky/orange). In the pooled figure MD medoids are bluish green #009E73. Panel letters lowercase bold, as in the paper figures. The outline width is fixed in pixels, so renders below ~1200 px look too heavy.

## Representation
- **Glyph:** a sphere at the FldA heavy-atom centroid, plus a stick to a sphere at the FMN isoalloxazine centroid. The ring is found by pruning leaf atoms from the bond graph, so it works with any atom naming. The glyph is always about 16 Å long.
- **Docking colours (v1):** ZDOCK blue, HDOCK bluish green, Chai-1/Boltz-2 reddish purple. Poses that failed the paper filter are small, pale and have no stick. The two MD starting poses get a black halo.
- **MD colours (v1):** nhq_open sky, nhq_closed orange, nsq_open vermillion. Replicates 1/2/3 are shaded dark/base/light. Sphere radius is 0.6 + 3.2·sqrt(population fraction).
- **Fig. S6c** uses α, the angle between centroid→FMN and centroid→cluster. α and the distances do not depend on the chosen frame.

## Frame of reference (read before interpreting)
- The reference is the IspG of ZDOCK open complex.3 (the open MD start). The closed reference is HDOCK closed model_22, fitted onto it with RMSD 1.29 Å.
- **Site folding:** the subunit whose cluster is nearest the FMN is mapped onto reference subunit A. The dimer's two sites are symmetry-equivalent, so every pose is shown at one site. In all 171 MD medoids FldA sits at the cluster of MD chain C.
- **Fit atoms (default `cluster`):** CA 264–311 of the proximal subunit (the three Cys-ligand loops) plus the proximal cluster's Fe centroid. A fit on the TIM barrel (CA 1–259 of both subunits) is not usable:
  - The open and closed docking receptors already differ by 4.3 Å on it.
  - MD medoids differ from the docking receptor by 4–8 Å (TIM barrel) and 4–15 Å (C-terminal domain), and also from each other. This matches the project's `RMSD_IspG_*.xvg` (nhq_open rep1 reaches about 1.5 nm).
  - Even the cluster window fits MD medoids with an RMSD of 3–6 Å (column `fit_rmsd`). The grey IspG drawn is therefore a reference, not each medoid's own IspG.

## Counts
| Set | n | passed paper filter |
|---|---|---|
| ZDOCK open / closed | 10 / 10 | 7 / 0 |
| HDOCK open / closed | 100 / 100 | 6 / 14 |
| Chai-1 / Boltz-2 (cofolding) | 5 / 5 | excluded (conformation step) |
| MD nhq_open, reps 1/2/3 | 20/20/20 medoids (of 22/25/50 clusters) | together cover 99.9/99.8/90.0 % of 11,112 frames |
| MD nhq_closed | 20/20/11 (of 22/35/11) | 99.9/97.5/100 % |
| MD nsq_open | 20/20/20 (of 42/37/35) | 94.6/96.9/97.8 % |

The paper filter flags come from `Docking/docking_filter.csv`, matched to model ids by tool and HADDOCK3 interface score. The scores come from the four HADDOCK summary CSVs listed in the script.

## Data notes
- **ZDOCK/HDOCK chain naming:** chain A holds IspG subunit 1 (residues 1–372) and then FldA (residues 1–176, FMN as residue 177), with numbering that restarts. Chain B is IspG subunit 2. Clusters sit in chains C/D (closed: C/E, with CDI in D/K). The element columns are not standard.
- **Chai-1 / Boltz-2 chains:** A/B are IspG, C or G is FldA, and the cofactors are named `LIG`.
- **MD chains:** A is IspG, B is FldA, C is IspG, D is FMN. The cluster is residue 373 (FEO for nhq, FER for nsq).
- **Cluster-ligand Cys:** named C1O/C2O/C3O in the NHQ medoids and C1R/C2R/C3R in the NSQ medoids; both are treated as protein (CYS) and enter the cluster-site fit.
- **`docking_filter.csv`** (paper filter flags) gives, for every tool, the minimum distance from any FMN heavy atom to the cluster atom FE4.
- The paper's filter uses the atom named FE4 only (column `fmn_fe4_min`, used in Fig. S6b,c). `fmn_fe_min` is the distance to any Fe, 1–3 Å shorter.
- Cluster populations come from `cluster.log` for every trajectory. The medoid TITLE times were checked against the cluster middles.
