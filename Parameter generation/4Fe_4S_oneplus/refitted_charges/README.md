# [4Fe–4S]+ charges refitted in the optimized broken-symmetry state

The Merz–Kollman single point used to fit the production +1 RESP charges
(`../ESP_generation/small_MK_rerun.log`) converged to a broken-symmetry solution 15.3 kcal/mol above the optimized
state. In that solution the majority spin sits on the other iron pair. The files in this folder contain charges
refitted to the electrostatic potential of the optimized state.

They are a drop-in replacement for the +1 files in `../../tleap_files/` (`FER_core.mol2`, `C1R/C2R/C3R.lib`). Only the
charges of the 14 fitted atoms differ: FE1–4, the sulfides S1–4, and CB and SG of C1R/C2R/C3R. Atom names, types,
coordinates, bonds and `FeS_oneplus.frcmod` are unchanged.

The production simulations used the original charges. Rescoring the post-transfer (NSQ) trajectories with the
refitted charges changes the FldA–IspG MM/GBSA binding free energy by −0.3 kcal/mol (−0.31, −0.25 and −0.23 kcal/mol
for replicates 1–3).

## How these files were made

1. `esp_from_fchk.py` recomputes the potential on the same MK grid with the density of the optimized state
   (`../MOL_small_opt.fchk`, E = −3519.228212 Ha). This writes `fes_reduced_lowBS.esp`:
   `python esp_from_fchk.py ../MOL_small_opt.fchk ../../RESP_charge_assignment/fes_reduced.esp ../MOL_small_fc_reoptimization.log fes_reduced_lowBS.esp`
   (requires PySCF).
2. The RESP fit and assembly from `../../RESP_charge_assignment/` (`resp1_FER.in`, `generate_mol2_files.py`) are
   rerun with only the ESP file replaced. The fit is a single-stage RESP with the same ff19SB backbone charges. The
   uniform correction to the 14 fitted atoms is −0.043021 e per atom (production: −0.035778). See `lowBS.out` and
   `FER_charge_assembly_lowBS.log`.
3. The same post-edits as in the production files are applied: CB typed CT, and the SG types follow the QM
   connectivity. The C1R SG binds FE2 and the C2R SG binds FE1.

## Charges (e): production → refitted

| Atom | Production | Refitted | Δ |
|---|---|---|---|
| FE1 | 0.3507 | 0.4382 | +0.087 |
| FE2 | 0.7300 | 0.6275 | −0.103 |
| FE3 | 0.4160 | 0.4207 | +0.005 |
| FE4 (no Cys) | 0.2841 | 0.1819 | −0.102 |
| S1 | −0.7112 | −0.6297 | +0.081 |
| S2 | −0.5376 | −0.5870 | −0.049 |
| S3 | −0.6651 | −0.6341 | +0.031 |
| S4 | −0.5813 | −0.5972 | −0.016 |
| C1R CB / SG (on FE2) | 0.0784 / −0.7572 | 0.1326 / −0.6522 | +0.054 / +0.105 |
| C2R CB / SG (on FE1) | 0.0107 / −0.5541 | 0.0423 / −0.6632 | +0.032 / −0.109 |
| C3R CB / SG (on FE3) | 0.0509 / −0.6755 | 0.0370 / −0.6778 | −0.014 / −0.002 |

The net charge of the cluster with its three cysteines is −2 in both sets.

## Use

Replace `FER_core.mol2` and `C1R/C2R/C3R.lib` in the tleap input of the +1 system (`Initialization/nsq_open/MOL_tleap.in`) and rebuild the
topology. Coordinates do not change, so existing trajectories can be rescored with the new topology
(`gmx mdrun -rerun`).
