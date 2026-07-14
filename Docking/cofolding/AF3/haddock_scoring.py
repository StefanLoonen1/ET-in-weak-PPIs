#!/usr/bin/env python3
from __future__ import annotations

import argparse
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

from haddock.gear.yaml2cfg import read_from_yaml_config
from haddock.libs.libworkflow import WorkflowManager
from haddock.libs.libio import working_directory
from haddock.gear.haddockmodel import HaddockModel
from haddock.modules.scoring.emscoring import DEFAULT_CONFIG


# ----------------------------
# PDB helpers
# ----------------------------
def recname(line: str) -> str:
    return line[0:6].strip() if len(line) >= 6 else line.strip()

def get_chain_id(line: str) -> str:
    return line[21] if len(line) >= 22 else ""

def get_resname(line: str) -> str:
    return line[17:20].strip() if len(line) >= 20 else ""

def read_lines(p: Path) -> List[str]:
    return p.read_text(errors="replace").splitlines(True)

def write_lines(p: Path, lines: List[str]) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("".join(lines))

def flatten_models(lines: List[str]) -> List[str]:
    out = []
    for ln in lines:
        if recname(ln) in ("MODEL", "ENDMDL"):
            continue
        out.append(ln)
    return out

def normalize_ter_end(lines: List[str]) -> List[str]:
    """Ensure a single END; keep TER records but avoid duplicates."""
    out: List[str] = []
    prev_ter = False
    for ln in lines:
        r = recname(ln)
        if r == "END":
            continue
        if r == "TER":
            if prev_ter:
                continue
            prev_ter = True
            out.append("TER\n")
            continue
        prev_ter = False
        out.append(ln)
    if not out or recname(out[-1]) != "END":
        out.append("END\n")
    return out

def filter_records(
    lines: List[str],
    strip_conect: bool,
    drop_all_hetatm: bool,
    drop_fmn: bool,
) -> List[str]:
    """Keep only ATOM/HETATM/TER/END; optionally drop all HETATM and/or FMN; optionally strip CONECT."""
    out: List[str] = []
    for ln in lines:
        r = recname(ln)

        if strip_conect and r == "CONECT":
            continue

        if r in ("TER", "END"):
            out.append(ln)
            continue

        if r == "ATOM":
            if drop_fmn and get_resname(ln) == "FMN":
                continue
            out.append(ln)
            continue

        if r == "HETATM":
            if drop_fmn and get_resname(ln) == "FMN":
                continue
            if drop_all_hetatm:
                continue
            out.append(ln)
            continue

        # drop all other records (HEADER/REMARK/etc.)
    return out

def summarize_chains(lines: List[str]) -> Dict[str, int]:
    """Count atoms per chain for ATOM/HETATM lines."""
    counts: Dict[str, int] = {}
    for ln in lines:
        if recname(ln) in ("ATOM", "HETATM"):
            ch = get_chain_id(ln) or "?"
            counts[ch] = counts.get(ch, 0) + 1
    return counts


# ----------------------------
# HADDOCK per-model run
# ----------------------------
def find_scored_pdbs(em_out: Path) -> List[Path]:
    return sorted([p for p in em_out.rglob("*.pdb")])

def run_haddock3_single(
    pdb_path: Path,
    run_dir: Path,
    ncores: Optional[int],
) -> Tuple[Optional[Path], Optional[Dict[str, Any]], Optional[str], Optional[Path]]:
    """
    Returns: (scored_pdb, ems_params, error, em_out_dir)
    """
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)

    try:
        ems = read_from_yaml_config(DEFAULT_CONFIG)
        ems["per_interface_scoring"] = True
        if ncores is not None:
            ems["ncores"] = int(ncores)

        workflow_params = {"topoaa": {"molecules": [pdb_path]}, "emscoring": ems}

        with working_directory(run_dir):
            wf = WorkflowManager(workflow_params=workflow_params, start=0, run_dir=run_dir)
            wf.run()

        em_out = run_dir / "1_emscoring"
        if not em_out.exists():
            return None, None, f"Missing emscoring output dir: {em_out}", None

        scored = find_scored_pdbs(em_out)
        if not scored:
            return None, None, f"No scored PDB produced under: {em_out}", em_out

        return scored[0], ems, None, em_out

    except Exception as e:
        return None, None, f"{type(e).__name__}: {e}", None

def compute_classic_score(scored_pdb: Path, ems_params: Dict[str, Any]) -> Optional[float]:
    hm = HaddockModel(scored_pdb)
    try:
        return float(
            hm.calc_haddock_score(
                w_vdw=float(ems_params.get("w_vdw", 1.0)),
                w_elec=float(ems_params.get("w_elec", 1.0)),
                w_desolv=float(ems_params.get("w_desolv", 1.0)),
                w_air=float(ems_params.get("w_air", 1.0)),
                w_bsa=float(ems_params.get("w_bsa", 1.0)),
            )
        )
    except Exception:
        return None


# ----------------------------
# Interface TSV reading
# ----------------------------
def _try_read_score(tsv: Path) -> Optional[float]:
    if not tsv.exists():
        return None
    try:
        df = pd.read_csv(tsv, sep="\t")
    except Exception:
        return None
    if df.empty or "score" not in df.columns:
        return None
    try:
        return float(df["score"].iloc[0])
    except Exception:
        return None

def read_score_from_pair_tsv(em_out: Path, pair: str) -> Optional[float]:
    """
    HADDOCK emscoring commonly writes:
      emscoring_A_C.tsv
    but sometimes different separators are used.
    We try a small set of plausible filenames.
    """
    pair = pair.replace(",", "_")
    candidates = [
        em_out / f"emscoring_{pair}.tsv",           # emscoring_A_C.tsv
        em_out / f"emscoring_{pair.replace('_','')}.tsv",  # emscoring_AC.tsv
        em_out / f"{pair}.tsv",                     # A_C.tsv (rare)
    ]
    for c in candidates:
        val = _try_read_score(c)
        if val is not None:
            return val
    return None


# ----------------------------
# Main
# ----------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb-dir", required=True, help="Directory containing PDB files to score.")
    ap.add_argument("--out", required=True, help="Output directory.")
    ap.add_argument("--ncores", type=int, default=None)

    ap.add_argument("--strip-conect", action="store_true")
    ap.add_argument("--drop-fmn", action="store_true")
    ap.add_argument("--drop-all-hetatm", action="store_true", help="Recommended for HADDOCK screening (protein-only).")

    ap.add_argument("--expect-chains", default="A,B,C",
                    help="Comma-separated expected chains (default A,B,C). Used for warning only.")
    args = ap.parse_args()

    pdb_dir = Path(args.pdb_dir).expanduser().resolve()
    out_dir = Path(args.out).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    pdb_paths = sorted(pdb_dir.glob("*.pdb"))
    if not pdb_paths:
        raise SystemExit(f"[ERROR] No .pdb files found under: {pdb_dir}")

    rewritten_dir = out_dir / "rewritten_pdbs"
    runs_dir = out_dir / "haddock3_runs"
    if rewritten_dir.exists():
        shutil.rmtree(rewritten_dir)
    if runs_dir.exists():
        shutil.rmtree(runs_dir)
    rewritten_dir.mkdir(parents=True, exist_ok=True)
    runs_dir.mkdir(parents=True, exist_ok=True)

    expected = {c.strip() for c in args.expect_chains.split(",") if c.strip()}

    rows: List[Dict[str, Any]] = []
    print(f"[INFO] Scoring {len(pdb_paths)} PDBs from: {pdb_dir}")
    print("[INFO] Interface TSVs expected: emscoring_A_C.tsv and emscoring_B_C.tsv (or close variants).")

    for i, pdb_in in enumerate(pdb_paths, start=1):
        # Default row template (prevents missing columns)
        row: Dict[str, Any] = dict(
            input_pdb=pdb_in.name,
            rewritten_pdb="",
            scored_pdb="",
            classic_haddock_score=None,
            interface_A_C_score=None,
            interface_B_C_score=None,
            interface_sum_AC_BC=None,
            chain_atom_counts="",
            status="",
        )

        try:
            lines = read_lines(pdb_in)
            lines = flatten_models(lines)
            lines = filter_records(
                lines,
                strip_conect=bool(args.strip_conect),
                drop_all_hetatm=bool(args.drop_all_hetatm),
                drop_fmn=bool(args.drop_fmn),
            )
            lines = normalize_ter_end(lines)

            counts = summarize_chains(lines)
            row["chain_atom_counts"] = ",".join([f"{k}:{v}" for k, v in sorted(counts.items())])

            # Warn if unexpected chains present (does not fail)
            present = set(counts.keys())
            missing = expected - present
            extra = present - expected
            if missing:
                print(f"[WARN] {pdb_in.name}: missing expected chain(s): {sorted(missing)}")
            if extra:
                print(f"[WARN] {pdb_in.name}: extra chain(s) present: {sorted(extra)}")

            rewritten_path = rewritten_dir / pdb_in.name
            write_lines(rewritten_path, lines)
            row["rewritten_pdb"] = str(rewritten_path)

            n_atoms = sum(1 for ln in lines if recname(ln) in ("ATOM", "HETATM"))
            if n_atoms == 0:
                row["status"] = "FAIL: rewritten has 0 atoms"
                rows.append(row)
                print(f"[FAIL] ({i}/{len(pdb_paths)}) {pdb_in.name}: {row['status']}")
                continue

            run_dir = runs_dir / pdb_in.stem
            scored_pdb, ems_params, err, em_out = run_haddock3_single(rewritten_path, run_dir, ncores=args.ncores)

            if err or scored_pdb is None or ems_params is None or em_out is None:
                row["status"] = f"FAIL: {err or 'unknown'}"
                rows.append(row)
                print(f"[FAIL] ({i}/{len(pdb_paths)}) {pdb_in.name}: {row['status']}")
                continue

            row["scored_pdb"] = str(scored_pdb)
            row["classic_haddock_score"] = compute_classic_score(scored_pdb, ems_params)

            ac = read_score_from_pair_tsv(em_out, "A_C")
            bc = read_score_from_pair_tsv(em_out, "B_C")
            row["interface_A_C_score"] = ac
            row["interface_B_C_score"] = bc
            row["interface_sum_AC_BC"] = (ac + bc) if (ac is not None and bc is not None) else None

            if row["interface_sum_AC_BC"] is None:
                row["status"] = f"MISSING_TSV_SCORE: AC={'OK' if ac is not None else 'NA'} BC={'OK' if bc is not None else 'NA'}"
            else:
                row["status"] = "OK"

            rows.append(row)
            print(f"[INFO] ({i}/{len(pdb_paths)}) {pdb_in.name}: {row['status']}")

        except Exception as e:
            row["status"] = f"FAIL: {type(e).__name__}: {e}"
            rows.append(row)
            print(f"[FAIL] ({i}/{len(pdb_paths)}) {pdb_in.name}: {row['status']}")

    out_csv = out_dir / "summary.csv"
    out_df = pd.DataFrame(rows)

    # Robust sort: primary = interface_sum, fallback = classic
    out_df["_sum"] = pd.to_numeric(out_df["interface_sum_AC_BC"], errors="coerce")
    out_df["_classic"] = pd.to_numeric(out_df["classic_haddock_score"], errors="coerce")
    out_df["_rank"] = out_df["_sum"].fillna(out_df["_classic"])
    out_df = out_df.sort_values("_rank", ascending=True, na_position="last").drop(columns=["_sum", "_classic", "_rank"])

    out_df.to_csv(out_csv, index=False)
    print(f"[DONE] Summary written: {out_csv}")
    print(f"[DONE] Rewritten PDBs: {rewritten_dir}")
    print(f"[DONE] Per-model HADDOCK runs: {runs_dir}")

    # Helpful final hint if nothing succeeded
    if (pd.to_numeric(out_df["interface_sum_AC_BC"], errors="coerce").notna().sum() == 0):
        print("[HINT] No models produced AC+BC interface scores. Check per-model run logs under haddock3_runs/<model>/")
        print("       Common next step: inspect 0_topoaa logs for topology failures or residue naming issues.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
