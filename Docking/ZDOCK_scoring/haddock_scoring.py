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
    """Drop MODEL/ENDMDL records (some generators wrap a single model)."""
    out: List[str] = []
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


def detect_ligand_like_hetatm_chains(lines: List[str]) -> List[str]:
    """Heuristic: chains that only contain HETATM records (often ligands/cofactors)"""
    seen_atom: Dict[str, bool] = {}
    seen_het: Dict[str, bool] = {}
    for ln in lines:
        r = recname(ln)
        if r not in ("ATOM", "HETATM"):
            continue
        ch = get_chain_id(ln) or "?"
        if r == "ATOM":
            seen_atom[ch] = True
        else:
            seen_het[ch] = True
    ligand_like = []
    for ch in sorted(set(seen_atom) | set(seen_het)):
        if seen_het.get(ch, False) and not seen_atom.get(ch, False):
            ligand_like.append(ch)
    return ligand_like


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

        # topoaa takes a list of PDBs (molecules). Here we score the complex as provided in one file.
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


def read_score_from_pair_tsv(em_out: Path, chain1: str, chain2: str) -> Optional[float]:
    """
    HADDOCK emscoring commonly writes:
      emscoring_A_C.tsv
    but sometimes different separators are used (AC / A-C).
    Also, depending on internal ordering, either A_C or C_A may be present.
    """
    c1 = chain1.strip()
    c2 = chain2.strip()
    pairs = [(c1, c2), (c2, c1)]  # try both directions
    seps = ["_", "", "-"]
    for a, b in pairs:
        for sep in seps:
            pair = f"{a}{sep}{b}"
            candidates = [
                em_out / f"emscoring_{pair}.tsv",
                em_out / f"{pair}.tsv",  # rare
            ]
            for c in candidates:
                val = _try_read_score(c)
                if val is not None:
                    return val
    return None


def protein_segments_from_lines(lines: List[str]) -> List[int]:
    """Return an ordered list of segment IDs for protein segments.

    A 'protein segment' is a contiguous block of ATOM records terminated by a TER.
    This matters for PDBs where multiple chains share the same chain ID (e.g., two 'A' chains).
    We use segment indices (0,1,2,...) rather than chain letters to keep them distinct.
    """
    seg_ids: List[int] = []
    seg = -1
    in_atom_block = False
    for ln in lines:
        rn = recname(ln)
        if rn == "ATOM":
            if not in_atom_block:
                seg += 1
                seg_ids.append(seg)
                in_atom_block = True
        elif rn == "TER":
            # close current block if we were in one
            in_atom_block = False
    return seg_ids


def remap_protein_segments(lines: List[str], target_chain_ids: List[str]) -> List[str]:
    """Remap protein segments (ATOM blocks) to target chain IDs, in order of appearance.

    Only ATOM and the matching TER line are remapped. HETATM-only chains are left unchanged
    (and may already be removed if protein-only scoring is enabled).
    """
    # segment assignment
    seg = -1
    in_atom_block = False
    current_chain = None
    out: List[str] = []
    for ln in lines:
        rn = recname(ln)
        if rn == "ATOM":
            if not in_atom_block:
                seg += 1
                in_atom_block = True
                # choose mapped chain id if provided, else keep original
                if seg < len(target_chain_ids):
                    current_chain = target_chain_ids[seg]
                else:
                    current_chain = ln[21]
            if current_chain is not None:
                ln = ln[:21] + str(current_chain)[0] + ln[22:]
            out.append(ln)
        elif rn == "TER":
            # remap TER chain to match current protein segment if we're closing one
            if in_atom_block and current_chain is not None and len(ln) >= 22:
                ln = ln[:21] + str(current_chain)[0] + ln[22:]
            out.append(ln)
            in_atom_block = False
        else:
            out.append(ln)
    return out
# ----------------------------
# Main
# ----------------------------
def main() -> int:
    ap = argparse.ArgumentParser(
        description=(
            "Run HADDOCK3 topoaa + emscoring on a directory of PDB models and extract "
            "classic and per-interface scores."
        )
    )
    ap.add_argument("--pdb-dir", required=True, help="Directory containing PDB files to score.")
    ap.add_argument("--out", required=True, help="Output directory.")
    ap.add_argument("--ncores", type=int, default=None)

    ap.add_argument(
        "--include-nonprot",
        action="store_true",
        help="Also include '*_nonprot.pdb' files when scanning --pdb-dir (default: excluded).",
    )
    ap.add_argument("--strip-conect", action="store_true")
    ap.add_argument("--drop-fmn", action="store_true")
    ap.add_argument(
        "--drop-all-hetatm",
        action="store_true",
        help="Drop all HETATM records before scoring (protein-only).",
    )
    ap.add_argument(
        "--auto-drop-hetatm-only-chains",
        action="store_true",
        help=(
            "If the input contains chains made exclusively of HETATM records (common for ligand/cofactor chains), "
            "force protein-only scoring by dropping all HETATM records."
        ),
    )

    ap.add_argument(
        "--force-protein-chain-ids",
        default="A,B,C",
        help=(
            "Force remapping of protein segments (contiguous ATOM blocks) to these chain IDs, in order. "
            "This fixes cases where multiple proteins share the same chain ID (e.g., FldA also labeled 'A'). "
            "Default: A,B,C (IspG=A,B; FldA=C)."
        ),
    )

    # New: let the user specify which interfaces matter
    ap.add_argument(
        "--ispg-chains", default="A,B",
        help="Comma-separated chain IDs for IspG (e.g., 'A,B').",
    )
    ap.add_argument(
        "--flda-chain", default="C",
        help="Chain ID for FldA (e.g., 'C' or 'G').",
    )

    args = ap.parse_args()

    # Normalize chain arguments early so they are always defined
    ispg_chains = [c.strip() for c in str(args.ispg_chains).split(',') if c.strip()]
    flda_chain = str(args.flda_chain).strip()


    pdb_dir = Path(args.pdb_dir).expanduser().resolve()
    out_dir = Path(args.out).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    pdb_paths = sorted(pdb_dir.glob("*.pdb"))
    if not pdb_paths:
        raise SystemExit(f"[ERROR] No .pdb files found under: {pdb_dir}")

    # Auto-detect sensible default interface chains if the defaults do not match the PDBs.
    # This is especially useful for AF3/CHAI-like outputs where the two protein chains are A and B
    # and the accompanying *_nonprot.pdb contains only cofactors/ligands.
    try:
        test_lines = read_lines(pdb_paths[0])
        test_lines = flatten_models(test_lines)
        chain_stats = chain_record_stats(test_lines)
        protein_chains = [ch for ch, st in chain_stats.items() if st.get("atom", 0) > 0]
    except Exception:
        protein_chains = []

    
    if protein_chains:
        # If the user kept the defaults (A,B and C) but 'C' doesn't exist as a protein chain,
        # fall back to the two most prominent protein chains.
        using_default_flda = (str(args.flda_chain).strip() == "C")
        missing_flda = (flda_chain not in protein_chains)
        if using_default_flda and missing_flda and len(protein_chains) >= 2:
            # pick top two by ATOM count
            protein_chains_sorted = sorted(
                protein_chains,
                key=lambda ch: chain_stats.get(ch, {}).get("atom", 0),
                reverse=True,
            )
            ispg_chains = [protein_chains_sorted[0]]
            flda_chain = protein_chains_sorted[1]

        # If any requested IspG chains are absent as protein chains, also fall back.
        if any(ch not in protein_chains for ch in ispg_chains) and len(protein_chains) >= 2:
            protein_chains_sorted = sorted(
                protein_chains,
                key=lambda ch: chain_stats.get(ch, {}).get("atom", 0),
                reverse=True,
            )
            ispg_chains = [protein_chains_sorted[0]]
            if flda_chain not in protein_chains_sorted[1:]:
                flda_chain = protein_chains_sorted[1]
    if not ispg_chains:
        raise SystemExit("[ERROR] --ispg-chains must contain at least one chain ID.")
    if not flda_chain:
        raise SystemExit("[ERROR] --flda-chain must be a single chain ID (e.g., 'C').")

    rewritten_dir = out_dir / "rewritten_pdbs"
    runs_dir = out_dir / "haddock3_runs"
    if rewritten_dir.exists():
        shutil.rmtree(rewritten_dir)
    if runs_dir.exists():
        shutil.rmtree(runs_dir)
    rewritten_dir.mkdir(parents=True, exist_ok=True)
    runs_dir.mkdir(parents=True, exist_ok=True)

    rows: List[Dict[str, Any]] = []
    print(f"[INFO] Scoring {len(pdb_paths)} PDBs from: {pdb_dir}")
    print(f"[INFO] Target interfaces: {','.join(ispg_chains)} vs {flda_chain}")

    for i, pdb_in in enumerate(pdb_paths, start=1):
        # Default row template (prevents missing columns)
        row: Dict[str, Any] = dict(
            input_pdb=pdb_in.name,
            rewritten_pdb="",
            scored_pdb="",
            classic_haddock_score=None,
            chain_atom_counts="",
            status="",
        )
        # One column per requested interface + a summed column
        for ch in ispg_chains:
            row[f"interface_{ch}_{flda_chain}_score"] = None
        row["interface_sum_ispg_flda"] = None

        try:
            lines = read_lines(pdb_in)
            lines = flatten_models(lines)

            # Optional heuristic: if the model contains HETATM-only chains (often ligands/cofactors),
            # enforce protein-only scoring unless the user explicitly requested otherwise.
            if args.auto_drop_hetatm_only_chains:
                het_only = detect_ligand_like_hetatm_chains(lines)
                if het_only and not args.drop_all_hetatm:
                    print(
                        f"[INFO] {pdb_in.name}: detected HETATM-only chain(s) {het_only} -> enabling --drop-all-hetatm"
                    )
                    drop_all_hetatm = True
                else:
                    drop_all_hetatm = bool(args.drop_all_hetatm)
            else:
                drop_all_hetatm = bool(args.drop_all_hetatm)

            lines = filter_records(
                lines,
                strip_conect=bool(args.strip_conect),
                drop_all_hetatm=drop_all_hetatm,
                drop_fmn=bool(args.drop_fmn),
            )
            lines = normalize_ter_end(lines)

            counts = summarize_chains(lines)
            row["chain_atom_counts"] = ",".join([f"{k}:{v}" for k, v in sorted(counts.items())])

            # Warn if requested chains are missing (does not fail)
            present = set(counts.keys())
            expected = set(ispg_chains + [flda_chain])
            missing = expected - present
            if missing:
                print(f"[WARN] {pdb_in.name}: missing requested chain(s): {sorted(missing)}")

            rewritten_path = rewritten_dir / pdb_in.name
            # Force protein segment chain IDs (fixes duplicate chain letters across proteins)
            target_ids = [c.strip() for c in str(args.force_protein_chain_ids).split(',') if c.strip()]
            if target_ids:
                lines = remap_protein_segments(lines, target_ids)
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

            # Read per-interface TSVs for requested pairs and compute sum
            scores: List[float] = []
            missing_pairs: List[str] = []
            for ch in ispg_chains:
                val = read_score_from_pair_tsv(em_out, ch, flda_chain)
                row[f"interface_{ch}_{flda_chain}_score"] = val
                if val is None:
                    missing_pairs.append(f"{ch}-{flda_chain}")
                else:
                    scores.append(float(val))

            row["interface_sum_ispg_flda"] = sum(scores) if len(scores) == len(ispg_chains) else None

            if row["interface_sum_ispg_flda"] is None:
                row["status"] = "MISSING_TSV_SCORE: " + ",".join(missing_pairs) if missing_pairs else "MISSING_TSV_SCORE"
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
    out_df["_sum"] = pd.to_numeric(out_df["interface_sum_ispg_flda"], errors="coerce")
    out_df["_classic"] = pd.to_numeric(out_df["classic_haddock_score"], errors="coerce")
    out_df["_rank"] = out_df["_sum"].fillna(out_df["_classic"])
    out_df = out_df.sort_values("_rank", ascending=True, na_position="last").drop(columns=["_sum", "_classic", "_rank"])

    out_df.to_csv(out_csv, index=False)
    print(f"[DONE] Summary written: {out_csv}")
    print(f"[DONE] Rewritten PDBs: {rewritten_dir}")
    print(f"[DONE] Per-model HADDOCK runs: {runs_dir}")

    # Helpful final hint if nothing succeeded
    if (pd.to_numeric(out_df.get("interface_sum_ispg_flda", pd.Series([])), errors="coerce").notna().sum() == 0):
        print("[HINT] No models produced the requested interface TSV scores.")
        print("       Inspect per-model logs under haddock3_runs/<model>/ (especially 0_topoaa/ and 1_emscoring/).")
        print("       If your models contain ligand/cofactor chains, try: --auto-drop-hetatm-only-chains")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())