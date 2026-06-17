from __future__ import annotations

import csv
import json
import os
import sys
import time
from pathlib import Path
from typing import List, Optional, Sequence, Tuple, Dict, Any

# MODELLER
try:
    from modeller import Environ, log, alignment as m_alignment, model as m_model
    from modeller.scripts import complete_pdb
    from modeller.automodel import automodel, refine, autosched, assess
except Exception as e:
    print("ERROR: MODELLER not available. Install MODELLER and set your license key.", file=sys.stderr)
    raise

# MDAnalysis (used for RMSD + also inside compute_rmsd)
try:
    import MDAnalysis as mda  # noqa: F401
except Exception as e:
    print("ERROR: MDAnalysis not available. Please install MDAnalysis.", file=sys.stderr)
    raise


def md_level_to_refine(label: str):
    if label == "none":
        return None
    if label == "fast":
        return refine.fast
    if label == "slow":
        return refine.slow
    raise ValueError(f"Unknown md_level: {label}")


def ensure_dir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


def write_csv_header(out_csv: Path) -> None:
    if not out_csv.exists():
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        with out_csv.open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow([
                "timestamp",
                "param_id",
                "replicate",
                "gap_open", "gap_extend",
                "feature_weights",
                "improve_alignment",
                "md_level",
                "max_var_iters",
                "deviation",
                "target_code",
                "model_path",
                "dope_score",
                "rmsd_refA",
                "rmsd_refB",
            ])


def detect_fasta_code(fasta_path: str) -> str:
    with open(fasta_path, "r") as fh:
        for line in fh:
            if line.startswith(">"):
                return line[1:].strip().split()[0]
    raise ValueError(f"No FASTA header line ('>') found in {fasta_path}")


def parse_templates(templates: Sequence[str], workdir: Path) -> Tuple[List[Tuple[Path, str]], List[str]]:
    """
    Parse CLI templates specified as:
      CODE:PATH_TO_PDB  (preferred)
      CODE              (expects workdir/CODE.pdb already exists)

    Returns:
      templates: [(pdb_path, code), ...]
      knowns_codes: [code, ...]
    """
    out_templates: List[Tuple[Path, str]] = []
    knowns_codes: List[str] = []

    for t in templates:
        if ":" in t:
            code, path = t.split(":", 1)
        else:
            code, path = t, None

        knowns_codes.append(code)

        if path:
            src = Path(path).resolve()
            if not src.exists():
                raise FileNotFoundError(f"Template PDB not found: {src}")
            dst = workdir / f"{code}.pdb"
            if not dst.exists():
                try:
                    os.symlink(src, dst)
                except Exception:
                    import shutil
                    shutil.copyfile(src, dst)
            out_templates.append((dst, code))
        else:
            out_templates.append((workdir / f"{code}.pdb", code))

    return out_templates, knowns_codes


def build_base_pir(env, query_fasta: Path, target_code: str, templates: Sequence[Tuple[Path, str]], out_pir: Path) -> Path:
    """
    Build a base multiple alignment PIR with 1–2 templates (structures) + target sequence.
    Uses align2d() for broad MODELLER compatibility.
    `templates` is a list of tuples: (pdb_path: Path, code: str)
    """
    log.none()
    aln = m_alignment(env)

    # Append structure templates
    for tpath, tcode in templates:
        m = m_model(env, file=str(tpath))
        aln.append_model(m, atom_files=str(tpath), align_codes=tcode)

    # Append target sequence from FASTA (rename to target_code)
    detected = detect_fasta_code(str(query_fasta))
    aln.append(file=str(query_fasta), alignment_format="FASTA", align_codes=detected)
    aln[-1].code = target_code

    # Align target to structures
    aln.align2d()

    out_pir.parent.mkdir(parents=True, exist_ok=True)
    aln.write(file=str(out_pir), alignment_format="PIR")
    return out_pir


def refine_alignment(env, base_pir: Path, gap_open: int, gap_extend: int, feature_weights) -> Path:
    """
    Try SALIGN refinement; fall back to align2d() upon failure.
    Returns a PIR path (base or refined).
    """
    try:
        import modeller.salign as salign

        aln = m_alignment(env)
        aln.append(file=str(base_pir), alignment_format="PIR")

        # pairwise pre-alignment
        salign.salign(
            aln,
            gap_penalties_1d=(gap_open, gap_extend),
            alignment_type="PAIRWISE",
            feature_weights=feature_weights,
            similarity_flag=True,
            nsegm=1,
        )

        # progressive multiple alignment
        salign.salign(
            aln,
            gap_penalties_1d=(gap_open, gap_extend),
            alignment_type="TREE",
            feature_weights=feature_weights,
        )

        out = base_pir.with_suffix(".refined.pir")
        aln.write(file=str(out), alignment_format="PIR")
        return out

    except Exception:
        # conservative fallback
        try:
            aln = m_alignment(env)
            aln.append(file=str(base_pir), alignment_format="PIR")
            aln.align2d()
            out = base_pir.with_suffix(".refined.pir")
            aln.write(file=str(out), alignment_format="PIR")
            return out
        except Exception:
            # last resort: return the base PIR
            return base_pir


def compute_rmsd(model_pdb: Path, ref_pdb: Path, selection: str = "protein and name CA") -> float:
    """
    Best-fit RMSD (Å) using sequence-based mapping of CA residues only.
    Requires Biopython. No other fallbacks are attempted.
    """
    import numpy as np  # noqa: F401
    import MDAnalysis as mda
    from MDAnalysis.analysis.rms import rmsd as mda_rmsd
    from Bio import pairwise2
    from Bio.Data.IUPACData import protein_letters_3to1

    # Load structures
    u_model = mda.Universe(str(model_pdb))
    u_ref = mda.Universe(str(ref_pdb))

    # Select atoms
    ag_m = u_model.select_atoms(selection)
    ag_r = u_ref.select_atoms(selection)
    if len(ag_m) == 0 or len(ag_r) == 0:
        raise ValueError(f"Selection '{selection}' returned zero atoms in model or reference.")

    # Map 3-letter to 1-letter (add common non-standards)
    AA3_TO_1 = {k.upper(): v for k, v in protein_letters_3to1.items()}
    AA3_TO_1.update({
        "MSE": "M",  # selenomethionine
        "SEC": "U",  # selenocysteine
        "PYL": "O",  # pyrrolysine
        "CSO": "C", "SEP": "S", "TPO": "T", "PTR": "Y",  # common PTMs -> base residue
    })

    def residues_with_ca(ag):
        out = []
        for res in ag.residues:
            ca = res.atoms.select_atoms("name CA")
            if len(ca) == 1:
                resname = res.resname.upper()
                out.append((ca.indices[0], AA3_TO_1.get(resname, "X")))
        return out

    res_m = residues_with_ca(ag_m)
    res_r = residues_with_ca(ag_r)
    if not res_m or not res_r:
        raise ValueError("No CA residues found to map for sequence-based RMSD.")

    seq_m = "".join(aa for _, aa in res_m)
    seq_r = "".join(aa for _, aa in res_r)

    # Global alignment (identity scoring)
    ali = pairwise2.align.globalxx(seq_m, seq_r, one_alignment_only=True)[0]
    ali_m, ali_r, score, start, end = ali

    # Build 1:1 CA index mapping from ungapped positions
    idx_m = idx_r = 0
    map_m = []
    map_r = []
    for a, b in zip(ali_m, ali_r):
        if a != "-" and b != "-":
            map_m.append(res_m[idx_m][0])
            map_r.append(res_r[idx_r][0])
        if a != "-":
            idx_m += 1
        if b != "-":
            idx_r += 1

    if len(map_m) == 0 or len(map_m) != len(map_r):
        raise ValueError("Sequence-based mapping failed to find a 1:1 CA correspondence.")

    X = ag_m.universe.atoms[map_m].positions.astype(float)
    Y = ag_r.universe.atoms[map_r].positions.astype(float)

    # Best-fit RMSD with centering + superposition
    return float(mda_rmsd(X, Y, center=True, superposition=True))


def build_models(
    workdir: Path,
    target_code: str,
    alignment_file: Path,
    knowns_codes: Sequence[str],
    md_label: str,
    max_var_iters: int,
    deviation: int,
    nmodels: int,
) -> List[Dict[str, Any]]:
    """
    Build nmodels models in one call (MODELLER randomizes each model internally).
    Returns a list of dicts: [{'path': Path, 'dope': float, 'name': str}, ...]
    """
    ensure_dir(workdir)
    log.none()

    env = Environ()
    env.io.atom_files_directory = [str(workdir), ".", "./", str(Path(alignment_file).parent)]

    class MyModel(automodel):
        pass

    mdl_outdir = workdir
    ensure_dir(mdl_outdir)

    a = MyModel(
        env,
        alnfile=str(alignment_file),
        knowns=list(knowns_codes),
        sequence=target_code,
        assess_methods=(assess.DOPE,),
    )

    # Randomization/optimization controls
    a.library_schedule = autosched.slow
    a.max_var_iterations = max_var_iters
    a.deviation = deviation
    a.md_level = md_level_to_refine(md_label)
    a.starting_model = 1
    a.ending_model = nmodels

    old = os.getcwd()
    os.chdir(mdl_outdir)
    try:
        a.make()

        if not a.outputs:
            raise RuntimeError("MODELLER produced no outputs; check logs above.")

        results: List[Dict[str, Any]] = []
        for out in a.outputs:
            name = out.get("name")  # e.g., QRY1.B99990001

            p_candidate = Path(f"{name}.pdb") if name else None
            if p_candidate and p_candidate.exists():
                model_path = (mdl_outdir / p_candidate).resolve()
            else:
                pdbs = sorted(Path(".").glob("*.B*.pdb")) or sorted(Path(".").glob("*.pdb"))
                if not pdbs:
                    raise RuntimeError(f"Could not find a PDB output for {name or '(unknown)'}")
                model_path = (mdl_outdir / pdbs[-1]).resolve()

            dope = out.get("DOPE score")
            if dope is None:
                dope = out.get("DOPE")
            if dope is None:
                try:
                    mdl = complete_pdb(env, str(model_path))
                    dope = float(mdl.assess_dope()) if hasattr(mdl, "assess_dope") else float("nan")
                except Exception:
                    dope = float("nan")

            results.append({"path": model_path, "dope": float(dope), "name": name or model_path.name})

        return results
    finally:
        os.chdir(old)


def append_result_row(
    out_csv: Path,
    *,
    param_id: str,
    replicate: int,
    gap_open: int,
    gap_extend: int,
    feature_weights: Sequence[float],
    improve_alignment: bool,
    md_level: str,
    max_var_iters: int,
    deviation: int,
    target_code: str,
    model_path: Path,
    dope_score: float,
    rmsd_refA: float,
    rmsd_refB: float,
) -> None:
    with out_csv.open("a", newline="") as fh:
        csv.writer(fh).writerow([
            time.strftime("%Y-%m-%d %H:%M:%S"),
            param_id,
            replicate,
            gap_open,
            gap_extend,
            json.dumps(tuple(feature_weights)),
            int(improve_alignment),
            md_level,
            max_var_iters,
            deviation,
            target_code,
            str(model_path),
            dope_score,
            rmsd_refA,
            rmsd_refB,
        ])
