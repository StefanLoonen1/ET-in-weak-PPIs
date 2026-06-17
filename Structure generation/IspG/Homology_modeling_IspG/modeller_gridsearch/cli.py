from __future__ import annotations

import argparse
import sys
from pathlib import Path

from modeller import Environ  # comes from MODELLER

from .params import REPEATS_DEFAULT, DEFAULT_SELECTION, iter_grid
from .helpers import (
    ensure_dir,
    write_csv_header,
    parse_templates,
    build_base_pir,
    refine_alignment,
    build_models,
    compute_rmsd,
    append_result_row,
)


def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Integrated MODELLER grid search (build base PIR once, optional SALIGN refinement)."
    )
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--target_code", required=True)
    ap.add_argument("--query_fasta", required=True, help="Target sequence (FASTA).")
    ap.add_argument("--templates", required=True, nargs="+", help="CODE:PATH_TO_PDB (1–2 templates).")
    ap.add_argument("--refA", required=True)
    ap.add_argument("--refB", required=True)
    ap.add_argument("--repeats", type=int, default=REPEATS_DEFAULT)
    ap.add_argument("--selection", default=DEFAULT_SELECTION)
    ap.add_argument(
        "--no_refine_alignment",
        action="store_true",
        help="Use the base PIR for all grid points (ignore IMPROVE_ALIGNMENT_GRID).",
    )
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_argparser().parse_args(argv)

    workdir = Path(args.workdir).resolve()
    ensure_dir(workdir)

    out_csv = workdir / "results.csv"
    write_csv_header(out_csv)

    # Parse + stage templates into workdir (MODELLER-friendly)
    templates, knowns_codes = parse_templates(args.templates, workdir=workdir)

    # Build base PIR once
    env = Environ()
    base_pir = workdir / "base_alignment.pir"
    build_base_pir(env, Path(args.query_fasta), args.target_code, templates, base_pir)

    # Iterate grid
    param_combos = list(iter_grid())
    total_models = len(param_combos) * int(args.repeats)
    done_models = 0

    for gp in param_combos:
        improve_align = gp.improve_alignment and (not args.no_refine_alignment)

        pid = gp.to_param_id()
        param_dir = workdir / pid
        ensure_dir(param_dir)

        # Choose alignment (base or refined)
        aln_use = base_pir
        if improve_align:
            try:
                env2 = Environ()
                aln_use = refine_alignment(env2, base_pir, gp.gap_open, gp.gap_extend, gp.feature_weights)
            except Exception as e:
                print(f"[WARN] SALIGN refinement failed for {pid}: {e}. Using base PIR.", file=sys.stderr, flush=True)
                aln_use = base_pir

        try:
            # Build all replicates in one call
            model_infos = build_models(
                workdir=param_dir,
                target_code=args.target_code,
                alignment_file=aln_use,
                knowns_codes=knowns_codes,
                md_label=gp.md_level,
                max_var_iters=gp.max_var_iters,
                deviation=gp.deviation,
                nmodels=int(args.repeats),
            )

            # Process each model (replicate index = order returned by a.outputs)
            for rep_idx, info in enumerate(model_infos, start=1):
                print(f"[{done_models+1:>4}/{total_models}] {pid} rep {rep_idx}", flush=True)

                model_path = info["path"]
                dope = info["dope"]

                rmsA = compute_rmsd(model_path, Path(args.refA), selection=args.selection)
                rmsB = compute_rmsd(model_path, Path(args.refB), selection=args.selection)

                append_result_row(
                    out_csv,
                    param_id=pid,
                    replicate=rep_idx,
                    gap_open=gp.gap_open,
                    gap_extend=gp.gap_extend,
                    feature_weights=gp.feature_weights,
                    improve_alignment=improve_align,
                    md_level=gp.md_level,
                    max_var_iters=gp.max_var_iters,
                    deviation=gp.deviation,
                    target_code=args.target_code,
                    model_path=model_path,
                    dope_score=dope,
                    rmsd_refA=rmsA,
                    rmsd_refB=rmsB,
                )

                print(f"[OK] {pid} rep {rep_idx}: DOPE={dope:.2f} RMSD_A={rmsA:.3f} RMSD_B={rmsB:.3f}", flush=True)
                done_models += 1

        except Exception as e:
            print(f"[FAIL] {pid}: {e}", file=sys.stderr, flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
