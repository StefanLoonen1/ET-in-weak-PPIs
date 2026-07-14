#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Optional


REP_RE = re.compile(r"^rep(\d+)$", re.IGNORECASE)
CLUSTER_RE = re.compile(r"^pathways_cluster(\d+)$", re.IGNORECASE)


def parse_decay_rates_first_column(path: Path) -> list[float]:
    """
    Parse only the first column of each non-empty line in pathways1.out.
    Assumes the first column is the decay rate.
    """
    vals: list[float] = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s[0] in ("#", ";", "@"):
                continue

            first = s.split()[0]
            try:
                vals.append(float(first))
            except (ValueError, IndexError):
                continue
    return vals


def find_replicate_index(parts: tuple[str, ...]) -> Optional[int]:
    for i, p in enumerate(parts):
        if REP_RE.match(p):
            return i
    return None


def infer_metadata_from_dry_clusters(dry_dir: Path) -> tuple[Optional[str], Optional[str], Optional[str]]:
    """
    Example path:
    .../nhq_open/rep3/Clusters/dry_clusters

    Returns:
    condition = nhq_open
    state = open
    replicate = rep3
    """
    parts = dry_dir.parts
    rep_idx = find_replicate_index(parts)
    if rep_idx is None:
        return None, None, None

    replicate = parts[rep_idx]

    if rep_idx - 1 < 0:
        return None, None, None

    condition = parts[rep_idx - 1]
    cl = condition.lower()

    if cl.endswith("_open"):
        state = "open"
    elif cl.endswith("_closed"):
        state = "closed"
    else:
        state = None

    return condition, state, replicate


def rep_sort_key(rep: str) -> int:
    m = REP_RE.match(rep)
    return int(m.group(1)) if m else 999999


def main() -> int:
    ap = argparse.ArgumentParser(
        description=(
            "Search dry_clusters/pathways_cluster*/pathways1.out under a root directory, "
            "take the highest decay rate from the first column of each pathways1.out, "
            "and write one row per cluster to CSV."
        )
    )
    ap.add_argument("--root", required=True, help="Root directory, e.g. Outputs/pathways_scripts")
    ap.add_argument("--out", default="decay_rates_v3.csv", help="Output CSV file")
    ap.add_argument("--verbose", action="store_true", help="Print debug messages")
    args = ap.parse_args()

    root = Path(args.root).expanduser().resolve()
    out_csv = Path(args.out).expanduser().resolve()

    if not root.exists():
        raise SystemExit(f"ERROR: root does not exist: {root}")

    rows: list[dict] = []
    n_dry_dirs = 0
    n_cluster_dirs = 0
    n_missing_out = 0
    n_bad_meta = 0
    n_no_vals = 0

    for dry_dir in root.rglob("clean_clusters"):
        if not dry_dir.is_dir():
            continue

        n_dry_dirs += 1

        condition, state, replicate = infer_metadata_from_dry_clusters(dry_dir)
        if condition is None or state is None or replicate is None:
            n_bad_meta += 1
            if args.verbose:
                print(f"[skip] could not infer metadata from dry_clusters path: {dry_dir}")
            continue

        for cluster_dir in sorted(dry_dir.glob("pathways_cluster*")):
            if not cluster_dir.is_dir():
                continue

            m = CLUSTER_RE.match(cluster_dir.name)
            if not m:
                continue

            n_cluster_dirs += 1
            cluster_id = int(m.group(1))

            out_file = cluster_dir / "pathways1.out"
            if not out_file.exists():
                n_missing_out += 1
                if args.verbose:
                    print(f"[skip] missing pathways1.out: {out_file}")
                continue

            vals = parse_decay_rates_first_column(out_file)
            if not vals:
                n_no_vals += 1
                if args.verbose:
                    print(f"[skip] no decay rates parsed from first column: {out_file}")
                continue

            # Highest value = closest to zero, e.g. 5.8e-08 is higher than 3.2e-08
            best_decay_rate = max(vals)

            rows.append(
                {
                    "condition": condition,
                    "state": state,
                    "replicate": replicate,
                    "cluster_id": cluster_id,
                    "decay_rate": f"{best_decay_rate:.6e}",
                }
            )

    rows.sort(
        key=lambda r: (
            r["condition"],
            r["state"],
            rep_sort_key(r["replicate"]),
            r["cluster_id"],
        )
    )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "condition",
                "state",
                "replicate",
                "cluster_id",
                "decay_rate",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Found {n_dry_dirs} dry_clusters directories.")
    print(f"Found {n_cluster_dirs} pathways_cluster* directories.")
    print(f"Wrote {len(rows)} rows to: {out_csv}")

    if n_missing_out:
        print(f"Skipped {n_missing_out} cluster folders without pathways1.out")
    if n_bad_meta:
        print(f"Skipped {n_bad_meta} dry_clusters folders due to missing metadata")
    if n_no_vals:
        print(f"Skipped {n_no_vals} pathways1.out files due to no decay rates in the first column")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())