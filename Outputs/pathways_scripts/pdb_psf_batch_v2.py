#!/usr/bin/env python3
import os
import re
import sys
import subprocess

SCRIPT = "pdb_psf.py"

SYSTEMS = {
    #"nhq_open": os.path.join("nhq_open", "nhq_open_dry.prmtop"),
    #"nhq_closed": os.path.join("nhq_closed", "nhq_closed_dry.prmtop"),
    "nsq_open": os.path.join("nsq_open", "nsq_open_dry.prmtop"),
}

REPS = [1, 2, 3]

# Input files in dry_clusters are named like:
# cluster1_dry.pdb
# cluster10_dry.pdb
INPUT_PATTERN = re.compile(r"^Cluster(\d+)_dry\.pdb$")


def main():
    success = 0
    failed = 0
    skipped = 0

    for system, topology in SYSTEMS.items():
        print(f"\n=== {system} ===")

        if not os.path.isfile(topology):
            print(f"[ERROR] Missing topology: {topology}")
            continue

        for rep in REPS:
            cluster_dir = os.path.join(system, f"rep{rep}", "raw_clusters", "clean_clusters")

            if not os.path.isdir(cluster_dir):
                print(f"[skip] Missing folder: {cluster_dir}")
                skipped += 1
                continue

            pdb_files = sorted(
                f for f in os.listdir(cluster_dir)
                if INPUT_PATTERN.match(f)
            )

            if not pdb_files:
                print(f"[skip] No matching cluster*_dry.pdb files in: {cluster_dir}")
                skipped += 1
                continue

            print(f"\n[INFO] {system} rep{rep}")

            for pdb_name in pdb_files:
                match = INPUT_PATTERN.match(pdb_name)
                if not match:
                    print(f"[skip] Unexpected filename: {pdb_name}")
                    skipped += 1
                    continue

                cluster_num = int(match.group(1))

                pdb = os.path.join(cluster_dir, pdb_name)
                psf = os.path.join(cluster_dir, f"cluster{cluster_num}.psf")

                cmd = [
                    sys.executable,
                    SCRIPT,
                    "-p", pdb,
                    "-t", topology,
                    "-o", psf,
                ]

                print(f"[RUN] cluster {cluster_num}: {pdb_name}")

                result = subprocess.run(cmd)

                if result.returncode == 0:
                    print(f"[OK] {psf}")
                    success += 1
                else:
                    print(f"[FAIL] {pdb}")
                    failed += 1

    print(f"\nDone. Success: {success} | Failed: {failed} | Skipped: {skipped}")


if __name__ == "__main__":
    main()