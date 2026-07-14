#!/usr/bin/env python3
from pathlib import Path
from collections import Counter, defaultdict, deque
import re

# ---------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------

#STATES = ["nhq_open"]
#REPS = ["rep3"]
#STATES = ["nhq_open", "nhq_closed", "nsq_open"]
STATES = ["nsq_open"]
REPS = ["rep1", "rep2", "rep3"]

TEMPLATE_PDBS = {
    #"nhq_open": Path("nhq_open") / "nhq_open_dry.pdb",
    #"nhq_closed": Path("nhq_closed") / "nhq_closed_dry.pdb",
    "nsq_open": Path("nsq_open") / "nsq_open_dry.pdb", 
}

INPUT_PATTERN = re.compile(r"^Cluster_(\d+)_dry\.pdb$")

# ---------------------------------------------------------------------
# LOW-LEVEL PDB HELPERS
# ---------------------------------------------------------------------

def is_atom_line(line: str) -> bool:
    return line.startswith("ATOM") or line.startswith("HETATM")


def parse_atom_line(line: str) -> dict:
    line = line.rstrip("\n")
    if len(line) < 80:
        line = line.ljust(80)

    return {
        "record":   line[0:6],
        "serial":   line[6:11],
        "atomname": line[12:16],
        "altloc":   line[16:17],
        "resname":  line[17:20],
        "chain":    line[21:22],
        "resseq":   line[22:26],
        "icode":    line[26:27],
        "x":        line[30:38],
        "y":        line[38:46],
        "z":        line[46:54],
        "occ":      line[54:60],
        "bfac":     line[60:66],
        "tail":     line[66:80],
        "raw":      line,
    }


def replace_coordinates(template_line: str, source_atom: dict) -> str:
    """
    Keep template atom formatting/order/labels, replace coordinates and chain ID
    with those from the source atom. Chain ID lives at column 21 (0-indexed),
    inside the region [0:30] that would otherwise be copied verbatim from the
    template — which has no chain IDs.
    """
    line = template_line.rstrip("\n")
    if len(line) < 80:
        line = line.ljust(80)

    return (
        line[:21]
        + source_atom["chain"]   # column 21: chain ID
        + line[22:30]
        + source_atom["x"]
        + source_atom["y"]
        + source_atom["z"]
        + source_atom["occ"]
        + source_atom["bfac"]
        + line[66:]
    )

# ---------------------------------------------------------------------
# RESIDUE-BLOCK PARSING
# ---------------------------------------------------------------------

def read_residue_blocks(path: Path):
    """
    Read PDB into consecutive residue blocks.
    Each block stores:
      - residue signature for matching
      - atom list
    We deliberately do NOT rely on identical residue numbering between files.
    """
    blocks = []
    current_id = None
    current_atoms = []

    with path.open("r") as f:
        for line in f:
            if not is_atom_line(line):
                continue

            atom = parse_atom_line(line)
            residue_id = (
                atom["resname"].strip(),
                atom["chain"].strip(),
                atom["resseq"].strip(),
                atom["icode"].strip(),
            )

            if current_id is None:
                current_id = residue_id

            if residue_id != current_id:
                blocks.append(make_block(current_id, current_atoms))
                current_id = residue_id
                current_atoms = []

            current_atoms.append(atom)

    if current_atoms:
        blocks.append(make_block(current_id, current_atoms))

    return blocks


def make_block(residue_id, atoms):
    resname = atoms[0]["resname"].strip()
    atomnames = tuple(a["atomname"].strip() for a in atoms)

    # Signature used for matching across template and cluster.
    # This is independent of chain/residue numbering.
    signature = (resname, atomnames)

    return {
        "residue_id": residue_id,
        "signature": signature,
        "atoms": atoms,
    }


def compare_block_signatures(template_blocks, source_blocks, source_name="source"):
    t_counts = Counter(b["signature"] for b in template_blocks)
    s_counts = Counter(b["signature"] for b in source_blocks)

    if t_counts == s_counts:
        return True

    print(f"[ERROR] Residue-block signature mismatch between template and {source_name}.")

    only_t = t_counts - s_counts
    only_s = s_counts - t_counts

    if only_t:
        print("\nBlocks present more often in template:")
        for k, v in sorted(only_t.items()):
            resname, atomnames = k
            print(f"  {v}x {resname} ({len(atomnames)} atoms)")

    if only_s:
        print(f"\nBlocks present more often in {source_name}:")
        for k, v in sorted(only_s.items()):
            resname, atomnames = k
            print(f"  {v}x {resname} ({len(atomnames)} atoms)")

    return False

# ---------------------------------------------------------------------
# REORDERING
# ---------------------------------------------------------------------

def reorder_cluster_to_template(template_pdb: Path, cluster_pdb: Path, output_pdb: Path):
    template_blocks = read_residue_blocks(template_pdb)
    source_blocks = read_residue_blocks(cluster_pdb)

    n_template_atoms = sum(len(b["atoms"]) for b in template_blocks)
    n_source_atoms = sum(len(b["atoms"]) for b in source_blocks)

    print(f"[info] template blocks: {len(template_blocks)} | source blocks: {len(source_blocks)}")
    print(f"[info] template atoms:  {n_template_atoms} | source atoms:  {n_source_atoms}")

    if len(template_blocks) != len(source_blocks):
        raise ValueError(
            f"Residue-block count mismatch: template={len(template_blocks)}, source={len(source_blocks)}"
        )

    if n_template_atoms != n_source_atoms:
        raise ValueError(
            f"Atom count mismatch: template={n_template_atoms}, source={n_source_atoms}"
        )

    ok = compare_block_signatures(template_blocks, source_blocks, source_name=cluster_pdb.name)
    if not ok:
        raise ValueError("Template/source residue-block signatures do not match.")

    # Queue source blocks by signature in source order
    source_lookup = defaultdict(deque)
    for block in source_blocks:
        source_lookup[block["signature"]].append(block)

    # Build mapping: template block i -> first unused source block with same signature
    mapped_source_blocks = []
    for t_block in template_blocks:
        sig = t_block["signature"]
        if not source_lookup[sig]:
            raise ValueError(f"No source residue block left for signature {sig[0]} ({len(sig[1])} atoms)")
        mapped_source_blocks.append(source_lookup[sig].popleft())

    leftovers = sum(len(v) for v in source_lookup.values())
    if leftovers != 0:
        raise ValueError(f"{leftovers} unmatched source residue blocks remain after mapping.")

    # Flatten mapped source atoms in template block order
    source_atoms_in_template_order = []
    for t_block, s_block in zip(template_blocks, mapped_source_blocks):
        if len(t_block["atoms"]) != len(s_block["atoms"]):
            raise ValueError(
                f"Residue atom-count mismatch for block {t_block['signature'][0]}: "
                f"template={len(t_block['atoms'])}, source={len(s_block['atoms'])}"
            )

        # Atom names within the residue must match exactly
        t_names = [a["atomname"].strip() for a in t_block["atoms"]]
        s_names = [a["atomname"].strip() for a in s_block["atoms"]]
        if t_names != s_names:
            raise ValueError(
                f"Atom order mismatch within residue block {t_block['signature'][0]}"
            )

        source_atoms_in_template_order.extend(s_block["atoms"])

    # Now write output using template formatting/order and source coordinates
    atom_index = 0
    with template_pdb.open("r") as fin, output_pdb.open("w") as fout:
        for line in fin:
            if is_atom_line(line):
                s_atom = source_atoms_in_template_order[atom_index]
                fout.write(replace_coordinates(line, s_atom) + "\n")
                atom_index += 1
            else:
                fout.write(line)

    if atom_index != len(source_atoms_in_template_order):
        raise ValueError("Not all reordered source atoms were written.")

# ---------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------

def main():
    for state in STATES:
        template_pdb = TEMPLATE_PDBS[state]

        if not template_pdb.exists():
            print(f"[skip] Missing template for {state}: {template_pdb}")
            continue

        for rep in REPS:
            cluster_dir = Path(state) / rep / "raw_clusters" 
            if not cluster_dir.exists():
                print(f"[skip] Missing cluster directory: {cluster_dir}")
                continue

            out_dir = cluster_dir / "clean_clusters"
            out_dir.mkdir(exist_ok=True)

            cluster_files = sorted(cluster_dir.glob("Cluster_*_dry.pdb"))
            if not cluster_files:
                print(f"[skip] No matching stripped cluster files in {cluster_dir}")
                continue

            print(f"\n=== Processing {state} / {rep} ===")
            print(f"Template: {template_pdb}")

            for cluster_file in cluster_files:
                m = INPUT_PATTERN.match(cluster_file.name)
                if not m:
                    print(f"[skip] Unexpected filename format: {cluster_file.name}")
                    continue

                cluster_id = m.group(1).zfill(4)
                out_file = out_dir / f"Cluster{cluster_id}_dry.pdb"

                try:
                    reorder_cluster_to_template(template_pdb, cluster_file, out_file)
                    print(f"[ok] Wrote {out_file}")
                except Exception as e:
                    print(f"[ERROR] {cluster_file}: {e}")


if __name__ == "__main__":
    main()