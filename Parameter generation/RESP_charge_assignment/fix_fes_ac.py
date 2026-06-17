#!/usr/bin/env python3
"""
Fixes the .ac file for Fe4S4 cluster:
  - Retypes DU atoms to s (bridging sulfur)
  - Retypes Fe atoms to Fe
  - Adds Fe-S bonds based on distance cutoff
  - Adds S(cys)-Fe bonds

Usage: python fix_fes_ac.py small.ac small_fixed.ac
"""

import sys
import math

def distance(a, b):
    return math.sqrt(sum((a[i]-b[i])**2 for i in range(3)))

def parse_ac(filename):
    atoms = []
    bonds = []
    header = []
    with open(filename) as f:
        for line in f:
            if line.startswith('ATOM'):
                parts = line.split()
                idx  = int(parts[1])
                name = parts[2]
                res  = parts[3]
                resn = int(parts[4])
                x, y, z = float(parts[5]), float(parts[6]), float(parts[7])
                chg  = float(parts[8])
                typ  = parts[9]
                atoms.append({'idx': idx, 'name': name, 'res': res,
                               'resn': resn, 'x': x, 'y': y, 'z': z,
                               'chg': chg, 'type': typ, 'line': line})
            elif line.startswith('BOND'):
                parts = line.split()
                bonds.append({'idx': int(parts[1]),
                              'a1': int(parts[2]),
                              'a2': int(parts[3]),
                              'type': parts[4],
                              'n1': parts[5],
                              'n2': parts[6],
                              'line': line})
            else:
                header.append(line)
    return header, atoms, bonds

def fix_and_write(in_file, out_file):
    header, atoms, bonds = parse_ac(in_file)

    # --- Fix atom types ---
    for a in atoms:
        if a['type'] == 'DU' and a['name'].startswith('S'):
            a['type'] = 's'
            print(f"  Retyped {a['name']} (idx {a['idx']}) DU -> s")
        if a['type'] == 'Fe':
            print(f"  Fe atom {a['name']} (idx {a['idx']}) kept as Fe")

    # --- Add Fe-S bonds by distance ---
    # Fe-S bonds typically 2.2-2.4 Å, use 2.6 Å cutoff to be safe
    FE_S_CUTOFF = 2.6

    fe_atoms = [a for a in atoms if a['type'] == 'Fe']
    s_atoms  = [a for a in atoms if a['type'] in ('s', 'S', 'ss', 'sh')
                or a['name'].startswith('S')]

    existing_bonds = {(min(b['a1'],b['a2']), max(b['a1'],b['a2'])) for b in bonds}
    new_bonds = []
    bond_idx = max(b['idx'] for b in bonds) + 1

    for fe in fe_atoms:
        for s in s_atoms:
            d = distance((fe['x'], fe['y'], fe['z']),
                         (s['x'],  s['y'],  s['z']))
            if d < FE_S_CUTOFF:
                key = (min(fe['idx'], s['idx']), max(fe['idx'], s['idx']))
                if key not in existing_bonds:
                    new_bonds.append({'idx': bond_idx,
                                      'a1': fe['idx'],
                                      'a2': s['idx'],
                                      'type': '8',
                                      'n1': fe['name'],
                                      'n2': s['name']})
                    existing_bonds.add(key)
                    print(f"  Added bond {fe['name']}({fe['idx']}) - "
                          f"{s['name']}({s['idx']})  d={d:.3f} Å")
                    bond_idx += 1

    # --- Write fixed .ac ---
    with open(out_file, 'w') as f:
        for line in header:
            f.write(line)
        for a in atoms:
            f.write(f"ATOM  {a['idx']:>6}  {a['name']:<4} {a['res']} "
                    f"{a['resn']:>5}    "
                    f"{a['x']:>8.3f}{a['y']:>8.3f}{a['z']:>8.3f}  "
                    f"{a['chg']:>10.6f}        {a['type']}\n")
        for b in bonds:
            f.write(f"BOND{b['idx']:>5}{b['a1']:>5}{b['a2']:>5}"
                    f"{b['type']:>5}  {b['n1']:>4} {b['n2']:>4}\n")
        for b in new_bonds:
            f.write(f"BOND{b['idx']:>5}{b['a1']:>5}{b['a2']:>5}"
                    f"{b['type']:>5}  {b['n1']:>4} {b['n2']:>4}\n")

    print(f"\nWrote fixed .ac to {out_file}")
    print(f"  Original bonds: {len(bonds)}")
    print(f"  New Fe-S bonds added: {len(new_bonds)}")
    print(f"  Total bonds: {len(bonds) + len(new_bonds)}")

if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: python fix_fes_ac.py input.ac output.ac")
        sys.exit(1)
    fix_and_write(sys.argv[1], sys.argv[2])