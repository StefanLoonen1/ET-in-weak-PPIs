"""Recompute the MK grid potential of fes_reduced.esp from the density of the optimised (lowest) BS state.

usage: python esp_from_fchk.py MOL_small_opt.fchk fes_reduced.esp ref_mulliken.log out.esp
"""
import re, sys
import numpy as np
from pyscf import gto, df

fchk, esp_in, ref_log, esp_out = sys.argv[1:5]


def read_fchk(path):
    data, lines, i = {}, [l.rstrip() for l in open(path).read().split('\n')], 0
    while i < len(lines):
        m = re.match(r'^(\S.{0,40}?)\s+([IRC])\s+N=\s*(\d+)', lines[i])
        if m:
            key, typ, n = m.group(1).strip(), m.group(2), int(m.group(3))
            vals, i = [], i + 1
            if typ == 'C':  # 5 entries of 12 characters per line
                i += -(-n // 5)
                continue
            while len(vals) < n and i < len(lines):
                vals += lines[i].split(); i += 1
            if typ != 'C':
                data[key] = np.array(vals[:n], dtype=int if typ == 'I' else float)
            continue
        m = re.match(r'^(\S.{0,40}?)\s+([IR])\s+(\S+)$', lines[i])
        if m:
            data[m.group(1).strip()] = float(m.group(3))
        i += 1
    return data


F = read_fchk(fchk)
Z = F['Atomic numbers']
Zeff = F['Nuclear charges']
R = F['Current cartesian coordinates'].reshape(-1, 3)  # bohr
stypes, nprim, s2a = F['Shell types'], F['Number of primitives per shell'], F['Shell to atom map'] - 1
exps, coef = F['Primitive exponents'], F['Contraction coefficients']
spcoef = F.get('P(S=P) Contraction coefficients', np.zeros_like(coef))
print('shell types present:', sorted(set(stypes.tolist())), ' total energy', F['Total Energy'])
assert not any(t in (2, 3) for t in stypes), 'cartesian d/f not handled'

# per-atom basis in PySCF format, and the Gaussian -> PySCF AO permutation
sym = {1: 'H', 6: 'C', 16: 'S', 26: 'Fe'}
labels = [f'{sym[z]}{k + 1}' for k, z in enumerate(Z)]
basis = {lab: [] for lab in labels}
g_shells = []  # (atom, l, nfunc) in Gaussian order
p = 0
for t, n, a in zip(stypes, nprim, s2a):
    e, c, cp = exps[p:p + n], coef[p:p + n], spcoef[p:p + n]
    p += n
    if t == -1:  # SP shell -> s and p
        basis[labels[a]].append([0] + [[x, y] for x, y in zip(e, c)])
        basis[labels[a]].append([1] + [[x, y] for x, y in zip(e, cp)])
        g_shells.append((a, -1))
    else:
        l = abs(t)
        basis[labels[a]].append([l] + [[x, y] for x, y in zip(e, c)])
        g_shells.append((a, l))

mol = gto.M(atom=[(lab, R[k]) for k, lab in enumerate(labels)], unit='Bohr', basis=basis,
            ecp={lab: 'lanl2dz' for lab in labels if lab.startswith('Fe')},
            charge=int(F['Charge']), spin=int(F['Multiplicity']) - 1, cart=False, verbose=0)

# Gaussian AO order per shell: s; p x,y,z; SP = s,x,y,z; pure d: d0,d+1,d-1,d+2,d-2 (PySCF: d-2,d-1,d0,d+1,d+2).
# PySCF may re-sort shells within an atom, so match every PySCF shell to a Gaussian shell by (atom, l, exponents).
gsh, off, p = [], 0, 0
for t, n, a in zip(stypes, nprim, s2a):
    e = exps[p:p + n]
    p += n
    if t == -1:
        gsh.append([a, 0, e, [off]])
        gsh.append([a, 1, e, [off + 1, off + 2, off + 3]])
        off += 4
    elif t == -2:
        gsh.append([a, 2, e, [off + 4, off + 2, off, off + 1, off + 3]])
        off += 5
    else:
        nf = 2 * t + 1
        gsh.append([a, t, e, list(range(off, off + nf))])
        off += nf
perm, used = [], set()
for b in range(mol.nbas):
    a, l, e = mol.bas_atom(b), mol.bas_angular(b), mol.bas_exp(b)
    k = next(k for k, g in enumerate(gsh) if k not in used and g[0] == a and g[1] == l
             and len(g[2]) == len(e) and np.allclose(g[2], e))
    used.add(k)
    perm += gsh[k][3]
perm = np.array(perm)
nao = mol.nao_nr()
assert nao == len(perm) == off, (nao, len(perm), off)


def tri2full(v):
    n = int((np.sqrt(8 * len(v) + 1) - 1) / 2)
    M = np.zeros((n, n))
    M[np.tril_indices(n)] = v
    return M + M.T - np.diag(np.diag(M))


P = tri2full(F['Total SCF Density'])[np.ix_(perm, perm)]
Ps = tri2full(F['Spin SCF Density'])[np.ix_(perm, perm)]

# --- validation: Mulliken charges / spins against the Gaussian log of the same state
S = mol.intor('int1e_ovlp')
ao_atom = np.zeros(nao, dtype=int)
for a, (_, _, p0, p1) in enumerate(mol.aoslice_by_atom()):
    ao_atom[p0:p1] = a
q = Zeff - np.bincount(ao_atom, weights=np.einsum('ij,ji->i', P, S))
sp = np.bincount(ao_atom, weights=np.einsum('ij,ji->i', Ps, S))
txt = open(ref_log, errors='ignore').read().split('Mulliken charges and spin densities:')[-1].split('\n')[2:2 + len(Z)]
qref = np.array([float(l.split()[2]) for l in txt])
sref = np.array([float(l.split()[3]) for l in txt])
print(f'electrons from density: {np.trace(P @ S):.4f} (fchk {F["Number of electrons"]:.0f})')
print(f'Mulliken check vs Gaussian: max |dq| {np.abs(q - qref).max():.4f}, max |dspin| {np.abs(sp - sref).max():.4f}')

# --- ESP on the original grid
L = open(esp_in).read().split('\n')
nat, npt = int(L[0][:5]), int(L[0][5:10])
atoms_esp = np.array([[float(x) for x in l.split()] for l in L[1:1 + nat]])
pts = np.array([[float(x) for x in l.split()] for l in L[1 + nat:1 + nat + npt]])
V_old, xyz_esp = pts[:, 0], pts[:, 1:]
# the ESP job is in Gaussian's standard orientation, the fchk in the input frame: rigid (Kabsch) fit esp -> fchk
ca, cb = atoms_esp.mean(0), R.mean(0)
U, _, Wt = np.linalg.svd((atoms_esp - ca).T @ (R - cb))
D = np.diag([1, 1, np.sign(np.linalg.det(U @ Wt))])
rot = U @ D @ Wt
fit = (atoms_esp - ca) @ rot + cb
print(f'geometry check after rigid fit: RMSD {np.sqrt(((fit - R) ** 2).sum(1).mean()):.2e} bohr, '
      f'max {np.abs(fit - R).max():.2e} bohr')
xyz = (xyz_esp - ca) @ rot + cb
V = np.zeros(npt)
for s0 in range(0, npt, 400):
    chunk = xyz[s0:s0 + 400]
    fm = gto.fakemol_for_charges(chunk)
    V[s0:s0 + 400] = -np.einsum('ijp,ij->p', df.incore.aux_e2(mol, fm), P)
V += (Zeff[None, :] / np.linalg.norm(xyz[:, None, :] - R[None], axis=2)).sum(1)
d = V - V_old
print(f'ESP new vs old state: RMS diff {np.sqrt((d ** 2).mean()):.5f} a.u., max {np.abs(d).max():.5f}, '
      f'RMS of V {np.sqrt((V_old ** 2).mean()):.5f}')
with open(esp_out, 'w') as fh:
    fh.write(L[0] + '\n')
    fh.write('\n'.join(L[1:1 + nat]) + '\n')
    for v, (x, y, z) in zip(V, xyz_esp):  # keep the original (standard-orientation) frame of the .esp file
        fh.write(f'{v:16.7E}{x:16.7E}{y:16.7E}{z:16.7E}\n')
print('wrote', esp_out)
