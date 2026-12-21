#!/usr/bin/env python3
"""Bases for the fixed-orbital study from the high-spin ROHF orbitals of [Fe2S2(SCH3)4]2-, CAS(10e,10o).

Input: a FCIDUMP in the ROHF active orbitals (any rotation among them; they are all singly occupied). Output, all in
fe2s2/ (C1 labels):
  fe2s2_rohf.FciDmp      canonical basis: eigenvectors of the Fock matrix of the ten singly occupied orbitals,
                         F = h + sum_r [(pq|rr) - 1/2 (pr|qr)] (the open shells of the high-spin determinant)
  fe2s2_rohf_loc.FciDmp  Edmiston-Ruedenberg localised and ordered site by site (omq.localize), as the localised basis
                         of the paper
  rohf_to_loc.npy        U: column j = localised orbital j in the canonical orbitals (as fe2s2_no_to_loc_rotation.npy)
Reports: exact singlet energies (must agree in both bases and with the input), the local determinant (alpha on site A,
beta on site B) and its energy, and the weights of the local determinant and of the single CSF of the two S = 5/2 sites
in the exact singlet.

Usage: python prepare_rohf.py fe2s2/rohf.FciDmp
"""

import sys
from pathlib import Path

import numpy as np
from pyscf import fci
from pyscf.fci import cistring, spin_op

from omq.conventions import read_molcas_fcidump, write_fcidump
from omq.localize import rotate, site_localized_orbitals

HERE = Path(__file__).resolve().parent


def exact(p):
    n, ne = p.norb, p.nelec_ab
    e, c = fci.direct_spin1.FCI().kernel(p.h1, p.eri, n, ne, tol=1e-12, max_cycle=2000, max_space=40)
    return e + p.ecore, c


def main():
    src = Path(sys.argv[1])
    p0 = read_molcas_fcidump(str(src))
    n = p0.norb
    J = np.einsum("pqrr->pq", p0.eri)
    K = np.einsum("prrq->pq", p0.eri)
    f = p0.h1 + J - 0.5 * K
    w, u_c = np.linalg.eigh(f)
    print("open-shell Fock eigenvalues (Eh):", np.round(w, 4))
    pc = rotate(p0, u_c)
    write_fcidump(str(HERE / "fe2s2" / "fe2s2_rohf.FciDmp"), pc)
    u_l, sites = site_localized_orbitals(p0, 2)
    print("sites (localised-orbital indices before ordering):", sites)
    pl = rotate(p0, u_l)
    write_fcidump(str(HERE / "fe2s2" / "fe2s2_rohf_loc.FciDmp"), pl)
    r = u_c.T @ u_l  # localised orbitals (columns) in the canonical orbitals
    np.save(HERE / "fe2s2" / "rohf_to_loc.npy", r)
    print("rotation orthogonality:", np.abs(r.T @ r - np.eye(n)).max())
    ec, _ = exact(pc)
    el, c = exact(pl)
    print(f"exact singlet energy: canonical {ec:.6f}, localised {el:.6f}, difference {abs(ec - el):.1e}")
    na = cistring.num_strings(n, 5)
    a, b = (1 << 5) - 1, ((1 << 5) - 1) << 5
    loc = np.zeros((na, na))
    loc[cistring.str2addr(n, 5, a), cistring.str2addr(n, 5, b)] = 1.0
    csf = loc.copy()
    for s in range(1, 6):
        csf = (spin_op.contract_ss(csf, n, (5, 5)) - s * (s + 1) * csf) / (0 - s * (s + 1))
    csf /= np.linalg.norm(csf)
    for lab, v in (("local determinant", loc), ("CSF |5/2,5/2;0>", csf)):
        print(f"{lab}: weight in the exact singlet {abs(np.vdot(c, v))**2:.4f}")


if __name__ == "__main__":
    main()
