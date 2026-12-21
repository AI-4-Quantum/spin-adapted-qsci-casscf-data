"""CAS(22e,16o) bases in the high-spin ROHF orbitals (raw.FciDmp from dump_rohf22.inp; active order: six bridging-S 3p,
then the ten Fe 3d of the CAS(10e,10o) of study_a_orbitals/fe2s2):
  can.FciDmp    [10 Fe 3d canonical as fe2s2_rohf.FciDmp (open-shell Fock eigenvectors), 6 S 3p as in the ROHF]
  split.FciDmp  [10 Fe 3d localized as fe2s2_rohf_loc.FciDmp (rohf_to_loc.npy, site A then B), 6 S 3p unchanged]
  U_split.npy   columns = split orbitals in the canonical orbitals (for --rotation / --state-rotation)
Check: with the S 3p frozen doubly occupied, the Fe 3d part reproduces the CAS(10e,10o) integrals of rohf_raw.FciDmp.
Usage: python make_bases.py"""
from pathlib import Path

import numpy as np

from omq.conventions import read_molcas_fcidump, write_fcidump
from omq.localize import rotate

H = Path(__file__).resolve().parent
A = H.parents[1] / "study_a_orbitals" / "fe2s2"
p = read_molcas_fcidump(str(H / "raw.FciDmp"))
assert p.norb == 16 and p.nelec == 22, (p.norb, p.nelec)
s, d = list(range(6)), list(range(6, 16))
# frozen-core check against the CAS(10,10)
h = p.h1[np.ix_(d, d)] + sum(2 * p.eri[np.ix_(d, d, [k], [k])][:, :, 0, 0] - p.eri[np.ix_(d, [k], [k], d)][:, 0, 0, :] for k in s)
q = read_molcas_fcidump(str(A / "rohf_raw.FciDmp"))
print("CAS(10,10) check: max |h1 diff|", np.abs(h - q.h1).max(), " max |eri diff|", np.abs(p.eri[np.ix_(d, d, d, d)] - q.eri).max())
J = np.einsum("pqrr->pq", q.eri)
K = np.einsum("prrq->pq", q.eri)
w, uc = np.linalg.eigh(q.h1 + J - 0.5 * K)
r = np.load(A / "rohf_to_loc.npy")
order = d + s
P = np.eye(16)[:, order]  # new orbital j = old orbital order[j]
Ucan = P @ np.block([[uc, np.zeros((10, 6))], [np.zeros((6, 10)), np.eye(6)]])
can = rotate(p, Ucan)
U = np.block([[r, np.zeros((10, 6))], [np.zeros((6, 10)), np.eye(6)]])
spl = rotate(can, U)
write_fcidump(str(H / "can.FciDmp"), can)
write_fcidump(str(H / "split.FciDmp"), spl)
np.save(H / "U_split.npy", U)
# compare the 3d blocks with the CAS(10,10) bases of Figs. 3-5 (frozen S 3p)
for name, prob, ref in (("canonical", can, "fe2s2_rohf.FciDmp"), ("localized", spl, "fe2s2_rohf_loc.FciDmp")):
    d2, s2 = list(range(10)), list(range(10, 16))
    hh = prob.h1[np.ix_(d2, d2)] + sum(2 * prob.eri[np.ix_(d2, d2, [k], [k])][:, :, 0, 0] - prob.eri[np.ix_(d2, [k], [k], d2)][:, 0, 0, :] for k in s2)
    rr = read_molcas_fcidump(str(A / ref))
    print(f"{name} 3d block vs {ref}: max |h1 diff| {np.abs(np.abs(hh) - np.abs(rr.h1)).max():.1e}")
print("written can.FciDmp, split.FciDmp, U_split.npy")
