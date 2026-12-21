"""Bridging-S 3p orbitals among the doubly occupied high-spin ROHF orbitals of [Fe2S2(SCH3)4]2- (study_a_orbitals/fe2s2/
rohf.rasscf.h5, C1): Mulliken population of every orbital on the 3p functions of the two bridging S atoms (S bonded to both
Fe; ANO-RCC-MB: second contracted p shell) and on the Fe d functions; the six largest among the doubly occupied orbitals.
Usage: python select_s3p_rohf.py [H5] -> select_s3p_rohf.txt (printed)"""
import sys
import h5py
import numpy as np

f = h5py.File(sys.argv[1] if len(sys.argv) > 1 else "../../study_a_orbitals/fe2s2/rohf.rasscf.h5", "r")
nb = int(f.attrs["NBAS"][0])
C = np.array(f["MO_VECTORS"]).reshape(nb, nb).T  # columns = MOs
S = np.array(f["AO_OVERLAP_MATRIX"]).reshape(nb, nb)
ids = np.array(f["BASIS_FUNCTION_IDS"])  # center (1-based), shell n within l, l, m
lab = [x.decode().strip() for x in f["CENTER_LABELS"]]
xyz = np.array(f["CENTER_COORDINATES"]) * 0.529177210903
occ = np.array(f["MO_OCCUPATIONS"])
ene = np.array(f["MO_ENERGIES"])
typ = [x.decode() for x in f["MO_TYPEINDICES"]]
fe = [i for i, s in enumerate(lab) if s.upper().startswith("FE")]
br = [i for i, s in enumerate(lab) if s.upper().startswith("S") and all(np.linalg.norm(xyz[i] - xyz[j]) < 2.6 for j in fe)]
print("Fe centres", [lab[i] for i in fe], "bridging S", [lab[i] for i in br])
s3p = [k for k, (c, n, l, m) in enumerate(ids) if c - 1 in br and l == 1 and n == 2]
fed = [k for k, (c, n, l, m) in enumerate(ids) if c - 1 in fe and l == 2]
print(f"{len(s3p)} bridging-S 3p and {len(fed)} Fe d functions")
pop = C * (S @ C)
ps, pd = pop[s3p].sum(0), pop[fed].sum(0)
order = np.argsort(-ps)
print(f"{'MO':>4} {'type':>4} {'occ':>5} {'energy':>9} {'S 3p':>6} {'Fe d':>6}")
for i in order[:14]:
    print(f"{i + 1:4d} {typ[i]:>4} {occ[i]:5.2f} {ene[i]:9.4f} {ps[i]:6.3f} {pd[i]:6.3f}")
dbl = [i for i in order if occ[i] > 1.99]
pick = sorted(dbl[:6])
print("six largest among the doubly occupied (1-based):", [i + 1 for i in pick], f"summed S 3p population {ps[pick].sum():.2f}",
      "| next:", f"{ps[dbl[6]]:.3f}")
print("active (singly occupied) orbitals (1-based):", [i + 1 for i in range(nb) if abs(occ[i] - 1) < 0.01])
