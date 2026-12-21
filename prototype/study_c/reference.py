"""Exact reference for a study C system: the S = 0 ground state of the FCIDUMP's irrep with the same PySCF FCI as study A
(omq.solvers.pyscf_fci.spin_fci: direct_spin1_symm, spin penalty, residual and <S^2> checked). Writes the energy and
timing to OUT.json and the CI vector (PySCF/ffsim string order, shape (n_alpha strings, n_beta strings)) to OUT.npy, so
the scans read the reference and the exact-state samples instead of solving the full space again.

Usage: python reference.py FCIDUMP OUT   (OUT.json, OUT.npy; threads from OMP_NUM_THREADS)
"""

import json
import resource
import sys
import time

import numpy as np

from omq.conventions import read_molcas_fcidump
from omq.solvers.pyscf_fci import spin_fci

prob = read_molcas_fcidump(sys.argv[1])
t0 = time.time()
_, e, vecs = spin_fci(prob)
vec = np.asarray(vecs[0])
np.save(sys.argv[2] + ".npy", vec)
out = dict(fcidump=sys.argv[1], norb=prob.norb, nelec=list(prob.nelec_ab), irrep=prob.isym, energy=float(e[0]),
           n_determinants=int(vec.size), n_nonzero=int(np.count_nonzero(vec)), seconds=time.time() - t0,
           peak_rss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2)
json.dump(out, open(sys.argv[2] + ".json", "w"), indent=1)
print(json.dumps(out))
