"""SKQD time step of study A's definition, dt = pi / (E_max - E_min) in the (N_a, N_b) sector, for large spaces:
E_min is the exact reference (reference.py), E_max the largest Ritz value of a plain Lanczos run (three vectors, no
reorthogonalisation; only the extreme Ritz value is used), stopped when it changes by less than --rtol relative.
Prints the estimate after every step; writes OUT.json.

Usage: python dt.py FCIDUMP REF OUT [--rtol 1e-5] [--max-steps 60]
"""

import argparse
import json
import time

import numpy as np
import scipy.linalg as la

from omq.conventions import read_molcas_fcidump

ap = argparse.ArgumentParser()
ap.add_argument("fcidump")
ap.add_argument("ref")
ap.add_argument("out")
ap.add_argument("--rtol", type=float, default=1e-5)
ap.add_argument("--max-steps", type=int, default=60)
args = ap.parse_args()

import ffsim  # noqa: E402

prob = read_molcas_fcidump(args.fcidump)
e_min = json.load(open(args.ref + ".json"))["energy"] - prob.ecore
lin = ffsim.linear_operator(ffsim.MolecularHamiltonian(prob.h1, prob.eri), prob.norb, prob.nelec_ab)
rng = np.random.default_rng(1)
v = rng.standard_normal(lin.shape[0])
v /= np.linalg.norm(v)
v_prev, beta = np.zeros_like(v), 0.0
alphas, betas, e_max, t0 = [], [], None, time.time()
for step in range(1, args.max_steps + 1):
    w = lin @ v - beta * v_prev
    alpha = float(np.dot(w, v))
    w -= alpha * v
    alphas.append(alpha)
    beta = float(np.linalg.norm(w))
    ritz = la.eigvalsh_tridiagonal(np.array(alphas), np.array(betas)) if betas else np.array(alphas)
    new = float(ritz[-1])
    print(json.dumps(dict(step=step, e_max=new, seconds=round(time.time() - t0, 1))), flush=True)
    if e_max is not None and abs(new - e_max) < args.rtol * abs(new):
        e_max = new
        break
    e_max = new
    betas.append(beta)
    v_prev, v = v, w / beta
dt = float(np.pi / (e_max - e_min))
out = dict(fcidump=args.fcidump, e_min=e_min, e_max=e_max, dt=dt, lanczos_steps=step, seconds=time.time() - t0)
json.dump(out, open(args.out + ".json", "w"), indent=1)
print(json.dumps(out), flush=True)
