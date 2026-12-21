"""SKQD Krylov states for a study C system, one state per file and resumable: OUTDIR/k00.npy, k01.npy, ... with
|psi_k> = U^k |psi_0>, U = second-order Trotter of the double-factorised H (ffsim, as SKQDSampler with
evolution="trotter", trotter_order=1, one step per dt) or exp(-i H dt) (--evolution exact). A run that stops can be
started again and continues from the last complete file. OUTDIR/info.json records dt, the reference and the time per
step. scan_c.py --skqd-states OUTDIR samples these states (shots split evenly, as SKQDSampler.sample).

Usage: python krylov_c.py FCIDUMP OUTDIR --dt DT [--krylov-dim 16] [--reference rhf|OCC] [--rotation U.npy]
       [--evolution trotter|exact]
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from omq import sqd
from omq.conventions import read_molcas_fcidump

ap = argparse.ArgumentParser()
ap.add_argument("fcidump")
ap.add_argument("outdir")
ap.add_argument("--dt", type=float, required=True)
ap.add_argument("--krylov-dim", type=int, default=16)
ap.add_argument("--reference", default="rhf")
ap.add_argument("--rotation", default=None)
ap.add_argument("--evolution", default="trotter", choices=["trotter", "exact"])
args = ap.parse_args()

import ffsim  # noqa: E402
import scipy.sparse.linalg as sla  # noqa: E402

prob = read_molcas_fcidump(args.fcidump)
n, nelec = prob.norb, prob.nelec_ab
out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)
info_file = out / "info.json"
info = json.load(open(info_file)) if info_file.exists() else dict(
    fcidump=args.fcidump, dt=args.dt, krylov_dim=args.krylov_dim, reference=args.reference, rotation=args.rotation,
    evolution=args.evolution, trotter_order=1, trotter_steps=1, step_seconds=[])
for key in ("dt", "reference", "rotation", "evolution"):
    if info[key] != getattr(args, key):
        raise SystemExit(f"{out} was started with {key} = {info[key]!r}, not {getattr(args, key)!r}")
info["krylov_dim"] = args.krylov_dim

done = sorted(int(p.stem[1:]) for p in out.glob("k[0-9][0-9].npy"))
if done:
    k0 = done[-1]
    vec = np.load(out / f"k{k0:02d}.npy")
else:
    k0 = 0
    if args.rotation:
        occ = [c == "1" for c in args.reference]
        vec = ffsim.slater_determinant(n, (tuple(np.flatnonzero(occ[:n])), tuple(np.flatnonzero(occ[n:]))),
                                       orbital_rotation=np.load(args.rotation))
    else:
        ref = args.reference if args.reference in ("rhf", "uhf") else [c == "1" for c in args.reference]
        vec = sqd.SKQDSampler(reference=ref).reference_states(prob)[0]
    vec = np.asarray(vec, dtype=complex)
    np.save(out / "k00.npy", vec)
ham = ffsim.MolecularHamiltonian(prob.h1, prob.eri)
if args.evolution == "trotter":
    df = ffsim.DoubleFactorizedHamiltonian.from_molecular_hamiltonian(ham)
    info["df_terms"] = len(df.diag_coulomb_mats)
    step = lambda v: ffsim.simulate_trotter_double_factorized(v, df, args.dt, norb=n, nelec=nelec, n_steps=1,  # noqa: E731
                                                               order=1)
else:
    lin = ffsim.linear_operator(ham, n, nelec)
    step = lambda v: sla.expm_multiply(-1j * args.dt * lin, v, traceA=0.0)  # noqa: E731
json.dump(info, open(info_file, "w"), indent=1)
for k in range(k0 + 1, args.krylov_dim):
    t0 = time.time()
    vec = step(vec)
    np.save(out / f"k{k:02d}.tmp.npy", vec)
    (out / f"k{k:02d}.tmp.npy").rename(out / f"k{k:02d}.npy")  # complete files only
    info["step_seconds"].append(time.time() - t0)
    json.dump(info, open(info_file, "w"), indent=1)
    print(json.dumps(dict(k=k, seconds=round(time.time() - t0, 1), norm=float(np.linalg.norm(vec)))), flush=True)
