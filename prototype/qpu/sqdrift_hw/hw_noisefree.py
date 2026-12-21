#!/usr/bin/env python3
"""Noise-free and random-bitstring references for the SqDRIFT hardware runs (project .venv; nothing is submitted).

For hw/<label> (hw_build.py, hw_submit.py, hw_analyse.py): the same circuits (same draw), simulated exactly and sampled
with the shots per circuit of the hardware run ("ideal"), or uniform random 2n-bit strings with the same total number
of shots ("random"). The CSF-SQD error (post-selection on the electron numbers) for the same subsets as the hardware
scan (the first m shots of every circuit), for --reps independent sample draws.

Usage: python hw_noisefree.py LABEL ideal|random [--reps 3] [--procs P]   -> hw/<label>/noisefree_<kind>.json
(--procs: circuits simulated in P forked processes, sampled in order in the main process, so the samples do not
depend on P; start with OMP_NUM_THREADS=1, the GUGA solves get --solver-threads)
"""

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np

import hwlib as H
import tradeoff as T

HERE = Path(__file__).resolve().parent
_SIM = None  # (Simulator, simplified circuits), set before the worker processes are forked


def _run_one(i):
    return _SIM[0].run(_SIM[1][i])


def draw_samples(sim, simp, reps, per, procs=1):
    """Shots of every circuit for each rep: each circuit simulated once, all reps drawn from its state (2026-12-15).
    Each rep keeps its own generator, used over the circuits in the same order as the old loop, so the samples equal
    the old ones; with procs > 1 only the simulation runs in forked processes (2026-12-16)."""
    global _SIM
    import ffsim

    rngs = [np.random.default_rng(40_000 + 101 * r) for r in range(reps)]
    per_rep = [[] for _ in range(reps)]
    t0, pool = time.time(), None
    if procs > 1:
        import multiprocessing as mp

        _SIM = (sim, simp)
        pool = mp.get_context("fork").Pool(procs)
        vecs = pool.imap(_run_one, range(len(simp)))
    else:
        vecs = (sim.run(fc) for fc in simp)
    for i, vec in enumerate(vecs):
        for r in range(reps):
            a, b = ffsim.sample_state_vector(vec, norb=sim.n, nelec=sim.nelec, shots=int(per), concatenate=False,
                                             bitstring_type=ffsim.BitstringType.INT, seed=rngs[r])
            per_rep[r].append((np.asarray(a, np.int64), np.asarray(b, np.int64)))
        if (i + 1) % 50 == 0:
            print(f"simulated {i + 1}/{len(simp)} circuits, {time.time() - t0:.0f} s", flush=True)
    if pool is not None:
        pool.close()
        pool.join()
    return per_rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("label")
    ap.add_argument("kind", choices=["ideal", "random"])
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--solver-threads", type=int, default=None)
    args = ap.parse_args()
    d = HERE / "hw" / args.label
    meta = json.loads((d / "circuits.json").read_text())
    hw = json.loads((d / "analysis.json").read_text())
    steps = [s["shots_per_circuit"] for s in hw["scan"]]
    per, C = max(steps), meta["n_circuits"]
    prob, smp = H.sampler(meta["system"], meta["N"], meta["per_k"], seed=meta["seed"], **T.VARIANTS["plain"])
    n = prob.norb
    e_ref = json.loads((HERE / "e_ref.json").read_text())[meta["system"]]
    guga = H.guga_solver()
    t0 = time.time()
    if args.kind == "ideal":
        fcs = smp.drawn_circuits(prob)
        assert len(fcs) == C, (len(fcs), C)
        sim = H.Simulator(prob)
        simp = [H.simplify(fc, None, merge=True) for fc in fcs]
    out = dict(label=args.label, kind=args.kind, system=meta["system"], N=meta["N"], circuits=C, e_ref=e_ref,
               reps=args.reps, scan=[dict(shots_per_circuit=m, shots=m * C, err=[], n_csf=[], n_conf=[]) for m in steps])
    if args.kind == "ideal":
        per_rep = draw_samples(sim, simp, args.reps, per, args.procs)
        np.savez_compressed(d / f"noisefree_{args.kind}_samples.npz",
                            a=np.array([[s[0] for s in pr] for pr in per_rep]),
                            b=np.array([[s[1] for s in pr] for pr in per_rep]))
    if args.solver_threads:
        os.environ["OMP_NUM_THREADS"] = str(args.solver_threads)
    for r in range(args.reps):
        rng = np.random.default_rng(40_000 + 101 * r + (0 if args.kind == "ideal" else 7))
        if args.kind == "ideal":
            samples = per_rep[r]
        for row in out["scan"]:
            m = row["shots_per_circuit"]
            if args.kind == "ideal":
                a = np.concatenate([s[0][:m] for s in samples])
                b = np.concatenate([s[1][:m] for s in samples])
            else:
                x = rng.integers(0, 1 << (2 * n), size=m * C)
                a, b = x & ((1 << n) - 1), x >> n
            res = H.csf_error(prob, guga, a, b, e_ref)
            row["err"].append(res["err"])
            row["n_csf"].append(res["n_csf"])
            row["n_conf"].append(res["n_conf"])
            print(args.label, args.kind, r, m, None if res["err"] is None else round(1e3 * res["err"], 3), res["n_csf"],
                  f"{time.time() - t0:.0f} s", flush=True)
        (d / f"noisefree_{args.kind}.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
