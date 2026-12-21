#!/usr/bin/env python3
"""Configuration recovery on the SqDRIFT hardware shots (project .venv; classical post-processing, nothing is submitted).

For the same shot subsets as hw_analyse.py (the first m shots of every circuit): shots with the wrong total electron
number are repaired at the configuration level (omq.sqd.select_configurations(recovery="score"), as recover_test.py)
instead of being discarded. Self-consistent: the first occupations are the mean occupations of the valid shots, later
ones the 1-RDM diagonal of the previous singlet CSF solve; every iteration repairs the original shots again. Reported:
the CSF error of the last iteration (and of every iteration in the json).

Usage: python hw_recover.py LABEL [LABEL ...] [--iterations 5] [--seed 0] -> hw/<label>/recovery.json
"""

import argparse
import json
from pathlib import Path

import numpy as np

import hwlib as H
from hw_analyse import load
from omq import sqd
from recover_test import solve

HERE = Path(__file__).resolve().parent


def run(label, guga, iterations, seed):
    d = HERE / "hw" / label
    meta = json.loads((d / "circuits.json").read_text())
    prob, _, _ = H.system(meta["system"])
    n = prob.norb
    e_ref = json.loads((HERE / "e_ref.json").read_text())[meta["system"]]
    bits = load(d)
    idx = sorted(bits)
    ab = {i: (np.array([int(s[n:], 2) for s in bits[i]], np.int64), np.array([int(s[:n], 2) for s in bits[i]], np.int64))
          for i in idx}
    per = max(len(bits[i]) for i in idx)
    steps = sorted({m for m in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, per) if m <= per})
    out = dict(label=label, system=meta["system"], e_ref=e_ref, iterations=iterations, seed=seed, scan=[])
    for m in steps:
        a = np.concatenate([ab[i][0][:m] for i in idx])
        b = np.concatenate([ab[i][1][:m] for i in idx])
        rng = np.random.default_rng(seed)
        occ, hist = None, []
        for it in range(iterations):
            conf, st = sqd.select_configurations(a, b, prob, recovery="score", occupations=occ, rng=rng)
            conf = np.unique(conf, axis=0).astype(int)
            e, n_csf, occ = solve(guga, prob, conf)
            hist.append(dict(iteration=it, err=e - e_ref, n_csf=n_csf, n_conf=int(len(conf))))
        out["scan"].append(dict(shots_per_circuit=m, shots=int(len(a)), err=hist[-1]["err"], n_csf=hist[-1]["n_csf"],
                                n_conf=hist[-1]["n_conf"], history=hist))
        print(label, m, len(a), " ".join(f"{1e3 * h['err']:.3f}/{h['n_csf']}" for h in hist), flush=True)
    (d / "recovery.json").write_text(json.dumps(out, indent=1, default=float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("labels", nargs="+")
    ap.add_argument("--iterations", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    guga = H.guga_solver()
    for label in args.labels:
        run(label, guga, args.iterations, args.seed)


if __name__ == "__main__":
    main()
