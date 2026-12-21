"""Re-solve one alpha x beta product point of scan_c.py with other Davidson settings and record whether it converged.

The samples are drawn exactly as in scan_c.py (same seed, same largest shot count, same permutation), so the product
space is the one of the scan record. The solve is solve_fermion's (PySCF SelectedCI with fix_spin_, ss = S(S+1),
shift 0.1, energy from the RDMs), written out here to read the Davidson's convergence flag and the penalized eigenvalue.

Written for the exact-sample product of Fe2S2 CAS(22e,16o) in the split ROHF basis at 1e5 shots (2026-12-13), whose
scan_c.py solves (max_cycle 1000, max_space 30) did not converge. From PySCF's default start (the determinants of lowest
penalized diagonal) the Davidson stays about 0.45 Eh above the exact energy with a residual norm of 0.5, also with
max_space 100. With --warm-shots W it first solves the product of the first W shots (scan_c.py settings, max_cycle 1000,
max_space 30), whose strings are a subset of those of the K shots, and starts the K-shot solve from that vector placed
in the larger space. The lowest penalized eigenvalue does not depend on the start vector once the Davidson converges.

Usage: python resolve_det.py FCIDUMP LABEL OUT.jsonl --ref REF [--state-rotation U.npy] --seed S --shots K
           --draw 1000000 [--warm-shots W] [--max-cycle 3000] [--max-space 100] [--max-memory 30000] [--civec OUT.npy]
"""

from __future__ import annotations

import argparse
import json
import time

import numpy as np
from pyscf import fci

from omq import sqd
from omq.conventions import read_molcas_fcidump
from scan_c import CachedExactSampler, rotate_state


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("fcidump")
    ap.add_argument("label")
    ap.add_argument("out")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--state-rotation", default=None)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--shots", type=int, required=True)
    ap.add_argument("--draw", type=int, required=True, help="largest shot count of the scan (samples drawn at once)")
    ap.add_argument("--max-cycle", type=int, default=3000)
    ap.add_argument("--max-space", type=int, default=100)
    ap.add_argument("--max-memory", type=int, default=30000, help="MB for the Davidson vectors")
    ap.add_argument("--civec", default=None)
    ap.add_argument("--warm-shots", type=int, default=0)
    args = ap.parse_args(argv)

    prob = read_molcas_fcidump(args.fcidump)
    n, nelec = prob.norb, prob.nelec_ab
    e_ref = json.load(open(args.ref + ".json"))["energy"]
    vec = np.load(args.ref + ".npy").ravel()
    if args.state_rotation:
        vec = rotate_state(vec, np.load(args.state_rotation), prob)
    rng = np.random.default_rng(args.seed)
    a, b = sqd.draw_samples(CachedExactSampler(vec, e_ref), prob, args.draw, rng)
    perm = rng.permutation(len(a))
    a, b = a[perm], b[perm]

    def strings(k):  # sorted unique strings as in solve_fermion (_check_ci_strs)
        ua, ub = sqd.determinant_sqd_strings(a[:k], b[:k], nelec)
        return np.sort(np.unique(ua)), np.sort(np.unique(ub))

    def solve(ua, ub, max_cycle, max_space, ci0=None):
        s = prob.ms2 / 2
        myci = fci.addons.fix_spin_(fci.selected_ci.SelectedCI(), ss=s * (s + 1), shift=0.1)
        myci.max_memory = args.max_memory
        myci.verbose = 5  # one Davidson line per iteration in the .out file
        t0 = time.time()
        e_pen, civ = fci.selected_ci.kernel_fixed_space(myci, prob.h1, prob.eri, n, nelec, (ua, ub), ci0=ci0,
                                                        max_cycle=max_cycle, max_space=max_space)
        t = time.time() - t0
        dm1 = myci.make_rdm1(civ, n, nelec)
        dm2 = myci.make_rdm2(civ, n, nelec)
        e = float(np.einsum("pr,pr->", dm1, prob.h1) + 0.5 * np.einsum("prqs,prqs->", dm2, prob.eri))
        ss = float(myci.spin_square(civ, n, nelec)[0])
        return civ, dict(converged=bool(myci.converged), det_E_penalized=float(e_pen + prob.ecore),
                         det_E=e + prob.ecore, det_err=e + prob.ecore - e_ref, det_S2=ss, t_det=t)

    confs, _ = sqd.configurations_from_strings(a[: args.shots], b[: args.shots], n)
    ua, ub = strings(args.shots)
    rec = dict(kind="resolve", system=args.label, sampler="exact", seed=args.seed, shots=args.shots,
               n_conf=int(len(confs)), det_n=int(len(ua) * len(ub)), det_n_strings=int(len(ua)),
               max_cycle=args.max_cycle, max_space=args.max_space, max_memory=args.max_memory,
               warm_shots=args.warm_shots)
    print(json.dumps(rec), flush=True)
    ci0 = None
    if args.warm_shots:
        wa, wb = strings(args.warm_shots)
        wciv, winfo = solve(wa, wb, 1000, 30)
        rec["warm"] = dict(det_n=int(len(wa) * len(wb)), **winfo)
        print(json.dumps(rec["warm"]), flush=True)
        ia, ib = np.searchsorted(ua, wa), np.searchsorted(ub, wb)
        assert np.array_equal(ua[ia], wa) and np.array_equal(ub[ib], wb)
        c0 = np.zeros((len(ua), len(ub)))
        c0[np.ix_(ia, ib)] = np.asarray(wciv)
        ci0 = fci.selected_ci._as_SCIvector(c0, (ua, ub))
    civ, info = solve(ua, ub, args.max_cycle, args.max_space, ci0)
    rec.update(info)
    if args.civec:
        np.save(args.civec, np.asarray(civ))
    with open(args.out, "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
