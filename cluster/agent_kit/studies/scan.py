"""Energy vs subspace size at fixed orbitals: spin-adapted (CSF) SQD vs determinant SQD on the same samples.

For each sampler and seed, max(shots) samples are drawn once (and shuffled); smaller shot counts
use prefixes, so the subspaces are nested. Per shot count:
  csf      : CSFs of the sampled configurations (all requested 2S values: the spin ladder)
  csf_prod : CSFs of the configurations of the alpha x beta product (the configurations that the
             determinant-SQD space touches)
  det      : determinant SQD (qiskit-addon-sqd: merged unique strings, Cartesian product,
             PySCF selected CI with spin penalty)
  closure  : number of determinants of the sampled configurations (spin-complete determinant space)

Usage: scan.py FCIDUMP LABEL OUT.jsonl [--samplers exact,lucj,lucj-uhf,sqdrift,skqd] [--shots 100,300,...]
       [--seeds 0,1,2] [--ladder 2,4,...] [--no-product]
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import time

import numpy as np
from qiskit_addon_sqd.fermion import solve_fermion

from omq import sqd
from omq.conventions import read_molcas_fcidump
from omq.solvers.neci_guga import NECIGUGASubspaceSolver


def make_sampler(name: str, seed: int, reference=None, skqd=None, lucj_uhf=None, sqdrift=None):
    if name == "exact":
        return sqd.ExactStateSampler()
    if name == "lucj":
        return sqd.LUCJSampler()
    if name == "lucj-uhf":
        return sqd.LUCJUHFSampler(**(lucj_uhf or {}))
    if name == "sqdrift":
        return sqd.SqDRIFTSampler(seed=seed, reference=reference, **(sqdrift or {}))
    if name == "skqd":
        return sqd.SKQDSampler(**(skqd or {}))
    raise ValueError(name)


def guga_energy(guga, prob, confs, stot):
    guga.configurations = confs
    try:
        r = guga.solve(dataclasses.replace(prob, ms2=int(stot)))
    except RuntimeError:  # no CSF of this spin on these configurations
        return None, 0
    return float(r.metadata["e_eigenvalue"]), int(r.metadata["n_csfs"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("fcidump")
    ap.add_argument("label")
    ap.add_argument("out")
    ap.add_argument("--samplers", default="exact,lucj,sqdrift")
    ap.add_argument("--shots", default="100,300,1000,3000,10000")
    ap.add_argument("--seeds", default="0,1,2")
    ap.add_argument("--ladder", default="")
    ap.add_argument("--no-product", action="store_true")
    ap.add_argument("--product-spin-penalty", choices=["on", "off"], default="on",
                    help="alpha x beta product solve: on = qiskit-addon-sqd spin penalty (PySCF fix_spin_, shift 0.1, "
                         "<S^2> = S(S+1)); off = lowest eigenvalue of H in the product")
    ap.add_argument("--product-only", action="store_true",
                    help="solve only the alpha x beta product (no CSF, ladder, sector, determinant-list solves)")
    ap.add_argument("--det-list-spin-penalty", choices=["on", "off"], default="off",
                    help="--det-list solve: off = NECI, lowest eigenvalue of H; on = PySCF, H + 0.1 (S^2 - S(S+1)) as "
                         "for the product (omq.sqd.solve_determinant_list)")
    ap.add_argument("--det-list-only", action="store_true",
                    help="solve only the sampled determinants (implies --det-list; no CSF, ladder, sector, product solves)")
    ap.add_argument("--save-samples", default=None, help="directory for the drawn alpha/beta strings (.npz per sampler and seed)")
    ap.add_argument("--det-list", action="store_true", help="also NECI determinant mode on exactly the sampled determinants")
    ap.add_argument("--executable", default=None)
    ap.add_argument("--sqdrift-reference", default=None,
                    help="2n mode occupations (alpha block, beta block) as a 0/1 string; default active-space RHF")
    ap.add_argument("--sqdrift-groups", type=int, default=10, help="drawn terms (groups) per circuit")
    ap.add_argument("--sqdrift-randomizations", type=int, default=20, help="circuits per Krylov power")
    ap.add_argument("--sqdrift-time", type=float, default=1.0)
    ap.add_argument("--sqdrift-k", type=int, default=1, help="Krylov powers k = 1..K (time k * --sqdrift-time)")
    ap.add_argument("--sqdrift-rotation", default=None,
                    help=".npy orbital rotation U (as --skqd-rotation): --sqdrift-reference is then an occupation string in "
                         "that basis, prepared with PrepareSlaterDeterminant")
    ap.add_argument("--sector", default=None,
                    help="also solve on the configurations of one sector of the Z2 symmetries found in the integrals "
                         "(reference, lowest or an integer); recorded as sec_* next to the unfiltered csf_* numbers")
    ap.add_argument("--sqdrift-reference-vector", default=None,
                    help=".npy start state (e.g. a CSF) instead of the reference determinant (ffsim backend, plain draws)")
    ap.add_argument("--sqdrift-keep-diagonal", action="store_true",
                    help="draw the diagonal terms (n_p, n_p n_q) too; default: removed (qiskit-fermions recommendation)")
    ap.add_argument("--sqdrift-no-filter", action="store_true",
                    help="plain qDRIFT draws (published noiseless setting); default: redraw terms that cannot move an electron")
    ap.add_argument("--skqd-krylov-dim", type=int, default=10)
    ap.add_argument("--skqd-dt", type=float, default=None, help="default pi / spectral range")
    ap.add_argument("--skqd-dt-scale", type=float, default=1.0, help="multiple of the default time step")
    ap.add_argument("--skqd-rotation", default=None,
                    help=".npy orbital rotation U (column j = orbital j of another basis in this FCIDUMP's orbitals): "
                         "--skqd-reference is then an occupation string in that basis, e.g. the broken-symmetry "
                         "determinant of localised orbitals written in natural orbitals")
    ap.add_argument("--skqd-evolution", default="exact", choices=["exact", "trotter"])
    ap.add_argument("--skqd-reference-vector", default=None,
                    help=".npy start state vector in this FCIDUMP's orbitals (PySCF/ffsim FCI convention), e.g. a CSF; "
                         "overrides --skqd-reference")
    ap.add_argument("--skqd-trotter-order", type=int, default=1, help="ffsim order: 0 first, 1 second (default), 2 fourth")
    ap.add_argument("--skqd-reference", default="rhf",
                    help="rhf, occupation, or 2n 0/1 mode occupations (alpha block, beta block)")
    ap.add_argument("--lucj-uhf-guess", default=None,
                    help="lucj-uhf: extra UHF start as 2n 0/1 mode occupations (alpha block, beta block)")
    ap.add_argument("--lucj-uhf-rotation", default=None,
                    help=".npy orbital rotation U (as --skqd-rotation): --lucj-uhf-guess is then an occupation string "
                         "in that basis")
    ap.add_argument("--lucj-n-reps", type=int, default=1, help="lucj-uhf: LUCJ repetitions (0: all terms)")
    args = ap.parse_args(argv)
    sqdrift = dict(num_groups=args.sqdrift_groups, num_randomizations=args.sqdrift_randomizations,
                   time=args.sqdrift_time, krylov_powers=args.sqdrift_k, filter_trivial=not args.sqdrift_no_filter,
                   reference_rotation=None if args.sqdrift_rotation is None else np.load(args.sqdrift_rotation),
                   keep_diagonal=args.sqdrift_keep_diagonal,
                   reference_vector=None if args.sqdrift_reference_vector is None else np.load(args.sqdrift_reference_vector))
    lucj_uhf = dict(n_reps=args.lucj_n_reps or None,
                    uhf_guess=None if args.lucj_uhf_guess is None else [c == "1" for c in args.lucj_uhf_guess],
                    uhf_guess_rotation=None if args.lucj_uhf_rotation is None else np.load(args.lucj_uhf_rotation))
    skqd_ref = args.skqd_reference if args.skqd_reference in ("rhf", "uhf", "occupation", "bs-localized") else \
        [c == "1" for c in args.skqd_reference]
    skqd = dict(krylov_dim=args.skqd_krylov_dim, dt=args.skqd_dt, dt_scale=args.skqd_dt_scale,
                evolution=args.skqd_evolution, trotter_order=args.skqd_trotter_order, reference=skqd_ref)

    prob = read_molcas_fcidump(args.fcidump)
    if args.skqd_rotation:  # determinant of rotated orbitals as SKQD start state
        import ffsim

        occ = [c == "1" for c in args.skqd_reference]
        n = prob.norb
        skqd["reference"] = ffsim.slater_determinant(
            n, (tuple(np.flatnonzero(occ[:n])), tuple(np.flatnonzero(occ[n:]))), orbital_rotation=np.load(args.skqd_rotation))
    if args.skqd_reference_vector:
        skqd["reference"] = np.load(args.skqd_reference_vector).astype(complex)
    shots = sorted(int(x) for x in args.shots.split(","))
    spins = [prob.ms2] + [int(x) for x in args.ladder.split(",") if x.strip() and int(x) != prob.ms2]
    if args.det_list_only:
        args.det_list = True
    only = args.product_only or args.det_list_only
    if only:
        spins = [prob.ms2]
    guga = NECIGUGASubspaceSolver(executable=args.executable, rdms=False)
    sd_solver = NECIGUGASubspaceSolver(executable=args.executable, davidson_max_iter=2000)
    out = open(args.out, "a")

    def emit(rec):
        out.write(json.dumps(rec) + "\n")
        out.flush()
        print(json.dumps(rec), flush=True)

    sector_labels = None
    if args.sector is not None:
        sector_labels, broken = sqd.z2_symmetry_labels(prob)
        emit(dict(kind="sector_labels", system=args.label, labels=sector_labels.tolist(), largest_breaking_integral=broken))
    ref = {}
    for stot in spins:
        e, n = guga_energy(guga, prob, "full", stot)
        ref[stot] = e
        emit(dict(kind="reference", system=args.label, stot=stot, energy=e, n_csfs=n))

    skqd_sampler = None  # one instance for all seeds: the Krylov states are computed once
    for sname in args.samplers.split(","):
        for seed in (int(x) for x in args.seeds.split(",")):
            rng = np.random.default_rng(seed)
            sq_ref = None if args.sqdrift_reference is None else "bs-localized" if args.sqdrift_reference == "bs-localized" \
                else [c == "1" for c in args.sqdrift_reference]
            if sname == "skqd":
                skqd_sampler = skqd_sampler or make_sampler(sname, seed, skqd=skqd)
                sampler = skqd_sampler
            else:
                sampler = make_sampler(sname, seed, sq_ref, lucj_uhf=lucj_uhf, sqdrift=sqdrift)
            t0 = time.time()
            a, b = sqd.draw_samples(sampler, prob, shots[-1], rng)
            perm = rng.permutation(len(a))
            a, b = a[perm], b[perm]
            t_sample = time.time() - t0
            if args.save_samples:
                from pathlib import Path

                Path(args.save_samples).mkdir(parents=True, exist_ok=True)
                np.savez_compressed(Path(args.save_samples) / f"{args.label}_{sname}_s{seed}.npz", a=a, b=b)
            for k in shots:
                ak, bk = a[:k], b[:k]
                confs, _ = sqd.configurations_from_strings(ak, bk, prob.norb)
                extra = {} if sname != "skqd" else dict(skqd={**sampler.last_info, "reference": args.skqd_reference_vector or args.skqd_reference})
                if sname == "sqdrift":
                    extra = dict(sqdrift=sampler.last_info)
                if sname == "lucj-uhf":
                    extra = dict(lucj_uhf=dict(uhf=sampler.last_uhf, s2=sampler.last_s2, init=sampler.last_init,
                                               n_reps=sampler.n_reps, guess=args.lucj_uhf_guess,
                                               rotation=args.lucj_uhf_rotation))
                rec = dict(kind="scan", system=args.label, sampler=sname, seed=seed, shots=k, **extra,
                           sampler_energy=getattr(sampler, "last_energy", None), t_sample=t_sample,
                           n_conf=int(len(confs)), n_det_closure=sqd.n_determinants_of_configurations(confs, prob.nelec_ab))
                for stot in ([] if only else spins):
                    e, n = guga_energy(guga, prob, confs, stot)
                    rec[f"csf_E_{stot}"], rec[f"csf_n_{stot}"] = e, n
                    rec[f"csf_err_{stot}"] = None if e is None else e - ref[stot]
                if sector_labels is not None and not only:
                    sec = sqd.configuration_sectors(confs, sector_labels)
                    if args.sector == "lowest":
                        trial = {int(t): guga_energy(guga, prob, confs[sec == t], prob.ms2)[0] for t in np.unique(sec)}
                        target = min((t for t in trial if trial[t] is not None), key=trial.get)
                    elif args.sector == "reference":
                        occ = np.asarray(sqd.reference_occupation(prob), int)
                        target = int(sqd.configuration_sectors(occ[:prob.norb] + occ[prob.norb:], sector_labels)[0])
                    else:
                        target = int(args.sector)
                    kept = confs[sec == target]
                    rec.update(sec_target=target, sec_n_conf=int(len(kept)))
                    for stot in spins:
                        e, n = guga_energy(guga, prob, kept, stot) if len(kept) else (None, 0)
                        rec[f"sec_csf_E_{stot}"], rec[f"sec_csf_n_{stot}"] = e, n
                        rec[f"sec_csf_err_{stot}"] = None if e is None else e - ref[stot]
                ua, ub = sqd.determinant_sqd_strings(ak, bk, prob.nelec_ab)
                s = prob.ms2 / 2
                if not args.det_list_only:
                    e_det, _, _, ss = solve_fermion((ua, ub), prob.h1, prob.eri,
                                                    spin_sq=s * (s + 1) if args.product_spin_penalty == "on" else None,
                                                    max_cycle=1000, max_space=30)
                    rec.update(det_E=float(e_det + prob.ecore), det_err=float(e_det + prob.ecore - ref[prob.ms2]),
                               det_S2=float(ss), det_n=int(len(ua) * len(ub)), det_n_strings=int(len(ua)),
                               det_spin_penalty=args.product_spin_penalty == "on")
                if args.det_list and not args.product_only and args.det_list_spin_penalty == "on":
                    e_dl, s2_dl, n_dl = sqd.solve_determinant_list(prob, ak, bk, spin_sq=s * (s + 1))
                    rec.update(detlist_E=e_dl, detlist_n=n_dl, detlist_err=e_dl - ref[prob.ms2], detlist_S2=s2_dl,
                               detlist_spin_penalty=True)
                elif args.det_list and not args.product_only:
                    from omq.solvers.neci_guga import determinant_spin_square

                    e_dl, (da, db, dc) = sd_solver.solve_determinants(prob, ak, bk)
                    rec.update(detlist_E=float(e_dl), detlist_n=int(len(da)), detlist_err=float(e_dl - ref[prob.ms2]),
                               detlist_S2=determinant_spin_square(prob, da, db, dc))
                if not args.no_product and not only:
                    pc = sqd.product_configurations(ua, ub, prob.norb)
                    e, n = guga_energy(guga, prob, pc, prob.ms2)
                    rec.update(csf_prod_n_conf=int(len(pc)), csf_prod_E=e, csf_prod_n=n,
                               csf_prod_err=None if e is None else e - ref[prob.ms2])
                emit(rec)
    out.close()


if __name__ == "__main__":
    main()
