"""Study C scan: error against subspace size at fixed orbitals in large active spaces, CSF-SQD against determinant SQD
on the same samples. Study A's scan (cluster/agent_kit/studies/scan.py) with the changes the sizes need:
  * reference energy and exact ground state read once from reference.py (REF.json, REF.npy), not solved per seed;
  * only S = 0 (no spin ladder);
  * the alpha x beta product is always counted (det_n, det_n_strings) but solved (PySCF selected CI, as scan.py) only
    when it has at most --product-cap determinants; above, det_E/det_err are None and det_skipped is True;
  * the SKQD time step can be given (--skqd-dt, from probe_c.py), since the two Lanczos runs cost many H matvecs;
  * the Krylov states are computed once per run and shared by all seeds (as scan.py);
  * the CSF space on the configurations of the alpha x beta product (scan.py's csf_prod_*, the spin-adapted counterpart
    of the product space) only with --csf-product-cap N: solved when the product has at most --csf-product-max-det
    determinants and its configurations at most N S = 0 CSFs of the target irrep (counted before the solve, n_csf_s0);
    otherwise csf_prod_skipped is True.
Records have study A's keys (csf_E_0, csf_n_0, csf_err_0, det_*, csf_prod_*), so prototype/study_a/summarize.py and the
plots apply.

Usage: python scan_c.py FCIDUMP LABEL OUT.jsonl --ref REF [--samplers exact,skqd,sqdrift] [--shots 1000,...]
       [--seeds 0,1,2] [--product-cap 2000000] [--skqd-krylov-dim 16] [--skqd-dt DT] [--skqd-evolution trotter]
       [--skqd-reference rhf|OCC] [--skqd-rotation U.npy] [--skqd-states DIR (from krylov_c.py)] [--sqdrift-groups 10] [--sqdrift-circuits 20]
       [--sqdrift-krylov-powers 1] [--sqdrift-reference OCC] [--sqdrift-rotation U.npy]
       [--sqdrift-samples DIR (from sqdrift_c.py)] [--csf-product-cap N] [--csf-product-max-det 4000000]
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from qiskit_addon_sqd.fermion import solve_fermion

from omq import sqd
from omq.conventions import read_molcas_fcidump
from omq.solvers.neci_guga import NECIGUGASubspaceSolver


class CachedExactSampler:
    """Exact-state samples from the stored reference vector (draw_samples calls state())."""

    name = "exact"

    def __init__(self, vec: np.ndarray, energy: float):
        self.vec, self.last_energy = vec, energy

    def state(self, problem):
        return self.vec


class StoredKrylovSampler:
    """SKQD samples from Krylov states written by krylov_c.py (DIR/k00.npy ...): shots split evenly over the states
    as in SKQDSampler.sample; the states are read one at a time."""

    name = "skqd"

    def __init__(self, folder: str, krylov_dim: int | None = None, state_rotation: np.ndarray | None = None):
        self.folder = Path(folder)
        files = sorted(self.folder.glob("k[0-9][0-9].npy"))
        self.files = files[:krylov_dim] if krylov_dim else files
        info = json.load(open(self.folder / "info.json"))
        self.last_info = {k: info[k] for k in ("dt", "evolution", "trotter_order", "trotter_steps", "reference",
                                               "rotation") if k in info}
        self.last_info.update(krylov_dim=len(self.files), states=str(self.folder))
        self.last_energy = None
        self.state_rotation = state_rotation

    def sample(self, problem, shots, rng):
        import ffsim

        per = np.full(len(self.files), shots // len(self.files))
        per[: shots % len(self.files)] += 1
        sa, sb = [], []
        for f, k in zip(self.files, per):
            if k == 0:
                continue
            vec = np.load(f)
            if self.state_rotation is not None:
                vec = rotate_state(vec, self.state_rotation, problem)
            a, b = ffsim.sample_state_vector(vec, norb=problem.norb, nelec=problem.nelec_ab, shots=int(k),
                                             concatenate=False, bitstring_type=ffsim.BitstringType.INT, seed=rng)
            sa.append(np.asarray(a))
            sb.append(np.asarray(b))
        return np.concatenate(sa), np.concatenate(sb)


class StoredSqDRIFTSampler:
    """SqDRIFT samples written by sqdrift_c.py (DIR/s{seed}/c0000.npz ...), all circuits in circuit order; the scan
    must ask for exactly the stored number of shots (its largest shot count)."""

    name = "sqdrift"

    def __init__(self, folder: str, seed: int):
        self.folder = Path(folder)
        info = json.load(open(self.folder / "info.json"))
        self.files = [self.folder / f"s{seed}" / f"c{i:04d}.npz" for i in range(info["n_circuits"])]
        missing = [f.name for f in self.files if not f.exists()]
        if missing:
            raise FileNotFoundError(f"{self.folder}/s{seed}: {len(missing)} of {len(self.files)} circuits missing")
        self.last_info = {k: info[k] for k in ("groups", "num_randomizations", "krylov_powers", "time",
                                               "filter_trivial", "expm", "n_circuits", "reference", "rotation")}
        self.last_info.update(num_groups=self.last_info.pop("groups"), samples=str(self.folder))
        self.last_energy = None

    def sample(self, problem, shots, rng):
        parts = [np.load(f) for f in self.files]
        a = np.concatenate([p["alpha"] for p in parts]).astype(np.int64)
        b = np.concatenate([p["beta"] for p in parts]).astype(np.int64)
        if len(a) != shots:
            raise ValueError(f"{self.folder}: {len(a)} stored shots, the scan asks for {shots}")
        return a, b


def n_csf_s0(confs: np.ndarray, orbsym, isym: int) -> int:
    """Number of S = 0 CSFs on the configurations (0/1/2 per orbital) whose irrep is isym (0-based; orbsym 1-based
    OpenMolcas labels, product irrep = XOR of the singly occupied orbitals' labels - 1): C(k, k/2) - C(k, k/2 + 1)
    for k open shells."""
    from math import comb

    confs = np.asarray(confs)
    sym = np.asarray(orbsym, dtype=np.int64) - 1
    irrep = np.bitwise_xor.reduce(np.where(confs == 1, sym[None, :], 0), axis=1)
    k = (confs == 1).sum(axis=1)[irrep == isym]
    return int(sum(comb(int(x), x // 2) - comb(int(x), x // 2 + 1) for x in k if x % 2 == 0))


def occupation(text: str) -> list[bool]:
    return [c == "1" for c in text]


def rotate_state(vec: np.ndarray, u: np.ndarray, problem) -> np.ndarray:
    """A state stored in the orbitals of u's rows, written in u's columns (the FCIDUMP's orbitals): W(u^T) |vec>
    (split_localize.py: u = U, stored states in the natural orbitals, FCIDUMP split-localised)."""
    import ffsim

    return ffsim.apply_orbital_rotation(np.asarray(vec, dtype=complex).ravel(), u.T, norb=problem.norb,
                                        nelec=problem.nelec_ab)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("fcidump")
    ap.add_argument("label")
    ap.add_argument("out")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--samplers", default="exact,skqd")
    ap.add_argument("--shots", default="1000,3000,10000,30000,100000")
    ap.add_argument("--seeds", default="0,1,2")
    ap.add_argument("--product-cap", type=int, default=2_000_000)
    ap.add_argument("--skqd-krylov-dim", type=int, default=16)
    ap.add_argument("--skqd-dt", type=float, default=None)
    ap.add_argument("--skqd-evolution", default="trotter", choices=["trotter", "exact"])
    ap.add_argument("--skqd-trotter-order", type=int, default=1)
    ap.add_argument("--skqd-reference", default="rhf")
    ap.add_argument("--skqd-rotation", default=None)
    ap.add_argument("--skqd-states", default=None, help="folder of Krylov states from krylov_c.py (instead of "
                                                         "computing them here)")
    ap.add_argument("--state-rotation", default=None, help="U.npy: the stored exact and Krylov states are in the "
                                                            "orbitals of U's rows and are rotated into the FCIDUMP's "
                                                            "orbitals (U's columns) before sampling")
    ap.add_argument("--sqdrift-groups", type=int, default=10)
    ap.add_argument("--sqdrift-circuits", type=int, default=20)
    ap.add_argument("--sqdrift-krylov-powers", type=int, default=1)
    ap.add_argument("--sqdrift-reference", default=None)
    ap.add_argument("--sqdrift-rotation", default=None)
    ap.add_argument("--sqdrift-samples", default=None, help="folder of SqDRIFT samples from sqdrift_c.py (instead of "
                                                             "simulating the circuits here)")
    ap.add_argument("--csf-product-cap", type=int, default=0, help="solve the CSF space on the product's "
                                                                    "configurations up to this many S = 0 CSFs (0: off)")
    ap.add_argument("--csf-product-max-det", type=int, default=4_000_000, help="form the product's configurations "
                                                                               "only up to this many determinants")
    ap.add_argument("--executable", default=None)
    args = ap.parse_args(argv)

    import ffsim

    prob = read_molcas_fcidump(args.fcidump)
    n, nelec = prob.norb, prob.nelec_ab
    ref_info = json.load(open(args.ref + ".json"))
    e_ref = ref_info["energy"]
    shots = sorted(int(x) for x in args.shots.split(","))
    guga = NECIGUGASubspaceSolver(executable=args.executable, rdms=False)
    out = open(args.out, "a")

    def emit(rec):
        out.write(json.dumps(rec) + "\n")
        out.flush()
        print(json.dumps(rec), flush=True)

    emit(dict(kind="reference", system=args.label, stot=prob.ms2, energy=e_ref, source=args.ref,
              n_determinants=ref_info.get("n_determinants")))

    skqd_ref = args.skqd_reference if args.skqd_reference in ("rhf", "uhf") else occupation(args.skqd_reference)
    if args.skqd_rotation:  # determinant of rotated orbitals (e.g. the broken-symmetry string of the localised basis)
        occ = occupation(args.skqd_reference)
        skqd_ref = ffsim.slater_determinant(n, (tuple(np.flatnonzero(occ[:n])), tuple(np.flatnonzero(occ[n:]))),
                                            orbital_rotation=np.load(args.skqd_rotation))
    skqd_sampler = None
    exact_vec = None
    state_rot = np.load(args.state_rotation) if args.state_rotation else None
    for sname in args.samplers.split(","):
        for seed in (int(x) for x in args.seeds.split(",")):
            rng = np.random.default_rng(seed)
            if sname == "exact":
                if exact_vec is None:
                    exact_vec = np.load(args.ref + ".npy").ravel()
                    if state_rot is not None:
                        exact_vec = rotate_state(exact_vec, state_rot, prob)
                sampler = CachedExactSampler(exact_vec, e_ref)
            elif sname == "skqd" and args.skqd_states:
                sampler = skqd_sampler = skqd_sampler or StoredKrylovSampler(args.skqd_states, args.skqd_krylov_dim,
                                                                             state_rot)
            elif sname == "skqd":
                skqd_sampler = skqd_sampler or sqd.SKQDSampler(
                    krylov_dim=args.skqd_krylov_dim, dt=args.skqd_dt, evolution=args.skqd_evolution,
                    trotter_order=args.skqd_trotter_order, reference=skqd_ref)
                sampler = skqd_sampler
            elif sname == "sqdrift" and args.sqdrift_samples:
                sampler = StoredSqDRIFTSampler(args.sqdrift_samples, seed)
            elif sname == "sqdrift":
                sampler = sqd.SqDRIFTSampler(
                    num_groups=args.sqdrift_groups, num_randomizations=args.sqdrift_circuits, seed=seed,
                    krylov_powers=args.sqdrift_krylov_powers,
                    reference=None if args.sqdrift_reference is None else occupation(args.sqdrift_reference),
                    reference_rotation=None if args.sqdrift_rotation is None else np.load(args.sqdrift_rotation))
            else:
                raise ValueError(sname)
            t0 = time.time()
            a, b = sqd.draw_samples(sampler, prob, shots[-1], rng)
            perm = rng.permutation(len(a))
            a, b = a[perm], b[perm]
            t_sample = time.time() - t0
            for k in shots:
                ak, bk = a[:k], b[:k]
                confs, _ = sqd.configurations_from_strings(ak, bk, n)
                extra = {}
                if sname == "skqd":  # stored states: start state and rotation as recorded in their info.json
                    extra = dict(skqd={**sampler.last_info} if args.skqd_states else
                                 {**sampler.last_info, "reference": args.skqd_reference, "rotation": args.skqd_rotation})
                if sname == "sqdrift":  # stored samples: start and rotation as recorded in their info.json
                    extra = dict(sqdrift={**sampler.last_info} if args.sqdrift_samples else
                                 {**sampler.last_info, "reference": args.sqdrift_reference,
                                  "rotation": args.sqdrift_rotation})
                if args.state_rotation:
                    extra["state_rotation"] = args.state_rotation
                rec = dict(kind="scan", system=args.label, sampler=sname, seed=seed, shots=k, **extra,
                           t_sample=t_sample, n_conf=int(len(confs)),
                           n_det_closure=sqd.n_determinants_of_configurations(confs, nelec))
                t1 = time.time()
                guga.configurations = confs
                try:
                    r = guga.solve(prob)
                    e, nc = float(r.metadata["e_eigenvalue"]), int(r.metadata["n_csfs"])
                except RuntimeError:  # no S = 0 CSF on these configurations
                    e, nc = None, 0
                rec.update({f"csf_E_{prob.ms2}": e, f"csf_n_{prob.ms2}": nc,
                            f"csf_err_{prob.ms2}": None if e is None else e - e_ref, "t_csf": time.time() - t1})
                ua, ub = sqd.determinant_sqd_strings(ak, bk, nelec)
                n_prod = int(len(ua) * len(ub))
                rec.update(det_n=n_prod, det_n_strings=int(len(ua)), det_skipped=n_prod > args.product_cap)
                if n_prod <= args.product_cap:
                    t1 = time.time()
                    s = prob.ms2 / 2
                    e_det, _, _, ss = solve_fermion((ua, ub), prob.h1, prob.eri, spin_sq=s * (s + 1),
                                                    max_cycle=1000, max_space=30)
                    rec.update(det_E=float(e_det + prob.ecore), det_err=float(e_det + prob.ecore - e_ref),
                               det_S2=float(ss), t_det=time.time() - t1)
                else:
                    rec.update(det_E=None, det_err=None, det_S2=None)
                if args.csf_product_cap > 0:
                    if prob.ms2 != 0:
                        raise ValueError("--csf-product-cap counts S = 0 CSFs only")
                    rec.update(csf_prod_n_conf=None, csf_prod_n_pred=None, csf_prod_n=None, csf_prod_E=None,
                               csf_prod_err=None, csf_prod_skipped=True)
                    if n_prod <= args.csf_product_max_det:
                        pc = sqd.product_configurations(ua, ub, n)
                        n_pred = n_csf_s0(pc, prob.orbsym, prob.isym)
                        rec.update(csf_prod_n_conf=int(len(pc)), csf_prod_n_pred=n_pred)
                        if n_pred <= args.csf_product_cap:
                            t1 = time.time()
                            guga.configurations = pc
                            r = guga.solve(prob)
                            e = float(r.metadata["e_eigenvalue"])
                            rec.update(csf_prod_n=int(r.metadata["n_csfs"]), csf_prod_E=e, csf_prod_err=e - e_ref,
                                       csf_prod_skipped=False, t_csf_prod=time.time() - t1)
                emit(rec)
    out.close()


if __name__ == "__main__":
    main()
