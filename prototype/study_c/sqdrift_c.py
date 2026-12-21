"""Study C SqDRIFT samples: the circuits simulated in parallel worker processes, the samples of each circuit stored.

Per case (FCIDUMP, N drawn groups, start determinant, orbital rotation) and seed, the circuits are those of
SqDRIFTSampler(num_groups=N, num_randomizations=R, time=1, filter_trivial=False, seed=seed, krylov_powers=K,
expm="lanczos").drawn_circuits: R circuits for each k = 1 .. K, k-major (study A's A6 setting, arXiv:2508.02578 v3:
plain qDRIFT draws, t = 1; study C uses R = 100 instead of 500). --keep-diagonal: the diagonal terms are drawn as well
(SqDRIFTSampler keep_diagonal=True, the circuits then average to exp(-iHkt)); default: removed. The shots (--shots, the largest of the scan) are split
over the circuits as in SqDRIFTSampler.sample (shots // n each, the first shots % n one more).

A worker redraws the circuits of its case and seed (Hamiltonian 0.1 s, ~0.01 s per circuit; the draws depend only on
the seed), simulates circuit i with Lanczos exponentials and samples its shots with rng default_rng([seed, i]).
SqDRIFTSampler.sample uses one rng for all circuits in turn; parallel circuits need their own, so the samples differ
from a serial run with the same seed, the circuits do not.

Output: OUT/LABEL/info.json, OUT/LABEL/s{seed}/c{i:04d}.npz (alpha and beta strings as uint32, k, seconds, products,
norm), OUT/LABEL/circuits.jsonl (one line per circuit). Circuits with a file are skipped (restart after a stop).
scan_c.py --samplers sqdrift --sqdrift-samples OUT/LABEL scans them.

Usage: python sqdrift_c.py OUT --case LABEL:FCIDUMP:N[:OCC[:U.npy]] [--case ...] [--seeds 0,1,2] [--circuits 100]
       [--powers 3] [--shots 1000000] [--workers 8] [--keep-diagonal] [--max-tasks M (test: stop after M circuits)]
OCC: 2n mode occupations (alpha block, beta block) or "rhf" (default: active-space RHF); U.npy: the occupied orbitals
are U's columns (SqDRIFTSampler reference_rotation).
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

_CACHE: dict = {}


def parse_case(text: str) -> dict:
    parts = text.split(":")
    if not 3 <= len(parts) <= 5:
        raise ValueError(f"--case LABEL:FCIDUMP:N[:OCC[:U.npy]], not {text!r}")
    label, fcidump, groups = parts[:3]
    occ = parts[3] if len(parts) > 3 and parts[3] not in ("", "rhf") else None
    rot = parts[4] if len(parts) > 4 and parts[4] else None
    return dict(label=label, fcidump=str(Path(fcidump).resolve()), groups=int(groups), reference=occ,
                rotation=None if rot is None else str(Path(rot).resolve()))


def sampler_and_circuits(case: dict, seed: int, circuits: int, powers: int):
    """(problem, sampler, drawn circuits) of a case and seed, cached per worker process."""
    from omq import sqd
    from omq.conventions import read_molcas_fcidump

    key = (case["label"], seed)
    if key not in _CACHE:
        prob = read_molcas_fcidump(case["fcidump"])
        s = sqd.SqDRIFTSampler(
            num_groups=case["groups"], num_randomizations=circuits, time=1.0, filter_trivial=False, seed=seed,
            krylov_powers=powers, expm="lanczos", keep_diagonal=case.get("keep_diagonal", False),
            reference=None if case["reference"] is None else [c == "1" for c in case["reference"]],
            reference_rotation=None if case["rotation"] is None else np.load(case["rotation"]))
        _CACHE[key] = (prob, s, s.drawn_circuits(prob))
    return _CACHE[key]


def run_circuit(case: dict, seed: int, i: int, n_shots: int, circuits: int, powers: int, path: str) -> dict:
    import ffsim

    from omq import sqd

    prob, s, circs = sampler_and_circuits(case, seed, circuits, powers)
    t0 = time.time()
    vec = s.simulate_ffsim(circs[i], prob)
    seconds = time.time() - t0
    a, b = ffsim.sample_state_vector(vec, norb=prob.norb, nelec=prob.nelec_ab, shots=n_shots, concatenate=False,
                                     bitstring_type=ffsim.BitstringType.INT, seed=np.random.default_rng([seed, i]))
    a, b = np.asarray(a, dtype=np.uint32), np.asarray(b, dtype=np.uint32)
    confs, _ = sqd.configurations_from_strings(a.astype(np.int64), b.astype(np.int64), prob.norb)
    k = s.powers()[i // circuits]
    norm = float(np.linalg.norm(vec))
    tmp = path[:-4] + ".tmp.npz"
    np.savez(tmp, alpha=a, beta=b, k=k, seconds=seconds, products=s.last_products, norm=norm)
    os.replace(tmp, path)
    return dict(label=case["label"], seed=seed, circuit=i, k=k, seconds=round(seconds, 2), products=s.last_products,
                norm=norm, shots=n_shots, n_conf=int(len(confs)), pid=os.getpid())


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--case", action="append", required=True)
    ap.add_argument("--seeds", default="0,1,2")
    ap.add_argument("--circuits", type=int, default=100, help="circuits per Krylov power k")
    ap.add_argument("--powers", type=int, default=3, help="k = 1 .. K")
    ap.add_argument("--shots", type=int, default=1_000_000)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--keep-diagonal", action="store_true", help="draw the diagonal terms as well")
    ap.add_argument("--max-tasks", type=int, default=None)
    args = ap.parse_args(argv)

    cases = [parse_case(c) for c in args.case]
    for c in cases:
        if args.keep_diagonal:  # only then, so that the info.json of the earlier runs still matches
            c["keep_diagonal"] = True
    seeds = [int(x) for x in args.seeds.split(",")]
    n_circ = args.circuits * args.powers
    per = np.full(n_circ, args.shots // n_circ)
    per[: args.shots % n_circ] += 1
    out = Path(args.out)
    tasks, logs = [], {}
    for case in cases:
        d = out / case["label"]
        for seed in seeds:
            (d / f"s{seed}").mkdir(parents=True, exist_ok=True)
        info = dict(**case, num_randomizations=args.circuits, krylov_powers=list(range(1, args.powers + 1)), time=1.0,
                    filter_trivial=False, expm="lanczos", n_circuits=n_circ, shots=args.shots,
                    shots_per_circuit="shots // n_circuits, the first shots % n_circuits one more",
                    sample_rng="numpy default_rng([seed, circuit])", seeds=seeds)
        if (d / "info.json").exists():
            old = json.load(open(d / "info.json"))
            if {k: v for k, v in old.items() if k != "seeds"} != {k: v for k, v in info.items() if k != "seeds"}:
                raise SystemExit(f"{d}/info.json differs from this call")
            info["seeds"] = sorted(set(old["seeds"]) | set(seeds))
        json.dump(info, open(d / "info.json", "w"), indent=1)
        logs[case["label"]] = open(d / "circuits.jsonl", "a")
        for seed in seeds:
            for i in range(n_circ):
                path = d / f"s{seed}" / f"c{i:04d}.npz"
                if not path.exists():
                    tasks.append((case, seed, i, int(per[i]), str(path)))
    # longest circuits first (more groups), then seed by seed so that each seed's samples are complete early
    tasks.sort(key=lambda t: (-t[0]["groups"], t[1], t[0]["label"], t[2]))
    if args.max_tasks is not None:
        tasks = tasks[: args.max_tasks]
    print(json.dumps(dict(step="start", cases=[c["label"] for c in cases], seeds=seeds, tasks=len(tasks),
                          workers=args.workers)), flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(run_circuit, case, seed, i, n, args.circuits, args.powers, path)
                for case, seed, i, n, path in tasks]
        for done, f in enumerate(as_completed(futs), 1):
            rec = f.result()
            logs[rec["label"]].write(json.dumps(rec) + "\n")
            logs[rec["label"]].flush()
            print(json.dumps(dict(**rec, done=done, of=len(tasks), elapsed=round(time.time() - t0))), flush=True)
    print(json.dumps(dict(step="end", seconds=round(time.time() - t0))), flush=True)


if __name__ == "__main__":
    main()
