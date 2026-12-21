#!/usr/bin/env python3
"""Qubit region for a SqDRIFT hardware run, chosen with the SqDRIFT circuits themselves (project .venv; reads a
calibration snapshot of qpuplan.snapshot.take_snapshot, nothing is submitted; no LUCJ circuit is involved).

Candidates: every rectangular block of 2n qubits of the square lattice (h x w with h * w = 2n, e.g. 4 x 8 and 8 x 4 for
32 qubits), without qubits whose readout error is >= 10 % or sx error >= 1 % and without couplers with CZ error >= 2 %
(the thresholds of qpu_lucj_test.py); blocks that these exclusions disconnect are dropped. For every block, a sample of
the drawn SqDRIFT circuits (exactly simplified, hwlib.simplify, merged diagonal gates) is compiled into the block with
Qiskit (optimization level 3, SABRE layout and routing on the block's couplers), and the block with the highest mean
predicted fidelity F = 1.086 ESP exp(-t / 13.6 us) of the sample is chosen.

Writes RUN_DIR/meta_dryrun.json (system, physical_qubits = the chosen block, for hw_build.py), RUN_DIR/snapshot.json and
RUN_DIR/placement.json (all blocks with mean F, ESP, CZ count and duration of the sample).

Usage: python hw_place.py SYSTEM N SEED --run-dir ../runs/<dir with one snapshot ibm_chicago_*.json> [--sample-per-k 10]
       [--workers 8]
"""

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import hwlib as H
import tradeoff as T
from tradeoff_fid import fidelity

HERE = Path(__file__).resolve().parent
CZ_THR, RO_THR, SX_THR = 0.02, 0.10, 0.01
NCOL = 10
_STATE = {}


def blocks(snap, nq):
    """Candidate blocks: (shape, qubits in row-major order, couplers among them in block indices)."""
    nrow = snap["num_qubits"] // NCOL
    q = snap["qubits"]
    bad = {x["id"] for x in q if (x["readout_error"] or 1) >= RO_THR or (x["sx_error"] or 0) >= SX_THR}
    err = {tuple(sorted(e["q"])): (e["error"] if e["error"] is not None else 1.0) for e in snap["edges"]}
    out = []
    for h in range(1, nrow + 1):
        if nq % h or nq // h > NCOL:
            continue
        w = nq // h
        for r0 in range(nrow - h + 1):
            for c0 in range(NCOL - w + 1):
                qs = [NCOL * (r0 + r) + c0 + c for r in range(h) for c in range(w)]
                if bad & set(qs):
                    continue
                idx = {p: i for i, p in enumerate(qs)}
                edges = [(idx[a], idx[b]) for (a, b), e in err.items() if a in idx and b in idx and e < CZ_THR]
                import rustworkx as rx

                g = rx.PyGraph()
                g.add_nodes_from(range(nq))
                g.add_edges_from_no_data(edges)
                if rx.is_connected(g):
                    out.append((f"{h}x{w}", qs, edges))
    return out


def _init(system, N, per_k, seed, pick, snap):
    prob, smp = H.sampler(system, N, per_k, seed=seed, **T.VARIANTS["plain"])
    fcs = smp.drawn_circuits(prob)
    _STATE.update(qcs=[H.to_qiskit(H.simplify(fcs[i], None, merge=True)) for i in pick], snap=snap, info=H.backend_info())


def _score(block):
    shape, qs, edges = block
    rows = []
    for qc in _STATE["qcs"]:
        c = H.transpile_region(qc, edges, layout="sabre")
        r = H.esp_and_duration(c, _STATE["snap"], qs, _STATE["info"])
        rows.append((r["esp"], r["duration_s"], r["cz"], float(fidelity(r["esp"], r["duration_s"]))))
    a = np.array(rows)
    return dict(shape=shape, qubits=qs, F_mean=float(a[:, 3].mean()), esp_mean=float(a[:, 0].mean()),
                cz_mean=float(a[:, 2].mean()), duration_us_mean=float(1e6 * a[:, 1].mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("system")
    ap.add_argument("N", type=int)
    ap.add_argument("seed", type=int)
    ap.add_argument("--per-k", type=int, default=500)
    ap.add_argument("--sample-per-k", type=int, default=10)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--run-dir", required=True)
    args = ap.parse_args()
    t0 = time.time()
    d = Path(args.run_dir)
    (sp,) = sorted(d.glob("ibm_chicago_*.json"))
    snap = json.loads(sp.read_text())
    prob, _, _ = H.system(args.system)
    nq = 2 * prob.norb
    cand = blocks(snap, nq)
    pick = [k * args.per_k + i for k in range(3) for i in range(args.sample_per_k)]
    print(f"{args.system}: {len(cand)} candidate blocks of {nq} qubits, {len(pick)} sample circuits, {args.workers} workers",
          flush=True)
    with ProcessPoolExecutor(args.workers, initializer=_init,
                             initargs=(args.system, args.N, args.per_k, 1000 + args.seed, pick, snap)) as ex:
        res = sorted(ex.map(_score, cand), key=lambda r: -r["F_mean"])
    best = res[0]
    (d / "snapshot.json").write_text(json.dumps(snap))
    (d / "meta_dryrun.json").write_text(json.dumps(dict(
        system=args.system, physical_qubits=best["qubits"], placement="block with the highest mean predicted fidelity "
        "of a sample of the SqDRIFT circuits (hw_place.py)", snapshot_taken_at=snap["taken_at"],
        calibration_time=snap["calibration_time"]), indent=1))
    (d / "placement.json").write_text(json.dumps(dict(system=args.system, N=args.N, seed=1000 + args.seed,
                                                      sample_circuits=len(pick), snapshot=sp.name, blocks=res,
                                                      seconds=round(time.time() - t0, 1)), indent=1))
    for r in res[:5]:
        print(f"  {r['shape']} {r['qubits'][0]:3d}..{r['qubits'][-1]:3d}: F {r['F_mean']:.3f}, ESP {r['esp_mean']:.3f}, "
              f"CZ {r['cz_mean']:.0f}, {r['duration_us_mean']:.1f} us")
    print(f"best: {best['shape']} block {best['qubits']} -> {d} ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
