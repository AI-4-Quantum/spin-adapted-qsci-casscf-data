#!/usr/bin/env python3
"""SqDRIFT circuits for a hardware run (project .venv; nothing is submitted).

Draws the circuits of tradeoff.py task SYSTEM_N<N>_plain_s<SEED> (diagonal terms kept, plain draws, k = 1-3, t = 1,
seed 1000 + SEED, per_k circuits per k), simplifies them exactly and compiles them onto the 20-qubit region of a
fresh LUCJ dry run (qpu_lucj_test.py --dry-run --tag ...) as tradeoff.compile_one (best ESP of merged/separate diagonal
gates and fixed/SABRE layout within the region). Per circuit: k, CZ, 2q depth, ESP, duration and the predicted
hardware fidelity F = 1.086 ESP exp(-t / 13.6 us) (tradeoff_fid.py).

Writes hw/<label>/circuits.qpy (QPY version 15, for ~/venvs/omq-qpu) and hw/<label>/circuits.json.

Usage: python hw_build.py SYSTEM N SEED --per-k 500 --run-dir ../runs/<SYSTEM>_ibm_chicago_1000000_sqd1211
"""

import argparse
import json
from pathlib import Path

import numpy as np

import hwlib as H
import tradeoff as T
from tradeoff_fid import fidelity

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("system")
    ap.add_argument("N", type=int)
    ap.add_argument("seed", type=int)
    ap.add_argument("--per-k", type=int, default=500)
    ap.add_argument("--run-dir", required=True)
    args = ap.parse_args()
    d = Path(args.run_dir)
    meta = json.loads((d / "meta_dryrun.json").read_text())
    snap = json.loads((d / "snapshot.json").read_text())
    assert meta["system"] == args.system, (meta["system"], args.system)
    phys = [int(q) for q in meta["physical_qubits"]]
    idx = {q: v for v, q in enumerate(phys)}
    edges = [(idx[a], idx[b]) for a, b in (e["q"] for e in snap["edges"]) if a in idx and b in idx]
    info = H.backend_info()
    prob, smp = H.sampler(args.system, args.N, args.per_k, seed=1000 + args.seed, **T.VARIANTS["plain"])
    fcs = smp.drawn_circuits(prob)
    from qiskit import qpy

    label = f"{args.system}_N{args.N}_s{args.seed}_k{args.per_k}"
    out = HERE / "hw" / label
    out.mkdir(parents=True, exist_ok=True)
    isas, rows = [], []
    for i, fc in enumerate(fcs):
        best = None
        for merge in (True, False):
            qc = H.to_qiskit(H.simplify(fc, None, merge=merge))
            for layout in ("fixed", "sabre"):
                c = H.transpile_region(qc, edges, layout=layout)
                r = H.esp_and_duration(c, snap, phys, info)
                r.update(merge=merge, layout=layout)
                if best is None or r["esp"] > best["esp"]:
                    best, isa = r, c
        r = best
        isa.name = f"sqdrift_{args.system}_N{args.N}_s{args.seed}_k{i // args.per_k + 1}_{i % args.per_k:03d}"
        isas.append(isa)
        rows.append(dict(index=i, k=i // args.per_k + 1, cz=r["cz"], depth2q=r["depth2q"], esp=r["esp"],
                         duration_s=r["duration_s"], fidelity=float(fidelity(r["esp"], r["duration_s"])),
                         merge=r["merge"], layout=r["layout"]))
    with open(out / "circuits.qpy", "wb") as f:
        qpy.dump(isas, f, version=15)
    cz = np.array([r["cz"] for r in rows])
    esp = np.array([r["esp"] for r in rows])
    F = np.array([r["fidelity"] for r in rows])
    dur = 1e6 * np.array([r["duration_s"] for r in rows])
    summary = dict(label=label, system=args.system, N=args.N, variant="plain", seed=1000 + args.seed, per_k=args.per_k,
                   n_circuits=len(rows), region=phys, run_dir=str(d), calibration_time=snap.get("calibration_time"),
                   snapshot_taken_at=snap.get("taken_at"), cz_mean=float(cz.mean()), cz_max=int(cz.max()),
                   esp_mean=float(esp.mean()), esp_median=float(np.median(esp)), esp_min=float(esp.min()),
                   duration_us_mean=float(dur.mean()), fidelity_mean=float(F.mean()), circuits=rows)
    (out / "circuits.json").write_text(json.dumps(summary, indent=1))
    print(f"{label}: {len(rows)} circuits, CZ mean {cz.mean():.0f} (max {cz.max()}), duration {dur.mean():.1f} us, "
          f"ESP mean {esp.mean():.3f}, predicted F mean {F.mean():.3f} -> {out}", flush=True)


if __name__ == "__main__":
    main()
