#!/usr/bin/env python3
"""Shots of the SqDRIFT hardware runs (hw/<label>/bitstrings_j*.npz from hw_submit.py; project .venv).

Per run: fraction of shots with (N_alpha, N_beta) right, measured fidelity F (corrected for the fraction p0 of random
bitstrings with the right numbers) against the predicted F = 1.086 ESP exp(-t / 13.6 us), and the CSF-SQD error of
the shots (post-selection on the electron numbers) for growing shot subsets (the first m shots of every circuit).
Qubits 0..n-1 (rightmost bits) = alpha, n..2n-1 = beta. Writes hw/<label>/analysis.json and hw/summary_hw.md.

Usage: python hw_analyse.py LABEL [LABEL ...]   (summary of all analysed runs: python hw_analyse.py --summary)
"""

import json
import sys
from math import comb
from pathlib import Path

import numpy as np

import hwlib as H

HERE = Path(__file__).resolve().parent


def load(d):
    bits = {}
    for f in sorted(d.glob("bitstrings_j*.npz")):
        z = np.load(f)
        bits.update({int(k[1:]): z[k] for k in z.files})
    return bits


def analyse(label, guga):
    d = HERE / "hw" / label
    meta = json.loads((d / "circuits.json").read_text())
    system = meta["system"]
    prob, _, _ = H.system(system)
    n, (na, nb) = prob.norb, prob.nelec_ab
    e_ref = json.loads((HERE / "e_ref.json").read_text())[system]
    bits = load(d)
    idx = sorted(bits)
    esp = np.array([meta["circuits"][i]["esp"] for i in idx])
    Fp = np.array([meta["circuits"][i]["fidelity"] for i in idx])
    p0 = comb(n, na) * comb(n, nb) / 2 ** (2 * n)
    ab = {i: (np.array([int(s[n:], 2) for s in bits[i]], np.int64), np.array([int(s[:n], 2) for s in bits[i]], np.int64))
          for i in idx}
    good = np.array([((np.bitwise_count(a) == na) & (np.bitwise_count(b) == nb)).sum() for a, b in ab.values()])
    tot = np.array([len(bits[i]) for i in idx])
    v = good.sum() / tot.sum()
    out = dict(label=label, system=system, circuits=len(idx), shots=int(tot.sum()), shots_per_circuit=int(tot.max()),
               valid=float(v), F_measured=float((v - p0) / (1 - p0)), F_predicted=float(Fp.mean()),
               esp_mean=float(esp.mean()), e_ref=e_ref, scan=[])
    per = int(tot.max())
    steps = sorted({m for m in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, per) if m <= per})
    for m in steps:
        a = np.concatenate([ab[i][0][:m] for i in idx])
        b = np.concatenate([ab[i][1][:m] for i in idx])
        r = H.csf_error(prob, guga, a, b, e_ref)
        out["scan"].append(dict(shots_per_circuit=m, shots=int(len(a)), **r))
        print(label, m, len(a), None if r["err"] is None else round(1e3 * r["err"], 3), r["n_csf"], flush=True)
    (d / "analysis.json").write_text(json.dumps(out, indent=1, default=float))
    return out


def main():
    if sys.argv[1:] != ["--summary"]:
        guga = H.guga_solver()
        for label in sys.argv[1:]:
            analyse(label, guga)
    res = [json.loads(f.read_text()) for f in sorted((HERE / "hw").glob("*/analysis.json"))]
    lines = ["# SqDRIFT on ibm_chicago: hardware shots", "",
             "| run | circuits | shots | valid | F measured | F predicted | ESP mean | error mH / CSFs (all shots) |",
             "|---|---|---|---|---|---|---|---|"]
    for r in res:
        last = r["scan"][-1]
        err = "–" if last["err"] is None else f"{1e3 * last['err']:.2f} / {last['n_csf']}"
        lines.append(f"| {r['label']} | {r['circuits']} | {r['shots']} | {r['valid']:.3f} | {r['F_measured']:.3f} | "
                     f"{r['F_predicted']:.3f} | {r['esp_mean']:.3f} | {err} |")
    for r in res:
        lines += ["", f"## {r['label']}: error against shots (first m shots of every circuit)", "",
                  "| shots per circuit | shots | error mH | CSFs | configurations |", "|---|---|---|---|---|"]
        for s in r["scan"]:
            err = "–" if s["err"] is None else f"{1e3 * s['err']:.3f}"
            lines.append(f"| {s['shots_per_circuit']} | {s['shots']} | {err} | {s['n_csf']} | {s['n_conf']} |")
    (HERE / "hw" / "summary_hw.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
