"""Reduce one OpenMolcas + omq run to the essentials in results/ (kB range, for cruise-control fetches).

results/summary.txt      final energy, convergence, iterations, wall time, transport/solver
results/iterations.csv   RASSCF iteration energies and max rotation / BLB (from the OpenMolcas log)
results/solver.jsonl     per solver call: energies, subspace sizes, pruning, seconds (socket: server log;
                         file transport: the omq.json of the driver)

Usage: reduce_case.py NAME.log RESULTS_DIR [--server server.log] [--omq-json NAME.omq.json] [--wall SECONDS]
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

KEEP = ("request", "call", "seconds", "energies", "n_configurations", "n_csfs", "n_pruned", "n_sampled_configurations",
        "n_det_closure", "n_det_product", "n_used", "n_valid_n", "n_valid_ab", "shots", "spin_ladder", "sampler_energy",
        "sector", "frozen")


def iterations(log: str):
    rows, on = [], False
    for line in log.splitlines():
        if "RASSCF iterations: Energy and convergence" in line:
            on = True
        elif on and re.match(r"^ +\d+ +\d+ +\d+ +\d+ +-", line):
            f = line.split()
            rows.append((int(f[0]), float(f[4]), f[5].rstrip("*"), f[6].rstrip("*"), f[-1]))
        elif on and "onvergence after" in line:
            break
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("log")
    ap.add_argument("results")
    ap.add_argument("--server")
    ap.add_argument("--omq-json")
    ap.add_argument("--wall", default="?")
    ap.add_argument("--label", default="")
    a = ap.parse_args()
    out = Path(a.results)
    out.mkdir(parents=True, exist_ok=True)
    log = Path(a.log).read_text(errors="ignore") if Path(a.log).exists() else ""
    rows = iterations(log)
    with open(out / "iterations.csv", "w") as f:
        f.write("iter,energy,delta_e,max_rot,walltime\n")
        for r in rows:
            f.write(",".join(map(str, r)) + "\n")
    final = re.findall(r"RASSCF root number\s+1 Total energy:\s+(-?\d+\.\d+)", log)
    conv = re.findall(r"(No convergence|Convergence) after\s*(\d+)\s+iterations", log)
    errors = [l.strip() for l in log.splitlines() if "ERROR" in l][:5]
    calls = []
    if a.server and Path(a.server).exists():
        for line in Path(a.server).read_text(errors="ignore").splitlines():
            if line.startswith("[omq-socket] info "):
                rec = json.loads(line[len("[omq-socket] info "):])
                calls.append({k: rec[k] for k in KEEP if k in rec})
    elif a.omq_json and Path(a.omq_json).exists():
        for c in json.loads(Path(a.omq_json).read_text())["calls"]:
            calls.append({"call": c["call"], "seconds": c["seconds"], "energies": c["energies"],
                          **{k: c["metadata"][k] for k in KEEP if k in c["metadata"]}})
    with open(out / "solver.jsonl", "w") as f:
        for c in calls:
            f.write(json.dumps(c) + "\n")
    with open(out / "summary.txt", "w") as f:
        f.write(f"run {a.label}\n")
        f.write(f"final energy {final[-1] if final else 'none'}\n")
        f.write(f"convergence {' '.join(conv[-1]) if conv else 'none'}\n")
        f.write(f"rasscf iterations {len(rows)}\nsolver calls {len(calls)}\nwall seconds {a.wall}\n")
        if calls and "n_csfs" in calls[-1]:
            f.write(f"final subspace {calls[-1].get('n_configurations')} configurations / {calls[-1]['n_csfs']} CSFs\n")
        for e in errors:
            f.write(f"error: {e}\n")


if __name__ == "__main__":
    main()
