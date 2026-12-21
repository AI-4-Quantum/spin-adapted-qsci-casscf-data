#!/usr/bin/env python3
"""SqDRIFT hardware runs on ibm_chicago (~/venvs/omq-qpu): circuits of hw_build.py (hw/<label>/circuits.qpy).

  --run LABEL:SHOTS   total shots of a run (repeatable); every circuit gets ceil(SHOTS / circuits) shots. A run is
                      split into jobs of at most max_experiments circuits and at most --max-job-s estimated seconds
                      (the jobs are capped at 60 s by the sampler)
  --mode dry          map the region circuits onto the physical qubits, check the region against the current
                      calibration, estimate the QPU time per job and print the time left; submits nothing
  --mode qpu          the same, then submit all jobs (SamplerV2, XY4 dynamical decoupling, 60 s cap each); the job IDs
                      are written to hw/<label>/jobs.json at once, then the shots, usage and metrics are fetched.
                      Refused if a region fails the thresholds or the instance would have less than --min-left-s left.

QPU-time model (measured on chicago): 36 us per shot for a 6.7 us circuit, plus the extra circuit duration per shot;
3 s per job; at most 0.005 s per circuit (overhead jobs, 2026-12-11). Nothing secret is printed or stored.
"""

import argparse
import datetime as dt
import json
import logging
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import qpu_lucj_test as Q  # noqa: E402
from overhead_submit import check_region  # noqa: E402

MEASURED_PER_SHOT = 36e-6
LUCJ_CIRCUIT_S = 6.7e-6
PER_JOB_S = 3.0
PER_CIRCUIT_S = 0.005


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def estimate(dur, shots):
    return float(shots * (MEASURED_PER_SHOT + (np.asarray(dur) - LUCJ_CIRCUIT_S)).sum() + PER_JOB_S
                 + len(dur) * PER_CIRCUIT_S)


def split(n, dur, shots, max_exp, max_s):
    """Consecutive circuit blocks (all k mixed per job is not needed: the shots are pooled afterwards)."""
    per_circ = shots * (MEASURED_PER_SHOT + (np.asarray(dur) - LUCJ_CIRCUIT_S)) + PER_CIRCUIT_S
    n_jobs = max(math.ceil(n / max_exp), math.ceil((per_circ.sum() + PER_JOB_S) / (max_s - PER_JOB_S)))
    while True:
        blocks = np.array_split(np.arange(n), n_jobs)
        if all(len(b) <= max_exp and estimate(dur[b], shots) <= max_s for b in blocks):
            return [b.tolist() for b in blocks]
        n_jobs += 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", action="append", required=True, help="LABEL:TOTAL_SHOTS")
    ap.add_argument("--mode", required=True, choices=["dry", "qpu"])
    ap.add_argument("--backend", default="ibm_chicago")
    ap.add_argument("--account-name", required=True, help="name of a saved IBM Quantum account")
    ap.add_argument("--max-job-s", type=float, default=35.0)
    ap.add_argument("--min-left-s", type=float, default=300.0)
    args = ap.parse_args()
    logging.getLogger("qiskit_ibm_runtime").setLevel(logging.ERROR)
    from qiskit import qpy, transpile
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2

    service = QiskitRuntimeService(name=args.account_name)
    backend = service.backend(args.backend)
    max_exp = int(backend.configuration().max_experiments)
    runs = []
    for spec in args.run:
        label, total = spec.split(":")
        d = HERE / "hw" / label
        meta = json.loads((d / "circuits.json").read_text())
        with open(d / "circuits.qpy", "rb") as f:
            circs = qpy.load(f)
        phys = meta["region"]
        isa = []
        for c in circs:
            m = transpile(c, backend=backend, initial_layout=phys, optimization_level=0, seed_transpiler=1)
            n_in = sum(i.operation.num_qubits == 2 for i in c.data)
            n_out = sum(i.operation.num_qubits == 2 for i in m.data)
            assert n_out == n_in, (c.name, n_in, n_out)  # region circuits use region couplers only: no routing
            isa.append(m)
        dur = np.array([r["duration_s"] for r in meta["circuits"]])
        shots = math.ceil(float(total) / len(isa))
        blocks = split(len(isa), dur, shots, max_exp, args.max_job_s)
        jobs = [dict(circuits=b, shots=shots, total_shots=shots * len(b), estimate_s=estimate(dur[b], shots))
                for b in blocks]
        runs.append(dict(label=label, dir=d, meta=meta, isa=isa, jobs=jobs, region_issues=check_region(backend, phys)))
    left = service.usage().get("usage_remaining_seconds")
    est = sum(j["estimate_s"] for r in runs for j in r["jobs"])
    rec = dict(time=now(), mode=args.mode, backend=backend.name, pending_jobs=backend.status().pending_jobs,
               usage_left_before_s=left, estimate_total_s=est, runs={})
    for r in runs:
        m = r["meta"]
        rec["runs"][r["label"]] = dict(
            n_circuits=len(r["isa"]), shots_per_circuit=r["jobs"][0]["shots"],
            total_shots=sum(j["total_shots"] for j in r["jobs"]), n_jobs=len(r["jobs"]),
            estimate_s=sum(j["estimate_s"] for j in r["jobs"]),
            jobs=[dict(n_circuits=len(j["circuits"]), total_shots=j["total_shots"], estimate_s=round(j["estimate_s"], 1))
                  for j in r["jobs"]],
            region=m["region"], calibration_time_build=m["calibration_time"], region_issues=r["region_issues"],
            cz_mean=m["cz_mean"], cz_max=m["cz_max"], esp_mean=m["esp_mean"], duration_us_mean=m["duration_us_mean"],
            fidelity_mean=m["fidelity_mean"])
    print(json.dumps({k: v for k, v in rec.items() if k != "time"}, indent=1, default=str))
    if args.mode == "dry":
        for r in runs:
            (r["dir"] / "dryrun.json").write_text(json.dumps(dict(rec, runs={r["label"]: rec["runs"][r["label"]]}),
                                                             indent=1, default=str))
        print(f"dry run: nothing submitted; {est:.0f} s estimated, {left} s left -> {left - est:.0f} s after")
        return
    bad = {r["label"]: r["region_issues"] for r in runs if r["region_issues"]}
    if bad:
        raise SystemExit(f"regions with qubits or couplers above the thresholds: {bad}")
    if left is None or left - est < args.min_left_s:
        raise SystemExit(f"{left} s left, {est:.0f} s estimated: would go below --min-left-s {args.min_left_s}")
    handles = []
    for r in runs:
        ids = []
        for n, j in enumerate(r["jobs"]):
            sampler = SamplerV2(mode=backend)
            sampler.options.dynamical_decoupling.enable = True
            sampler.options.dynamical_decoupling.sequence_type = "XY4"
            sampler.options.environment.job_tags = ["omq-sqdrift-hw"]
            sampler.options.max_execution_time = Q.MAX_EXECUTION_TIME
            job = sampler.run([r["isa"][i] for i in j["circuits"]], shots=j["shots"])
            ids.append(dict(job=n, job_id=job.job_id(), submitted_at=now(), n_circuits=len(j["circuits"]),
                            first_circuit=j["circuits"][0], shots=j["shots"], estimate_s=j["estimate_s"]))
            (r["dir"] / "jobs.json").write_text(json.dumps(ids, indent=1))
            handles.append((r, n, job, ids))
            print(f"{r['label']} job {n}: {job.job_id()} submitted", flush=True)
    for r, n, job, ids in handles:
        res = job.result()
        circ = r["jobs"][n]["circuits"]
        bits = {f"c{i:04d}": np.array(res[p].data.meas.get_bitstrings()) for p, i in enumerate(circ)}
        np.savez_compressed(r["dir"] / f"bitstrings_j{n}.npz", **bits)
        spans = getattr(res.metadata.get("execution", {}), "get", lambda *_: None)("execution_spans")
        m = job.metrics() or {}  # timing keys only: nothing about the account or instance is stored
        ids[n].update(usage_s=job.usage(), status=str(job.status()),
                      metrics={k: m.get(k) for k in ("timestamps", "usage", "bss", "num_circuits")},
                      execution_spans=str(spans) if spans is not None else None)
        (r["dir"] / "jobs.json").write_text(json.dumps(ids, indent=1, default=str))
        print(f"{r['label']} job {n}: usage {ids[n]['usage_s']} s", flush=True)
    rec["left_after_s"] = service.usage().get("usage_remaining_seconds")
    for r in runs:
        (r["dir"] / "run.json").write_text(json.dumps(dict(rec, runs={r["label"]: rec["runs"][r["label"]]}), indent=1,
                                                      default=str))
    print(f"done; {rec['left_after_s']} s left", flush=True)


if __name__ == "__main__":
    main()
