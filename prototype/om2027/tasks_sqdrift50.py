"""Reruns of the SqDRIFT examples of the supplementary material (N2 CAS(6e,6o) with 1000 shots, CAS(10e,10o) with
10000 shots, run_examples.sh) and of the CAS(10e,10o) run with 1000 shots quoted in Sec. III E (results_tests/*_1k),
with the diagonal terms kept and plain draws, N = 50, k = 1..3, 100 circuits per k (Werner's go 2026-12-02 after
pilot D). Otherwise as run_examples.sh: sqd-det, sampled determinants, accumulated, freeze 2e-6 after 3, seed 0.
Runner: prototype/study_a/run_tasks.py (tasks with "cmd"), output in runs_sqdrift50/.

Usage: python tasks_sqdrift50.py full|dry > tasks_sqdrift50[_dry].json   (dry: 3 RASSCF iterations, 5 circuits per k)
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE.parents[1]
RUN_CASE = str(R / "cluster/agent_kit/scripts/run_case.sh")
SQ50 = ["--sqdrift-groups", "50", "--sqdrift-k", "3", "--sqdrift-randomizations", "100", "--sqdrift-no-filter",
        "--sqdrift-keep-diagonal"]


def tasks(inputs=None):
    inputs = inputs or {"cas66": HERE / "n2_cas66.inp", "cas1010": HERE / "n2_cas1010.inp"}
    out = []
    for tag, inp, shots, est in (("cas66", "cas66", 1000, 30), ("cas1010", "cas1010", 10000, 1200),
                                 ("cas1010_1k", "cas1010", 1000, 1600)):
        cmd = [RUN_CASE, str(inputs[inp]), "socket", "--solver", "sqd-det", "--det-subspace", "sampled", "--accumulate",
               "--shots", str(shots), "--seed", "0", "--freeze-tol", "2e-6", "--freeze-after", "3",
               "--sampler", "sqdrift", *SQ50]
        out.append(dict(name=f"E_{tag}_sqdrift50", set="E", est_min=est, cmd=cmd))
    return out


if __name__ == "__main__":
    if sys.argv[1] == "dry":
        d = HERE / "dry_sqdrift50" / "inputs"
        d.mkdir(parents=True, exist_ok=True)
        inputs = {}
        for key in ("cas66", "cas1010"):
            src = HERE / f"n2_{key}.inp"
            text = re.sub(r"ITERation = 200 100", "ITERation = 3 100", src.read_text())
            assert "3 100" in text
            (d / src.name).write_text(text)
            inputs[key] = d / src.name
        t = tasks(inputs)
        for x in t:
            x["cmd"][x["cmd"].index("--sqdrift-randomizations") + 1] = "5"
            x["est_min"] = 5.0
    else:
        t = tasks()
    json.dump(t, sys.stdout, indent=1)
