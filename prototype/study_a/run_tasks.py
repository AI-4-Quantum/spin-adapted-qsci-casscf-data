"""Run study A tasks (tasks.py output) in parallel on ai4q: one core per task (OMP, OpenBLAS and rayon pools set to 1),
longest estimate first, at most --jobs at once. Resumable: a task with a .done marker is skipped.

Usage (from the repository, after `source setup/env.sh`):
  nohup python prototype/study_a/run_tasks.py TASKS.json OUTDIR --jobs 48 > OUTDIR/runner.log 2>&1 &

OUTDIR/results/NAME.jsonl  scan.py records          OUTDIR/logs/NAME.out, NAME.time  stdout/stderr, /usr/bin/time -v
OUTDIR/status.tsv          one line per finished task: name, exit code, wall s, peak RSS MB
OUTDIR/running.tsv         PID and start time of the running tasks (rewritten on every change)
Temporary NECI files go to /dev/shm/study_a_tmp/<study>_<OUTDIR name>/ (removed at the end if empty). A task with "cmd" (and
optional "env") runs that command instead of scan.py, with OMQ_TAG = its name, OMQ_RESULTS = OUTDIR/results and its own
OMQ_WORK below the temporary folder, removed when the task ends (study B: run_case.sh loops).
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

R = Path(__file__).resolve().parents[2]
SCAN = R / "cluster/agent_kit/studies/scan.py"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tasks")
    ap.add_argument("outdir")
    ap.add_argument("--jobs", type=int, default=48)
    ap.add_argument("--sets", help="only these sets, e.g. A1,A2,A3,A4,A5 (default: all)")
    args = ap.parse_args()
    out = Path(args.outdir).resolve()
    for d in ("results", "logs"):
        (out / d).mkdir(parents=True, exist_ok=True)
    tmp = Path("/dev/shm/study_a_tmp") / f"{out.parent.name}_{out.name}"
    tmp.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RAYON_NUM_THREADS="1", MKL_NUM_THREADS="1",
               TMPDIR=str(tmp))
    tasks = sorted(json.load(open(args.tasks)), key=lambda t: -t["est_min"])
    if args.sets:
        tasks = [t for t in tasks if t["set"] in args.sets.split(",")]
    todo = [t for t in tasks if not (out / "logs" / f"{t['name']}.done").exists()]
    print(f"{time.strftime('%F %T')} {len(todo)} of {len(tasks)} tasks to run, {args.jobs} at once, pid {os.getpid()}",
          flush=True)
    running = {}

    def write_running():
        with open(out / "running.tsv", "w") as f:
            for p, (t, t0) in running.items():
                f.write(f"{p.pid}\t{t['name']}\t{time.strftime('%T', time.localtime(t0))}\n")

    while todo or running:
        while todo and len(running) < args.jobs:
            t = todo.pop(0)
            timing = ["/usr/bin/time", "-v", "-o", str(out / "logs" / f"{t['name']}.time")]
            task_env = env
            if "cmd" in t:  # any command (study B: run_case.sh loops); own OpenMolcas scratch, removed afterwards
                work = tmp / t["name"]
                shutil.rmtree(work, ignore_errors=True)
                work.mkdir(parents=True)
                task_env = dict(env, OMQ_TAG=t["name"], OMQ_RESULTS=str(out / "results"), OMQ_WORK=str(work),
                                OMQ_SOCKET_DIR="/tmp", OMQ_ENV="/nonexistent", **t.get("env", {}))
                cmd = timing + t["cmd"]
            else:  # study A: one scan.py process
                res = out / "results" / f"{t['name']}.jsonl"
                res.unlink(missing_ok=True)  # scan.py appends
                seeds = ",".join(map(str, range(10) if t["seeds"] == "all" else t["seeds"]))
                cmd = timing + [sys.executable, str(SCAN), t["fcidump"], t["system"], str(res), "--seeds", seeds,
                                "--shots", t["shots"], *t["args"]]
            with open(out / "logs" / f"{t['name']}.cmd", "w") as f:
                f.write(" ".join(cmd) + "\n")
            p = subprocess.Popen(cmd, stdout=open(out / "logs" / f"{t['name']}.out", "w"), stderr=subprocess.STDOUT,
                                 env=task_env, cwd=str(out))
            running[p] = (t, time.time())
            write_running()
        time.sleep(2)
        for p in [p for p in running if p.poll() is not None]:
            t, t0 = running.pop(p)
            tm = (out / "logs" / f"{t['name']}.time").read_text() if (out / "logs" / f"{t['name']}.time").exists() else ""
            m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", tm)
            rc = p.returncode
            if "cmd" in t:
                shutil.rmtree(tmp / t["name"], ignore_errors=True)
            with open(out / "status.tsv", "a") as f:
                f.write(f"{t['name']}\t{rc}\t{time.time() - t0:.0f}\t{int(m.group(1)) // 1024 if m else -1}\n")
            if rc == 0:
                (out / "logs" / f"{t['name']}.done").touch()
            print(f"{time.strftime('%F %T')} {'done' if rc == 0 else f'FAILED rc={rc}'} {t['name']} "
                  f"{time.time() - t0:.0f} s; {len(todo)} waiting, {len(running)} running", flush=True)
            write_running()
    try:
        tmp.rmdir()
    except OSError:
        print(f"temporary files left in {tmp}", flush=True)
    print(f"{time.strftime('%F %T')} all finished", flush=True)


if __name__ == "__main__":
    main()
