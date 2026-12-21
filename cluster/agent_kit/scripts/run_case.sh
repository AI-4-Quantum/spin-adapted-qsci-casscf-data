#!/bin/bash
# Run one OpenMolcas CASSCF input with one external solver and transport, then reduce to results/.
#
# Usage: run_case.sh INPUT.inp TRANSPORT [omq solver options ...]
#   TRANSPORT  native | socket | file
#   The input contains the line "@SOLVER@", which becomes
#     native: nothing (OpenMolcas' own CI),
#     socket: "SOCKet" + a UNIX socket in node-local /tmp (omq serve runs next to OpenMolcas),
#     file:   the NECI dummy keywords of the existing external-solver handshake (omq run).
#   and optionally "@EXTRA@", replaced by $OMQ_RASSCF_EXTRA (literal \n sequences become new lines).
# On the cluster (cruise-control job directory): raw output stays in raw/<name>/ next to the job,
# the essentials go to results/<name>/ (summary.txt, iterations.csv, solver.jsonl; kB range).
# Environment: OMQ_ENV = the stack's env file (default on RoSI: /bigdata/casus/quantum/sw/milan/omq-stack/omq_env.sh,
#   written by the setup session: modules, venv, MOLCAS, OMQ_NECI_GUGA). Without it (local use), set MOLCAS,
#   OMQ_NECI_GUGA and OMQ_VENV yourself. OMQ_TAG (suffix of the run name), OMQ_RESULTS / OMQ_WORK / OMQ_SOCKET_DIR.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
inp=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
transport=$2
shift 2

OMQ_ENV=${OMQ_ENV:-/bigdata/casus/quantum/sw/milan/omq-stack/omq_env.sh}
if [ -f "$OMQ_ENV" ]; then
  source "$OMQ_ENV"   # modules + venv + MOLCAS + OMQ_NECI_GUGA (written by the setup session)
else
  : "${MOLCAS:?set OMQ_ENV, or MOLCAS, OMQ_NECI_GUGA and OMQ_VENV}" "${OMQ_VENV:?set OMQ_VENV}"
  source "$OMQ_VENV/bin/activate"
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-${OMP_NUM_THREADS:-2}}

name=$(basename "$inp" .inp)_${transport}${OMQ_TAG:+_$OMQ_TAG}
jobdir=${SLURM_SUBMIT_DIR:-}
if [ -n "$jobdir" ]; then results=$jobdir/results/$name; raw=$jobdir/raw/$name
else results=${OMQ_RESULTS:?set OMQ_RESULTS outside batch jobs}/$name; raw=$results; fi
work=${OMQ_WORK:-${TMPDIR:-/tmp}}/omq_$$   # keep paths short: OpenMolcas truncates long file names
mkdir -p "$results" "$raw" "$work"
extra=$(printf "%b" "${OMQ_RASSCF_EXTRA:-}")

case $transport in
  native) solver_lines="" ;;
  socket)
    sockdir=${OMQ_SOCKET_DIR:-/tmp}; sock=${sockdir%/}/omq_${SLURM_JOB_ID:-$$}.sock   # short path; no "//" (OM comment)
    solver_lines=$'SOCKet\n unix:'"$sock" ;;
  file) solver_lines=$'NECI\nGUGA\nTOTAlwalkers\n 1000\nRDMLinspace\n 1 1 1' ;;
  *) echo "transport must be native, socket or file" >&2; exit 2 ;;
esac
python - "$inp" "$work/$name.inp" "$solver_lines" "$extra" <<'PY'
import sys
src, dst, solver, extra = sys.argv[1:5]
open(dst, "w").write(open(src).read().replace("@SOLVER@", solver).replace("@EXTRA@", extra))
PY
for f in "$(dirname "$inp")"/*.xyz "$(dirname "$inp")"/*Orb; do [ -e "$f" ] && cp "$f" "$work/"; done
cd "$work"

t0=$(date +%s)
case $transport in
  native)
    MOLCAS_WORKDIR=$work MOLCAS_PROJECT=$name "$MOLCAS/pymolcas" "$name.inp" > "$name.log" 2>&1 || true ;;
  socket)
    rm -f "$sock"
    omq serve --listen "unix:$sock" "$@" > server.log 2>&1 &
    server=$!
    for _ in $(seq 120); do [ -S "$sock" ] && break; sleep 1; done
    OMQ_SESSION=$name MOLCAS_WORKDIR=$work MOLCAS_PROJECT=$name "$MOLCAS/pymolcas" "$name.inp" > "$name.log" 2>&1 || true
    kill "$server" 2>/dev/null || true
    wait "$server" 2>/dev/null || true
    rm -f "$sock" ;;
  file)
    omq run "$name.inp" --workroot "$work/wd" --molcas "$MOLCAS" "$@" > omq.out 2>&1 || true ;;
esac
t1=$(date +%s)

# raw output stays next to the job (cluster) / in the results dir (local)
cp "$name.inp" "$name.log" "$raw/" 2>/dev/null || true
cp server.log omq.out ./*.omq.json "$raw/" 2>/dev/null || true
cp "$name.RasOrb" "$name.rasscf.h5" "$raw/" 2>/dev/null || true   # final orbitals (kept since 2026-12-15)
python "$here/reduce_case.py" "$name.log" "$results" --server server.log --omq-json "$name.omq.json" \
       --wall $((t1 - t0)) --label "$name $transport $*" || true
cat "$results/summary.txt" 2>/dev/null || true
