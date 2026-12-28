#!/bin/bash
# OpenMolcas 2027 contribution (2026-10-19): example CASSCF loops through the socket with the omq solvers.
# Werner's choices: determinant SQD (sqd-det) for the sample-based solvers; N2 CAS(6,6) with all five solvers,
# CAS(10,10) with the three sample sources. 1000 (CAS(6,6)) or 10000 (CAS(10,10)) shots per iteration, seed 0.
# SQD with two LUCJ layers, plus SQD from exact ground-state samples as the ideal reference (Werner, 2026-10-19;
# the first one-layer LUCJ runs are kept in results_tests/*_lucj1).
# Since 2026-10-20 (Werner): the SQD subspace holds only the sampled determinants (--det-subspace sampled, NECI-based
# solver); the alpha x beta product runs of 2026-10-19 are kept in results_tests/*_product.
# Freeze rule as in the single-author studies (2e-6 Eh over 3 calls): without it the sampled subspace keeps growing
# and RASSCF does not converge (CAS(10,10) SqDRIFT, 150+ iterations).
# Usage: run_examples.sh cas66|cas1010 ["tag tag ..."]   (default: all runs of that system)
# Paths default to the layout of the project repository (R = its root); set MOLCAS, OMQ_NECI_GUGA, OMQ_VENV,
# OMQ_WORK, OMQ_SOCKET_DIR or OMQ_RESULTS beforehand to override them.
here=$(cd "$(dirname "$0")" && pwd); R=$(cd "$here/../.." && pwd); tmp=${TMPDIR:-/tmp}
export MOLCAS=${MOLCAS:-$R/OpenMolcas/build} OMQ_NECI_GUGA=${OMQ_NECI_GUGA:-$R/build/neci-public/bin/guga_subspace_solver} \
       OMQ_VENV=${OMQ_VENV:-$R/.venv} OMQ_WORK=${OMQ_WORK:-${tmp%/}/omqw} OMQ_SOCKET_DIR=${OMQ_SOCKET_DIR:-$tmp} \
       OMQ_RESULTS=${OMQ_RESULTS:-$here/results} OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
only=" ${2:-} "
run() {  # tag transport [omq options]
  local tag=$1 tr=$2; shift 2
  if [ -n "${only// /}" ] && [[ "$only" != *" $tag "* ]]; then return; fi  # a run list was given, tag not in it
  local start=$(date +%s)
  OMQ_TAG=$tag "$R/cluster/rosi/run_case.sh" "$here/$inp" $tr "$@" > "$here/log_${inp%.inp}_$tag.txt" 2>&1
  echo "${inp%.inp} $tag $(( $(date +%s) - start ))s" >> "$here/done.txt"
}
case $1 in
  cas66) inp=n2_cas66.inp; shots=1000 ;;
  cas1010) inp=n2_cas1010.inp; shots=10000 ;;  # Werner, 2026-10-20: 1000 too few in CAS(10,10); 1000-sample runs in results_tests/*_1k
  *) echo "usage: $0 cas66|cas1010 [\"tag ...\"]" >&2; exit 2 ;;
esac
sqd=(--solver sqd-det --det-subspace sampled --accumulate --shots $shots --seed 0 --freeze-tol 2e-6 --freeze-after 3)
run native native
run sqd socket "${sqd[@]}" --sampler lucj --lucj-reps 2
run sqd_exact socket "${sqd[@]}" --sampler exact
run sqdrift socket "${sqd[@]}" --sampler sqdrift
run skqd socket "${sqd[@]}" --sampler skqd
if [ "$1" = cas66 ]; then
  run vqe socket --solver vqe --ansatz uccsd
  run varqite socket --solver varqite --ansatz uccsd
fi
# VQE/VarQITE with LUCJ were tried on 2026-10-20 and dropped (Werner): the linear method needs ~100 iterations per
# macroiteration with LUCJ (5-11 with UCCSD); stopped run in results_tests/stopped/.
