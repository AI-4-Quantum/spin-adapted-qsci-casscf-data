#!/bin/bash
# Retiming of the Table S1 sets (tab:si_cost) with the released standalone GUGA subspace solver v1.0.0
# (build/gss-v1.0.0, built from the tag with the default Release flags), one set at a time on one core,
# with /usr/bin/time for the peak memory and a log of the machine load every 60 s.
# Inputs: inputs/<set>/input (output_dir rewritten); results: runs_v1/<set>/{result,time.txt,solver.out};
# load log: runs_v1/load.log; progress: runs_v1/bench.log.
# Usage: nice -n 19 bash run_bench_v1.sh
set -u
H=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$H/../.." && pwd)
BIN=$R/build/gss-v1.0.0/build/bin/guga_subspace_solver
OUT=$H/runs_v1
SETS="n2_18_sampled_1e4 n2_18_sampled_1e5 n2_18_sampled_1e6 n2_18_sampled_1e7 n2_18_product_1e6
fe_rohf_split_sampled_1e4 fe_rohf_split_sampled_1e5 fe_rohf_split_sampled_1e6 fe_rohf_split_sampled_1e7
fe_rohf_split_product_1e4
fe_rohf_can_sampled_1e4 fe_rohf_can_sampled_1e5 fe_rohf_can_sampled_1e6 fe_rohf_can_sampled_1e7
fe_rohf_can_product_1e4"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$OUT"
( while true; do echo "$(date +%T) $(cut -d' ' -f1-3 /proc/loadavg)"; sleep 60; done ) >> "$OUT/load.log" &
LOADPID=$!
trap 'kill $LOADPID 2>/dev/null' EXIT
echo "$(date +%F_%T) start, solver $BIN" >> "$OUT/bench.log"
for s in $SETS; do
    d=$OUT/$s
    mkdir -p "$d"
    # output_dir: this run; <repo> in the FCIDUMP path (data repository copies): the root of this repository
    sed -e "s|^# output_dir .*|# output_dir $d|" -e "s|^# fcidump <repo>/|# fcidump $R/|" "$H/inputs/$s/input" > "$d/input"
    ( cd "$d" && /usr/bin/time -v -o time.txt "$BIN" input > solver.out 2>&1 )
    echo "$(date +%T) $s exit $?" >> "$OUT/bench.log"
done
echo "$(date +%F_%T) done" >> "$OUT/bench.log"
