#!/bin/bash
# Re-solve the alpha x beta product of exact samples, Fe2S2 CAS(22e,16o) split ROHF basis, 1e5 shots, seeds 0-2
# (scan_c.py with max_cycle 1000, max_space 30 did not converge): start from the converged 3e4-shot product vector,
# then max_cycle 3000, max_space 100; 4 threads each, nice 19.
P=$(cd "$(dirname "$0")" && pwd)
PY=$P/../../.venv/bin/python
FD=$P/fe2s2_22_16_rohf
SHM=/dev/shm/study_c/rohf22
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 RAYON_NUM_THREADS=4
mkdir -p $SHM/resolve
cd $P/scans
for s in 0 1 2; do
    name=C_Fe2S2_rohf_split_exact_det_resolve_s$s
    nice -n 19 /usr/bin/time -v -o $name.time $PY $P/resolve_det.py $FD/split.FciDmp Fe2S2_22_16_rohf_split \
        C_Fe2S2_rohf_split_exact_det_resolve.jsonl --ref $SHM/ref --state-rotation $FD/U_split.npy --seed $s \
        --shots 100000 --draw 1000000 --warm-shots 30000 --max-cycle 3000 --max-space 100 --civec $SHM/resolve/civec_s$s.npy \
        > $name.out 2>&1 &
done
wait
echo "$(date '+%F %T') resolve done"
