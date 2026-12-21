#!/bin/bash
# Study C, Fe2S2 CAS(22e,16o) in the high-spin ROHF orbitals (Werner 2026-12-11: no prior CASSCF at fixed orbitals, as
# Figs. 3-5): canonical (can) and split-localized (split) basis from fe2s2_22_16_rohf/make_bases.py. Same protocol as the
# CASSCF bases (run_round2.sh, run_round3.sh, run_sqdrift_d50.sh). Parts (each started with nohup, nice 19):
#   sqdrift   SqDRIFT samples, N = 50, diagonal terms kept, k = 1-3, 500 circuits per k, 1e6 shots, seeds 0-2, from the
#             local determinant (alpha: Fe1 3d + S 3p, beta: Fe2 3d + S 3p of the split basis), W workers; then the scans
#             (CSF seeds 0-2; alpha x beta product seed 0 up to 1e5 determinants), after the reference
#   main      (waits for the reference) exact-state scans (CSF: 10 seeds, 1e3-1e6; product: seeds 0-2 up to 2e6
#             determinants; CSF at 3e6 and 1e7 shots: seeds 0-2), SKQD Delta t, 16 Krylov states from the local
#             determinant (stored in the canonical basis), and the same scans for SKQD
# The reference (exact singlet in the canonical basis) is computed before: reference.py can.FciDmp ref in $SHM.
set -u
R=$(cd "$(dirname "$0")/../.." && pwd)  # repository root
P=$R/prototype/study_c
FD=$P/fe2s2_22_16_rohf
SC=$P/scans
SHM=/dev/shm/study_c/rohf22
PY=$R/.venv/bin/python
BS=11111000001111110000011111111111
SHOTS=1000,3000,10000,30000,100000,300000,1000000
SEEDS=0,1,2,3,4,5,6,7,8,9
KF=$SHM/krylov_bs
OUT=$P/samples_rohf22
cd $R && source setup/env.sh >/dev/null
threads() { export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=$1 RAYON_NUM_THREADS=$1 MKL_NUM_THREADS=$1; }
run() { local name=$1; shift; nice -n 19 /usr/bin/time -v -o $name.time "$@" > $name.out 2>&1; }
wait_ref() { while [ ! -s $SHM/ref.json ] || pgrep -u $(id -u) -f "reference.py $FD/can.FciDmp" > /dev/null; do sleep 60; done; }
rot() { [ $1 = split ] && echo "--state-rotation $FD/U_split.npy"; }

scans() {  # scans SAMPLER_TAG SAMPLER_ARGS...
    local tag=$1; shift
    cd $SC
    for b in can split; do
        ( threads 1; run C_Fe2S2_rohf_${b}_$tag $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_rohf_$b C_Fe2S2_rohf_${b}_$tag.jsonl \
            --ref $SHM/ref $(rot $b) "$@" --seeds $SEEDS --shots $SHOTS --product-cap 0 ) &
        ( threads 4; run C_Fe2S2_rohf_${b}_${tag}_det $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_rohf_$b \
            C_Fe2S2_rohf_${b}_${tag}_det.jsonl --ref $SHM/ref $(rot $b) "$@" --seeds 0,1,2 --shots $SHOTS --product-cap 2000000 ) &
        ( threads 1; run C_Fe2S2_rohf_${b}_${tag}_large $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_rohf_$b \
            C_Fe2S2_rohf_${b}_${tag}_large.jsonl --ref $SHM/ref $(rot $b) "$@" --seeds 0,1,2 --shots 3000000,10000000 --product-cap 0 ) &
    done
    wait
}

case $1 in
sqdrift)
    W=${2:-24}
    mkdir -p $OUT $SC/sqdrift; threads 1; cd $OUT
    run sample $PY $P/sqdrift_c.py $OUT --keep-diagonal --workers $W --seeds 0,1,2 --circuits 500 --powers 3 --shots 1000000 \
        --case rohf_can_g50:$FD/can.FciDmp:50:$BS:$FD/U_split.npy --case rohf_split_g50:$FD/split.FciDmp:50:$BS || exit 1
    for b in can split; do
        cp $OUT/rohf_${b}_g50/circuits.jsonl $SC/sqdrift/rohf_${b}_g50_circuits.jsonl
        cp $OUT/rohf_${b}_g50/info.json $SC/sqdrift/rohf_${b}_g50_info.json
    done
    wait_ref
    cd $SC
    for b in can split; do
        d=$OUT/rohf_${b}_g50; C=C_Fe2S2_rohf_${b}_sqdrift_g50
        run $C $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_rohf_$b $C.jsonl --ref $SHM/ref --samplers sqdrift \
            --sqdrift-samples $d --seeds 0,1,2 --shots $SHOTS --product-cap 0 &
        run ${C}_det $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_rohf_$b ${C}_det.jsonl --ref $SHM/ref --samplers sqdrift \
            --sqdrift-samples $d --seeds 0 --shots $SHOTS --product-cap 100000 &
    done
    wait ;;
main)
    wait_ref
    scans exact --samplers exact &
    threads 4; cd $SHM
    [ -s dt.json ] || run dt $PY $P/dt.py $FD/can.FciDmp ref dt || exit 1
    DT=$($PY -c "import json; print(json.load(open('dt.json'))['dt'])")
    run krylov $PY $P/krylov_c.py $FD/can.FciDmp $KF --dt $DT --reference $BS --rotation $FD/U_split.npy || exit 1
    scans skqd --samplers skqd --skqd-states $KF
    wait ;;
esac
echo "$(date '+%F %T') $1 done"
