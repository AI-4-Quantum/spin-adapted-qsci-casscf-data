#!/bin/bash
# Study C, round 2 (Werner's go 2026-11-07: Fe2S2 Krylov states and scans, N2 CAS(10,20) Krylov states with
# 8 threads, SqDRIFT sizing; nice 10). One part per call, each started with nohup and its own PID file:
#   fe2s2_exact       exact-state scans of Fe2S2 (22,16), CSF subspace only (product counted, not solved): NO basis,
#                     split by occupation, split by projector; 10 seeds, 1 thread each
#   fe2s2_exact_det   the same with the alpha x beta product solved up to 2 M determinants, seeds 0-2, NO basis and
#                     occupation split, 4 threads each (PySCF's selected CI took 9 min for 152 000 determinants on
#                     one thread: Fe2S2's spin ladder makes its Davidson slow)
#   fe2s2_c1ref       lowest singlet of the C1 split-basis FCIDUMP (is the Ag ground state the lowest singlet?)
#   fe2s2_skqd        dt, Krylov states from the BS determinant (built in the split basis, stored in the NO basis;
#                     4 threads), then fe2s2_skqd_scans
#   fe2s2_skqd_scans  (waits for the Krylov states) SKQD scans in the NO and the occupation-split basis, as
#                     fe2s2_exact (10 seeds, CSF only) and fe2s2_exact_det (seeds 0-2, product solved)
#   n2_18_skqd        SKQD scans of N2 CAS(10,18) from the stored Krylov states (1 000 – 1 M and 3 M / 10 M shots)
#   n2_20_skqd        dt and Krylov states of N2 CAS(10,20) (8 threads), then its SKQD scan
#   sqdrift_probe     single SqDRIFT circuits on N2 CAS(10,18) and Fe2S2 (22,16) (first version: expm_multiply,
#                     stopped after the first circuit; rerun with --lanczos, see README)
# Changed 21:35 (fe2s2_exact split into CSF-only and det runs; fe2s2_skqd_scans) as a new file: the parts started
# 21:14 keep running the old copy.
set -u
R=$(cd "$(dirname "$0")/../.." && pwd)  # repository root
P=$R/prototype/study_c
FD=$P/fcidump/fe2s2_22_16
SC=$P/scans
SHM=/dev/shm/study_c
PY=$R/.venv/bin/python
BS=11111000001111110000011111111111   # split basis: alpha Fe1 3d + S 3p, beta Fe2 3d + S 3p
SHOTS=1000,3000,10000,30000,100000,300000,1000000
SEEDS=0,1,2,3,4,5,6,7,8,9
KF=$SHM/krylov/fe2s2_22_16_bs
cd $R && source setup/env.sh >/dev/null

threads() { export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=$1 RAYON_NUM_THREADS=$1 MKL_NUM_THREADS=$1; }
run() { local name=$1; shift; nice -n 10 /usr/bin/time -v -o $name.time "$@" > $name.out 2>&1; }

# fe2s2_scans SAMPLER_ARGS... : CSF-only scans (3 bases for exact, 2 for skqd) and det scans (seeds 0-2, 2 bases)
fe2s2_scans() {
    local tag=$1; shift
    local bases="no split_occupation"; [ $tag = exact ] && bases="no split_occupation split_projector"
    cd $SC
    for b in $bases; do
        local f=$FD/$b.FciDmp rot=""
        [ $b != no ] && rot="--state-rotation $FD/U_${b#split_}.npy"
        ( threads 1; run C_Fe2S2_${b}_$tag $PY $P/scan_c.py $f Fe2S2_22_16_$b C_Fe2S2_${b}_$tag.jsonl \
            --ref $SHM/fe2s2_final/ref $rot "$@" --seeds $SEEDS --shots $SHOTS --product-cap 0 ) &
    done
    for b in no split_occupation; do
        local f=$FD/$b.FciDmp rot=""
        [ $b != no ] && rot="--state-rotation $FD/U_${b#split_}.npy"
        ( threads 4; run C_Fe2S2_${b}_${tag}_det $PY $P/scan_c.py $f Fe2S2_22_16_$b C_Fe2S2_${b}_${tag}_det.jsonl \
            --ref $SHM/fe2s2_final/ref $rot "$@" --seeds 0,1,2 --shots $SHOTS --product-cap 2000000 ) &
    done
    wait
}

case $1 in
fe2s2_exact)
    fe2s2_scans exact --samplers exact ;;
fe2s2_c1ref)
    threads 4; cd $SHM/fe2s2_final
    run ref_c1_split_occupation $PY $P/reference.py $FD/split_occupation.FciDmp ref_c1_split_occupation ;;
fe2s2_skqd)
    threads 4; cd $SHM/fe2s2_final
    [ -s fe2s2_dt.json ] || run fe2s2_dt $PY $P/dt.py $FD/no.FciDmp ref fe2s2_dt || exit 1
    DT=$($PY -c "import json; print(json.load(open('fe2s2_dt.json'))['dt'])")
    run fe2s2_krylov $PY $P/krylov_c.py $FD/no.FciDmp $KF --dt $DT --reference $BS --rotation $FD/U_occupation.npy \
        || exit 1
    fe2s2_scans skqd --samplers skqd --skqd-states $KF ;;
fe2s2_skqd_scans)
    while pgrep -u $(id -u) -f "krylov_c.py .*$KF" > /dev/null; do sleep 60; done
    [ -s $KF/k15.npy ] || { echo "Krylov states incomplete"; exit 1; }
    fe2s2_scans skqd --samplers skqd --skqd-states $KF ;;
n2_18_skqd)
    threads 1; cd $SC; F=$P/fcidump/n2_cas10_18/n2.FciDmp; K=$SHM/krylov/n2_cas10_18_rhf
    run C_N2_cas10_18_skqd $PY $P/scan_c.py $F N2_cas10_18 C_N2_cas10_18_skqd.jsonl --ref $SHM/ref/n2_cas10_18 \
        --samplers skqd --skqd-states $K --seeds $SEEDS --shots $SHOTS &
    run C_N2_cas10_18_skqd_large $PY $P/scan_c.py $F N2_cas10_18 C_N2_cas10_18_skqd_large.jsonl \
        --ref $SHM/ref/n2_cas10_18 --samplers skqd --skqd-states $K --seeds $SEEDS --shots 3000000,10000000 \
        --product-cap 4000000 &
    wait ;;
n2_20_skqd)
    threads 8; F=$P/fcidump/n2_cas10_20/n2.FciDmp; K=$SHM/krylov/n2_cas10_20_rhf; cd $SHM/ref
    [ -s n2_cas10_20_dt.json ] || run n2_cas10_20_dt $PY $P/dt.py $F n2_cas10_20 n2_cas10_20_dt --rtol 1e-4 \
        --max-steps 40 || exit 1
    DT=$($PY -c "import json; print(json.load(open('n2_cas10_20_dt.json'))['dt'])")
    cd $SHM/krylov; run n2_cas10_20_rhf $PY $P/krylov_c.py $F $K --dt $DT || exit 1
    threads 1; cd $SC
    run C_N2_cas10_20_skqd $PY $P/scan_c.py $F N2_cas10_20 C_N2_cas10_20_skqd.jsonl --ref $SHM/ref/n2_cas10_20 \
        --samplers skqd --skqd-states $K --seeds $SEEDS --shots $SHOTS ;;
sqdrift_probe)
    threads 1; mkdir -p $SHM/probe; cd $SHM/probe
    run lz_n2_18 $PY $P/sqdrift_probe.py $P/fcidump/n2_cas10_18/n2.FciDmp $P/scans/sqdrift_probe_n2_18.jsonl \
        --groups 5,20,50 --powers 1,3 --circuits 2 --lanczos &
    run lz_fe2s2 $PY $P/sqdrift_probe.py $FD/no.FciDmp $P/scans/sqdrift_probe_fe2s2.jsonl --groups 5,20,50 \
        --powers 1,3 --circuits 2 --lanczos --reference $BS --rotation $FD/U_occupation.npy &
    wait ;;
*) echo "unknown part $1"; exit 1 ;;
esac
