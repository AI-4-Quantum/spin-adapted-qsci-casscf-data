#!/bin/bash
# Study C, round 3 (Werner's go 2026-11-09): one part per call, started with nohup, nice 10, 1 thread per scan.
#   csfprod   the CSF space on the configurations of the alpha x beta product (scan_c.py --csf-product-cap), as study
#             A's csf_prod curve: N2 CAS(10,18) exact, SKQD and SqDRIFT samples, seeds 0-2, up to 1 M CSFs (product
#             solved again up to 2 M determinants); Fe2S2 (22,16) all nine sample sets, seed 0, up to 500 000 CSFs
#             (the C1 split basis needs ~75 kB per CSF in the GUGA solve), product counted only. 12 scans, 3 at a time
#   large     3 M and 10 M shots: Fe2S2 exact and SKQD in the NO and occupation-split basis (seeds 0-2, CSF only);
#             N2 CAS(10,20) exact (seeds 0-9, product up to 4 M as for CAS(10,18)), and its SKQD samples once the
#             Krylov states of run_round2.sh n2_20_skqd are complete
set -u
R=$(cd "$(dirname "$0")/../.." && pwd)  # repository root
P=$R/prototype/study_c
FD=$P/fcidump/fe2s2_22_16
SC=$P/scans
SHM=/dev/shm/study_c
PY=$R/.venv/bin/python
SHOTS=1000,3000,10000,30000,100000,300000,1000000
KF=$SHM/krylov/fe2s2_22_16_bs
cd $R && source setup/env.sh >/dev/null
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { local name=$1; shift; nice -n 10 /usr/bin/time -v -o $name.time "$@" > $name.out 2>&1; }

case $1 in
csfprod)
    cd $SC
    N2=$P/fcidump/n2_cas10_18/n2.FciDmp
    n2="$PY $P/scan_c.py $N2 N2_cas10_18"
    n2a="--ref $SHM/ref/n2_cas10_18 --seeds 0,1,2 --shots $SHOTS --product-cap 2000000 --csf-product-cap 1000000"
    fe="--ref $SHM/fe2s2_final/ref --seeds 0 --shots $SHOTS --product-cap 0 --csf-product-cap 500000"
    rot="--state-rotation $FD/U_occupation.npy"
    {
    echo "C_N2_cas10_18_exact_csfprod $n2 C_N2_cas10_18_exact_csfprod.jsonl --samplers exact $n2a"
    echo "C_N2_cas10_18_skqd_csfprod $n2 C_N2_cas10_18_skqd_csfprod.jsonl --samplers skqd --skqd-states $SHM/krylov/n2_cas10_18_rhf $n2a"
    echo "C_N2_cas10_18_sqdrift_g20_csfprod $n2 C_N2_cas10_18_sqdrift_g20_csfprod.jsonl --samplers sqdrift --sqdrift-samples $SHM/sqdrift/n2_18_g20 $n2a"
    for b in no split_occupation split_projector; do
        r=""; [ $b != no ] && r="--state-rotation $FD/U_${b#split_}.npy"
        echo "C_Fe2S2_${b}_exact_csfprod $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_$b C_Fe2S2_${b}_exact_csfprod.jsonl --samplers exact $r $fe"
    done
    for b in no split_occupation; do
        r=""; [ $b != no ] && r="$rot"
        echo "C_Fe2S2_${b}_skqd_csfprod $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_$b C_Fe2S2_${b}_skqd_csfprod.jsonl --samplers skqd --skqd-states $KF $r $fe"
        for g in 5 20; do
            echo "C_Fe2S2_${b}_sqdrift_g${g}_csfprod $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_$b C_Fe2S2_${b}_sqdrift_g${g}_csfprod.jsonl --samplers sqdrift --sqdrift-samples $SHM/sqdrift/fe2s2_${b%_occupation}_g$g $fe"
        done
    done
    } > csfprod_queue.txt
    # NAME CMD... -> nice/time wrapper; 3 scans at a time
    xargs -d '\n' -P 3 -I{} bash -c 'set -- {}; name=$1; shift; nice -n 10 /usr/bin/time -v -o $name.time "$@" > $name.out 2>&1' \
        < csfprod_queue.txt
    rm csfprod_queue.txt ;;
large)
    cd $SC
    L=3000000,10000000
    for b in no split_occupation; do
        r=""; [ $b != no ] && r="--state-rotation $FD/U_occupation.npy"
        run C_Fe2S2_${b}_exact_large $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_$b C_Fe2S2_${b}_exact_large.jsonl \
            --ref $SHM/fe2s2_final/ref --samplers exact $r --seeds 0,1,2 --shots $L --product-cap 0 &
        run C_Fe2S2_${b}_skqd_large $PY $P/scan_c.py $FD/$b.FciDmp Fe2S2_22_16_$b C_Fe2S2_${b}_skqd_large.jsonl \
            --ref $SHM/fe2s2_final/ref --samplers skqd --skqd-states $KF $r --seeds 0,1,2 --shots $L --product-cap 0 &
    done
    F=$P/fcidump/n2_cas10_20/n2.FciDmp; K=$SHM/krylov/n2_cas10_20_rhf
    run C_N2_cas10_20_exact_large $PY $P/scan_c.py $F N2_cas10_20 C_N2_cas10_20_exact_large.jsonl \
        --ref $SHM/ref/n2_cas10_20 --samplers exact --seeds 0,1,2,3,4,5,6,7,8,9 --shots $L --product-cap 4000000 &
    (   # SKQD once the Krylov states are complete
        while pgrep -u $(id -u) -f "krylov_c.py .*$K" > /dev/null; do sleep 120; done
        [ -s $K/k15.npy ] || { echo "N2 CAS(10,20) Krylov states incomplete" > C_N2_cas10_20_skqd_large.out; exit 1; }
        run C_N2_cas10_20_skqd_large $PY $P/scan_c.py $F N2_cas10_20 C_N2_cas10_20_skqd_large.jsonl \
            --ref $SHM/ref/n2_cas10_20 --samplers skqd --skqd-states $K --seeds 0,1,2,3,4,5,6,7,8,9 --shots $L \
            --product-cap 4000000 ) &
    wait ;;
*) echo "unknown part $1"; exit 1 ;;
esac
