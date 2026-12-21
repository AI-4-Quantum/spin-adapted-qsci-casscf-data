#!/bin/bash
# Study C SqDRIFT rerun (Werner's go 2026-12-02 after pilot D, prototype/study_a_orbitals/collect_pilotD.out): diagonal
# terms kept, plain draws, N = 50, k = 1-3, 500 circuits per k, 1e6 shots, seeds 0-2, exponentials by Lanczos.
# Cost test (/dev/shm/study_c/sqdrift_d50_costtest, one circuit per k): 166 s (Fe2S2 NO), 88 s (split), 258 s (N2 CAS(10,18))
# per circuit, so ~640 core-h for the 3 x 3 x 1500 circuits. One sampling call for all three cases (W workers of 1 thread,
# N2 ~9 GB each; restartable: circuits with a file are skipped), then the scans of run_sqdrift.sh for N = 50:
# CSF subspace (seeds 0-2), alpha x beta product to 1e5 determinants (Fe2S2, seed 0), CSFs of the product configurations
# (Fe2S2 seed 0, cap 5e5; N2 seeds 0-2, product to 2e6 determinants, cap 1e6).
# Usage: nohup nice -n 19 bash run_sqdrift_d50.sh [W] > OUT/run.log 2>&1 &   (W default 10)
set -u
W=${1:-10}
R=$(cd "$(dirname "$0")/../.." && pwd)  # repository root
P=$R/prototype/study_c
FD=$P/fcidump/fe2s2_22_16
SC=$P/scans
OUT=$P/samples_d50
PY=$R/.venv/bin/python
BS=11111000001111110000011111111111   # split basis: alpha Fe1 3d + S 3p, beta Fe2 3d + S 3p
SHOTS=1000,3000,10000,30000,100000,300000,1000000
FREF=/dev/shm/study_c/fe2s2_final/ref
NREF=/dev/shm/study_c/ref/n2_cas10_18
cd $R && source setup/env.sh >/dev/null
mkdir -p $OUT $SC/sqdrift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { local name=$1; shift; /usr/bin/time -v -o $name.time "$@" > $name.out 2>&1; }

cd $OUT
run sample_d50 $PY $P/sqdrift_c.py $OUT --keep-diagonal --workers $W --seeds 0,1,2 --circuits 500 --powers 3 \
    --shots 1000000 \
    --case fe2s2_no_g50:$FD/no.FciDmp:50:$BS:$FD/U_occupation.npy \
    --case fe2s2_split_g50:$FD/split_occupation.FciDmp:50:$BS \
    --case n2_18_g50:$P/fcidump/n2_cas10_18/n2.FciDmp:50 || exit 1
for l in fe2s2_no_g50 fe2s2_split_g50 n2_18_g50; do
    cp $OUT/$l/circuits.jsonl $SC/sqdrift/${l}_d50_circuits.jsonl; cp $OUT/$l/info.json $SC/sqdrift/${l}_d50_info.json
done

cd $SC
for b in no split_occupation; do
    d=$OUT/fe2s2_${b%_occupation}_g50; F=$FD/$b.FciDmp; L=Fe2S2_22_16_$b; C=C_Fe2S2_${b}_sqdrift_g50
    run $C $PY $P/scan_c.py $F $L $C.jsonl --ref $FREF --samplers sqdrift --sqdrift-samples $d --seeds 0,1,2 \
        --shots $SHOTS --product-cap 0 &
    run ${C}_det $PY $P/scan_c.py $F $L ${C}_det.jsonl --ref $FREF --samplers sqdrift --sqdrift-samples $d --seeds 0 \
        --shots $SHOTS --product-cap 100000 &
    run ${C}_csfprod $PY $P/scan_c.py $F $L ${C}_csfprod.jsonl --samplers sqdrift --sqdrift-samples $d --ref $FREF \
        --seeds 0 --shots $SHOTS --product-cap 0 --csf-product-cap 500000 &
done
F=$P/fcidump/n2_cas10_18/n2.FciDmp; d=$OUT/n2_18_g50; C=C_N2_cas10_18_sqdrift_g50
run $C $PY $P/scan_c.py $F N2_cas10_18 $C.jsonl --ref $NREF --samplers sqdrift --sqdrift-samples $d --seeds 0,1,2 \
    --shots $SHOTS &
run ${C}_csfprod $PY $P/scan_c.py $F N2_cas10_18 ${C}_csfprod.jsonl --samplers sqdrift --sqdrift-samples $d --ref $NREF \
    --seeds 0,1,2 --shots $SHOTS --product-cap 2000000 --csf-product-cap 1000000 &
wait
echo "$(date '+%F %T') all done"
