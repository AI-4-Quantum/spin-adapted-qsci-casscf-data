#!/bin/bash
# dump.sh INPUT ORBITALS NAME: FCIDUMP of a RASSCF call through the external-NECI path -> fe2s2/NAME.FciDmp
here=$(cd "$(dirname "$0")" && pwd); inp=$1; orb=$2; name=$3
R=$(cd "$here/../../.." && pwd)  # repository root
source $R/setup/env.sh >/dev/null 2>&1
export PATH=$R/.venv/bin:$PATH
work=/dev/shm/study_a_orb/dump_$name; rm -rf $work; mkdir -p $work
cp $here/$inp $work/fe2s2.inp; cp $here/geometry_Fe2S2.xyz $work/; cp $here/$orb $work/orbitals.RasOrb
cd $work && GRAB_DEST=$work OMP_NUM_THREADS=2 timeout 3600 nice -n 15 omq neci fe2s2.inp --workroot $work --neci $R/prototype/study_c/grab.sh --molcas $MOLCAS > $here/$name.dump.out 2>&1
[ -s $work/fe2s2.FciDmp ] && cp $work/fe2s2.FciDmp $here/$name.FciDmp && ls -la $here/$name.FciDmp || tail -5 $here/$name.dump.out
