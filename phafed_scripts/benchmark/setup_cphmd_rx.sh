#!/bin/bash
# CpHMD without replica exchange from the same pH-REX walkers as the T_lambda scan r1/r2 (setup_scan.sh),
# to separate the effect of the starting structures from the method. Settings as the CpHMD CPU set, 1 ns.
cd /nfsscratch/Users/maemmad/phafed_test
RX=/Dedicated/schnieders/andthiel/cphmd/ASP/repEx-penta
SC=prod/cphmd_b2.4_r1
declare -A D1=([1.44]=1 [2.44]=5 [3.44]=0 [4.44]=6 [5.44]=4)   # run1_GPU
declare -A D2=([1.44]=2 [2.44]=0 [3.44]=3 [4.44]=7 [5.44]=5)   # run2_GPU
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev
  for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for r in 1 2; do
  for ph in 1.44 2.44 3.44 4.44 5.44; do
    d=prod/cphmd_rx_pH${ph}_r$r
    [ -d "$d" ] && continue
    if [ $r = 1 ]; then src=run1_GPU/${D1[$ph]}; else src=run2_GPU/${D2[$ph]}; fi
    mkdir "$d"
    cp $SC/ASP_penta.pdb $SC/ASP_penta.key "$d"/
    cp $RX/$src/ASP_penta.dyn "$d"/
    echo "start $d <- $src" > "$d"/START
    sub X${ph}r$r MODE=cphmd,RUNDIR=$d,TOTAL=1000000,MASS=5,FRIC=0.5,PH=$ph
  done
done
echo CPHMD_RX_SUBMITTED
