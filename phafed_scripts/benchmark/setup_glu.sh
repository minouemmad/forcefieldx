#!/bin/bash
# GLU pentapeptide pH-AFED (1500 K, m 150000, NHC), windows model pKa 3.75 +/- 2, 2 replicas,
# starting from the CpHMD repex rung structures (Thiel et al.; pH 1.75 uses the 2.75 rung), lambda 0.5.
cd /nfsscratch/Users/maemmad/phafed_test
R=/Dedicated/schnieders/andthiel/cphmd/GLU/repex-penta
declare -A D1=([1.75]=3 [2.75]=3 [3.75]=2 [4.75]=4 [5.75]=5)   # run1_GPU dir holding pH 2.75/2.75/3.75/4.75/5.75
declare -A D2=([1.75]=6 [2.75]=6 [3.75]=3 [4.75]=2 [5.75]=4)   # run2_GPU
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev; for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for ph in 1.75 2.75 3.75 4.75 5.75; do
  for r in 1 2; do
    d=prod/glu_afed_m150000_T1500_pH${ph}_r$r
    [ -d "$d" ] && continue
    mkdir "$d"
    cp glu_inputs/GLU_penta.pdb glu_inputs/GLU_penta.key "$d"/
    if [ $r = 1 ]; then k=${D1[$ph]}; run=run1_GPU; else k=${D2[$ph]}; run=run2_GPU; fi
    cp $R/$run/$k/GLU_penta.dyn "$d"/
    echo "start $d <- $run/$k" > "$d"/START
    sub E${ph}r$r MODE=afed,SYS=GLU_penta,RUNDIR=$d,TOTAL=1000000,MASS=150000,FRIC=0,TTEMP=1500,PH=$ph,FFXDIR=ffx-nhc
  done
done
echo GLU_SUBMITTED
