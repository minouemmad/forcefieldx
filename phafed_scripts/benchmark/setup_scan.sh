#!/bin/bash
# T_lambda scan at constant lambda speed (mass = 100 * T_lambda), starting from the CpHMD repex rung
# structures (Thiel et al.) pre-equilibrated at each window's pH; lambda starts at 0.5.
cd /nfsscratch/Users/maemmad/phafed_test
RX=/Dedicated/schnieders/andthiel/cphmd/ASP/repEx-penta
S=prod/afed_nhc_m150000_T1500_t0.5_b2.4_pH1.44_r1
declare -A D1=([1.44]=1 [2.44]=5 [3.44]=0 [4.44]=6 [5.44]=4)   # run1_GPU dir at pH 1.94/2.44/3.44/4.44/5.44
declare -A D2=([1.44]=2 [2.44]=0 [3.44]=3 [4.44]=7 [5.44]=5)   # run2_GPU
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev; for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for T in 750 1000 2500 1500; do
  M=$((T * 100))
  for ph in 1.44 2.44 3.44 4.44 5.44; do
    for r in 1 2; do
      d=prod/scan_T${T}_m${M}_pH${ph}_r$r
      [ -d "$d" ] && continue
      mkdir "$d"
      cp $S/ASP_penta.pdb "$d"/
      sed -e "s/^esv.mass .*/esv.mass $M/" -e "s/^esv.temperature .*/esv.temperature $T/" $S/ASP_penta.key > "$d"/ASP_penta.key
      if [ $r = 1 ]; then k=${D1[$ph]}; run=run1_GPU; else k=${D2[$ph]}; run=run2_GPU; fi
      cp $RX/$run/$k/ASP_penta.dyn "$d"/
      echo "start $d <- $run/$k" >> "$d"/START
      sub S${T}p${ph}r$r MODE=afed,RUNDIR=$d,TOTAL=1000000,MASS=$M,FRIC=0,TTEMP=$T,PH=$ph,FFXDIR=ffx-nhc
    done
  done
done
echo SCAN_SUBMITTED
