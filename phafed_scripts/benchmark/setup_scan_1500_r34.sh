#!/bin/bash
# Two more replicas for the 1500 K T_lambda scan (mass 150000, 1 ns, lambda 0.5), same starts as the 2500 K r3/r4.
# r3: CpHMD pH-REX run3 walkers at the window's pH (1.94 for pH 1.44), as r1/r2 use run1/run2.
# r4: walkers not used by r1-r3 (each pH-REX run has 8 independent trajectories), nearest pH available.
cd /nfsscratch/Users/maemmad/phafed_test
RX=/Dedicated/schnieders/andthiel/cphmd/ASP/repEx-penta
S=prod/afed_nhc_m150000_T1500_t0.5_b2.4_pH1.44_r1
T=1500; M=150000
declare -A R3=([1.44]=run3_GPU/4 [2.44]=run3_GPU/6 [3.44]=run3_GPU/3 [4.44]=run3_GPU/1 [5.44]=run3_GPU/5)
declare -A R4=([1.44]=run1_GPU/7 [2.44]=run2_GPU/1 [3.44]=run3_GPU/0 [4.44]=run1_GPU/2 [5.44]=run3_GPU/7)
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev
  for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for r in 3 4; do
  for ph in 1.44 2.44 3.44 4.44 5.44; do
    d=prod/scan_T${T}_m${M}_pH${ph}_r$r
    [ -d "$d" ] && continue
    if [ $r = 3 ]; then src=${R3[$ph]}; else src=${R4[$ph]}; fi
    mkdir "$d"
    cp $S/ASP_penta.pdb "$d"/
    sed -e "s/^esv.mass .*/esv.mass $M/" -e "s/^esv.temperature .*/esv.temperature $T/" $S/ASP_penta.key > "$d"/ASP_penta.key
    cp $RX/$src/ASP_penta.dyn "$d"/
    echo "start $d <- $src ($(grep -o 'pH: [0-9.]*' $RX/$src/ASP_penta.esv | head -1))" >> "$d"/START
    sub S${T}p${ph}r$r MODE=afed,RUNDIR=$d,TOTAL=1000000,MASS=$M,FRIC=0,TTEMP=$T,PH=$ph,FFXDIR=ffx-nhc
  done
done
echo DONE
