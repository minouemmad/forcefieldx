#!/bin/bash
# Tautomer-temperature test: titration lambda at 1500 K (m 150000, NHC), tautomer lambda at 298 K with
# mass 5; identical starts to the all-hot comparison sets (Asp: scan 1500 K arm; GLU: glu_afed runs).
cd /nfsscratch/Users/maemmad/phafed_test
TAUT=$'# Tautomer lambda at the physical temperature with the CpHMD mass; only titration lambda is hot.\nesv.tautomer.temperature 298\nesv.tautomer.mass 5'
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev; for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for ph in 1.44 2.44 3.44 4.44 5.44; do for r in 1 2; do
  src=prod/scan_T1500_m150000_pH${ph}_r$r; d=prod/scan_taut298_T1500_m150000_pH${ph}_r$r
  [ -d "$d" ] && continue; mkdir "$d"
  cp $src/ASP_penta.pdb $src/START "$d"/; { cat $src/ASP_penta.key; echo "$TAUT"; } > "$d"/ASP_penta.key
  RX=/Dedicated/schnieders/andthiel/cphmd/ASP/repEx-penta; cp $RX/$(awk '{print $4}' $src/START)/ASP_penta.dyn "$d"/
  sub Q${ph}r$r MODE=afed,RUNDIR=$d,TOTAL=1000000,MASS=150000,FRIC=0,TTEMP=1500,PH=$ph,FFXDIR=ffx-taut
done; done
for ph in 1.75 2.75 3.75 4.75 5.75; do for r in 1 2; do
  src=prod/glu_afed_m150000_T1500_pH${ph}_r$r; d=prod/glu_afed_taut298_m150000_T1500_pH${ph}_r$r
  [ -d "$d" ] && continue; mkdir "$d"
  cp $src/GLU_penta.pdb $src/START "$d"/; { cat $src/GLU_penta.key; echo "$TAUT"; } > "$d"/GLU_penta.key
  RX=/Dedicated/schnieders/andthiel/cphmd/GLU/repex-penta; cp $RX/$(awk '{print $4}' $src/START)/GLU_penta.dyn "$d"/
  sub F${ph}r$r MODE=afed,SYS=GLU_penta,RUNDIR=$d,TOTAL=1000000,MASS=150000,FRIC=0,TTEMP=1500,PH=$ph,FFXDIR=ffx-taut
done; done
echo TAUT_SUBMITTED
