#!/bin/bash
# GLU pentapeptide CpHMD without replica exchange: the baseline for the GLU pH-AFED sets. Same windows and
# starting walkers as setup_glu_2500.sh (replica r from GLU pH-REX run r), lambda mass 5, friction 0.5, 1 ns.
cd /nfsscratch/Users/maemmad/phafed_test
R=/Dedicated/schnieders/andthiel/cphmd/GLU/repex-penta
declare -A D1=([1.75]=3 [2.75]=3 [3.75]=2 [4.75]=4 [5.75]=5)
declare -A D2=([1.75]=6 [2.75]=6 [3.75]=3 [4.75]=2 [5.75]=4)
declare -A D3=([1.75]=6 [2.75]=6 [3.75]=1 [4.75]=3 [5.75]=0)
declare -A D4=([1.75]=2 [2.75]=2 [3.75]=7 [4.75]=5 [5.75]=3)
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev
  for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for r in 1 2 3 4; do
  for ph in 1.75 2.75 3.75 4.75 5.75; do
    d=prod/glu_cphmd_pH${ph}_r$r
    [ -d "$d" ] && continue
    eval "k=\${D$r[$ph]}"; src=run${r}_GPU/$k
    mkdir "$d"
    cp glu_inputs/GLU_penta.pdb "$d"/
    grep -v -E '^(phAFED|esv\.(temperature|mass|friction|thermostat|nhc\.tau)|# pH-AFED)' glu_inputs/GLU_penta.key > "$d"/GLU_penta.key
    cp $R/$src/GLU_penta.dyn "$d"/
    echo "start $d <- $src" > "$d"/START
    sub GK${ph}r$r MODE=cphmd,SYS=GLU_penta,RUNDIR=$d,TOTAL=1000000,MASS=5,FRIC=0.5,PH=$ph
  done
done
echo GLU_CPHMD_SUBMITTED
