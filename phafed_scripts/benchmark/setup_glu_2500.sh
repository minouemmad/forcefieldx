#!/bin/bash
# GLU pentapeptide pH-AFED at T_lambda 2500 K (mass 250000 = 100 x T, as in the Asp scan), NHC, windows
# model pKa 3.75 +/- 2, 4 replicas: replica r starts from GLU CpHMD repex run r (Thiel et al.) at the
# window's pH (pH 1.75 uses the 2.75 rung), lambda 0.5, 1 ns.
cd /nfsscratch/Users/maemmad/phafed_test
R=/Dedicated/schnieders/andthiel/cphmd/GLU/repex-penta
T=2500; M=250000
declare -A D1=([1.75]=3 [2.75]=3 [3.75]=2 [4.75]=4 [5.75]=5)
declare -A D2=([1.75]=6 [2.75]=6 [3.75]=3 [4.75]=2 [5.75]=4)
declare -A D3=([1.75]=6 [2.75]=6 [3.75]=1 [4.75]=3 [5.75]=0)
declare -A D4=([1.75]=2 [2.75]=2 [3.75]=7 [4.75]=5 [5.75]=3)
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev
  for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for r in 1 2 3 4; do
  for ph in 1.75 2.75 3.75 4.75 5.75; do
    d=prod/glu_afed_m${M}_T${T}_pH${ph}_r$r
    [ -d "$d" ] && continue
    eval "k=\${D$r[$ph]}"; src=run${r}_GPU/$k
    mkdir "$d"
    cp glu_inputs/GLU_penta.pdb "$d"/
    sed -e "s/^esv.mass .*/esv.mass $M/" -e "s/^esv.temperature .*/esv.temperature $T/" glu_inputs/GLU_penta.key > "$d"/GLU_penta.key
    cp $R/$src/GLU_penta.dyn "$d"/
    echo "start $d <- $src ($(grep -o 'pH: [0-9.]*' $R/$src/GLU_penta.esv | head -1))" > "$d"/START
    sub GU${ph}r$r MODE=afed,SYS=GLU_penta,RUNDIR=$d,TOTAL=1000000,MASS=$M,FRIC=0,TTEMP=$T,PH=$ph,FFXDIR=ffx-nhc
  done
done
echo GLU2500_SUBMITTED
