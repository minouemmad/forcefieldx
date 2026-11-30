#!/bin/bash
# Clean set, step 2: production for every equilibrated walker (EQUIL_DONE), both arms from the same start.
#   clean/<RES>/cphmd/pH<pH>_r<r>   standard CpHMD (lambda mass 5, friction 0.5, 298 K), andthiel's key
#   clean/<RES>/afed/pH<pH>_r<r>    pH-AFED: titration lambda NHC 1500 K / mass 150000 / friction 0,
#                                   tautomer lambda 298 K / mass 5
# Both: CPU/GPU cycle 1000/9000 (andthiel), CYCLES cycles (default 500 = 5 ns of atom dynamics),
# start from the equilibrated .dyn with lambda at the equilibrated end state (key guess, no .esv).
# Safe to re-run: existing run directories are skipped. Usage: bash setup_prod.sh [ASP|GLU ...]
set -u
C=/nfsscratch/Users/maemmad/phafed_test/clean
CYCLES=${CYCLES:-500}
cd $C
AFED_BLOCK='
# pH-AFED production (clean set): titration lambda hot and heavy, tautomer lambda physical.
phAFED true
esv.temperature 1500
esv.mass 150000
esv.friction 0
esv.thermostat nhc
esv.nhc.tau 0.5
esv.tautomer.temperature 298
esv.tautomer.mass 5'
for res in ${@:-ASP GLU}; do
  sys=${res}_penta
  for eq in $C/$res/eq/pH*_r*; do
    [ -f $eq/EQUIL_DONE ] || { echo "skip (not equilibrated): $eq"; continue; }
    tag=$(basename $eq); ph=${tag#pH}; ph=${ph%_r*}; r=${tag##*_r}
    for mode in cphmd afed; do
      d=$C/$res/$mode/$tag
      [ -d "$d" ] && continue
      mkdir -p "$d"
      cp $eq/$sys.pdb $eq/$sys.dyn "$d"/
      if [ $mode = afed ]; then
        grep -v -E '^esv\.friction' $eq/$sys.key > "$d"/$sys.key; echo "$AFED_BLOCK" >> "$d"/$sys.key
      else
        cp $eq/$sys.key "$d"/
      fi
      echo "start $d <- $eq (equilibrated .dyn; lambda from key guess)" > "$d"/START
      name=${res:0:1}${mode:0:1}${ph}r$r
      echo "$name $(qsub -terse -N $name -v MODE=$mode,RUNDIR=$d,PH=$ph,SYS=$sys,CYCLES=$CYCLES prod_gpu.job)"
    done
  done
done
echo PROD_SUBMITTED
