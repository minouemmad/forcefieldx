#!/bin/bash
# Stop a converged set: STOP file + TARGET = cycles done in each run dir, then qdel its jobs (one qstat snapshot).
# Usage: bash stop_set.sh ASP|GLU cphmd|afed
set -u
C=/nfsscratch/Users/maemmad/phafed_test/clean; res=$1; mode=$2
snap=$(qstat -u $USER | awk 'NR>2 {print $1, $3}')
for d in $C/$res/$mode/pH*_r*; do
  tag=$(basename $d); ph=${tag#pH}; ph=${ph%_r*}; r=${tag##*_r}; name=${res:0:1}${mode:0:1}${ph}r$r
  cyc=0; for f in $d/prod.part*.out; do [ -f $f ] && cyc=$((cyc + $(grep -c "Completed  *9000 time steps" $f))); done
  echo "converged $(date)" > $d/STOP; echo $cyc > $d/TARGET
  ids=$(echo "$snap" | awk -v n=$name '$2 == n {print $1}' | tr '\n' ' ')
  [ -n "$ids" ] && qdel $ids > /dev/null
  echo "$name stopped at $cyc cycles; qdel $ids"
done
