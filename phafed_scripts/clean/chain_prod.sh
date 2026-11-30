#!/bin/bash
# Give every production run a chain of LINKS held follow-on jobs so it survives untrappable pre-emption
# (SIGKILL on all.q drops the job from SGE) and bad nodes. Per run directory:
#   job in queue, not in error  -> chain links are held behind it
#   job in an error state (E)   -> qdel it, start a fresh chain (the run resumes from its .dyn/.esv)
#   no job                      -> start a fresh chain
# One qstat snapshot at the start; no polling. Usage: LINKS=3 bash chain_prod.sh [ASP|GLU ...]
set -u
C=/nfsscratch/Users/maemmad/phafed_test/clean
LINKS=${LINKS:-3}
CYCLES=${CYCLES:-500}
cd $C
snap=$C/logs/chain_qstat.$(date +%s).txt
qstat -u $USER | awk 'NR>2 {print $1, $3, $5}' > $snap
for res in ${@:-ASP GLU}; do
  for mode in cphmd afed; do
    for d in $C/$res/$mode/pH*_r*; do
      [ -f $d/START ] || continue
      tag=$(basename $d); ph=${tag#pH}; ph=${ph%_r*}; r=${tag##*_r}
      name=${res:0:1}${mode:0:1}${ph}r$r
      prev=""
      while read id st; do
        if [[ $st == *E* ]]; then qdel $id > /dev/null; echo "$name qdel $id ($st)"; else prev=$id; fi
      done < <(awk -v n=$name '$2 == n {print $1, $3}' $snap)
      ids=""
      for k in $(seq 1 $LINKS); do
        hold=${prev:+-hold_jid $prev}
        prev=$(qsub -terse -N $name $hold -v MODE=$mode,RUNDIR=$d,PH=$ph,SYS=${res}_penta,CYCLES=$CYCLES prod_gpu.job)
        ids="$ids $prev"
      done
      echo "$name chain$ids"
    done
  done
done
echo CHAIN_SUBMITTED
