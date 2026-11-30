#!/bin/bash
# Re-chain every clean-set run onto prod_gpu2.job (Nov 25). One qstat snapshot, no polling. Per run:
#   pending links (qw/hqw) of any version      -> qdel (replaced by prod_gpu2.job links)
#   error state (E)                            -> qdel
#   running on MS (unavailable)                -> qdel; new links held on it until it exits, then resume from .dyn/.esv
#   running elsewhere                          -> kept; new links are held behind it
#   then LINKS new prod_gpu2.job links, unless the run has reached its TARGET (STOP file = converged set)
# TARGET (cycles) is written per run dir if missing: ${CAP:-5000} (50 ns cap; the convergence check stops sets).
# Usage: LINKS=3 bash rechain.sh [ASP|GLU ...]    DRY=1 prints actions only.
#        ONLY_MISSING=1 bash rechain.sh            repair only (see below); used by the periodic convergence check.
set -u
C=/nfsscratch/Users/maemmad/phafed_test/clean
LINKS=${LINKS:-3}; CAP=${CAP:-5000}; DRY=${DRY:-0}
cd $C
snap=$C/logs/rechain_qstat.$(date +%s).txt
qstat -u $USER | awk 'NR>2 {q = ($5 ~ /[rt]/) ? $8 : "-"; print $1, $3, $5, q}' > $snap
run() { if [ "$DRY" = 1 ]; then echo "DRY: $*"; else "$@"; fi; }
for res in ${@:-ASP GLU}; do
  for mode in cphmd afed; do
    for d in $C/$res/$mode/pH*_r*; do
      [ -f $d/START ] || continue
      tag=$(basename $d); ph=${tag#pH}; ph=${ph%_r*}; r=${tag##*_r}
      name=${res:0:1}${mode:0:1}${ph}r$r
      [ -s $d/TARGET ] || { [ "$DRY" = 1 ] || echo $CAP > $d/TARGET; }
      prev=""; acts=""
      # ONLY_MISSING=1 (repair mode for the periodic check): qdel error-state jobs (their held links then run);
      # leave any run that still has a non-error job alone; re-chain only runs left with no job.
      if [ "${ONLY_MISSING:-0}" = 1 ]; then
        for id in $(awk -v n=$name '$2 == n && $3 ~ /E/ {print $1}' $snap); do run qdel $id > /dev/null; echo "$name qdel $id (E)"; done
        if [ -f $d/STOP ] || awk -v n=$name '$2 == n && $3 !~ /E/ {f=1} END {exit !f}' $snap; then continue; fi
        cyc=0; for f in $d/prod.part*.out; do [ -f $f ] && cyc=$((cyc + $(grep -c "Completed  *9000 time steps" $f))); done
        [ $cyc -ge $(cat $d/TARGET) ] && continue
        acts=" (no job, $cyc cycles)"
      else
      while read id st q; do
        if [[ $st == *E* ]]; then run qdel $id > /dev/null; acts="$acts del:$id($st)"
        elif [[ $st == *[rt]* && $q == MS@* ]]; then run qdel $id > /dev/null; prev=$id; acts="$acts del:$id(MS)"   # hold on it until it has exited
        elif [[ $st == *[rt]* ]]; then prev=$id; acts="$acts keep:$id"
        else run qdel $id > /dev/null; acts="$acts del:$id($st)"; fi
      done < <(awk -v n=$name '$2 == n {print $1, $3, $4}' $snap)
      fi
      if [ -f $d/STOP ]; then echo "$name STOP (converged set) $acts"; continue; fi
      ids=""
      for k in $(seq 1 $LINKS); do
        hold=${prev:+-hold_jid $prev}
        if [ "$DRY" = 1 ]; then prev="L$k"; else
          V="MODE=$mode,RUNDIR=$d,PH=$ph,SYS=${res}_penta,CYCLES=$CAP"
          new=$(qsub -terse -N $name $hold -v $V prod_gpu2.job 2>/dev/null) || new=""
          [ -z "$new" ] && new=$(qsub -terse -N $name -v $V prod_gpu2.job)   # held-on job already gone
          prev=$new; fi
        ids="$ids $prev"
      done
      echo "$name$acts new:$ids"
    done
  done
done
echo RECHAIN_DONE
