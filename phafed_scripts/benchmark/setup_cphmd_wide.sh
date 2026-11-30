#!/bin/bash
# CpHMD at the extra pH windows pH-AFED has (0.44, 6.44, 7.44), CPU and CPU/GPU cycle, 2 replicas,
# same starting structures as the pH-AFED wide windows (750K/3 -> r1, 750K/4 -> r2), lambda 0.5.
cd /nfsscratch/Users/maemmad/phafed_test
A=/Dedicated/schnieders/maemmad/pHAFED/ASP/750K
SC=prod/cphmd_b2.4_r1
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev; for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
for ph in 0.44 6.44 7.44; do
  for r in 1 2; do
    d=prod/cphmd_b2.4_pH${ph}_r$r
    if [ ! -d "$d" ]; then
      mkdir "$d"; cp $SC/ASP_penta.pdb $SC/ASP_penta.key "$d"/; cp $A/$((r+2))/ASP_penta.dyn "$d"/
      sub C${ph}r$r MODE=cphmd,RUNDIR=$d,TOTAL=1000000,MASS=5,FRIC=0.5,PH=$ph
    fi
    g=prod/gpu_cphmd_b2.4_pH${ph}_r$r
    if [ ! -d "$g" ]; then
      mkdir "$g"; cp $SC/ASP_penta.pdb $SC/ASP_penta.key "$g"/; cp $A/$((r+2))/ASP_penta.dyn "$g"/
      echo "GC${ph}r$r $(qsub -terse -N GC${ph}r$r -v MODE=cphmd,RUNDIR=$g,PH=$ph gpu_test.job)"
    fi
  done
done
echo WIDE_SUBMITTED
