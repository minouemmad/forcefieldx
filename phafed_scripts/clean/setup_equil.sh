#!/bin/bash
# Clean set, step 1: fresh equilibration from andthiel's solvated + minimized inputs (clean/inputs, md5 ASP
# 1ab0b574 / GLU fc8ff1ab, the PDB every one of his pH-REX runs started from) at andthiel's 8 pH windows,
# 4 replicas per window. Shared by the CpHMD and pH-AFED production arms (paired starts).
#   r1, r2  andthiel's exact prior: protonated if pH < 3.44 (ASP) / 3.75 (GLU), else deprotonated
#   r3      protonated at every pH      (esv.special.residues.titration 1.0)
#   r4      deprotonated at every pH    (esv.special.residues.titration 0.0)
# Tautomer start as andthiel: random for ASP, 0 for GLU (run1 equil.job).
# Keys: andthiel's run1 keys verbatim (ASH / GLH titration bias 2.5, tautomer 2.0), plus the r3/r4 line.
set -u
C=/nfsscratch/Users/maemmad/phafed_test/clean
cd $C
declare -A WIN=([ASP]="1.94 2.44 2.94 3.44 3.94 4.44 4.94 5.44" [GLU]="2.75 3.25 3.75 4.25 4.75 5.25 5.75 6.25")
declare -A PRIOR=([ASP]=3.44 [GLU]=3.75)
for res in ASP GLU; do
  sys=${res}_penta
  for ph in ${WIN[$res]}; do
    for r in 1 2 3 4; do
      d=$C/$res/eq/pH${ph}_r$r
      [ -d "$d" ] && continue
      mkdir -p "$d"
      cp inputs/$sys.pdb inputs/$sys.key "$d"/
      case $r in
        3) printf "\n# Bracketing replica: start protonated at every pH\nesv.special.residues.titration 1.0\n" >> "$d"/$sys.key; expect=1 ;;
        4) printf "\n# Bracketing replica: start deprotonated at every pH\nesv.special.residues.titration 0.0\n" >> "$d"/$sys.key; expect=0 ;;
        *) expect=$(awk -v p=$ph -v k=${PRIOR[$res]} 'BEGIN{print (p < k) ? 1 : 0}') ;;
      esac
      if [ $res = ASP ]; then taut=$((RANDOM % 2)); else taut=0; fi
      echo "res $res pH $ph replica $r expect_titration $expect tautomer $taut" > "$d"/START
      echo "${res:0:1}eq${ph}r$r $(qsub -terse -N ${res:0:1}eq${ph}r$r -v RUNDIR=$d,PH=$ph,SYS=$sys,TAUT=$taut,EXPECT=$expect equil.job)"
    done
  done
done
echo EQUIL_SUBMITTED
