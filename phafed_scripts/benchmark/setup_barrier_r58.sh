#!/bin/bash
# Nov 22: replicas 5-8 for sets A (Asp 1500 K b5.26), B (Asp 750 K b2.39), G (GLU 1500 K GLH 2.0).
# No unused repex walkers remain (Asp: 24 walkers, 20 used), so replica 4+k at pH index i starts from the
# current atom restart (.dyn) of replica k at the neighbouring pH index i+1 (i-1 for the last window):
# a different conformation and velocities, lambda re-initialised at 0.5. The 1 ns of the source run
# separates it from that trajectory; analysis treats it as an independent replica (flagged in START).
cd /nfsscratch/Users/maemmad/phafed_test
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev
  for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }
mk() {  # tag SYS template(with @PH@ @R@) mass ttemp phs...
  local tag=$1 sys=$2 tpl=$3 M=$4 T=$5; shift 5; local phs=("$@") n=${#phs[@]}
  for k in 1 2 3 4; do r=$((k+4))
    for i in $(seq 0 $((n-1))); do
      ph=${phs[$i]}; j=$((i+1)); [ $j -ge $n ] && j=$((i-1))
      d=$(echo $tpl | sed "s/@PH@/$ph/;s/@R@/$r/"); [ -d "$d" ] && continue
      s=$(echo $tpl | sed "s/@PH@/${phs[$j]}/;s/@R@/$k/")
      mkdir $d; cp $s/${sys}.pdb $s/${sys}.key $s/${sys}.dyn $d/
      echo "start $d <- restart of $s (replica $k, neighbouring pH)" > $d/START
      sub ${tag}${ph}r$r MODE=afed,SYS=$sys,RUNDIR=$d,TOTAL=1000000,MASS=$M,FRIC=0,TTEMP=$T,PH=$ph,FFXDIR=ffx-nhc
    done
  done
}
A="1.44 2.44 3.44 4.44 5.44"; G="1.75 2.75 3.75 4.75 5.75"
mk BA ASP_penta prod/bar_T1500_m150000_b5.26_pH@PH@_r@R@ 150000 1500 $A
mk BB ASP_penta prod/bar_T750_m75000_b2.39_pH@PH@_r@R@ 75000 750 $A
mk BG GLU_penta prod/glu_bar_T1500_m150000_g2.0_pH@PH@_r@R@ 150000 1500 $G
echo R58_SUBMITTED
