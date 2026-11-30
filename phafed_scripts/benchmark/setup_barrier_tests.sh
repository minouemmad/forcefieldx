#!/bin/bash
# Nov 19 follow-up to the paper review (pH-AFED pairs T_lambda 750 K with 10 kJ/mol = 2.39 kcal/mol, and
# T_lambda 1500 K with 22 kJ/mol = 5.26 kcal/mol; see memory phafed-asp-benchmark):
#  A  Asp pH-AFED 1500 K, mass 150000, ASH barrier 5.26      prod/bar_T1500_m150000_b5.26_pH*_r{1..4}
#  B  Asp pH-AFED  750 K, mass  75000, ASH barrier 2.39      prod/bar_T750_m75000_b2.39_pH*_r{1..4}
#  G  GLU pH-AFED 1500 K, mass 150000, GLH barrier 2.0       prod/glu_bar_T1500_m150000_g2.0_pH*_r{1..4}
#     (existing GLU 1500 K / 2500 K sets use GLH 2.39; Asp key default for GLH is 2.0)
#  X  CpHMD from pH-REX starts, replicas 3 and 4              prod/cphmd_rx_pH*_r{3,4}
#  K  GLU CpHMD (glu_cphmd_pH*_r1-4) extended 1 -> 2 ns
# Same windows, starting walkers and 1 ns/window as the 1500 K scan sets (setup_scan_1500_r34.sh,
# setup_cphmd_rx.sh, setup_glu_cphmd.sh), so every set is comparable replica-for-replica.
cd /nfsscratch/Users/maemmad/phafed_test
RXA=/Dedicated/schnieders/andthiel/cphmd/ASP/repEx-penta
RXG=/Dedicated/schnieders/andthiel/cphmd/GLU/repex-penta
SA=prod/afed_nhc_m150000_T1500_t0.5_b2.4_pH1.44_r1
SG=prod/glu_afed_m150000_T1500_pH3.75_r1
declare -A A1=([1.44]=run1_GPU/1 [2.44]=run1_GPU/5 [3.44]=run1_GPU/0 [4.44]=run1_GPU/6 [5.44]=run1_GPU/4)
declare -A A2=([1.44]=run2_GPU/2 [2.44]=run2_GPU/0 [3.44]=run2_GPU/3 [4.44]=run2_GPU/7 [5.44]=run2_GPU/5)
declare -A A3=([1.44]=run3_GPU/4 [2.44]=run3_GPU/6 [3.44]=run3_GPU/3 [4.44]=run3_GPU/1 [5.44]=run3_GPU/5)
declare -A A4=([1.44]=run1_GPU/7 [2.44]=run2_GPU/1 [3.44]=run3_GPU/0 [4.44]=run1_GPU/2 [5.44]=run3_GPU/7)
declare -A G1=([1.75]=3 [2.75]=3 [3.75]=2 [4.75]=4 [5.75]=5)
declare -A G2=([1.75]=6 [2.75]=6 [3.75]=3 [4.75]=2 [5.75]=4)
declare -A G3=([1.75]=6 [2.75]=6 [3.75]=1 [4.75]=3 [5.75]=0)
declare -A G4=([1.75]=2 [2.75]=2 [3.75]=7 [4.75]=5 [5.75]=3)
sub() { local n=$1 v=$2 prev first; prev=$(qsub -terse -N $n -v $v resume.job); first=$prev
  for c in 1 2 3 4; do prev=$(qsub -terse -N ${n}c$c -hold_jid $prev -v $v resume.job); done; echo "$n $first"; }

asp_set() {   # tag T M BIAS
  local tag=$1 T=$2 M=$3 B=$4
  for r in 1 2 3 4; do
    for ph in 1.44 2.44 3.44 4.44 5.44; do
      d=prod/bar_T${T}_m${M}_b${B}_pH${ph}_r$r
      [ -d "$d" ] && continue
      eval "src=\${A$r[$ph]}"
      mkdir "$d"
      cp $SA/ASP_penta.pdb "$d"/
      sed -e "s/^esv.mass .*/esv.mass $M/" -e "s/^esv.temperature .*/esv.temperature $T/" \
          -e "s/^ASH.titration.bias.magnitude .*/ASH.titration.bias.magnitude $B/" $SA/ASP_penta.key > "$d"/ASP_penta.key
      cp $RXA/$src/ASP_penta.dyn "$d"/
      echo "start $d <- $src" > "$d"/START
      sub ${tag}${ph}r$r MODE=afed,RUNDIR=$d,TOTAL=1000000,MASS=$M,FRIC=0,TTEMP=$T,PH=$ph,FFXDIR=ffx-nhc
    done
  done
}
asp_set BA 1500 150000 5.26
asp_set BB 750 75000 2.39

# G: GLU pH-AFED with GLH barrier 2.0
for r in 1 2 3 4; do
  for ph in 1.75 2.75 3.75 4.75 5.75; do
    d=prod/glu_bar_T1500_m150000_g2.0_pH${ph}_r$r
    [ -d "$d" ] && continue
    eval "k=\${G$r[$ph]}"; src=run${r}_GPU/$k
    mkdir "$d"
    cp glu_inputs/GLU_penta.pdb "$d"/
    sed -e "s/^GLH.titration.bias.magnitude .*/GLH.titration.bias.magnitude 2.0/" $SG/GLU_penta.key > "$d"/GLU_penta.key
    cp $RXG/$src/GLU_penta.dyn "$d"/
    echo "start $d <- $src" > "$d"/START
    sub BG${ph}r$r MODE=afed,SYS=GLU_penta,RUNDIR=$d,TOTAL=1000000,MASS=150000,FRIC=0,TTEMP=1500,PH=$ph,FFXDIR=ffx-nhc
  done
done

# X: CpHMD from pH-REX starts, replicas 3 and 4 (same walkers as the scan r3/r4)
for r in 3 4; do
  for ph in 1.44 2.44 3.44 4.44 5.44; do
    d=prod/cphmd_rx_pH${ph}_r$r
    [ -d "$d" ] && continue
    eval "src=\${A$r[$ph]}"
    mkdir "$d"
    cp prod/cphmd_rx_pH${ph}_r1/ASP_penta.pdb prod/cphmd_rx_pH${ph}_r1/ASP_penta.key "$d"/
    cp $RXA/$src/ASP_penta.dyn "$d"/
    echo "start $d <- $src" > "$d"/START
    sub X${ph}r$r MODE=cphmd,RUNDIR=$d,TOTAL=1000000,MASS=5,FRIC=0.5,PH=$ph
  done
done

# K: extend GLU CpHMD to 2 ns (resume.job continues from the restart files; the old chains have finished)
for r in 1 2 3 4; do
  for ph in 1.75 2.75 3.75 4.75 5.75; do
    d=prod/glu_cphmd_pH${ph}_r$r
    sub GL${ph}r$r MODE=cphmd,SYS=GLU_penta,RUNDIR=$d,TOTAL=2000000,MASS=5,FRIC=0.5,PH=$ph
  done
done
echo BARRIER_TESTS_SUBMITTED
