#!/bin/bash
# Submit build -> (afed, cphmd) -> analyze as a dependency chain.
cd /nfsscratch/Users/maemmad/phafed_test
B=$(qsub -terse build.job)
A=$(qsub -terse -N phafed-afed  -hold_jid "$B" -v MODE=afed  run.job)
C=$(qsub -terse -N phafed-cphmd -hold_jid "$B" -v MODE=cphmd run.job)
Z=$(qsub -terse -hold_jid "$A,$C" analyze.job)
echo "build=$B afed=$A cphmd=$C analyze=$Z"
