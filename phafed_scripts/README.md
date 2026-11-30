# pH-AFED run and analysis scripts

SGE job scripts and Python analysis used to test pH-AFED against AMOEBA CpHMD on the Asp and Glu
pentapeptides (Argon cluster; paths refer to the original scratch directories).

- `clean/` — paired CpHMD / pH-AFED production from shared equilibrated starts:
  `setup_equil.sh` + `equil.job` (fixed-protonation equilibration of the solvated PDB),
  `setup_prod.sh` + `prod_gpu2.job` (self-resuming CPU/GPU-cycle production), `chain_prod.sh`,
  `rechain.sh`, `stop_set.sh`; `analysis/clean_pka.py` (Hill-fit pKa, 298 K reweighting,
  drift / replica convergence checks).
- `benchmark/` — earlier test sets: run setup (`setup_*.sh`, `resume.job`, `gpu_resume.job`),
  extraction (`extract.py`), pKa fits and figures (`make_figures.py`, `figs_paper.py`, `status.py`),
  convergence (`drift_check.py`), reweighting (`reweight.py`, `reweight_fit.py`) and diagnostics.
