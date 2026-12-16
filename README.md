Force Field X: pH-AFED branch
=============================

This branch of [Force Field X](http://ffx.biochem.uiowa.edu) adds constant-pH adiabatic free energy
dynamics (pH-AFED; Hong et al., 2024) to AMOEBA constant-pH molecular dynamics (CpHMD; Thiel et al., 2024).

## Method

In CpHMD each titratable residue has a continuous titration variable λ that is light and held at the
atomic temperature, so protonation changes are rare. pH-AFED gives λ a large mass and its own hot
thermostat, so it crosses between protonation states more often while the atoms stay at 298 K.

What changed in FFX:

- Each extended variable has its own mass, temperature and thermostat (Langevin or Nosé–Hoover chain).
- Titration λ can be hot and heavy while the tautomer λ stays physical.
- pH replica exchange accounts for the λ temperature.
- λ positions, velocities and thermostat states are restored on restart.

## Usage

    bin/ffxc test.PhDynamics --mdE OpenMM --pH 4.0 -i Stochastic -b Adiabatic \
      --phAFED --thetaFriction 0 --thetaMass 150000 --thetaTemp 1500 \
      --cycles 2500 --titrationSteps 1000 --coordinateSteps 9000 --dt 1.0 peptide.pdb

The key file sets the thermostat (`esv.thermostat nhc`, `esv.nhc.tau 0.5`) and the physical tautomer λ
(`esv.tautomer.temperature 298`, `esv.tautomer.mass 5`). Build with `mvn` (JDK 21).

## Pentapeptide results

Snapshot of 15 December 2026; some runs are still in progress. All rows use the original model biases.

| Residue, method | pKa ± SE | Experiment | Error from experiment | Drift | Mean ns/run | Converged |
|---|---|---|---|---|---|---|
| ASP pH-AFED | 3.68 ± 0.09 | 3.94 | -0.26 | 0.09 | 25.0 | yes |
| ASP CpHMD (no repex) | 4.58 ± 0.33 | 3.94 | +0.64 | 0.16 | 21.5 | no |
| ASP CpHMD repex | 3.99 ± 0.10 | 3.94 | +0.05 | 0.05 | 10.9 | yes |
| GLU pH-AFED | 4.29 ± 0.22 | 4.25 | +0.04 | 0.02 | 25.0 | yes |
| GLU CpHMD (no repex) | 4.39 ± 0.35 | 4.25 | +0.14 | 0.04 | 23.6 | yes |
| GLU CpHMD repex | 4.10 ± 0.09 | 4.25 | -0.15 | 0.04 | 9.3 | yes |
| HIS pH-AFED | 6.25 ± 0.24 | 6.45 | -0.20 | 0.05 | 10.1 | yes |
| HIS CpHMD repex | 6.73 ± 0.11 | 6.45 | +0.28 | 0.04 | 25.2 | yes |
| LYS pH-AFED | 10.43 ± 0.33 | 10.40 | +0.03 | 0.05 | 12.3 | yes |
| LYS CpHMD repex | 10.42 ± 0.03 | 10.40 | +0.02 | n/a | n/a | n/a |
| CYS pH-AFED | 8.58 ± 0.70 | 8.55 | +0.03 | 0.05 | 6.2 | yes |
| CYS CpHMD repex | 8.13 ± 0.21 | 8.55 | -0.42 | 0.04 | 32.9 | yes |

HIS, LYS and CYS CpHMD without repex have not been run at these biases.

**How to read the table**

- Converged means drift below 0.1, where drift is the change in pKa between the first 75% of the data and all of it.
- SE is the standard error over replicas. A converged run can still have a large SE.
- λ ≤ 0.1 counts as deprotonated and λ ≥ 0.9 as protonated.
- ns/run is time per pH window per replica, so repex and non-repex values are comparable.
- Repex rows re-analyze the runs of Thiel et al. with the same method (3 to 5 replicas). LYS is the published value.
  The published values are ASP 3.96, GLU 4.12, HIS 6.62, LYS 10.42 and CYS 8.37.

**Biases (titration / tautomer, kcal/mol):** ASP 2.5 / 2.0, GLU 2.5 / 2.0, HIS 4.0 / 3.0, LYS 2.0, CYS 2.0.

## Why some replica errors are large

- **Slow side-chain motion.** In GLU pH-AFED the χ1 and χ2 rotamers rarely switch, so each replica keeps a
  different mix of conformations and its own protonation fraction. ASP does not show this.
- **Short runs.** HIS, LYS and CYS are still short, especially CYS. Their side chains have not been analyzed.
- **Rare λ transitions without repex.** CpHMD changes state about 0.2 to 0.4 times per ns, against about 2 for pH-AFED.

## Would higher biases converge faster?

Probably not. In preliminary pH-AFED runs with higher biases, λ changed state less often for all five
residues (for example 1.6 against 2.2 transitions per ns for ASP). The bias acts on λ, so it is also not
expected to speed up side-chain motion. These runs are too short or too few for a pKa comparison.

## References

- R. S. Hong et al. *J. Chem. Theory Comput.* **2024**, 20, 10010–10021. https://doi.org/10.1021/acs.jctc.4c00704
- A. C. Thiel et al. *J. Chem. Theory Comput.* **2024**, 20, 2921–2933. https://doi.org/10.1021/acs.jctc.3c01180

Run and analysis scripts are in [`phafed_scripts/`](phafed_scripts/README.md).
