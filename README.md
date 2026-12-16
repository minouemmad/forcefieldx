Force Field X: pH-AFED branch
=============================

This branch of [Force Field X](http://ffx.biochem.uiowa.edu) adds constant-pH adiabatic free energy
dynamics (pH-AFED; Hong et al., 2024) to AMOEBA constant-pH molecular dynamics (CpHMD; Thiel et al., 2024).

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

Snapshot of 15 December 2026; some runs are still in progress.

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

- Converged means drift below 0.1, where drift is the change in pKa between the first 75% of the data and all of it.
- SE is the standard error over replicas. A converged run can still have a large SE. Some replica errors are large due to slow side-chain motion without repex.
- λ ≤ 0.1 counts as deprotonated and λ ≥ 0.9 as protonated.
- CpHMD without repex changes state about 0.2 to 0.4 times per ns, against about 2 for pH-AFED.

**Biases (titration / tautomer, kcal/mol):** ASP 2.5 / 2.0, GLU 2.5 / 2.0, HIS 4.0 / 3.0, LYS 2.0, CYS 2.0.

## References

- R. S. Hong et al. *J. Chem. Theory Comput.* **2024**, 20, 10010–10021. https://doi.org/10.1021/acs.jctc.4c00704
- A. C. Thiel et al. *J. Chem. Theory Comput.* **2024**, 20, 2921–2933. https://doi.org/10.1021/acs.jctc.3c01180
