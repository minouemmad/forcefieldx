# pH-AFED benchmark: differences from related FFX versions (checked Dec 6, 2026)

## Build used by the ASP/GLU/HIS/LYS/CYS benchmark runs
- `ffx-equilfix` (built Nov 23, 2026) from this branch (phafed). It is separate from this working tree and was not rebuilt.

## Changes in acthiel212/forcefieldx (A. Thiel fork) that are NOT in the benchmark build
1. **GLU model pKa 4.25 -> 4.40** (`TitrationUtils.Titration.GLHtoGLU`; master `fd760bb`, pullrequest `cf87059`).
   The dynamics code (`ExtendedSystem`, GLH bias) uses this pKa directly, so GLU results from his build would be shifted
   relative to ours (not tested; expected about +0.15 pKa units). The benchmark used 4.25 for all GLU runs.
2. **Anionic Cys CB multipole -0.373272 -> -0.37306** (`AMOEBA_BIO_2018_CPHMD`, master `ef76801`, Mar 19, 2026). 0.0002 e; negligible.
- Also on his `pullrequest` branch (`96459b1`, Apr 2): Cys `freeEnergyDiff2` 0.0 -> -26.48 (GK21, dielectric 2). Only read by the
  rotamer-optimization / ManyBody code; does not affect dynamics (which uses the Fmod polynomials). No Fmod polynomial changes in his fork.

## Branch status
- `master` (fork master): merged with SchniedersLab/forcefieldx master (2a7c487, Oct 5, 2026); clean merge; not pushed.
- `phafed`: NOT merged (253 commits behind upstream). A trial merge conflicts in `ExtendedSystem`, `MolecularDynamics`, `DYNFilter`,
  `PhDynamics.groovy` (upstream ported it to `commands/PhDynamics.java`) and `Solvator.groovy`. Upstream also renamed properties:
  `lambda.titration.initial` -> `initial.titration.lambda`, `lambda.tautomer.initial` -> `initial.tautomer.lambda`,
  `esv.special.residues.*` changed, and uses a single `esvState` where phafed has per-lambda `esvStates`.
  The merge needs a port plus a build and a smoke test before it replaces the benchmark build.
