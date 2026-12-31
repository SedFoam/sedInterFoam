# Changelog

Revision history of the sedInterFoam solver and repository.

## v2606

### Solver

- **Missing term in the momentum equation of the sand.** With
  `p = p_rgh + rhof*gh`, the pressure force of both phases contains
  `-gh*grad(rhof)`. The term was only in the fluid; it is now also in
  `phiDrags` (`pU/pEqn.H`). It is zero away from the water/air interface.
  Without it, the sand was lifted at the water table.
- **Added mass**: `DDtU` is updated at every PIMPLE iteration when `Cvm` is not
  zero.
- **`alphafSmall`** (`transportProperties`, default 1e-6) protects the divisions
  by `alphaf`.
- **`alphasPlasticMin` and `alphasPlasticMax`** (`granularRheologyProperties`,
  defaults 0.41 and 0.62) bound the plastic volume fraction of the dilatancy
  model. The bounds were 0.48 and 0.585 in v2412.
- **`packingLimiterDelta`** (default 5e-3): width of the band below `alphasMax`
  used by the packing limiter, which is also about 20 times faster.
- Unsupported settings now stop the solver instead of printing a warning: kinetic
  theory with granular rheology, negative `SUS` or `Cvm`, `alphasSmall` or
  `alphafSmall` not positive, `alphasMax >= 1`.
- The face-centred variant (`solver/pUf`, switch `faceMomentum`) is removed.
- **Moving mesh**: mesh motion and deformation, sliding interfaces (AMI) with
  topology changes. The mesh is described in `constant/dynamicMeshDict`; without
  this file it is static and the results are unchanged. `correctPhi`,
  `checkMeshCourantNo` and `moveMeshOuterCorrectors` are read in the `PIMPLE`
  dictionary of `system/fvSolution`.
- **Absolute and relative fluxes.** `phi`, `phis` and `phif` are stored relative
  to the mesh motion, for the transport equations. The pressure equation and
  `fvc::ddtCorr` use absolute fluxes, and every divergence of a velocity is
  `fvc::div(fvc::absolute(phi, U))`: otherwise water is created or destroyed in
  the cells squeezed by a moving wall. `phi` is only converted with
  `correctPhi yes`.
- **`fvOptions` on the fluid momentum**: a source with `UNames (U.fluid);` is now
  applied (porous beach, for instance). It was ignored.

### Build, tests, tutorials

- **Six tutorials with a moving mesh**: `sloshingTank`, `mixerAMI2D`,
  `pistonBeach`, `pistonPorousBeach` (in the CI), `pistonBeachBreaking` and
  `pistonBeachRunup`.
- **`RAS/Sumer2011`: `maxCo` and `maxAlphaCo` 0.1** instead of 0.3, with which
  the run diverges (#14).
- **`libtwoPhaseModel.so` is renamed `libtwoPhaseSedInterModel.so`** (#12).
  sedFoam installs a different library under the former name: the last solver
  compiled broke the other one. Compile sedFoam again once if it was in this case.
- **`./Allwmake -prefix=...` works without a previous installation**: the
  libraries are now looked for in the directory where they are installed.
- **waves2Foam made optional at compile time.** The wave-generation and
  relaxation zone code (`readWaveProperties.H`, `relaxationZone`, the `waves`
  switch, the `gh` redefinition with `referencePoint`, `relaxing.correct()`)
  is now guarded by `-DWITH_WAVES2FOAM`, and the waves2Foam/GSL `-I`/`-l`
  flags in `solver/Make/options` are only added when the waves2Foam
  environment (`WAVES_SRC`) is sourced. The solver builds and runs `damBreak`
  without waves2Foam installed.
- **`solver/createFields.H` split** into `createPhaseFields.H` (phases and
  fractions), `createMixingFields.H` (`muf`, `nuf`, `rhof`, `rho`) and
  `createClosureFields.H` (gh, pressure, relaxation zone). Statement order is
  unchanged (validated bit-for-bit against the pre-split build).
- **OpenFOAM version detection fixed.** `solver/Allwmake` no longer truncates
  the API number to 3 characters (`2606` was shipped as `260`); the full
  number is exported as `OF_VERSION`/`-DOFVERSION`. The modern
  `p_rghEqn::solve()` branch (`#if OFVERSION >= 700` in `solver/pU/pEqn.H`)
  was evaluated but **diverged bit-for-bit** from the classic call on the
  `damBreak` CI case (the no-argument `solve()` ignores the `p_rghFinal`
  solver dictionary, `relTol 0`, selected on the final PIMPLE inner
  iteration). The version guard was therefore removed and the classic
  `solve(mesh.solver(p_rgh.select(pimple.finalInnerIter())))` call is kept,
  documented, for bit-for-bit reproducibility (all 4 CI cases validated).
- **`tutorials/Py/runAlltutorials.py` rewritten**: `subprocess.run(..., cwd=)`
  instead of cumulative `os.chdir`, actions `run`/`check`/`clean`, caseList
  covering the tutorials, and the same assertions as the CI test job.
- `.gitignore` added for OpenFOAM build and run artefacts; committed
  `__pycache__/*.pyc` files removed.
- `TurbulenceModels/Allwmake`: dead `wallFunctions` block removed.

## 2013–2023 — solver change log (historical)

1. Remove the cutting off of granular temperature at low concentration
   (previously, the granular temperature is set to zero when the sediment
   concentration is lower than 5e-4), in this way, the stability of the
   kinetic theory is improved. However, in order to bound the granular
   temperature, the viscosity model is switched to Syalmal, and the
   conductivity model is also switched to Syalmal.

2. Incorporate the momentum predictor option, so that it can be switched on
   or off in the `system/fvSolution`. The momentum predictor is found to give
   a better convergence for some cases. If it causes any instability, turning
   it off will solve the problem.

3. The vertical velocity oscillation is resolved by improving the
   velocity-pressure coupling.

4. The B value in the turbulence modulation model is calibrated to be 0.22,
   and it is calibrated using experiment data of Sumer et al. (1996).
