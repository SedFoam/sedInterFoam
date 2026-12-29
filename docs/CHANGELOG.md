# Changelog

Revision history of the sedInterFoam solver and repository.

## 2026 — Lot D: technical debt, build, documentation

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
  covering all 7 tutorials, and the same assertions as the CI test job.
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
