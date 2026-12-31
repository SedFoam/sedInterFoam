# Tutorials

Every case is scriptable with `./Allrun` (mesh, initialisation, solver) and can
be cleaned with `./Allclean`. `Allrun` stops at the first failing step, so a
solver crash is reported by a non-zero exit code — this is what the CI uses.

## Cases

| Case | Physics | External tools | In CI | Short run |
|------|---------|----------------|-------|-----------|
| `laminar/damBreak` | 2D air-water dam break (no sediment) | — | **yes** | `system/controlDict_CI` |
| `laminar/1DBedLoad` | 1D bed load, laminar | — | **yes** | `system/controlDict_CI` |
| `laminar/1DSedim` | 1D sedimentation column | — | **yes** | `system/controlDict_CI` |
| `RAS/1DSheetFlow` | 1D sheet flow, RANS | — | **yes** | `system/controlDict_CI` |
| `laminar/sloshingTank` | 2D sloshing tank, moving mesh | — | **yes** | `system/controlDict_CI` |
| `laminar/mixerAMI2D` | 2D stirred tank, rotating AMI | — | **yes** | `system/controlDict_CI` |
| `laminar/pistonBeach` | piston wave maker over an erodible, submerged beach | — | **yes** | `system/controlDict_CI` |
| `laminar/pistonPorousBeach` | piston wave maker and porous beach (`fvOptions`), no sediment | — | **yes** | `system/controlDict_CI` |
| `laminar/pistonBeachBreaking` | wave breaking over a submerged sand beach | — | no | `system/controlDict_CI` |
| `laminar/pistonBeachRunup` | wave breaking and run-up on an emerged sand beach | — | no | `system/controlDict_CI` |
| `RAS/Grilli2017` | submarine landslide and wave (1D, then 2D), see its README | — | no | — |
| `RAS/Sumer2011` | 2D sheet flow, RANS, waves | swak4Foam, waves2Foam | no | — |
| `LES/Sumer2011` | 3D sheet flow, LES, waves | swak4Foam, waves2Foam | no | — |
| `RAS/Dohmen-Janssen2002` | 2D oscillatory sheet flow, RANS | swak4Foam, waves2Foam | no | — |

The eight CI cases use small meshes (100–22 000 cells) and a shortened
`controlDict_CI` (end time of 0.03 to 1 s). The three wave cases need
`funkySetFields` (swak4Foam) and `setWaveField` (waves2Foam), use meshes of
about 1e6 cells built with `snappyHexMesh`, and run for tens of seconds of
physical time: they are therefore kept out of the CI matrix and must be run
manually.

## Running a case

Standard run (full physical time, as configured in `system/controlDict`):

```bash
cd tutorials/laminar/damBreak
./Allclean && ./Allrun
```

Short run, as done by the CI (only for the cases with a `controlDict_CI`):

```bash
cd tutorials/laminar/damBreak
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

The wave cases and the four `piston*` cases are meant to be run in parallel
(`decomposePar`, `runParallel`, `reconstructPar` are already scripted); pass
`-parallel`:

```bash
cd tutorials/RAS/Sumer2011
./Allclean && ./Allrun -parallel
```

The number of subdomains is set in `system/decomposeParDict`. The CI runs its
cases in serial.

Since v2506 `decomposePar` no longer copies `constant/` into the `processor*`
directories. The sand beaches keep a *field* there (`constant/motionDiffusivity`,
read by the mesh motion), so `Allrun -parallel` uses `decomposePar -constant`.

The solver output is written by `runApplication` to `log.sedInterFoam`
(`log.blockMesh`, `log.setFields`, ... for the other steps).

## Piston wave maker over a sand beach

`laminar/pistonBeach` combines a **moving wall**, a free surface and an erodible
bed. The piston is the whole inlet wall; its displacement (amplitude
`a = H/(2 m1)`, `m1` being the piston transfer function) is imposed with
`oscillatingDisplacement` and the mesh follows with `displacementLaplacian`.

The flume is 20 m long, with 0.59 m of water. The floor is rigid up to
`x = 15 m`, then a 1:8 sand beach rises from `y = 0.16 m` to `y = 0.46 m`, followed
by a flat crest, 0.29 m below the still water level.

The choices to keep when the case is adapted:

- **The mesh does not move in the sand.** The stroke is absorbed by the first
  1.5 m (`constant/motionDiffusivity`, see `laminar/pistonBeach/README.md`). A bed
  carried by the mesh leaves its equilibrium and the contact pressure diverges.
- **The bed does not touch the paddle**: the moving wall would push the sand into
  the next cells, up to `alphasMax`.
- **`alpha.solid` is transported with `Gauss limitedLinear01 1`.** `vanLeer`
  undershoots below zero, and the clipping of the solver then creates sand.
- **The bed is initialised at its hydrostatic equilibrium** (0.605 under the
  surface to 0.618 at the bottom, from the Johnson-Jackson contact pressure). A
  loose bed compacts, up to `alphasMax`.
- **`nuMax 1e2`** in `constant/transportProperties`: the Coulomb friction is a
  viscosity bounded by `nuMax`. With 1 m2/s the slope flows.
- **`maxDeltaT 0.0025`**: the time scheme is first order. The incident wave is
  8.5 cm high with 2.5 ms and 7.3 cm with 5 ms, for 10 cm in the linear theory.
- The flat parts of the bed are on mesh **faces**, never on cell centres.

`pistonBeachBreaking` and `pistonBeachRunup` use the same paddle with twice the
stroke and a beach at 3 m: the wave breaks over a submerged crest, or runs up a
dry beach. See their README.

## Checking a run

The CI applies the following checks to `log.sedInterFoam`; they can be reused
locally:

```bash
endTime=$(foamDictionary system/controlDict -entry endTime -value)
test -d "$endTime"                                     # end time written
grep -q '^End$' log.sedInterFoam                        # normal termination
! grep -qE 'FOAM FATAL|Segmentation fault|sigFpe' log.sedInterFoam
! grep -qiE '\b(nan|inf)\b' log.sedInterFoam            # no NaN/Inf
```

## Requirements

- OpenFOAM ESI (tested with v2606, CI builds with the latest `openfoam-dev`
  image).
- waves2Foam: **optional** at build time. When its `bin/bashrc` is sourced the
  solver is compiled with `-DWITH_WAVES2FOAM` and the wave generation /
  relaxation zone features are available; otherwise it builds and runs without
  them. The CI cases do not use waves2Foam. The three wave cases
  (`RAS/Sumer2011`, `LES/Sumer2011`, `RAS/Dohmen-Janssen2002`) require it.
- GSL: only when building with waves2Foam.
- swak4Foam: only for the three cases using `funkySetFields`.
