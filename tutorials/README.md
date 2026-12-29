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
| `RAS/Grilli2017` | submarine landslide and wave (1D, then 2D), see its README | — | no | — |
| `RAS/Sumer2011` | 2D sheet flow, RANS, waves | swak4Foam, waves2Foam | no | — |
| `LES/Sumer2011` | 3D sheet flow, LES, waves | swak4Foam, waves2Foam | no | — |
| `RAS/Dohmen-Janssen2002` | 2D oscillatory sheet flow, RANS | swak4Foam, waves2Foam | no | — |

The four CI cases use tiny meshes (100–4 000 cells) and a shortened
`controlDict_CI` (end time of 0.03 to 1 s). The three remaining cases need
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

Short run, as done by the CI (only for the four cases with a
`controlDict_CI`):

```bash
cd tutorials/laminar/damBreak
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

The three wave cases are meant to be run in parallel (`decomposePar`,
`runParallel`, `reconstructPar` are already scripted); pass `-parallel`:

```bash
cd tutorials/RAS/Sumer2011
./Allclean && ./Allrun -parallel
```

The four CI cases have no `system/decomposeParDict` and run in serial.

The solver output is written by `runApplication` to `log.sedInterFoam`
(`log.blockMesh`, `log.setFields`, ... for the other steps).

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
  them. The four CI cases do not use waves2Foam. The three wave cases
  (`RAS/Sumer2011`, `LES/Sumer2011`, `RAS/Dohmen-Janssen2002`) require it.
- GSL: only when building with waves2Foam.
- swak4Foam: only for the three cases using `funkySetFields`.
