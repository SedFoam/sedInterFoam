Tutorial: piston wave maker and porous beach
============================================

2D wave flume without sediment: a piston generates a regular wave in 0.30 m of
water, and a 1:8 porous wedge in front of the end wall absorbs it.  The case
shows how to use a porous medium with sedInterFoam, and checks the
conservation of water with a moving wall.

| Quantity | Value |
|----------|-------|
| flume | 8 m x 0.45 m, 200 x 45 = 9 000 cells (`dx = 4 cm`, `dy = 1 cm`) |
| water depth | 0.30 m |
| piston | `x_p = a sin(2 pi t/T)`, `a = 2.5 cm`, `T = 1.5 s` |
| wave (linear theory) | `H = 4.0 cm`, `L = 2.34 m` |
| porous beach | 1:8 slope from `x = 4.4 m`, crosses the still water level at `x = 6.8 m` |
| porous medium | Ergun law, 2 cm rubble, porosity 0.45: `d = 1.2e6 1/m2`, `f = 1.1e3 1/m` |

Run it
------

```bash
./Allclean && ./Allrun -parallel       # 4 subdomains, 20 s: about 12 min
python3 plotReflection.py              # wave heights, reflection, water volume
```

`./Allrun` alone runs in serial.  Short run, as done by the CI:

```bash
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

Porous beach
------------

The beach is a `cellZone` built by `topoSet` (`system/topoSetDict`) and a
Darcy-Forchheimer source (`system/fvOptions`).  The source must target
**`U.fluid`**, the velocity solved by sedInterFoam:

```
UNames          (U.fluid);
```

With `UNames (U);`, as in interFoam, the source is silently inactive: the only
trace is this warning in `log.sedInterFoam`.

```
Source porousBeach defined for field U but never used
```

The coefficients `d` and `f` have the same meaning as in interFoam.

What to check
-------------

`plotReflection.py` separates the incident and reflected waves along the
gauges, over the last 4 periods, and prints the largest variation of the volume
of water.  Reference values:

| Case | Incident wave | Reflected wave | Water volume |
|------|---------------|----------------|--------------|
| porous beach | 3.96 cm | 0.06 cm (1 %) | constant to 7e-5 |
| `active no;` in `fvOptions` | 3.8 cm | 3.8 cm (99 %) | constant to 6e-5 |

- The incident height is the one of the linear wave-maker theory (3.99 cm).
- Without the beach, the values are those of `t = 11` to `14 s`.  Later on, the
  piston reflects the returning wave and the flume starts to resonate: over the
  last 4 periods, the script gives 6.2 cm and 3.7 cm.
- The volume of water oscillates by 7e-5 at the period of the piston: the flux of
  the fluid is one time step behind the motion of the wall.  It does not drift.
- `max(alpha.water)` stays at 1.  A volume of water that drifts, or a volume
  fraction above 1 at the piston, means that the fluxes are not consistent with
  the mesh motion (see `docs/CHANGELOG.md`).

Numerical choices
-----------------

- `div(rhoPhi,U.fluid) Gauss limitedLinearV 1` and `maxDeltaT 0.0025` limit the
  numerical damping of the wave along the flume.
- `diffusivity inverseDistance (endWall)` in `constant/dynamicMeshDict`: the
  mesh deforms next to the piston, and hardly moves in the beach.  There is no
  sediment, so the strict confinement used in `pistonBeach` is not needed.
