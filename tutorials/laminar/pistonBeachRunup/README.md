Tutorial: breaker and run-up on an emerged beach
================================================

A 10 m wave flume with a 1:8 sand beach that rises from its toe (`x = 3 m`,
`y = 0.16 m`) to the outlet wall (`x = 10 m`, `y = 1.035 m`).  It crosses the still
water level (0.75 m) at `x = 7.72 m`: the last 2.3 m of beach are dry.  The flume,
the paddle and the sand are those of
[`pistonBeachBreaking`](../pistonBeachBreaking/).  The wave shoals, breaks near the
waterline and runs up the dry slope.

Why the beach holds
-------------------

A 1:8 slope (0.125) is well below the friction coefficient of the sand
(`muss = 0.32`): it must stay at rest.  This needs:

- **`nuMax 1e2`** in `constant/transportProperties`.  The Coulomb friction is a
  viscosity, `muss pff/(rhos |D|)`, and `nuMax` is its upper bound.  With 1 m2/s
  the bed is a very viscous fluid that flows down the slope at about 1 cm/s;
- **an initial bed in equilibrium** (`0_org/alpha.solid`): the contact pressure
  carries the buoyant weight of the sand below the still water level and its
  full weight above.

Run it
------

```bash
./Allclean && ./Allrun                 # serial, 11.5 s of physical time: ~25 min
./Allclean && ./Allrun -parallel       # 4 subdomains: ~10 min
```

Short run:

```bash
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

What to check
-------------

- the run goes to `endTime` without `FOAM FATAL` and without `NaN`;
- **the beach holds**: the bed changes by -2.5/+3.2 cm in 11.5 s, for cells of
  2 cm;
- `max(alpha.solid)` stays below `alphasMax` (0.621 at the end of the run);
- **the volumes** of water and sand (`postProcessing/volumes`).

Known limits
------------

- The volumes are not exactly conserved in this case: +0.25 % of water and
  +0.5 % of sand in 11.5 s.  With `maxCo 0.1` and `maxAlphaCo 0.1` the sand
  gains 0.2 % in 14 s.
- The run fails after 0.5 s on a mesh refined by 2 in both directions. It needs
  `maxCo 0.1` and `maxAlphaCo 0.1`.

The case was also run up to 14 s, with `maxCo` 0.25 and 0.1.

This case is not in the CI.
