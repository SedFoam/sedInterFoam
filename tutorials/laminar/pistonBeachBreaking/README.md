Tutorial: breaker over a submerged beach
========================================

A 10 m wave flume with a 1:8 sand beach right in front of the paddle: toe at
`x = 3 m` (`y = 0.16 m`), crest at `y = 0.68 m`, i.e. 0.07 m below the still water
level (0.75 m).  The piston stroke is twice the one of `pistonBeach`
(`H = 0.20 m` instead of `0.10 m`).  At the crest the wave is about 0.10 m high
in 0.07 m of water, far above the breaking limit (`H/h ~ 0.5`): it breaks and
overtops the crest.  The sand is fine (0.25 mm).

The beach is close to the paddle because the wave loses more than half of its
height over a 15 m approach: at the end of the 20 m flume of `pistonBeach` it
would not break.

Run it
------

```bash
./Allclean && ./Allrun                 # serial, 14 s of physical time: ~30 min
./Allclean && ./Allrun -parallel       # 4 subdomains: ~8 min
```

Short run:

```bash
cp -f system/controlDict_CI system/controlDict
./Allclean && ./Allrun
```

What to check
-------------

- the run goes to `endTime` without `FOAM FATAL` and without `NaN`;
- **the beach holds**: the bed changes by -1.9/+1.3 cm in 14 s, i.e. one cell;
- **no sand in the air**: no cell with `gamma < 1e-3` and a dilute
  `alpha.solid > 1e-4`;
- **the volumes**: water constant to 0.02 %, sand to 0.01 % over the 14 s.

This case is not in the CI.
