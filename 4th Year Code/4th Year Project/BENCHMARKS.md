# Test results

gfortran 13.3, `-O3 -march=native`, 4 core 2.1 GHz Xeon. The long runs were timed
three at a time, one thread each. Times will differ on other machines.

## Accuracy against time

The dissertation's Solar System (Sun and six planets, one fixed set of starting
angles). "Position error" is the angle along the orbit from a more careful
`radau` run.

100,000 years:

| Method | Time (s) | Energy error | Earth position error | Mars position error |
|---|---|---|---|---|
| Dissertation program | 351 | 5e-8 | 108° | 1.8° |
| `abm` | 105 | 6.6e-8 | 130° | 1.8° |
| `abm_block` | 92 | 3.7e-9 | 4.1° | 1.8° |
| `wh` | 2.3 | 1.6e-8 | 0.51° | 0.72° |
| `wh8` | 9 | 3.3e-14 | 0.00007° | 0.0003° |
| `radau` | 18 | 4.2e-15 | 0.000005° | 0.000001° |

The dissertation program's row was measured before, against a tight `abm` run.

1,000,000 years:

| Method | Time (s) | Energy error | Earth position error |
|---|---|---|---|
| Dissertation program | 2535 | 5.4e-7 | not measured |
| `wh` | 22 | 1.6e-8 | 5.2° |
| `wh8` | 91 | 6.4e-14 | 0.0014° |
| `radau` | 215 | 6.8e-14 | used as the reference |

## Checks against independent sources

- **REBOUND's IAS15**, real Solar System, 1000 years: `radau` agrees to 3e-9
  degrees and `wh8` to 4e-6 degrees for every planet.
- **JPL DE421**, planet positions 50 years on from 2000, with
  `examples/ephemeris.nml`: every planet within 0.02 arcseconds. Without
  relativity Mercury is 34 arcseconds out. With the Earth and Moon as one body,
  the Earth is 8 arcseconds out.
- **Mercury's relativistic perihelion advance**: theory 42.9805 arcseconds per
  century; `radau`, `wh` and `wh8` give 42.9805, `abm_block` 42.976, `abm` 42.77.
- **Order of accuracy**: the error of `wh` falls as the 2nd power of the step.
- **Old program**: `abm` and `abm_block` match it to 2e-9 AU after 1000 years.

## Close encounters

Final planet positions against REBOUND's IAS15:

| Method | Star passing the Solar System, 1400 yr | Two crossing Jupiters, 60 yr |
|---|---|---|
| `radau` | 2e-8 AU, 2.6 s | 1.4e-4 AU |
| `abm_block` | 1e-4 AU, 18.5 s | 1 AU |
| `abm` | 0.02 AU, 13.7 s | 2 AU |
| `wh8` | 1e-4 AU, 0.9 s, warned | 3 AU, warned |

The crossing planets are chaotic, so small errors grow quickly.

## Parallel speed

- 32 separate runs: 12.2 s on one thread, 6.5 s on two, 3.1 s on four.
- One run with 250 to 500 bodies: about 1.8 to 2 times faster on four threads. No
  gain on two, and none at all below 128 bodies.
