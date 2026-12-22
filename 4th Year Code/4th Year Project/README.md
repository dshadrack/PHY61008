# N-body simulation

Simulates the motion of a star's planets, moons, test particles and passing
stars under gravity, with a choice of five integrators.

## Build and run

Needs gfortran.

    make                                # optimised build
    ./nbody examples/solar_system.nml   # run from a settings file
    ./nbody                             # answer questions instead

If the compiler's threads library is missing (as on some Windows installs), use
`make OPENMP=`. The Code::Blocks project lists the same files, without
OpenMP, but has not been tested since they were added.

## Which integrator?

| `method` | What it is | Use it for |
|---|---|---|
| `wh8` | High-order symplectic Wisdom-Holman, ABA(8,6,4) | Long runs of planets on separate orbits. The fastest for a given accuracy |
| `radau` | Adaptive 15th order Gauss-Radau | Everything else: close encounters, moons, passing stars, eccentric orbits. The default |
| `wh` | Second order Wisdom-Holman | Quick surveys where 1e-8 in energy is enough |
| `abm` | Adams-Bashforth-Moulton, one shared adaptive step | The dissertation's method |
| `abm_block` | The same, with a separate step for each body | The dissertation's section 4.2 |

`wh` and `wh8` assume one dominant mass and orbits that do not cross. They print
a warning if two bodies come within 3 Hill radii, but it is only checked at each
step, so do not rely on it to catch every fast encounter.

## Settings

A settings file is a Fortran namelist: `&settings`, then `name = value` lines,
then `/`. Lines starting with `!` are comments.

| Setting | Default | Meaning |
|---|---|---|
| `method` | `'radau'` | See above |
| `bodies` | blank | Bodies file. Blank uses the dissertation's Solar System with random starting angles |
| `years` | 100 | How long to simulate |
| `outputs` | 1000 | Number of evenly spaced times to record |
| `output` | blank | Start of the output file names. Blank writes none |
| `final_state` | blank | Save the end state here, as a bodies file that can be run onwards (single runs only) |
| `check_positions` | `.false.` | Run again more precisely, and report how far each body's final position moved (single runs only) |
| `relativity` | `.false.` | First-order general relativity from the central body |
| `softening_au` | 0 | Softening length. Not for `wh` or `wh8` |
| `runs` | 1 | Number of independent runs, shared between processor cores |
| `randomise` | `.false.` | Turn each bound body in the bodies file through a random angle before each run |
| `seed` | 0 | Random seed. 0 picks a different one each time |
| `tolerance` | 5e-12, or 5e-14 for `abm_block` | Error allowed per step (`abm`, `abm_block`) |
| `steps_per_orbit` | 20 for `wh`, 12 for `wh8` | Steps in the shortest orbit (`wh`, `wh8`) |
| `eta` | 0.3 | Step size factor; smaller is more careful (`radau`) |

Set `OMP_NUM_THREADS` to limit how many cores are used. It affects `runs`, and
single runs of `abm`, `abm_block` or `radau` with more than 128 massive bodies.

**Energy is not enough to judge a result.** It says little about where along its
orbit a planet has got to. Use `check_positions` when that matters.

## Bodies file

The first line that is not a `#` comment says which layout follows:

- `cartesian`: name, mass (solar masses), x y z (AU), vx vy vz (AU/day)
- `elements`: name, mass, semi-major axis (AU), eccentricity, inclination, node,
  argument of pericentre, mean anomaly (degrees). The first body is the one the
  others orbit, and its elements are ignored

A mass of 0 makes a test particle, which feels gravity but does not cause any.
These are cheap, as they do not interact with each other.

`examples/` has the real Solar System on 1 January 2000, with and without a
separate Moon, from the JPL DE421 ephemeris.

## Output

- `NAME_orbits.csv`: position relative to the central body and orbital elements
  of every body at each output time
- `NAME_conserved.csv`: relative errors in energy and angular momentum
- `NAME_summary.csv` (more than one run): the range of each body's semi-major
  axis and eccentricity. A negative semi-major axis means it became unbound

`python plot_run.py NAME` plots a run (needs numpy and matplotlib).

## Source files

| File | Contents |
|---|---|
| `main.f90` | Settings, reports, multiple runs |
| `simulation.f90` | One run from start to finish, and its output files |
| `integrator_*.f90` | The integrators |
| `forces.f90` | Gravity and relativity |
| `system.f90` | The bodies: reading, writing, energy, orbital elements |
| `constants.f90` | Physical constants |

Do not compile with `-ffast-math` or `-Ofast`: they remove the compensated
summation that keeps rounding errors from building up.
