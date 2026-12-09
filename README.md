# xpbd-cloth

[![ci](https://github.com/Kaustubh-1420/xpbd-cloth/actions/workflows/ci.yml/badge.svg)](https://github.com/Kaustubh-1420/xpbd-cloth/actions/workflows/ci.yml)

A small C++20 cloth solver using XPBD (Macklin, Müller & Chentanez 2016), written from
public papers, and checked against closed-form answers rather than by eye. You give it
physical parameters (stiffness in N·m, compliance in m/N, density in kg/m²) and it gives
the same answer whatever the time step, iteration count or mesh, within stated limits.

<img src="docs/hang.gif" width="360" alt="A cloth pinned at two corners falls; one pin slides in and the cloth gathers into folds">

*1 m × 1 m cloth, near-equilateral mesh, stretch + bending, one pin sliding in. Light
velocity damping (1.5/s) so it settles. There is no self-collision, so folds can pass
through each other.*

## What it shows

### 1. Stiffness that means what it says (stretch)

A mass hanging from one compliant constraint should stretch by exactly *m g α*, at any
time step and any iteration count. XPBD does, to 10⁻¹¹. Plain PBD, even when tuned to be
exact at one setting, is wrong at the other eight: more iterations or a smaller time step
make the same "spring" stiffer until it's rigid. The PBD case is kept in the suite as a
test that must fail (`tests/test_hooke.cpp`).

### 2. Bending calibrated against plate theory

![Bending figure: energy vs plate theory, cantilever sag vs grading, energy vs bend direction](docs/bending.png)

- **A.** Roll the cloth onto a perfect cylinder, with no solver involved, and compare the
  stored bending energy with a plate of stiffness *D*. Normalised bending matches, on
  uniform and graded meshes alike. Naive bending (one stiffness per hinge) is right on a
  uniform mesh and up to 32% too stiff once the rows are graded.
- **B.** A cantilevered strip under its own weight. Normalised bending sags 8–16% more
  than Euler–Bernoulli at every grading. The gap shrinks as the mesh is refined, toward
  about 5% for this strip's width: a plate effect, not discretisation (see Limits).
  Naive drifts to 2×. One XPBD run to rest
  sits on the curve (0.1% off).
- **C.** The same bend in different directions. On a square grid (one diagonal per quad)
  the stiffness ranges from 0.75× to 3× depending on direction. On the near-equilateral
  (staggered) mesh it is within 1% of plate theory in every direction.

The hinge weight is the discrete-shells weight (Grinspun et al. 2003; Wardetzky et al.
2007) divided by 3. On regular meshes the published weight gives an effective stiffness
of 3*D* for row-aligned bends, so dividing by 3 makes *D* the plate stiffness. Checked by
the cylinder test, which fails on the undivided weight.

### 3. What XPBD costs

![Solver-cost figure: tip sag error vs iterations per step for several meshes](docs/solver_cost.png)

The same strip and the same material, checked against the small-deflection static
solution of the same discrete model (`include/xpbd/static.hpp`, a matrix-free conjugate
gradient solve). A coarse mesh is within 1% at 10 iterations per step. A medium one needs
about 100. A finer or graded mesh is still off at 1000 (5.8% at 16 across, 1.7% graded);
16 across needs 3000. At low budgets it never comes to rest. At a fixed low budget, a
finer mesh makes the same fabric look floppier.

### 4. Energy

![Energy figure: energy lost over time and vs time step](docs/energy.png)

With no physical damping, every joule lost is numerical dissipation. Early on it shrinks
steadily with the time step (16× finer step, 10× less lost by 0.5 s). Over 10 s all
converged runs lose about 0.6 J of roughly 1 J, once the motion breaks into fine
flutter. The energy ledger also caught a convergence failure the animation hid: at 5
substeps × 1 iteration, edges stretch over 100% and the "elastic energy" is solver error.

### 5. Speed

One constraint projection (stretch or bending) costs about 38–40 ns at 5 or more
iterations (~39–50 ns at 1), from 149 to 30,000 vertices: cost grows linearly with
constraints × iterations, with no cache cliff at these sizes. Apple M1, single thread,
Release build, no SIMD (`apps/timing.cpp`).

| Mesh (triangles across) | Vertices | 1 iteration | 5 iterations | 20 iterations |
|---|---|---|---|---|
| 10 | 149 | 0.03 ms | 0.15 ms | 0.58 ms |
| 20 | 516 | 0.12 ms | 0.57 ms | 2.2 ms |
| 40 | 1,950 | 0.47 ms | 2.2 ms | 8.5 ms |
| 80 | 7,579 | 2.2 ms | 8.6 ms | 34 ms |
| 160 | 30,039 | 7.9 ms | 35 ms | 136 ms |

*Time per step.* Read it together with figure 3: the iterations a mesh needs grow with
its resolution, so the real cost of a converged answer grows faster than the vertex count.

### 6. Where it blows up

A cloth tilted 30° and dropped 0.6 m onto a frictionless floor, 2 s, no damping. A stable
run can only lose energy, so "blows up" means kinetic + gravitational energy rose above
its start (constraint energy is left out: unconverged, it counts solver error as stored
energy). Same result at every bending stiffness from 10⁻⁶ to 10⁻³ N·m:

| Substeps per 1/60 s | 1 iteration | 2 iterations | 5 iterations | 10 iterations |
|---|---|---|---|---|
| 20 | blows up | blows up | stable | stable |
| 80 | blows up | blows up | stable | stable |
| 320 | stable | stable | stable | stable |

The worst run gains 259 J of motion from a fall that releases 1.2 J. Bending stiffness
plays no part: the trigger is unconverged stretch (20–87% edge strain) at the landing.
Large hinge angles on their own are not a sign of trouble here: with no self-collision,
a soft cloth folds through itself (`apps/stability.cpp`).

### 7. Knowing when it has converged

![Residual figure: true error vs constraint residual](docs/residual.png)

The answer key in section 3 only exists for static scenes. For anything else, the
constraint residual of the last step (`include/xpbd/residual.hpp`: what is left of
C + α̃λ = 0, Macklin et al. 2016 eq. 10) is the available gauge. On the cantilever, where
both are known, the bending residual tracks the true error: higher residual, higher
error, with the three meshes lining up to within about 2×. Below about 3×10⁻⁴ rad every
run was within 1%; that is a working figure from these runs, not a general rule. The
stretch residual does not track the error here: stretch converges long before bending.

## Tests

30 test cases (`ctest`). Several come in pairs, where the known-bad version is checked to
fail:

| Test | Known-bad partner |
|---|---|
| Hooke's law: stretch = *m g α* at every Δt and iteration count | plain PBD |
| Cylinder energy = plate theory, uniform and graded | the published 3× weight; naive bending on a graded mesh |
| Energy is direction-independent on the staggered mesh | square grid at 45° |
| Tracked hinge angle stays continuous through 180° | the raw `atan2` reading, which jumps |
| Converged XPBD = static solution within 1%; staggered cantilever's gap to beam theory shrinks with refinement and with width | (mutation-checked: bending without /Δt² or without the α̃λ term fails it) |
| A hinge swung past 180° turns back at the energy bound, inside the solver | (mutation-checked: the raw `atan2` angle flips it over) |
| Velocity damping = exact (1 − *c* Δt)ⁿ decay | (mutation-checked: 10× damping fails it) |
| Bending gradient = finite differences | (mutation-checked: a flipped sign fails it) |

Also: pins never move, ground contact never penetrates and doesn't bounce, mass is
density × area at any resolution, the energy ledger matches hand-worked values. The suite
passes locally with Apple Clang, and under AddressSanitizer and UndefinedBehaviorSanitizer.
CI (`.github/workflows/ci.yml`) runs it with GCC and Clang on Linux, Clang on macOS, and
under both sanitizers.

## Build and run

```sh
cmake -S . -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

`scripts/reproduce.sh` rebuilds everything, reruns every experiment and regenerates the
figures in `docs/` (about 50 minutes on an M1, most of it the solver-cost sweep).

Header-only library in `include/xpbd/`:

| Header | Contents |
|---|---|
| `solver.hpp` | XPBD step, distance constraints, ground contact |
| `bending.hpp` | dihedral bending constraint, gradient, continuous angle |
| `cloth.hpp` | square and staggered grids, mass lumping, hinges, bending weights |
| `energy.hpp` | energy ledger (kinetic, gravity, stretch, bending) |
| `static.hpp` | small-deflection static solution, for checking XPBD |
| `scenes.hpp` | cantilever, cylinder rolling, beam-theory reference |
| `residual.hpp` | constraint residual after a step (C + α̃λ), stretch and bending |
| `io.hpp` | OBJ export |
| `particles.hpp` | particle state (positions, velocities, inverse masses) |
| `vec3.hpp` | 3-vector type and operations |

## Limits (as found)

- **No self-collision and no friction.** The floor is frictionless.
- **Bending calibration is for regular meshes.** Exact for row-aligned bends on square
  grids, direction-independent on the staggered mesh. Irregular meshes are untested.
  Poisson's ratio isn't a parameter: the mesh sets it.
- **The staggered cantilever is 7.7% softer than beam theory at 32 across.** About 2.6%
  is mesh error (first order in edge length, likely the one-row clamp). About 5% is a
  plate effect, not discretisation: with the mesh error removed, a strip half as wide as
  it is long sags 1.050× beam theory, falling to 1.007× at four times as wide. Narrow
  strips are softer, consistent with the mesh's effective Poisson ratio (1/(1−ν²)),
  which the sweep pins down only as ν², not its sign.

  | Strip width ÷ length | 0.125 | 0.25 | 0.5 | 1 | 2 | 4 |
  |---|---|---|---|---|---|---|
  | Sag ÷ beam theory, mesh error removed | 1.097 | 1.076 | 1.050 | 1.029 | 1.014 | 1.007 |

  Static solution, no solver budget involved. Each width is extrapolated to zero edge
  length from its two finest meshes (the error halves with the edge length)
  (`apps/width_sweep.cpp`). The cantilever in figure 2B and the tests is 0.5.

- **Fine and graded meshes need many iterations.** One run (16 across, 1000 iterations)
  settles 5.8% stiffer than the static solution after being far too soft at lower
  budgets. It is under-convergence: at 3000 iterations it is within 0.4% (0.35% soft at
  a tenth of the load; at full load that happens to cancel the ~0.4% stiffening from
  geometric nonlinearity, so the figure shows 0.01%). It isn't geometric nonlinearity
  (5.6% stiff at a tenth of the load). The error changes sign
  as iterations grow, so its sign doesn't say which way more iterations will move it.
- **Too few iterations at a coarse time step blow up** on a hard landing (section 6).
  The demos use 5 iterations.
- **Velocity damping** is used in the demos and the static runs. At rest it can't change
  where things settle, only how fast.

## References

- M. Macklin, M. Müller, N. Chentanez. *XPBD: Position-Based Simulation of Compliant
  Constrained Dynamics.* MIG 2016.
- M. Müller, B. Heidelberger, M. Hennix, J. Ratcliff. *Position Based Dynamics.* 2007.
- R. Bridson, S. Marino, R. Fedkiw. *Simulation of Clothing with Folds and Wrinkles.* SCA 2003.
- E. Grinspun, A. Hirani, M. Desbrun, P. Schröder. *Discrete Shells.* SCA 2003.
- M. Wardetzky, M. Bergou, D. Harmon, D. Zorin, E. Grinspun. *Discrete Quadratic
  Curvature Energies.* CAGD 2007.

## License

MIT. Uses [doctest](https://github.com/doctest/doctest) 2.4.11 (MIT), vendored in
`third_party/doctest/`.
