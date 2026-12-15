# Adaptive refinement

By default every bracketing n-cube is halved in every step (*uniform* refinement). With a
tolerance the method refines only the n-cubes whose estimated error is still too large, so a
smooth part of the solution is described by a few large n-cubes and a sharp bend by many small
ones.

```@setup ad
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## A tolerance instead of a number of steps

```@example ad
f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)      # a curve with a sharp peak
grid = (:x => -2:0.5:2, :y => -2:0.5:2)

adaptive = MDBM.MDBMProblem(f, grid)
MDBM.solve!(adaptive, 80; abstol = 1e-4, refinementratio = 0.5, selection = :count, verbosity = 0)

uniform = MDBM.solve!(MDBM.MDBMProblem(f, grid), 7; verbosity = 0)

(adaptive = (ncubes = length(adaptive.ncubes), evaluations = length(adaptive.fcache)),
 uniform  = (ncubes = length(uniform.ncubes),  evaluations = length(uniform.fcache)))
```

- `abstol` is the requested accuracy of the points. A single number is a distance in the
  parameter space, so it assumes parameters of the same unit and comparable scale. For
  parameters of different units or scales give one tolerance per parameter,
  `abstol = (tol₁, tol₂, …)`, each in the unit of its parameter; the mesh then does not depend
  on the choice of units.
- The first argument (`80`) is now only an upper bound on the number of steps; the refinement
  stops when no n-cube is above the tolerance.
- `refinementratio` and `selection` decide how many of the n-cubes above the tolerance are
  split in one step.

```@example ad
fig, ax, _ = MDBM.mdbmplot(adaptive; cubes = true, markersize = 0)
MDBM.mdbmplot!(ax, MDBM.reconstruct(adaptive); color = :crimson)
fig
```

The size of the n-cubes of the result:

```@example ad
levels = MDBM.getcubelevel(adaptive)          # number of halvings of each n-cube
errors = MDBM.getcubeerror(adaptive)          # its error indicator
(levels = extrema(levels), largest_indicator = maximum(errors))
```

## Parameters of different units: the error metric

`abstol = (tol₁, tol₂, …)` measures the error in units of one tolerance per parameter. For a
coupling between the parameters, or a tolerance that changes over the box, give
`errormetric`; the error is then compared with the number `abstol`:

- a symmetric positive definite matrix `W`: the length of a displacement `Δx` is
  `√(Δxᵀ W Δx)`. `W = Diagonal(1 ./ tol.^2)` with `abstol = 1` is the same as
  `abstol = tol`; off-diagonal terms weight combinations of the parameters.
- a function `(Δx, x) -> distance`: `Δx` is the displacement in the units of the parameters
  (an `SVector`), `x` the point of the n-cube as a tuple of parameter values. A relative
  tolerance, for example, divides by the size of `x`:

```@example ad
relative = MDBM.solve!(MDBM.MDBMProblem(f, grid), 80; abstol = 1e-2, refinementratio = 0.5,
                       selection = :count, verbosity = 0,
                       errormetric = (dx, x) -> hypot(dx...) / (0.1 + hypot(x...)))
weighted = MDBM.solve!(MDBM.MDBMProblem(f, grid), 80; abstol = 1e-4, refinementratio = 0.5,
                       selection = :count, verbosity = 0,
                       errormetric = [0.01 0.0; 0.0 1.0])     # an error in x counts 10 times less
(relative = length(relative.ncubes), weighted = length(weighted.ncubes), plain = length(adaptive.ncubes))
```

With a matrix the closest points are computed in that metric. With a function the
displacements are computed in the units of the parameters and the function gives their size.
For an axis whose ticks are not numbers (vectors, user types) the unit of that axis is one
cell of the initial grid.

## The selection rule

In every step the n-cubes with an indicator of at least `abstol` are candidates. Of these,
the ones above a threshold are split; with `r = refinementratio`:

| `selection` | Threshold | Character |
|---|---|---|
| `:minmax` (default) | `r·min + (1 − r)·max` of the indicators | cautious: few n-cubes per step while the errors are spread widely |
| `:meanmax` | `r·mean + (1 − r)·max` | in between |
| `:count` | the largest `r` fraction of the n-cubes | predictable: a fixed share per step; a good general choice with `r = 0.5` |

`r = 1` with `abstol = 0` is uniform refinement. `r` decides the *order* in which the n-cubes
are split, not the final result: a run to a tolerance ends when every n-cube is below it, and
in the tests below `r = 1` (`:minmax`) and `r = 0.5` (`:count`) gave the same final n-cubes for
all 45 combinations of problem and tolerance. Small `r` takes more steps with fewer
evaluations each and is the better choice together with a budget (`evaluationlimit`,
`timelimit`), because the run then stops with the largest errors removed first. For very
expensive functions a smaller value such as `r = 0.1` (`:count`) can therefore be worth its
additional steps, mainly where the solution has cusps or sharp corners; on smooth curves it
gains little over `r = 0.5`. Large `r`
(0.8–1) reduces the number of steps, which matters when the steps are evaluated in parallel or
in batches.

## The error indicator

No exact error is available for a black-box function, so the method compares what it knew
before a split with what it knows after it. `errorindicator` chooses how:

| Value | What is compared | Remark |
|---|---|---|
| `:model` (default) | the linear model of the parent n-cube with the linear model of the n-cube, over the n-cube | tracks the true error most closely |
| `:parent` | the point of the parent with the fitted solution of the n-cube | cheaper to interpret, blind where the curve only turns |
| `:residual` | the residual of the linear fit at the corners | needs no parent; zero for a curve (two parameters, one equation) fitted exactly |
| `:max` | the largest of the three | the most cautious |

`inheritederror = 1/4` (default) keeps the indicator of an n-cube at no less than a quarter of
its parent's. Without it one accidental agreement between parent and child — typical where
the curvature changes sign — would mark an n-cube as converged too early.

The indicator is an estimate, and `abstol` is compared with the estimate, not with the true
error. For a smooth solution resolved by the n-cubes the largest true error was at most 1.25
times `abstol` in the tests below. It can be several times larger in two situations: while
the n-cubes are still coarse compared with the features of the solution (a thin ellipse of
half width 0.04 with `abstol` of 3·10⁻³ to 3·10⁻²: 6–14×), and next to a cusp (1.1–9.7×,
while the 99th percentile of the errors stayed within 1.6 × `abstol`). Check it on your
problem by solving with two tolerances, and ask for a tolerance about ten times smaller than
the error you need where no single point may exceed it.

## Grading

`maxleveldiff = 1` (default) splits an n-cube that touches one more than one level finer, so
neighbouring n-cubes differ by at most a factor of two in size. This keeps the reconstruction
free of gaps where the size changes and costs a few per cent more evaluations. `0` switches
it off. `globalleveldiff = k` additionally keeps every n-cube within `k` levels of the finest
one.

`balancecheck` says when the grading is applied, like `neighbourcheck` for the neighbour search:

| `balancecheck` | grading | use |
|:--|:--|:--|
| `:every` | in every step (the behaviour of v1.0.0) | the grading also acts as a safeguard of the error indicator: an n-cube next to a much finer one is split and gets a new estimate |
| `:end` (default) | once, after the last step (repeated until no n-cube is split) | cheaper, most where the levels spread widely (2× faster next to the cusps of the test below); the final mesh is graded as with `:every`, so the reconstruction is the same, but the safeguard is missing (keep the default `inheritederror`). In 45 test runs it gave the same evaluations within 6 % and the same largest error |
| `:never` | not at all, the same as `maxleveldiff = 0` | only the points are needed; the reconstruction can have gaps where neighbours differ by more than one level |

The grading only examines the n-cubes that are finer than the coarsest level plus `maxleveldiff`,
because no other n-cube can be too fine for a neighbour. On a uniformly curved set it therefore
costs nothing, and an adaptive run costs about as much as a uniform one with the same number of
evaluations.

## Refining for another quantity

The mesh can also follow a quantity stored as side data (a response amplitude, a frequency):
`sidedatatol` splits the n-cubes over which that quantity varies by more than the given
amount. See [Side data](@ref).

## Uniform or adaptive?

The figure compares the two on three closed curves, from the same 13 × 13 initial grid
(spacing 0.25, centre shifted by (0.0123, 0.0071) so that nothing is symmetric to the grid):

- an ellipse with semi-axes 1 and 0.6 (curvature varies by a factor 4.6),
- a thin ellipse with semi-axes 1 and 0.04 (curvature varies by a factor 15 600),
- `|x|^0.5 + |y|^0.5 = 1`, with four cusps and a gradient that is unbounded at them.

The error of a point is its distance from the exact curve. In the first two columns every
column of colour is the distribution of the errors of all n-cubes after one bisection step
(uniform, 0–12 steps) or after one iteration (adaptive, `abstol = 1e-8`, `r = 0.5`,
`:count`); the red line is the largest error, the white one the median. The third column shows
the largest error of finished runs: uniform after 0–12 steps, adaptive for
`abstol = 10^-1 … 10^-8` (the dashes mark the requested `abstol`).

![Error distribution of uniform and adaptive refinement](../assets/fig_uniform_vs_adaptive.png)

| curve | largest error | uniform: evaluations | adaptive: evaluations |
|:--|:--|--:|--:|
| ellipse 1 × 0.6 | 1·10⁻⁴ | 2 057 (4 steps) | 2 540 |
| ellipse 1 × 0.6 | 3·10⁻⁸ | 130 133 (10 steps) | 130 133 |
| thin ellipse 1 × 0.04 | 9·10⁻⁵ | 23 539 (8 steps) | 7 681 |
| thin ellipse 1 × 0.04 | 1.2·10⁻⁶ | 182 601 (11 steps) | 92 948 |
| thin ellipse 1 × 0.04 | 3·10⁻⁷ | 364 375 (12 steps) | 139 345 |
| `\|x\|^0.5 + \|y\|^0.5 = 1` | 1·10⁻⁴ | 156 099 (10 steps) | 16 455 |
| `\|x\|^0.5 + \|y\|^0.5 = 1` | 3·10⁻⁵ | 638 003 (12 steps) | 36 690 |

What the figure shows:

- **Uniform refinement spreads the errors over several decades.** The median follows the
  second-order rate (4× smaller per step), but the largest error is set by the most curved
  part. After 12 steps the largest error is 2 times the median on the ellipse, 29 times on
  the thin ellipse and 10⁴ times next to the cusps, where it falls only at about first order
  (2× per step).
- **Adaptive refinement compresses the distribution from above.** The largest error follows
  `abstol`, and the evaluations go where the large errors are. On the nearly evenly curved
  ellipse it ends with the same n-cubes as a uniform run of the same accuracy (no gain, no
  loss); on the thin ellipse it needs 2–3 times fewer evaluations, at the cusps 10–20 times
  fewer, and the gap grows with the accuracy.
- **The cost of the adaptivity itself is small.** With the grading of the previous section an
  adaptive run on a sphere costs 0.75–1.14 times the time of a uniform run of the same
  accuracy (v1.0.0: 1.7–3.4 times).

Uniform refinement remains the default because it needs no tolerance in the units of the
problem, and `solve!(problem, k)` always means *k* halvings of the cell size. Prefer it when

- the solution is equally curved everywhere (a circle, a sphere): nothing can be saved;
- a fixed, regular resolution is wanted for post-processing;
- the function is not smooth (fractal boundary, noise): the indicator never falls below the
  tolerance. Use `interpolationorder = 0`, a number of steps, and a budget — see
  [Non-smooth and fractal sets](@ref).

Prefer adaptive refinement (`abstol`) when the accuracy needed is known and the solution has
parts of very different curvature, corners, cusps or thin features. On an evenly curved set it
costs the same as uniform refinement, so it is also a safe choice when one does not know in
advance.
