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

`r = 1` with `abstol = 0` is uniform refinement. Small `r` takes more steps with fewer
evaluations each; the total number of evaluations depends only weakly on it, so `0.5` is a
reasonable default. Large `r` (0.8–1) reduces the number of steps, which matters when the
steps are evaluated in parallel or in batches.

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

The indicator is an estimate. For a smooth solution the true error of the points is within a
small factor of `abstol`; check it on your problem by solving with two tolerances.

## Grading

`maxleveldiff = 1` (default) splits an n-cube that touches one more than one level finer, so
neighbouring n-cubes differ by at most a factor of two in size. This keeps the reconstruction
free of gaps where the size changes and costs a few per cent more evaluations. `0` switches
it off. `globalleveldiff = k` additionally keeps every n-cube within `k` levels of the finest
one.

## Refining for another quantity

The mesh can also follow a quantity stored as side data (a response amplitude, a frequency):
`sidedatatol` splits the n-cubes over which that quantity varies by more than the given
amount. See [Side data](@ref).

## When uniform refinement is the better choice

- The solution is equally curved everywhere (a circle, a sphere): nothing can be saved.
- A fixed, regular resolution is wanted for post-processing.
- The function is not smooth (fractal boundary, noise): the indicator never falls below the
  tolerance. Use `interpolationorder = 0`, a number of steps, and a budget — see
  [Non-smooth and fractal sets](@ref).
