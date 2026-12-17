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
- Each n-cube is halved only along the axes that reduce its error
  ([Halving only the axes that need it](@ref)).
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

## Halving only the axes that need it

Halving an n-cube along every axis is wasteful where the solution needs a finer step in one
parameter only. The curve `y = sin(1/x)` is the typical example: towards small `x` it oscillates
faster and faster, so `x` has to be resolved ever more finely, while the resolution needed in `y`
stays the same. An adaptive run therefore decides for every n-cube *which axes* are halved
(`directions = :auto`, the default with a tolerance); `directions = :all` halves every axis:

```@example ad
wave(x, y) = y - sin(1 / x)
box = (:x => 0.05:0.05:1, :y => -1.55:0.1:1.55)
options = (abstol = (1e-4, 1e-2), refinementratio = 0.5, selection = :count, verbosity = 0)

every = MDBM.solve!(MDBM.MDBMProblem(wave, box), 80; directions = :all, options...)
auto  = MDBM.solve!(MDBM.MDBMProblem(wave, box), 80; options...)            # directions = :auto

fig = Figure(size = (900, 620))
for (k, (p, name)) in enumerate(((every, ":all"), (auto, ":auto")))
    for (row, limits) in enumerate(((0.05, 1.0, -1.1, 1.1), (0.05, 0.12, -1.1, 1.1)))
        ax = Axis(fig[row, k]; limits, xlabel = "x [–]", ylabel = "y [–]",
                  title = row == 1 ? "$name: $(length(p.fcache)) evaluations" : "left end, enlarged")
        MDBM.mdbmplot!(ax, p; cubes = true, markersize = 0)
        MDBM.mdbmplot!(ax, MDBM.reconstruct(p); color = :crimson)
    end
end
fig
```

### How the axes are chosen

Inside an n-cube, with the local coordinates `ξ ∈ [-1, 1]ᴺ`, a smooth function is close to

```math
f(\xi) \approx \bar f + \sum_d g_d\,\xi_d + \tfrac12 \sum_d \delta_d\,\xi_d^2 + \sum_{i<j} t_{ij}\,\xi_i \xi_j .
```

The method keeps the linear part, so the rest is the error of the fitted model. Divided by the length
of the gradient it is an error of the position of the solution:

```math
E = \frac{1}{\lVert g\rVert}\Bigl(\tfrac12\sum_d |\delta_d| + \sum_{i<j}|t_{ij}|\Bigr),
\qquad
\Delta E_d = \frac{1}{\lVert g\rVert}\Bigl(\tfrac38 |\delta_d| + \tfrac12\sum_{j\neq d} |t_{dj}|\Bigr).
```

**The norm of `g`.** `‖g‖` is the Euclidean length of the gradient with respect to the parameters,
`‖g‖ = (Σ_d (g_d / h_d)²)^½`, where `h_d` is half the edge of the n-cube along axis `d`. `1/‖g‖` is then the
Euclidean distance between two level sets of the linear model that differ by one in `f`, and `E` is a
distance in the units of the parameters, the quantity that `abstol` limits. The other settings change the
coordinates in which this length is taken:

- `abstol = (tol₁, tol₂, …)`: the parameters are divided by their tolerances, `‖g‖ = (Σ_d (tol_d · g_d / h_d)²)^½`;
- `errormetric = W` (a matrix): `‖g‖ = √(∇fᵀ W⁻¹ ∇f)`, so `E` is the length `√(ΔxᵀWΔx)` of the shortest displacement;
- `errormetric` as a function: the displacement along the gradient is computed as above, and the function gives its size.

With one equation the norm scales `E` and every `ΔE_d` by the same factor, so it does not change which
axes are halved; it only changes how strict `abstol` is. In the max-norm, for example, the same displacement
would be shorter by a factor between 1 and `√N`, depending on the direction of the gradient: the run would act
as if `abstol` were up to `√N` times larger. To use such a measure, give it as an `errormetric` function,
e.g. `(dx, x) -> maximum(abs, dx)`. With several equations `E` is the distance between the solution sets of the
models, which takes the angles between the gradients into account. (`normp`, the p-norm of the test whether
an n-cube is kept, is a different setting; see [`solve!`](@ref).)

`ΔE_d` is what one halving of axis `d` removes, because it divides `δ_d` by 4 and `t_dj` by 2. The
n-cube is halved along every axis with `ΔE_d ≥ directionratio · max ΔE`. No additional evaluation
is needed:

- `t_ij` follows from the corner values of the n-cube;
- `δ_d` is the second difference over the two halves of the parent, measured whenever axis `d` is
  halved and divided by 4 for the children. Along an axis that was not halved the value of the parent
  remains valid, and it never falls below `inheritederror` times the parent's value. An n-cube found by
  the neighbour check takes over the values of the n-cube next to it, or larger ones where the known
  values around it show them.

The cells of the initial grid have no parent, so the first step halves them along every axis. After that,
for `y = sin(1/x)`, only `δ_x` differs from zero and every n-cube is halved along `x` alone. `E`
replaces the comparison with the parent's model as the error indicator of the run. The derivation
assumes a function that is smooth on the scale of the n-cube. With `interpolationorder = 0` the point is
the centre of the n-cube, and the size of the n-cube across the solution, `Σ|g_d|/‖g‖`, is added to `E`.

### The options

| `directions =` | axes that are halved | use |
|:--|:--|:--|
| `:auto` (default with `abstol` or `refinementratio < 1`) | for each n-cube those that reduce its error most | adaptive runs |
| `:all` (default of uniform runs) | every axis, the same as `1:N` | a uniform step; n-cubes of the same shape everywhere; the behaviour up to v1.2 |
| `[2, 3]` or `[:w, :omega]` | only these, in every n-cube | the resolution of the other parameters is fixed by the initial grid |

`directionratio` (default 0.5) is seldom worth changing: between 0.3 and 0.7 the number of evaluations
changed by at most 30 % in our tests.

!!! warning "A fixed list does not control the error of the other axes"
    With `directions = [:x]` the cells keep their initial size along `y`. The error that only a halving
    along `y` can reduce stays, however many steps are made, and the tolerance does not see it. Use a list
    only if the solution is known to be straight along the other parameters, or if their initial step
    is fine enough; otherwise `:auto` finds the same axes by itself.

`:auto` gains the more, the more unequal the axes are: parameters with very different scales in the
solution, an initial grid that is much finer in one direction, or one tolerance per parameter. The gain is
small or absent if the solution is curved alike in every direction (a circle on an even grid) or runs
diagonally to the axes.

| problem | `abstol` | evaluations, `:all` | evaluations, `:auto` |
|:--|:--|--:|--:|
| `y = sin(1/x)`, grid steps 0.05 × 0.1 | (10⁻⁵, 10⁻³) | 49 564 | 2 409 |
| circle of radius 1, grid steps 0.01 × 1 | 10⁻⁵ | 310 975 | 12 821 |
| ellipsoid, semi-axes 1 × 1 × 0.3 (surface) | 10⁻³ | 78 880 | 39 415 |
| stability lobes of turning, `(Ω, w, ω)` (curve, two equations) | (10⁻⁴, 10⁻², 10⁻²) | 102 193 | 69 640 |
| circle of radius 1, even grid (step 0.25) | 10⁻⁵ | 10 216 | 10 216 |
| sine wave along the diagonal of the box | 10⁻⁵ | 11 219 | 13 673 |

The n-cubes have different shapes after such a run. They still fill the region around the solution without
overlap, and [`reconstruct`](@ref) joins them across the different sizes.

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

The metric only changes how the error indicator measures distances: the displacement between the
solution sets of the parent's and the child's fitted models, and that of the parent's point from the
child's set. With a matrix both are measured in that metric, and the displacement between the two solution
sets is the shortest one in it. With a function the
displacements are computed in the units of the parameters and the function gives their size. The point of
an n-cube itself does not depend on the metric: it is always the point of the fitted solution set closest to
the centre of the n-cube, in the local coordinates `ξ ∈ [-1, 1]ᴺ` of the n-cube (see [How it works](@ref)).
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
in our tests with `directions = :all`, `r = 1` (`:minmax`) and `r = 0.5` (`:count`) gave the same final
n-cubes for all 45 combinations of problem and tolerance. Small `r` takes more steps with fewer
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
| `:model` (default) | the linear model of the parent n-cube with the linear model of the n-cube, over the n-cube; with `directions = :auto` the second differences along every axis | tracks the true error most closely |
| `:parent` | the point of the parent with the fitted solution of the n-cube | cheaper to interpret, blind where the curve only turns |
| `:residual` | the residual of the linear fit at the corners | needs no parent; zero for a curve (two parameters, one equation) fitted exactly |
| `:max` | the largest of the three | the most cautious |

`inheritederror = 1/4` (default) keeps the indicator of an n-cube at no less than a quarter of
its parent's. Without it one accidental agreement between parent and child — typical where
the curvature changes sign — would mark an n-cube as converged too early.

The indicator is an estimate, and `abstol` is compared with the estimate, not with the true
error. For a smooth solution resolved by the n-cubes the largest true error was at most 1.1
times `abstol` with `:auto` and 1.6 times with `:all` in the tests below. It can be much larger in two situations: while
the n-cubes are still coarse compared with the features of the solution (a thin ellipse of
half width 0.04 with `abstol` of 3·10⁻³ to 3·10⁻²: 2–14×; `sin(1/x)` with `abstol` of 10⁻⁴ to
10⁻³: 14–59×, at a few points), and next to a cusp (up to 5× with `:auto` and 10× with `:all`). Check it on your
problem by solving with two tolerances, and ask for a tolerance about ten times smaller than
the error you need where no single point may exceed it.

## Grading

Grading belongs to `directions = :all`; the n-cubes of `:auto` or of a list of axes are not graded.
`maxleveldiff = 1` (default) splits an n-cube that touches one more than one level finer, so
neighbouring n-cubes differ by at most a factor of two in size. This gives a mesh that changes
gradually and costs a few per cent more evaluations. The reconstruction does not need it. `0` switches
it off. `globalleveldiff = k` additionally keeps every n-cube within `k` levels of the finest
one.

`balancecheck` says when the grading is applied, like `neighbourcheck` for the neighbour search:

| `balancecheck` | grading | use |
|:--|:--|:--|
| `:every` | in every step (the behaviour of v1.0.0) | the grading also acts as a safeguard of the error indicator: an n-cube next to a much finer one is split and gets a new estimate |
| `:end` (default) | once, after the last step (repeated until no n-cube is split) | cheaper, most where the levels spread widely (2× faster next to the cusps of the test below); the final mesh is graded as with `:every`, but the safeguard is missing (keep the default `inheritederror`). In 45 test runs it gave the same evaluations within 6 % and the same largest error |
| `:never` | not at all, the same as `maxleveldiff = 0` | the size of neighbouring n-cubes does not matter |

The grading only examines the n-cubes that are finer than the coarsest level plus `maxleveldiff`,
because no other n-cube can be too fine for a neighbour. On a uniformly curved set it therefore
costs nothing, and an adaptive run costs about as much as a uniform one with the same number of
evaluations.

## Refining for another quantity

The mesh can also follow a quantity stored as side data (a response amplitude, a frequency):
`sidedatatol` splits the n-cubes over which that quantity varies by more than the given
amount. See [Side data](@ref), and the resonance band of the
[Stability chart of a delayed oscillator](@ref).

## Uniform or adaptive?

The figure compares uniform refinement with adaptive runs that halve every axis (`:all`) and that choose
the axes (`:auto`), on four curves:

- an ellipse with semi-axes 1 and 0.6 (curvature varies by a factor 4.6),
- a thin ellipse with semi-axes 1 and 0.04 (curvature varies by a factor 15 600),
- `|x|^0.5 + |y|^0.5 = 1`, with four cusps and a gradient that is unbounded at them,
- `y = sin(1/x)` for `x = 0.05 … 1`, which oscillates ever faster towards small `x`.

The first three start from the same 13 × 13 grid (spacing 0.25, centre shifted by (0.0123, 0.0071) so
that nothing is symmetric to the grid), the last one from steps of 0.05 in `x` and 0.1 in `y`. The error of a
point is its distance from the exact curve. In the first three columns every column of colour is the
distribution of the errors of all n-cubes after one step (adaptive: `abstol = 1e-8`, `r = 0.5`,
`:count`); the red line is the largest error, the white one the median. The last column shows the largest
error of finished runs: uniform after 0–12 steps (0–10 for `sin(1/x)`), adaptive for
`abstol = 10^-1 … 10^-8` (the dashes mark the requested `abstol`). None of the curves has a jump, so
the runs used `jumpcheck = 0`.

![Error distribution of uniform and adaptive refinement](../assets/fig_uniform_vs_adaptive.png)

| curve | largest error | uniform: evaluations | `:all`: evaluations | `:auto`: evaluations |
|:--|:--|--:|--:|--:|
| ellipse 1 × 0.6 | 1·10⁻⁴ | 2 057 (4 steps) | 2 540 | 2 842 |
| ellipse 1 × 0.6 | 3·10⁻⁸ | 130 133 (10 steps) | 130 133 | 161 251 |
| thin ellipse 1 × 0.04 | 9·10⁻⁵ | 23 539 (8 steps) | 7 677 | 1 156 |
| thin ellipse 1 × 0.04 | 1.2·10⁻⁶ | 182 601 (11 steps) | 92 945 | 8 775 |
| `\|x\|^0.5 + \|y\|^0.5 = 1` | 1·10⁻⁴ | 156 099 (10 steps) | 15 524 | 4 640 |
| `\|x\|^0.5 + \|y\|^0.5 = 1` | 3·10⁻⁵ | 638 003 (12 steps) | 73 637 | 11 618 |
| `y = sin(1/x)` | 1.4·10⁻⁵ | 746 620 (10 steps) | 64 623 | 3 595 |
| `y = sin(1/x)` | 1·10⁻⁸ | — | 2 088 172 | 55 204 |

What the figure shows:

- **Uniform refinement spreads the errors over several decades.** The median follows the
  second-order rate (4× smaller per step), but the largest error is set by the most curved
  part. After 12 steps the largest error is 2 times the median on the ellipse, 29 times on
  the thin ellipse and 10⁴ times next to the cusps, where it falls only at about first order
  (2× per step).
- **Adaptive refinement compresses the distribution from above.** The largest error follows
  `abstol`, and the evaluations go where the large errors are. On the nearly evenly curved ellipse the
  three need about the same number of evaluations; on the thin ellipse and at the cusps `:all`
  needs 2–10 times fewer than uniform refinement.
- **Choosing the axes compresses it further.** With `:auto` the largest error and the median
  stay closest together. The n-cubes become long along the curve where the curve is nearly parallel to an
  axis, which saves another factor of 3–11 on the thin ellipse and at the cusps, and of 18–38 on
  `sin(1/x)`.
- **No method sees what its grid does not resolve.** On the thin ellipse and on `sin(1/x)` the largest error
  stays far above `abstol` for coarse tolerances (the dashes far below the points): part of the curve is
  still missed or badly resolved by the cells. It meets `abstol` as soon as the cells resolve the curve.
- **The cost of the adaptivity itself is small.** The time grows almost in proportion to the number of
  evaluations for all three. For a cheap function one evaluation takes 0.9–2.6 μs (two or three parameters,
  one thread), with `:auto` up to 30 % more than with `:all` on surfaces and up to 85 % more on space curves. This is
  bookkeeping only: for a function that takes 1 ms it is 0.1–0.3 % of the run time, and the number of evaluations decides.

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
