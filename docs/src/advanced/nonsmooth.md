# Non-smooth and fractal sets

The default settings assume a function that is smooth on the scale of the n-cubes: a
hyperplane is fitted to the corner values. For a function with kinks, jumps, noise or a
fractal zero set that model is wrong, and the simpler rule is the robust one.

```@setup ns
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## Order 0: sign changes only

`interpolationorder = 0` keeps every n-cube in which each equation takes both signs among the
corners, and uses the centre of the n-cube as its point. Nothing is fitted.

```@example ns
function mandelbrot(x, y)
    c = complex(x, y); z = zero(c)
    for _ in 1:200
        z = z * z + c
        abs2(z) > 16 && break
    end
    return abs(z) - 2
end

p = MDBM.MDBMProblem(mandelbrot, (:re => -2:0.5:1, :im => -1.5:0.5:1.5))
MDBM.solve!(p, 7; interpolationorder = 0, verbosity = 0)

fig, ax, _ = MDBM.mdbmplot(p; connection = false, markersize = 1.5, color = :black,
                           axis = (aspect = DataAspect(),))
fig
```

| | Order 0 | Order 1 (default) |
|---|---|---|
| keeps an n-cube if | every equation changes sign on its corners | the fitted solution passes within the acceptance region |
| point | centre of the n-cube (error up to half an n-cube) | on the fitted solution (second-order error) |
| needs | nothing | a function that is close to linear inside an n-cube |
| fails for | two crossings of one edge | a saddle whose corner values cancel in the fit |

## Know the cost before it happens

For a smooth curve the number of n-cubes doubles per step. For a fractal boundary it grows
faster, by `2^D` with the box-counting dimension `D`, and the next step can be far more
expensive than the last. [`predictstep`](@ref) estimates it from the last two steps:

```@example ns
MDBM.predictstep(p)
```

`dimension` is the running estimate of `D` (1 for a smooth curve, 2 when the n-cubes fill an
area). Use a budget so that a run cannot escape:

```@example ns
limited = MDBM.MDBMProblem(mandelbrot, (:re => -2:0.5:1, :im => -1.5:0.5:1.5))
MDBM.solve!(limited, 30; interpolationorder = 0, evaluationlimit = 30_000)
```

## Kinks

A function with a kink on the solution — a maximum of several quantities, such as a spectral
radius or the largest real part of the eigenvalues — is smooth except where two branches
exchange. Order 1 works there, with a first-order error at the kink itself, and an adaptive
run keeps refining at the kink down to the tolerance. This is usually what one wants: the
corners of a stability chart are resolved. Expect the n-cubes at the kinks to be the smallest
ones.

## Noise

With noise of amplitude `δ` in the function values the zero set is known only to a width of
about `δ / ‖∇f‖`. Refining below that width does not improve the result: the n-cubes start
to fill the uncertain band, their number grows by nearly `2^N` per step instead of `2^(N-m)`,
and an adaptive run does not reach its tolerance.

- Stop at a cube size above `δ / ‖∇f‖` (a number of steps, or `abstol` well above that width).
- Use `evaluationlimit` as a safeguard.
- Watch `predictstep(p).dimension`: when it rises above the dimension of the solution set,
  the noise level has been reached.

## Jumps and poles: false sign changes

A jump of the function across zero and a pole both change the sign between neighbouring
points. One n-cube cannot tell them from a root: the corner values `-a` and `+a` fit a linear
function whether the function is a ramp or a step. Adaptive refinement makes it worse, because
a jump looks like an infinitely sharp bend to the error indicator: a false branch is refined to
the finest level and takes most of the evaluations.

### Roots or sign changes: what is returned

The interpolation order decides whether the method looks for roots or for sign changes.

- **Order 1 and 2 (default): roots.** An n-cube is kept if the solution set of the linear model
  fitted to its corner values passes through it or close to it (within `1 + ncubetolerance`
  half-sizes of its centre). A sign change is neither necessary (a branch that just misses the
  corners is kept) nor sufficient. Next to a pole the corner values are far from linear, e.g.
  `[74, 13, -20, 84]`, and the fitted model has its root outside the n-cube, so many pole
  n-cubes are dropped by the fit alone. Not all of them, and it depends on the direction of the
  pole relative to the grid; the rest is caught by the **jump test**, which is on by default
  (`jumpcheck = :auto`, i.e. 4 for these orders): such n-cubes are not refined any more, stay in
  the result, and `solve!` warns about them (with `verbosity ≥ 1`; `warnings = false` switches it off). Remove them with
  `dropcubes!`.
- **Order 0: sign changes.** Every n-cube in which each equation takes both signs is kept, its
  point is the centre. Poles, jumps and roots are all returned and refined; the jump test is
  off by default. Use it when the discontinuities are wanted too — the boundary of an indicator
  function that returns `±1` or a `Bool`, or the poles themselves — and tell them apart
  afterwards with [`jumpcubes`](@ref).

| you want | settings | afterwards |
|:--|:--|:--|
| the roots (default) | — (`jumpcheck = :auto` = 4) | `dropcubes!(p, jumpcubes(p))` if `solve!` warned |
| roots, and every n-cube refined | `jumpcheck = 0` | `dropcubes!(p, jumpcubes(p))` (expensive near poles) |
| every sign change, poles included | `interpolationorder = 0` | `poles = jumpcubes(p)` separates them |
| roots of a step or indicator function | `interpolationorder = 0` | nothing: its boundaries are what you want |

```@example ns
f(x, y) = tan(x) - y                                       # poles at x = π/2 and 3π/2
ax = (:x => 0:0.5:6, :y => -3:0.5:3)
r = MDBM.solve!(MDBM.MDBMProblem(f, ax), 6; verbosity = 0)  # roots: the poles are frozen
s = MDBM.solve!(MDBM.MDBMProblem(f, ax), 6; interpolationorder = 0, verbosity = 0)  # sign changes
(roots_run = (ncubes = length(r.ncubes), flagged = count(MDBM.jumpcubes(r))),
 signchange_run = (ncubes = length(s.ncubes), poles = count(MDBM.jumpcubes(s))))
```

```@example ns
MDBM.dropcubes!(r, MDBM.jumpcubes(r))                     # only y = tan(x) is left
x, y = MDBM.getinterpolatedsolution(r)
maximum(abs, sin.(x) .- y .* cos.(x))
```

### The neighbour check and false branches

The neighbour check (`neighbourcheck = :end` by default, see [The neighbour check](@ref))
examines the neighbours of the kept n-cubes across the faces on which every equation changes
sign, and their neighbours, until nothing new is found. It follows sign changes, so it also
follows poles and jumps. Two consequences:

- An n-cube flagged by the jump test does not start the search, so a frozen false branch is
  not continued.
- The n-cubes it finds have no stored ancestors, and the jump test cannot judge them until they
  have been split five times. With `jumpcheck = 0` it can rebuild a pole that the linear fit had
  dropped, at the finest level and n-cube by n-cube: for `(x+y+1)/(x−y+1) = 0` (adaptive,
  `abstol = 1e-5`, `directions = :all`) 199 911 n-cubes on the pole `x − y + 1 = 0` and 411 295 evaluations, against
  9 869 evaluations with the default and 11 696 with `jumpcheck = 0, neighbourcheck = :never`.
  `jumpcubes` afterwards flags only 191 of them. With `jumpcheck = 0` and possible poles, use
  `neighbourcheck = :never`.

### Oscillation that is too fast for the grid

Where a smooth function changes by its full range within one cell of the first levels, the range of the
corner values does not shrink there either, and the test can flag smooth n-cubes. For `y = sin(1/x)` with
steps of 0.05 in `x` this happens at `x ≈ 0.05` with uniform refinement and `directions = :all`
(95–111 n-cubes, whose points then keep an error of about 3·10⁻⁴). `solve!` warns about flagged n-cubes. If the
function has no jump, use a finer initial grid or `jumpcheck = 0`. A flagged n-cube does not start the
neighbour check either, so a thin part behind a very steep place can stay lost: for a disc with an arm 0.14 wide
(initial step 1, 6 steps, the arm given by an ellipse equation with slopes up to about 30) the search stops at
the root of the arm with the default, and finds the whole arm with `jumpcheck = 0` or `neighbourcheck = :every`.

### Cost of the jump test

It uses only stored values and costs no evaluation: the range of the corner values of every
n-cube is computed during its fit and kept, for split n-cubes, in a table. On problems without
jumps (one thread, cheap functions, the worst case) the test took 56–101 ns per n-cube, 0.2–0.4 %
of the run time, and the result was identical. The table and the two stored ranges take memory:
8–31 % more for the whole problem (31 % for a thin ellipse refined to `abstol = 1e-7`, 8 % for a
4-sphere). With a jump or a pole it saved 40–98 % of the evaluations in the examples of this page.

### Examples

![False sign changes](../assets/fig_false_signchange.png)

| problem (adaptive, `abstol = 1e-5`, `directions = :all`) | `jumpcheck = 0`: evaluations | of the n-cubes on the false branch | `jumpcheck = 4` | reformulated or constrained |
|:--|--:|--:|--:|--:|
| `tan(x) - y = 0` | 324 005 | 92 % | 38 291 | 9 984 (`sin(x) - y cos(x) = 0`) |
| `arg(z + 1 + i) = 1` | 113 626 | 95 % | 6 863 | 6 010 (half-plane constraint) |
| `y - 0.5 + H(x - 0.3) = 0` | 113 659 | 83 % | 14 575 | — |
| `1/(x² + y² - 1) = 0.5` | 342 414 | 95 % | 23 128 | 8 823 (`1 - 0.5(x² + y² - 1) = 0`) |

Ways to handle it, best first:

1. **Remove the jump from the function.** Multiply the pole out (`tan(x) - y` → `sin(x) - y cos(x)`,
   `1/g - c` → `1 - c·g`) or choose the branch of `angle`, `atan`, `log`, `sqrt` so that its cut
   lies outside the box. Then there is nothing to detect, and the cost is that of a smooth
   problem (in the adaptive examples 19–39× fewer evaluations than with the jump).
2. **A constraint that excludes the jump**, when its place is known (the half-plane of the
   branch cut in the example; see [Solutions that end](@ref)). The end of the true branch is
   then found to the size of the finest n-cube.
3. **The jump test** (`jumpcheck = 4`, the default for order 1 and 2), when the place is not
   known. An n-cube whose sign change comes from a jump or a pole is not refined any more; it
   stays in the result and is removed afterwards with `dropcubes!`. In the examples above it saved 87–94 % of the evaluations of an
   adaptive run and 17–40 % of a uniform run of 8 steps, and changed nothing on smooth curves
   and on curves with cusps.
4. **Remove afterwards** with `dropcubes!(problem, jumpcubes(problem))` after a run with
   `jumpcheck = 0`, without any saving, or by the residual of the function at the returned points
   (one more evaluation per point):

```@example ns
q = MDBM.solve!(MDBM.MDBMProblem(f, (:x => 0:0.5:6, :y => -3:0.5:3)), 60;
                abstol = 1e-5, jumpcheck = 4, verbosity = 0)
jump = MDBM.jumpcubes(q)
x, y = MDBM.getinterpolatedsolution(q)
large = abs.(f.(x, y)) .> 0.5                      # the residual test gives the same n-cubes
(evaluations = length(q.fcache), ncubes = length(x), jump = count(jump), same_as_residual = jump == large)
```

```@example ns
MDBM.dropcubes!(q, jump)
x, y = MDBM.getinterpolatedsolution(q)
maximum(abs, sin.(x) .- y .* cos.(x))              # only y = tan(x) is left
```

**How the test works.** At a root of a continuous function the range of the corner values
shrinks with the n-cube: by `2^-k` over `k` halvings if the function is differentiable. At a jump
it stays the height of the jump, and at a pole it grows. [`jumpcubes`](@ref) flags an n-cube if
this range has not halved over `levels` halvings (`levels = 4` by default; the value of
`jumpcheck`), both for the n-cube and for its parent; the range of the ancestor is taken without
its most extreme corner, which may lie right next to a pole. The test uses only stored values.

**Limits.**

- It needs the history: an n-cube is tested only from level `levels + 1` on. A false branch is
  therefore refined about five levels before it stops. In three parameters this is late: for a
  half-plane branch cut, 6 uniform steps saved only 8 % of 4.0 million evaluations, while
  `jumpcubes` afterwards flagged every n-cube on the cut.
- n-cubes found by the neighbour check are not tested until they have been split five times
  (see above).
- Where the true branch meets the jump (an end of the solution), the last few n-cubes of the true
  branch are flagged as well and the branch ends short of its end point: 4·10⁻⁴ from it in the
  adaptive `arg` example, against 1·10⁻⁴ when the flagged n-cubes are removed after a run
  without the option and 2·10⁻⁵ with the constraint.
- A point where the function is discontinuous but its zero set is not, like `xy/(x² + y²)` at
  the origin: the few n-cubes next to it are flagged (16–21 in an adaptive run), and
  `dropcubes!` leaves a hole of about 2·10⁻⁴ around the point. The cost hardly changes.
- A root where the function is only Hölder continuous with exponent `p ≤ 1/levels`, like
  `sign(x)·|x|^p - y` with `p ≤ 0.2` (a near jump across the y-axis), is taken for a jump. With
  `p = 0.3` nothing was flagged; for smaller `p` use a larger `levels`. The cusps of
  `|x|^p + |y|^p = 1` were not affected down to `p = 0.2` (2–4 n-cubes at the tips).

## Solutions that end

The zero set of a continuous function has no end inside the box: the function has opposite
signs on the two sides of it, and the border between the signs must go on. A solution that
ends is therefore always the end of a sign change of another kind — a jump of the function
(the branch cut of `angle`, `atan`, `log`, `sqrt` of a complex number) or the boundary of a
constraint. The method sees the jump as a sign change, so the true solution and the jump come
as one line through the end point:

```@example ns
f(x, y) = angle(complex(x + 1, y + 1)) - 1.0          # arg(z + 1 + i) = 1: a ray from −1 − i
grid = (:x => -2.97:0.3:3.03, :y => -3.02:0.3:2.98)
p = MDBM.solve!(MDBM.MDBMProblem(f, grid), 7; verbosity = 0)
x, y = MDBM.getinterpolatedsolution(p)
onray = abs.(f.(x, y)) .< 0.5                        # on the branch cut |f| ≈ π ± 1
(points = length(x), ray = count(onray), branch_cut = count(.!onray),
 polylines = length(MDBM.polylines(MDBM.reconstruct(p))))
```

With a tolerance it is worse: a jump looks like an infinitely sharp bend to the error
indicator, so an adaptive run refines the branch cut to the finest level (85 % of the n-cubes
in this example). The remedy is a constraint that excludes the jump; the end of the solution
is then the boundary of the constraint, and it is found to within the size of the finest
n-cube:

```@example ns
c(x, y) = (x + 1) * cos(1.0) + (y + 1) * sin(1.0)      # ≥ 0 on the side of the ray
q = MDBM.solve!(MDBM.MDBMProblem(f, grid; constraint = c), 60; abstol = 1e-4, verbosity = 0)
R = MDBM.reconstruct(q)
(evaluations = length(q.fcache), polylines = length(MDBM.polylines(R)),
 end_point_error = minimum(hypot(r[1] + 1, r[2] + 1) for r in R.points))
```

The same holds for a surface that ends at an edge in three parameters,
`arg((x − g(z)) + i (y − h(z))) = 1`: without a constraint the surface continues as the branch
cut; with the half-space constraint its free edge lies within two n-cube sizes of the edge
curve `(g(z), h(z), z)`.

Without the jump, filter by the residual as in the previous section; a residual that stays
large while the n-cubes shrink marks a jump, not a root.

## Solution sets of full dimension

If the function vanishes on a whole region, every n-cube in it brackets the "solution" (a
corner value of exactly zero counts as both signs). For example

```math
f(x, y) = \left(\max(|x| - 1, 0)^2 + \max(|y| - 1, 0)^2\right) x
```

is zero on the square ``|x|, |y| \le 1`` and on the line ``x = 0`` outside it. Uniform
refinement fills the square: the number of n-cubes there grows by 4 per step instead of 2,
and the step prediction shows it, because its dimension estimate is that of the set actually
found:

```@example ns
g(x, y) = (max(abs(x) - 1, 0)^2 + max(abs(y) - 1, 0)^2) * x
u = MDBM.MDBMProblem(g, (:x => -2.93:0.5:3.07, :y => -3.04:0.5:2.96))
dims = [(MDBM.solve!(u, 1; verbosity = 0); round(MDBM.predictstep(u).dimension; digits = 2)) for _ in 1:5]
```

A dimension estimate that rises above the number of parameters minus the number of
equations (here 2 > 1) means that the equations are degenerate somewhere, or that noise is
being resolved (see [Noise](@ref)).

Adaptive refinement treats the region like a region of a constraint (`f = nothing`): the
linear model of an n-cube inside it is exact (`f ≡ 0`), so the interior stays coarse, and only
the border of the region — where `f` is not twice differentiable — and the line are refined:

```@example ns
a = MDBM.solve!(MDBM.MDBMProblem(g, (:x => -2.93:0.5:3.07, :y => -3.04:0.5:2.96)), 12;
                abstol = 1e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
inside = [all(abs.(MDBM.getinterpolatedsolution(a.core, i)) .< 0.9) for i in eachindex(a.ncubes)]
lev = MDBM.getcubelevel(a)
(interior_levels = extrema(lev[inside]), border_and_line_levels = extrema(lev[.!inside]))
```

The n-cubes of the interior and their points represent the area, not a curve.
The same happens in three parameters, where the zero set of the analogous function is a cube
and a plane.
