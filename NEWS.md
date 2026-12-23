# MultiDimensionalBisectionMethod.jl v1.4.2

Accurate `smooth` and `constraints = :snap` for ticks that are not equidistant. With equidistant ticks nothing changes, and the n-cubes, their
points and the number of evaluations are the same as before in every case.

## Fixed

- `smooth` with unequal initial cells: gradients of cells of different length were averaged in units of the cells. The corrected points at the
  ticks had an error of second instead of third order, and the curved pieces next to them were less accurate than the points they connect. Unit
  circle with five unequal cells per axis, four halvings: points 9e-5 → 2e-12, curved pieces 1e-3 → 2e-6 (without correction 2e-3).
- The same for the points moved onto a constraint by `reconstruct(p; constraints = :snap)`: they missed it at the ticks by an error of first order.
- Both hold for ticks that are vectors as well, with the length along the polygon; curved pieces at a corner of the polygon stay wrong.

`smooth` takes up to 20 % more time.

# MultiDimensionalBisectionMethod.jl v1.4.1

Curves and surfaces of two equations without gaps, `smooth` for axes with vectors; the n-cubes, their points and the number of evaluations are
the same as in v1.4.0.

## Fixed

- `reconstruct` with two equations in three or more parameters: the mesh could have gaps, or edges with more than two triangles, between n-cubes of
  different size. Of 200 random curves in three parameters (initial grid 0.5) 39 had a gap at `abstol = 1e-2` and 21 at `1e-3`, now 1 and 0. The rest,
  mainly at coarse tolerances, comes from n-cubes that the linear fit rejects; a smaller tolerance or `ncubetolerance = 1` closes most of them.
  The mesh may change where n-cubes of different size meet. It takes about 10 % more time in three parameters and up to twice the time in four.
- `smooth` stopped with an error if the ticks of an axis are vectors or another type that is not a real number. The points are now corrected as
  for a real parameter; as such an axis may have a corner at every tick, only values of the same initial cell are compared.

# MultiDimensionalBisectionMethod.jl v1.4.0

Python and MATLAB; nothing changes for existing Julia code.

## New

- Interfaces for Python (folder `python`) and MATLAB (folder `matlab`), with the names of this package. The functions of the user stay in
  their language and get all new points of a step in one call. The overhead is 0.2–1 µs per evaluation in Python, 0.5–0.9 µs plus
  15 ms per `solve` in MATLAB. See the page *Python and MATLAB* of the documentation.
- `mdbm.NativeProblem`: a reduced version in MATLAB alone, for one to four parameters and uniform refinement. It gives the same n-cubes and points,
  8–22 times faster than the earlier MATLAB version.
- `Batched(g)` marks a function that takes all new points of a step at once. It works for the equations, for every constraint and for the
  side data; the keyword `vectorized`, which stays, covers only the equations.

## Changed

- Installing the package compiles for about 120 s instead of 100 s.

# MultiDimensionalBisectionMethod.jl v1.3.3

The same results in less time and memory; nothing changes in the use of the package.

## Faster

- The bookkeeping takes a fifth of the time of v1.3.2 (geometric mean of 11 problems with two to three parameters, one thread):
  0.3–0.8 µs instead of 1–12 µs per evaluation. In up to six parameters, with constraints, other number types and
  functions that jump, 462 cases were compared with v1.3.2:
  a third of the time, the same results (points of one region in five parameters differ in the last digit).
- Several threads: splitting, storing the new points and the neighbour search run in parallel as well, not only the calls of the
  functions and the fits. On 6 threads large problems need a fifth of the time of v1.3.2 on 6 threads. The result is the
  same for every number of threads. A step whose function calls take less than 50 µs together is evaluated on one thread.
- The first call in a session takes 0.4 s instead of 3–10 s inside a function, 0.1 s instead of 1.2 s at top level: `solve!` is
  compiled once per number of parameters and equations, no longer for every function, and in the package itself up to four
  parameters. With five and more parameters it still takes 10–20 s, up to a half more than before. Installing the package
  compiles for about 100 s instead of 60 s.
- `reconstruct` is 1.1 times (uniform meshes) to 1.8 times (n-cubes of different size) faster.
- The jump test (`jumpcheck`, on by default) took up to 80 % of the run time with `directions = :auto`, because of a type
  instability.

## How

- The n-cubes are in a linked tree instead of three hash tables: the neighbours and the ancestors are found without a search.
- What the children take over from an n-cube that was split is stored once, not in every child: a third of the memory is allocated.
- The place of the corner values in the table is searched once per n-cube, and n-cubes from the same split share it.
- The stored values are in a compact hash table (`problem.fcache` and `problem.ccache` are still dictionaries for reading), into
  which several threads insert at the same time.

## Fixed

- A tolerance that is not a `Float64` (`abstol = 1f-3`, `1 // 1000`, `big(1e-3)`) stopped `solve!` with an error.
- Adaptive refinement with values stored as `BigFloat` stopped with an error.

# MultiDimensionalBisectionMethod.jl v1.3.2

## Fixed

- The memory safeguard of `solve!` (`memorylimit`) did not prevent an `OutOfMemoryError` in long runs: it counted only the
  stored values, while a step needs about three times as much at its peak; it did not look at the memory that is free;
  and it had no estimate of the growth in the first step of a `solve!` call, so `solve!(p, 1)` in a loop was not
  protected. It now predicts the memory of the process after the next step from the growth of the previous steps and
  stops before a step that exceeds `memorylimit` or needs more than the free memory (above 256 MiB; not on macOS,
  where the reported free memory leaves out what the system can reclaim), with a warning. The result up
  to there is complete. `memorylimit = Inf` switches the check off.

# MultiDimensionalBisectionMethod.jl v1.3.1

## Changed defaults

- As many equations as parameters (isolated points, two or more parameters): `interpolationorder = 0` and
  `neighbourcheck = :every`. A linear fit could reject the only n-cube that contains the root. In a test with 299 roots
  in three parameters the old defaults lost 62, the new ones none, for 2.3 times the evaluations. The points are the centres of
  the n-cubes; `interpolate!(p; refit = true, interpolationorder = 1)` moves them to the fitted root.
  `interpolationorder = 1, neighbourcheck = :end` restores the previous behaviour. Worked example with a final Newton step:
  "Curves, surfaces and points" in the tutorials.
- `solve!` stops before a step that is predicted to exceed half of the memory of the computer
  (`memorylimit`), with a warning. The result up to there is complete. There is still no default time limit.

## New

- The number of steps can be left out with a tolerance or a limit: `solve!(problem; abstol = 1e-3)`.
- A warning if the steps or a limit end a run before the tolerance is reached.
- Several threads also share the bookkeeping (fit, search for missing points, neighbour search), from 1000 n-cubes on. 12 threads
  are 2 times faster on surfaces with a cheap function; before, it made almost no difference. The result does
  not depend on the number of threads. A function given as `errormetric` must be thread-safe.
- `jumpcubes(p; shallow = true)` also finds poles after one or two halvings, and `solve!` warns about them: with a
  loose tolerance the false branches of `tan(x)` were returned without a warning.
- `mdbmplot` and the Plots.jl recipes draw problems with one parameter.
- `mdbmplot`: arrows of the fitted gradients with the keyword `gradient`: `:all` (equal lengths),
  `:scaled` (length proportional to the norm), `:normal` (normal of the solution set in the plotted
  parameters, e.g. the direction of the crossing roots on a stability boundary). Options `arrowlength`,
  `arrowspacing`, `arrowcolor`.

## Fixed

- `smooth(R, p; subdivisions = 1)` returned the points uncorrected.
- `interpolationorder = 2` had no effect with `Float32`.
- Boundary edges on the seam of a periodic parameter where a constraint crosses it.
- The choice of the axes (`directions = :auto`) on an initial grid with unequal cells.
- `reconstruct` failed from about 35 halvings on.
- `getsidedata` of a problem from `solvelevels` also returned points that violate the constraint of that level.
- Error messages for `axesextend!` of a periodic axis or with infinite ticks, negative `abstol`, `refinementratio` outside 0 to 1, and
  limits of `errorhistogram` that are not positive.

## Documentation

- Nine case studies in `examples/case_studies`, with pages generated from them and tests of their
  results: cusp catastrophe, stability lobes of turning, delayed Mathieu equation, shimmy of a towed
  wheel, two delays, four-bar linkage (with an animation of the mechanism), parallel manipulator, stirred tank
  reactor, Fermi surface.
- The reconstruction is not free of gaps in every case, as the notes of v1.3.0 said: small holes of surfaces and open ends for
  several equations, with the remedies, are described in "The surface has small holes" of the FAQ.
- A continuous but very steep place can be taken for a jump, and the neighbour check then does not start there:
  "Non-smooth and fractal sets".

# MultiDimensionalBisectionMethod.jl v1.3.0

## Changed defaults

- Adaptive runs halve each n-cube only along the axes that reduce its error (`directions = :auto`).
  `directions = :all` restores the previous behaviour. Uniform runs are unchanged.

## New

- `directions` of `solve!` and `refine!`: `:auto`, `:all`, or a list of axis numbers or names (`[:w, :omega]`).
  Options `directional` and `directionratio`.
- `reconstruct` has no gaps between n-cubes of any size and shape; level grading is no longer needed for it.

## Fixed

- An adaptive run with a list of axes (`directions = [2, 3]`) could create overlapping n-cubes.

## Output

- `verbosity = 2` in a terminal: the histogram of the error indicators is redrawn in place after
  every step. `errorhistogram` has a `limits` keyword for a fixed range.
- `warnings = false` for `solve!` switches off its warnings (jumps and poles, errors thrown by the
  function) and keeps the other output.
- `mdbmplot`: `color = :cubesize` colours by the size of the n-cubes (product of the edge lengths),
  the name of an axis (`color = :x`) by the edge length along it. With `color = :error` the parts
  without an error estimate are drawn in black; before, they were missing from the figure.

# MultiDimensionalBisectionMethod.jl v1.2.0

## New

- `verbosity = 2` also prints the equivalent full grid (the finest step everywhere) with the
  fraction of it that was evaluated, and a text histogram of the error indicators of the
  n-cubes: `errorhistogram(problem; abstol)`.
- The printed problem shows the finest step and level of every axis and the equivalent full
  grid; `c` evaluations only when there are constraints.
- Makie: `mdbmplot!(x)` draws into the current axis (several solutions in one figure);
  `color = :error` colours by `log10` of the error indicator, with a colour bar.
- Documentation: GPU evaluation with `vectorized`; several solutions in one figure.
- Axes given as a vector of ranges, `[-10:10, -4:4]` (as in v0.2), are documented and tested;
  unnamed axes are called `x1, x2, …`.

## Changed behaviour

- An exception thrown by `f` or a constraint at a point is caught: the value is stored as `NaN`
  (the point is treated as undefined) and `solve!` warns. Before, it stopped `solve!`.

# MultiDimensionalBisectionMethod.jl v1.1.0

## Changed defaults

- `balancecheck = :end` (was `:every`): the level grading of adaptive runs is applied to the final
  mesh only. `balancecheck = :every` restores v1.0.0.
- `jumpcheck = :auto` (was off): with interpolation order 1 and 2, n-cubes on a jump or a pole
  of the function are not refined, and `solve!` warns about them. `jumpcheck = 0` restores v1.0.0.

## New

- **`balancecheck = :every | :end | :never`** for `solve!`: when the level grading
  (`maxleveldiff`) of an adaptive run is applied, like `neighbourcheck` for the neighbour search.
  The new default `:end` grades the final mesh only: the same final mesh quality, up to 2×
  faster where the levels spread widely (next to cusps), and 0.83–1.00× the time of `:every`
  on smoothly curved sets. `:every` grades in every step (the behaviour of v1.0.0), `:never`
  is the same as `maxleveldiff = 0`.
- `balancestep!`: one pass of level grading on its own (not exported).
- **The jump test, `jumpcheck`**, for `solve!`, **on by default** (`:auto`: 4 levels with
  interpolation order 1 and 2, off with order 0): an n-cube whose sign change comes from a jump
  or a pole of the function, recognised from the stored corner-value ranges of its ancestors, is
  not refined any more; it stays in the result and `solve!` warns about it. Order 1 is thereby a
  root-finding method, order 0 returns every sign change. In adaptive runs with a jump or a pole
  it saved 40–98 % of the evaluations; on problems without one the result is identical and the
  test costs 0.2–0.4 % of the run time (no evaluations; 8–31 % more memory for the stored
  ranges). The flagged n-cubes do not start the neighbour check either (`checkneighbour!` takes
  the same keyword), so a frozen false branch is not continued by n-cubes without history.
  `jumpcheck = 0` restores the behaviour of v1.0.0.
- **`jumpcubes(problem; levels = 4)`** flags those n-cubes, **`dropcubes!(problem, flags)`** removes
  n-cubes from the result.

## Documentation

- *Adaptive refinement*: a new section "Uniform or adaptive?" with the error distribution of
  both on an ellipse, a thin ellipse and a curve with cusps; what `refinementratio` changes
  (the order of the splits, not the final mesh); how far the true error can exceed `abstol`.
- *Non-smooth and fractal sets*: false sign changes (jumps and poles): roots (order 1) or sign
  changes (order 0), the jump test, the neighbour check on false branches, the ways to handle them;
  solutions that end (they continue as a jump of the function;
  a constraint removes it) and solution sets of full dimension (`f ≡ 0` on a region).
- *Expensive functions*: thread scaling on 72 threads, Julia and BLAS threads, shared machines.
- *More than three parameters*: memory per evaluated point corrected (about 300 B in the
  problem, about 500 B for the process, not 100 B); `predictive = true` loses n-cubes from five
  parameters on.

## Performance

- **The level grading (`balance!`) starts only from the n-cubes that can be too fine for a
  neighbour** (finer than the coarsest level plus `maxleveldiff`), instead of scanning every
  n-cube and its 3ⁿ − 1 neighbours in every adaptive step. The resulting meshes are identical.
  At the same accuracy, an adaptive run on a sphere now costs 0.97–1.07× a uniform run, against
  1.7–2.3× before. On an elongated ellipsoid ("needle") it costs 0.53× uniform, against 1.41×.

# MultiDimensionalBisectionMethod.jl v1.0.0

First release under the new name. It is a rewrite of MDBM.jl v0.2 (same method, same main
function names, new data structures); see "Coming from MDBM.jl v0.2" in the documentation
for the changes to make in existing scripts.

## New

- **Adaptive refinement to a tolerance** (`abstol`, `refinementratio`, `selection`): an error
  indicator from the comparison of the parent's and the child's fitted model, level grading,
  and a tolerance per parameter (`abstol = (tol₁, tol₂, …)`) for parameters of different units;
  a general error metric (`errormetric`: a weight matrix or a function `(Δx, x) -> distance`).
- **Several contour levels** on the same stored values (`solvelevels`).
- **Reconstruction** (`reconstruct`): segments, triangles, tetrahedra … built inside the
  n-cubes from the stored values, without gaps between n-cubes of different size, cut at the
  constraint boundaries, coincident points merged; `smooth` for third-order points and a curved form, `polylines` for
  the ordered branches of a curve, `boundaryfacets` for the free ends.
- **Constraints** as the closest feasible point of every n-cube; several constraint functions
  evaluated in the order of their cost; regions without an equation (`f = nothing`).
- **Side data** stored at the feasible points (`sidedata`, `getsidedata`,
  `interpolatesidedata`), optionally driving the refinement (`sidedatatol`).
- **Interpolation of order 0 and 2** next to the default order 1.
- **Budgets and prediction**: `timelimit`, `evaluationlimit`, `predictstep`.
- **Batched evaluation** (`vectorized`), periodic axes, extension of the range (`axesextend!`),
  predictive splitting (`predictive`).
- **Number types**: the parameters keep the type of the ticks (`Float32`, `BigFloat`, vectors,
  user types with `+`, `-` and a scalar product); the values are stored in the floating-point
  type the function returns (`valuetype`).
- Plotting with Makie (`mdbmplot`, package extension) and Plots.jl (recipes).
- `solve!` is `CommonSolve.solve!`.

## Changed

- The package is `MultiDimensionalBisectionMethod`; load it as
  `import MultiDimensionalBisectionMethod as MDBM`.
- `MDBM_Problem` is `MDBMProblem` (the old name is deprecated), `Axis` is `GridAxis`.
- An n-cube holds only its integer position; results are read with the `get…` functions.
- `checkneighbourNum` is replaced by `neighbourcheck = :end | :every | :never`.
- `interpsubcubesolution!` and `extract_paths` are replaced by `reconstruct` and `polylines`.
- Julia 1.10 or newer is required.

# MDBM.jl v0.2.2 Release Notes

This release introduces a major new feature: **error-based adaptive refinement**. This allows for more efficient and accurate discovery of solution manifolds by intelligently focusing computational effort on areas where the solution is changing most rapidly.

## ✨ New Features

### Error-Based Adaptive Refinement

The `solve!` function now supports error-based adaptive refinement, controlled by two new keyword arguments:

-   `refinementratio`: This parameter (between 0.0 and 1.0) controls the ratio of n-cubes to be refined based on their error. For example, a `refinementratio` of `0.3` will refine the 30% of n-cubes with the highest error.
-   `abstol`: This sets an absolute error tolerance for refinement. Only n-cubes with an error greater than this value will be refined.

These two parameters can be used together to achieve fine-grained control over the refinement process, leading to significant performance improvements and more accurate results, especially for complex problems.

#### Example

Here's how you can use the new error-based refinement feature:

```julia
using MDBM

# Define your problem...
# mymdbm = MDBM_Problem(...)

# Solve with error-based refinement:
# This will refine the 40% of n-cubes with the highest error in each iteration,
# but only if their error is above 1.0e-3.
solve!(mymdbm, 15, abstol=1.0e-3, refinementratio=0.4)
```

This adaptive approach avoids unnecessary refinement in smooth regions of the parameter space, concentrating the computational effort where it is most needed.

### High-Order Interpolation for Detailed Path Extraction

A new function `interpsubcubesolution!` has been introduced. It performs high-order interpolation within the solution n-cubes. This populates a tree structure (`posinterp`) in each n-cube, which can then be used with the `extract_paths` function to extract detailed geometric paths (e.g., curves in 3D problems).

### Dynamic Axis Extension

The `axesextend!` function has been improved to allow for more flexible extension of the parameter space. You can now provide a vector of new coordinates, and the function will automatically prepend or append them while maintaining the monotonicity of the axis.

## 🚀 Performance

The introduction of error-based adaptive refinement can lead to significant speedups, as fewer n-cubes are refined in each step, without sacrificing the accuracy of the solution.

We hope you enjoy these new features and improvements! As always, please feel free to open an issue on GitHub if you have any questions or feedback.
