# MultiDimensionalBisectionMethod.jl

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl/dev/)
[![CI](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/actions/workflows/CI.yml)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

The Multi-Dimensional Bisection Method (MDBM) finds the whole solution set — curves, surfaces, regions — of a system of nonlinear equations with constraints,

    f(x) = 0,   c(x) ≥ 0,     x ∈ ℝⁿ,  f: ℝⁿ → ℝᵐ,  m ≤ n,

inside a box of the parameter space. It needs only function values: `f` may be an iteration, an eigenvalue computation, a simulation or measured data. It refines the n-cubes that bracket the solution and evaluates the function along the solution only.

> Version 1 is a rewrite of [MDBM.jl](https://github.com/bachrathyd/MDBM.jl) v0.2 under the full name; `import MultiDimensionalBisectionMethod as MDBM` keeps the short name. What changed: [NEWS.md](NEWS.md) and the page *Coming from MDBM.jl v0.2* of the documentation.

**Intended for** functions that are expensive to evaluate, solution sets of dimension 1–2 (curves, surfaces; also regions), and up to about 5–6 parameters.
**Not intended for** isolated points in many dimensions (use Newton-type or swarm methods) or curves in very high-dimensional spaces (use continuation).
It detects **sign changes**: a jump or a pole (1/x at 0) brackets like a root. `solve!` recognizes most of them from the stored values, stops refining them and warns; `jumpcubes` and `dropcubes!` remove them.

## Installation

```julia
using Pkg
Pkg.add("MultiDimensionalBisectionMethod")
```

Requires Julia 1.10 or newer. Plotting needs one of the Makie backends (`GLMakie`, `CairoMakie`) or `Plots`; none of them is a dependency.

## Quick start

```julia
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = x^2 + y^2 - 4.0          # circle of radius 2
c(x, y) = x - y                    # only where x - y >= 0

problem = MDBM.MDBMProblem(f, (:x => [-5, -2.5, 0, 2.5, 5], :y => -5:2:5); constraint = c)
MDBM.solve!(problem, 5)            # 5 halvings of the cube size

x, y  = MDBM.getinterpolatedsolution(problem)   # one point per bracketing n-cube
curve = MDBM.reconstruct(problem)               # line segments, cut at the constraint boundary
```

626 evaluations of `f` (and 638 of the cheap constraint) instead of 20 769 on the brute-force grid of the same resolution.

Plotting — with Makie (`using GLMakie` for interactive windows, or `CairoMakie`):

```julia
using GLMakie
fig, ax, _ = MDBM.mdbmplot(problem; cubes = true, evaluated = true, color = :red)
MDBM.mdbmplot!(ax, curve; color = :black)
```

or with Plots.jl: `plot(problem)`, `plot!(curve)`, `plot!(MDBM.CubeOutlines(problem))`, `plot!(MDBM.EvaluatedPoints(problem))`.

For curves and surfaces (up to 3 parameters) `mdbmplot(problem)` and `plot(problem)` draw the lines or triangles by default; `connection = false` gives the points only. For higher-dimensional solution sets only the points are drawn unless a reconstruction is requested explicitly with `reconstruct`.

![method](assets/fig_method_circle.png)

## Python and MATLAB

The package can be used from both; your functions stay in your language, and the names are the same without `!`.

```python
# pip install "mdbm[plot] @ git+https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl#subdirectory=python"
import numpy as np, mdbm
ticks = np.linspace(-1.5, 1.5, 7)
problem = mdbm.MDBMProblem(lambda x, y, z: (x**2 + y**2 + z**2 - 1, z - x*y), {"x": ticks, "y": ticks, "z": ticks})
mdbm.solve(problem, abstol=1e-3)
mdbm.mdbmplot(mdbm.reconstruct(problem))
```

```matlab
% folder "matlab" on the path, Julia installed, mdbm.setup run once
ticks = -1.5:0.5:1.5;
problem = mdbm.MDBMProblem(@(x, y, z) [x^2 + y^2 + z^2 - 1; z - x*y], struct(x=ticks, y=ticks, z=ticks));
solve(problem, abstol=1e-3);
mdbmplot(reconstruct(problem))
```

Python (3.10 or newer) downloads Julia itself; MATLAB must be R2021b or newer on Windows or Linux. The overhead is 0.2–1 µs per evaluation in Python and
about 1 µs plus 15 ms per `solve` in MATLAB, and Julia starts in 6–7 s once per session. `mdbm.NativeProblem` is a reduced MATLAB version (uniform refinement, up to
four parameters) that needs no Julia. Installation, differences and measurements: [Python and MATLAB](https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl/dev/languages/);
folders [python/](python) and [matlab/](matlab).

## What it does

| | |
|---|---|
| Several equations | `f` returns a tuple: two equations in 3 parameters give a curve |
| Constraints | `constraint = c` (number or tuple); the solution ends exactly on `c = 0` |
| Regions | `f = nothing`: the region `c ≥ 0`, refined at its boundary only |
| Ordered constraints | `constraint = (cheap, expensive)`: later ones are evaluated only where the earlier ones do not rule the n-cube out |
| Side data | `sidedata = s`: `s(x...)` stored at the feasible grid points only |
| Adaptive refinement | `solve!(p, 80; abstol = 1e-4, refinementratio = 0.5)`: small n-cubes only where needed |
| Lost parts | neighbour check (`neighbourcheck`, `neighbourmode`), also usable as a continuation from a known piece |
| Reconstruction | `reconstruct(p)`: segments / triangles built inside the n-cubes, also for mixed cube sizes and shapes |
| Non-smooth functions | `interpolationorder = 0` uses sign changes only |
| Cost control | `predictstep(p)`, `timelimit`, `evaluationlimit`: the next step is predicted from the running box-counting dimension |
| Batched evaluation | threaded by default; `vectorized = fv` hands all new points of a step to one call (GPU, cluster) |
| Axes | non-uniform grids, periodic parameters, vector-valued ticks, `axesextend!` |

![adaptive](assets/fig_adaptive_curve.png)

![side data](assets/fig_sidedata.png)

## Choosing the settings

The defaults are the robust choice: order-1 interpolation with a generous acceptance region, every child of a refined n-cube evaluated, neighbour check at the end. The alternatives trade robustness for evaluations or accuracy.

| Situation | Setting | What it changes (measured) |
|---|---|---|
| `f` is not smooth (iteration count, noise, jumps), or the initial grid is coarse compared with the features | `interpolationorder = 0` | keeps every n-cube with a sign change; point error is first order in the cube size |
| the points themselves must be accurate (not only the lines between them) | `interpolationorder = 2` | third-order points for 27–57 % more evaluations (the halo of each n-cube is evaluated) |
| thin, long or fractal parts; parts may be missed at coarse levels | `neighbourcheck = :every` | lost parts are recovered at every level; needed for box-counting (1.27 instead of 1.17 on a Julia set) |
| very long thin parts and many threads | `neighbourcheck = :every` | the continuation fronts stay short and are evaluated in parallel |
| accuracy varies along the solution | `abstol`, `refinementratio = 0.5`, `selection = :count` | small n-cubes only where needed: about 2–3 times fewer evaluations when the curvature varies strongly; no gain, or a loss, when it is the same everywhere (circle, sphere) |
| every evaluation is expensive and the solution is smooth | `predictive = true` | only the children predicted to contain the solution are evaluated: −20…30 % (one equation), −40…70 % (several equations); relies on the neighbour check to repair wrong predictions, so it is not the default; use it up to four parameters (from five on it loses n-cubes) |
| the function has jumps or poles (`tan`, `angle`, `1/g`) and they cannot be removed from it | default (the jump test, `jumpcheck = 4`), then `dropcubes!(p, jumpcubes(p))` when `solve!` warns | the false branches stop being refined: 40–98 % fewer evaluations; `interpolationorder = 0` keeps and refines them; see *Non-smooth and fractal sets* |
| several constraints of different cost | `constraint = (cheap, expensive)` | the expensive one is skipped where the cheap one rules an n-cube out; pays with a fine initial grid (−25…38 %) |
| small closed curves may be missed | finer initial grid, or `neighbourmode = :all` | the method only finds what the initial grid or a neighbour of a found n-cube brackets |
| a region instead of a curve | `f = nothing` with adaptive refinement | the interior stays coarse, only the boundary is refined |
| a smooth picture, or more accurate points, from a coarse result | `MDBM.smooth(reconstruct(p), p)` | the points are corrected with the second differences of the stored values (third order instead of second, no evaluation) and joined by cubic Bézier pieces |
| parameters of different units or scales, with a tolerance | `abstol = (tol₁, tol₂, …)` | one tolerance per parameter, each in its own unit; the mesh no longer depends on the choice of units |
| single precision, extended precision | `Float32` / `BigFloat` ticks and function | parameters, stored values and points keep the type; other types are compiled at first use (a few seconds) |
| long runs | `verbosity = 1`, `timelimit`, `evaluationlimit` | a step predicted to take more than 5 s is announced; the run stops before a step that exceeds the budget |

Number of parameters, equations and constraints: all functions work for any of them; the tests cover curves, surfaces and volumes in 2 to 6 parameters with up to 5 equations. The cost per n-cube grows as 3ⁿ (new points of a refined n-cube), which is what limits the number of parameters in practice.

## Examples

Runnable scripts in [examples/](examples):

| File | Topic |
|---|---|
| `01_quickstart_curve_2D.jl` | curve with a constraint, points, reconstruction, plot |
| `02_surface_and_curve_3D.jl` | spheres and their intersection curve |
| `03_adaptive_refinement.jl` | tolerance-driven refinement compared with uniform |
| `04_constraint_region.jl` | region bounded by two constraints, ordered evaluation |
| `05_nonsmooth_mandelbrot.jl` | iteration-based function, step prediction, evaluation budget |
| `06_periodic_and_vector_axes.jl` | cyclic parameter, parameter running along a polygon |
| `07_continuation_and_range_extension.jl` | step-by-step use, extending the range, continuation |
| `08_vectorized_evaluation.jl` | one call per step |
| `sidedata_delayed_oscillator.jl` | stability region of a delayed oscillator with the response amplitude as side data |
| `case_studies/` | cusp catastrophe, turning lobes, delayed Mathieu equation, tyre shimmy, two delays, four-bar linkage; each checked against an independent reference ([pages with figures](https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl/dev/case_studies/)) |

## Main functions

```julia
MDBMProblem(f, axes; constraint, sidedata, vectorized, Nf, Nc, contour_level_f, contour_level_c)
solve!(problem, steps; interpolationorder, abstol, refinementratio, selection, neighbourcheck, neighbourmode,
       timelimit, evaluationlimit, verbosity, ...)
interpolate!, refine!, checkneighbour!           # the steps of solve!, callable one by one
getinterpolatedsolution, getinterpolatedgradient, getevaluatedpoints, getevaluatedfunctionvalues
getcubeerror, getcubelevel, getsidedata, predictstep
reconstruct, smooth, polylines, boundaryfacets, interpolatesidedata, connect, triangulation
axesextend!, recreate                            # extend the range; new contour level on the same evaluations
```

Every function has a docstring (`?MDBM.solve!`); the documentation in [docs/](docs/src) has tutorials, an *Advanced usage* part and the full reference (build it with `julia --project=docs docs/make.jl`).

Thread safety: without `vectorized`, `f`, the constraints and the side-data function are called from several threads when Julia runs with more than one thread; they must not share work arrays.

Threads: the calls of your functions and the bookkeeping (0.3–0.7 µs per evaluation on one thread) run in parallel. For a sphere in three parameters the speed-up on 6 cores was 5.1–5.4 when one call costs 9 µs or more, 3.3 at 0.9 µs and 1.9 for a function without cost. A step with a few hundred cheap calls gains less.

Return values: `f` and the constraints may return a number, a tuple, an `SVector` or a vector, of any real type; they need not be type-stable (at most 0.3 µs per call is lost). A `Bool` is taken as ±1, with a warning. Return `NaN` where the function is not defined: the n-cubes with such a corner are dropped and `solve!` prints a note. The number of returned values must be the same at every point.

## Changes from MDBM.jl v0.2

- `MDBM_Problem` is `MDBMProblem` (the old name still works, with a deprecation warning).
- `Axis` is `GridAxis` (no clash with Makie); axes can be given as `:name => ticks`.
- `mdbm.ncubes[i]` holds only the integer position; results are read with the `get…` functions.
- `checkneighbourNum` is `neighbourcheck = :end | :every | :never`; the neighbour mode is a keyword.
- `interpsubcubesolution!` / `extract_paths` are replaced by `reconstruct` and `polylines`.
- Constraints: a point is forced onto `c = 0` only if the unconstrained point is infeasible.
- Same results as v0.2.2 for unconstrained problems with uniform refinement (checked in the tests; from four parameters on a few n-cubes more are kept), in 1/12 to 1/150 of the run time for cheap functions.

## Citing

If you use this package, please cite

> D. Bachrathy, G. Stépán: Bisection method in higher dimensions and the efficiency number. *Periodica Polytechnica Mechanical Engineering* 56(2), 81–86, 2012. doi:[10.3311/pp.me.2012-2.01](https://doi.org/10.3311/pp.me.2012-2.01)

A paper on the adaptive version is in preparation.

Dr. Daniel Bachrathy, Department of Applied Mechanics, Budapest University of Technology and Economics — <https://www.mm.bme.hu/~bachrathy/research_EN.html>

![NumFOCUS logo](assets/numfocus-logo.png)

MDBM is a fiscally sponsored project of [NumFOCUS](https://numfocus.org), a nonprofit dedicated to supporting the open source scientific computing community.
