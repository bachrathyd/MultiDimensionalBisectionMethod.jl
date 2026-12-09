# MultiDimensionalBisectionMethod.jl

[![Powered by NumFOCUS](https://img.shields.io/badge/powered%20by-NumFOCUS-orange.svg?style=flat&colorA=E1523D&colorB=007D8A)](http://numfocus.org)

The Multi-Dimensional Bisection Method (MDBM) finds the whole solution set — curves, surfaces, regions — of a system of nonlinear equations with constraints,

    f(x) = 0,   c(x) ≥ 0,     x ∈ ℝⁿ,  f: ℝⁿ → ℝᵐ,  m ≤ n,

inside a box of the parameter space. It needs only function values: `f` may be an iteration, an eigenvalue computation, a simulation or measured data. It refines the n-cubes that bracket the solution and evaluates the function along the solution only.

> This branch (`v1`) is the rewrite of [MDBM.jl](https://github.com/bachrathyd/MDBM.jl) v0.2 under the new name. It is not registered yet. `import MultiDimensionalBisectionMethod as MDBM` keeps the short name.

**Intended for** functions that are expensive to evaluate, solution sets of dimension 1–2 (curves, surfaces; also regions), and up to about 5–6 parameters.
**Not intended for** isolated points in many dimensions (use Newton-type or swarm methods) or curves in very high-dimensional spaces (use continuation).
It detects **sign changes**: a jump or a pole (1/x at 0) is found like a root.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/bachrathyd/MDBM.jl", rev = "v1")
```

## Quick start

```julia
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = x^2 + y^2 - 4.0          # circle of radius 2
c(x, y) = x - y                    # only where x - y >= 0

problem = MDBM.MDBM_Problem(f, (:x => [-5, -2.5, 0, 2.5, 5], :y => -5:2:5); constraint = c)
MDBM.solve!(problem, 5)            # 5 halvings of the cube size

x, y  = MDBM.getinterpolatedsolution(problem)   # one point per bracketing n-cube
curve = MDBM.reconstruct(problem)               # line segments, cut at the constraint boundary
```

626 evaluations of `f` instead of 20 769 on the full grid of the same resolution.

Plotting — with Makie (`using GLMakie` for interactive windows, or `CairoMakie`):

```julia
using GLMakie
fig, ax, _ = MDBM.mdbmplot(problem; cubes = true, evaluated = true, color = :red)
MDBM.mdbmplot!(ax, curve; color = :black)
```

or with Plots.jl: `plot(problem)`, `plot!(curve)`, `plot!(MDBM.CubeOutlines(problem))`, `plot!(MDBM.EvaluatedPoints(problem))`.

![method](paper/figures/out/fig_method_circle.png)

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
| Reconstruction | `reconstruct(p)`: segments / triangles built inside the n-cubes, gap-free also for mixed cube sizes |
| Non-smooth functions | `interpolationorder = 0` uses sign changes only |
| Cost control | `predictstep(p)`, `timelimit`, `evaluationlimit`: the next step is predicted from the running box-counting dimension |
| Batched evaluation | threaded by default; `vectorized = fv` hands all new points of a step to one call (GPU, cluster) |
| Axes | non-uniform grids, periodic parameters, vector-valued ticks, `axesextend!` |

![adaptive](paper/figures/out/fig_adaptive_curve.png)

![side data](paper/figures/out/fig_sidedata.png)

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

Measured results with figures: [paper/results.md](paper/results.md).

## Main functions

```julia
MDBM_Problem(f, axes; constraint, sidedata, vectorized, Nf, Nc, contour_level_f, contour_level_c)
solve!(problem, steps; interpolationorder, abstol, refinementratio, selection, neighbourcheck, neighbourmode,
       timelimit, evaluationlimit, verbosity, ...)
interpolate!, refine!, checkneighbour!           # the steps of solve!, callable one by one
getinterpolatedsolution, getinterpolatedgradient, getevaluatedpoints, getevaluatedfunctionvalues
getcubeerror, getcubelevel, getsidedata, predictstep
reconstruct, boundaryfacets, connect, triangulation
axesextend!, recreate                            # extend the range; new contour level on the same evaluations
```

Every function has a docstring (`?MDBM.solve!`).

Thread safety: without `vectorized`, `f`, the constraints and the side-data function are called from several threads when Julia runs with more than one thread; they must not share work arrays.

## Changes from MDBM.jl v0.2

- `Axis` is `GridAxis` (no clash with Makie); axes can be given as `:name => ticks`.
- `mdbm.ncubes[i]` holds only the integer position; results are read with the `get…` functions.
- `checkneighbourNum` is `neighbourcheck = :end | :every | :never`; the neighbour mode is a keyword.
- `interpsubcubesolution!` / `extract_paths` are replaced by `reconstruct`.
- Constraints: a point is forced onto `c = 0` only if the unconstrained point is infeasible.
- Same results as v0.2.2 for unconstrained problems (checked in the tests), 10–50 times less overhead.

## Citing

If you use this package, please cite

> D. Bachrathy, G. Stépán: Bisection method in higher dimensions and the efficiency number. *Periodica Polytechnica Mechanical Engineering* 56(2), 81–86, 2012. doi:[10.3311/pp.me.2012-2.01](https://doi.org/10.3311/pp.me.2012-2.01)

A paper on the adaptive version is in preparation.

Dr. Daniel Bachrathy, Department of Applied Mechanics, Budapest University of Technology and Economics — <https://www.mm.bme.hu/~bachrathy/research_EN.html>

![NumFOCUS logo](assets/numfocus-logo.png)

MDBM is a fiscally sponsored project of [NumFOCUS](https://numfocus.org), a nonprofit dedicated to supporting the open source scientific computing community.
