```@meta
CurrentModule = MultiDimensionalBisectionMethod
```

# MultiDimensionalBisectionMethod.jl

The Multi-Dimensional Bisection Method (MDBM) computes the **whole solution set** of a system
of nonlinear equations with inequality constraints,

```math
\mathbf f(\mathbf x) = \mathbf 0 , \qquad \mathbf c(\mathbf x) \ge \mathbf 0 , \qquad
\mathbf x \in \mathbb R^{n}, \quad \mathbf f:\mathbb R^{n}\to\mathbb R^{m}, \quad m \le n ,
```

inside a box of the parameter space: isolated points, curves, surfaces, volumes or regions,
including all the separate branches that the initial grid resolves. It needs **function values
only**, so `f` may be an iteration, an eigenvalue computation, a simulation or measured data,
and it evaluates the function near the solution only — not on a full grid.

```@example home
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png") # hide

f(x, y) = x^2 + y^2 - 4.0          # a circle of radius 2 …
c(x, y) = x - y                    # … of which only the part with x - y ≥ 0 is wanted

problem = MDBM.MDBMProblem(f, (:x => -5:2.5:5, :y => -5:2:5); constraint = c)
MDBM.solve!(problem, 5; verbosity = 0)           # five halvings of the cube size

fig, ax, _ = MDBM.mdbmplot(problem; cubes = true, evaluated = true, color = :red,
                           axis = (aspect = DataAspect(),))
fig
```

The black dots are the points where `f` was evaluated: 626 of them, instead of 20 769 on the
full grid of the same resolution.

## Is it the right tool?

| Use it for | Use something else for |
|---|---|
| curves, surfaces and regions in 2 to about 6 parameters | isolated roots in many dimensions (Newton-type or global optimisers) |
| functions that are expensive, noisy in type, or not differentiable | a single curve in a very high-dimensional space (continuation) |
| problems where *all* branches are wanted and no starting point is known | problems where one accurate root from a good initial guess is enough |
| stability charts, bifurcation curves, design boundaries, level sets | |

The method detects **sign changes**: a jump or a pole (`1/x` at zero) is found like a root.

## Installation

```julia
using Pkg
Pkg.add("MultiDimensionalBisectionMethod")
```

Until the package is registered, install it from the repository:
`Pkg.add(url = "https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl")`.

The name is long on purpose (it says what the package does); the usual way to load it is

```julia
import MultiDimensionalBisectionMethod as MDBM
```

Plots need a plotting package: [Makie](https://docs.makie.org) (`using GLMakie` for interactive
windows, `using CairoMakie` for files) or [Plots.jl](https://docs.juliaplots.org).

## Where to go next

- **New here?** [Getting started](@ref) builds the first problem step by step, then
  [Curves, surfaces and points](@ref) and [Constraints and regions](@ref) cover the basic
  problem types.
- **Choosing options:** [Choosing the settings](@ref) is one table of "situation → setting".
- **Demanding problems:** the *Advanced usage* pages cover adaptive refinement, expensive
  functions (threads, batched evaluation, budgets), side data, non-smooth and fractal sets,
  periodic parameters, range extension and higher dimensions.
- **Looking for a function?** The [Public API](@ref) is searchable (search box at the top left)
  and grouped by task.

## Citing

If you use the package in published work, please cite

> D. Bachrathy, G. Stépán: Bisection method in higher dimensions and the efficiency number.
> *Periodica Polytechnica Mechanical Engineering* 56(2), 81–86, 2012.
> doi:[10.3311/pp.me.2012-2.01](https://doi.org/10.3311/pp.me.2012-2.01)

A paper on the adaptive version implemented here is in preparation.
