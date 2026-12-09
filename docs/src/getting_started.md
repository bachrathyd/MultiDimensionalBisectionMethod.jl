# Getting started

This page solves one small problem step by step and shows what comes out. It takes about five
minutes.

## 1. Define the problem

A problem is a function and one grid axis per parameter. The function takes the parameters as
separate arguments and returns a number (one equation) or a tuple (several equations).

```@example gs
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png") # hide

f(x, y) = x^2 + y^2 - 4.0                    # f(x, y) = 0 is a circle of radius 2

axes = (:x => -3:1.5:3, :y => -3:1.5:3)      # name => initial grid of each parameter
problem = MDBM.MDBMProblem(f, axes)
```

The initial grid may be coarse. It has one job: every separate part of the solution that you
want must be *seen* by it, i.e. pass through a cell in a way that the corner values reveal. A
closed curve much smaller than a cell can be missed; a finer initial grid finds it.

## 2. Solve

```@example gs
MDBM.solve!(problem, 4)                      # 4 refinement steps: the cells are halved 4 times
```

`solve!` evaluates `f` at the corners of the cells, keeps the cells (*n-cubes*) that bracket
the solution, halves them, and repeats. The line printed at the end gives the number of
bracketing n-cubes and of function evaluations. The problem object now holds the result:

```@example gs
problem
```

## 3. Read the result

Each bracketing n-cube holds one interpolated point of the solution:

```@example gs
x, y = MDBM.getinterpolatedsolution(problem)      # one vector per parameter
maximum(abs, f.(x, y))                            # how well the points satisfy f = 0
```

The points are not ordered. To get the curve as connected line segments, ask for the
*reconstruction*:

```@example gs
curve = MDBM.reconstruct(problem)
```

`curve.points` are the vertices and `curve.simplices` the pairs of vertex indices of the
segments (triangles for a surface). It is built inside the n-cubes from the stored function
values; nothing is evaluated again.

## 4. Plot

```@example gs
fig, ax, _ = MDBM.mdbmplot(problem; cubes = true, evaluated = true,
                           axis = (aspect = DataAspect(),))
fig
```

`cubes = true` draws the bracketing n-cubes, `evaluated = true` the points where `f` was
evaluated. With Plots.jl the same picture is `plot(problem)`,
`plot!(MDBM.CubeOutlines(problem))`, `plot!(MDBM.EvaluatedPoints(problem))`.

## 5. More accuracy

More steps give smaller n-cubes. Solving again continues from the present state, so the
existing evaluations are reused:

```@example gs
MDBM.solve!(problem, 3)                           # three more halvings
x, y = MDBM.getinterpolatedsolution(problem)
(ncubes = length(x), largest_residual = maximum(abs, f.(x, y)))
```

The error of the points falls by a factor of four per step (second order), the number of
evaluations doubles per step for a curve.

Instead of a number of steps you can give a tolerance and let the method refine only where it
is needed — see [Adaptive refinement](@ref).

## What next

- [Curves, surfaces and points](@ref): more equations and more parameters.
- [Constraints and regions](@ref): `c(x) ≥ 0`.
- [Plotting](@ref): what `mdbmplot` and the Plots.jl recipes draw.
- [Writing the function](@ref): parameters, return types, thread safety.
