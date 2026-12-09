# Constraints and regions

A constraint is a function `c` with the meaning `c(x...) ≥ 0`. Only the part of the solution
that satisfies it is returned, and the function `f` is not evaluated where the constraint
rules an n-cube out.

```@setup con
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## A curve that ends on a constraint

```@example con
f(x, y) = x^2 + y^2 - 4.0
c(x, y) = x - y                                  # keep the part below the line y = x

p = MDBM.MDBMProblem(f, (:x => -3:1.0:3, :y => -3:1.0:3); constraint = c)
MDBM.solve!(p, 4; verbosity = 0)

x, y = MDBM.getinterpolatedsolution(p)
minimum(c.(x, y))                                # no point violates the constraint
```

In an n-cube that the constraint boundary crosses, the point is moved to the closest point of
the fitted curve that is feasible — onto the boundary `c = 0` if necessary. The reconstruction
cuts the last segment exactly at the boundary:

```@example con
fig, ax, _ = MDBM.mdbmplot(p; cubes = true, axis = (aspect = DataAspect(),))
fig
```

## Several constraints, cheap ones first

Give a tuple of functions. They are evaluated in the given order, and each one only in the
n-cubes that are not already ruled out by the previous ones. Put the cheap constraints first
and the expensive ones last:

```@example con
cheap(x, y)     = 2.5 - abs(x)                   # a simple bound
expensive(x, y) = 1.0 - (x - 0.5)^2 - 4y^2       # pretend this one is costly

p = MDBM.MDBMProblem((x, y) -> y - 0.3 * sin(4x), (:x => -3:0.5:3, :y => -1:0.5:1);
                      constraint = (cheap, expensive))
MDBM.solve!(p, 5; verbosity = 0)
fig, ax, _ = MDBM.mdbmplot(p; axis = (aspect = DataAspect(),)); fig
```

One constraint function may also return several values (a tuple); use that when they are
computed together.

## A region: constraints without an equation

With `f = nothing` the result is the region `c ≥ 0` itself. Combine it with a tolerance, so
that only the boundary is refined and the interior stays coarse:

```@example con
inside(x, y) = 1.0 - (x^2 + 2y^2)                # an ellipse
above(x, y)  = y + 0.3 * cos(3x)                 # … above a wavy line

region = MDBM.MDBMProblem(nothing, (:x => -1.5:0.5:1.5, :y => -1.5:0.5:1.5);
                           constraint = (inside, above))
MDBM.solve!(region, 20; abstol = 2e-2, refinementratio = 0.5, verbosity = 0)

fig, ax, _ = MDBM.mdbmplot(MDBM.reconstruct(region); color = (:seagreen, 0.6),
                           axis = (aspect = DataAspect(),))
xs, ys = MDBM.cubeoutlines(region)
lines!(ax, xs, ys; color = (:black, 0.5), linewidth = 0.5)
fig
```

The reconstruction of a region is a set of triangles (tetrahedra in three parameters); its
boundary follows `c = 0`.

!!! tip "A yes/no function"
    A function that returns `true`/`false` can be used as a constraint (and as `f`): the
    value is taken as ±1, and a warning reminds you that the boundary is then located by
    bisection alone, with an error of up to half an n-cube. A continuous signed value, where
    you have one, gives second-order accurate boundaries for the same cost.

## How the boundary is drawn

[`reconstruct`](@ref) has three ways to treat a constraint boundary:

| `constraints =` | What happens | When |
|---|---|---|
| `:cut` (default) | every segment or triangle is cut at `c = 0`; new points are created on the boundary | accurate boundary, well-shaped triangles |
| `:snap` | the infeasible points are moved onto `c = 0`; no new points | fewer points, but the triangles along the boundary are distorted |
| `:none` | nothing is removed | to see the untreated result |
