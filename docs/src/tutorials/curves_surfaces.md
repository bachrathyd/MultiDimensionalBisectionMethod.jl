# Curves, surfaces and points

The dimension of the solution set is the number of parameters minus the number of equations.
The same four calls — `MDBMProblem`, `solve!`, `getinterpolatedsolution` / `reconstruct`,
`mdbmplot` — handle every case.

| Parameters | Equations | Solution set | Reconstruction |
|---|---|---|---|
| 2 | 1 | curve | line segments |
| 3 | 1 | surface | triangles |
| 3 | 2 | curve in space | line segments |
| 2 | 2 | isolated points | points |
| 4 | 1 | 3-dimensional set | tetrahedra |

```@setup cs
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## A curve with several branches

No starting point is needed, and every branch that the initial grid resolves is found:

```@example cs
f(x, y) = sin(3x) * cos(2y) - 0.3 * x * y        # several closed and open branches

p = MDBM.MDBMProblem(f, (:x => -3:0.5:3, :y => -3:0.5:3))
MDBM.solve!(p, 4; verbosity = 0)

fig, ax, _ = MDBM.mdbmplot(p; axis = (aspect = DataAspect(),))
fig
```

The segments of a reconstruction are not ordered. [`polylines`](@ref) chains them into
branches: every branch is a vector of point indices in the order along the curve, and a closed
branch repeats its first index at the end.

```@example cs
curve = MDBM.reconstruct(p)
branches = MDBM.polylines(curve)
(branches = length(branches), closed = count(b -> b[1] == b[end], branches), longest = maximum(length, branches))
```

`curve.points[branches[1]]` are the points of the first branch in order, ready for an arc-length
parametrisation or an export.

## A surface

One equation in three parameters. Two steps on a coarse grid already give a usable surface;
`reconstruct` returns triangles.

```@example cs
torus(x, y, z) = (sqrt(x^2 + y^2) - 1.2)^2 + z^2 - 0.5^2

p = MDBM.MDBMProblem(torus, (:x => -2:0.5:2, :y => -2:0.5:2, :z => -1:0.5:1))
MDBM.solve!(p, 2; verbosity = 0)

surface = MDBM.reconstruct(p)
println(length(surface.simplices), " triangles from ", length(p.fcache), " evaluations")

fig, ax, _ = MDBM.mdbmplot(surface; color = :lightsteelblue, wireframe = true,
                           axis = (aspect = :data,))
fig
```

`MDBM.smooth(surface, p)` returns a curved version of the same surface with more accurate
points, without any new evaluation (see [Accuracy: order 2 and the smooth form](@ref)).

## A curve in space: two equations, three parameters

Return a tuple. Here the curve is the intersection of a sphere and a wavy surface.

```@example cs
g(x, y, z) = (x^2 + y^2 + z^2 - 1.5^2,           # sphere
              z - 0.4 * sin(3x) * cos(2y))       # wavy sheet

p = MDBM.MDBMProblem(g, (:x => -2:0.5:2, :y => -2:0.5:2, :z => -2:0.5:2))
MDBM.solve!(p, 4; verbosity = 0)
curve = MDBM.reconstruct(p)

fig, ax, _ = MDBM.mdbmplot(curve; color = :black, linewidth = 2, axis = (aspect = :data,))
fig
```

The two functions are evaluated together, at the same points; for a method that intersects
two separately computed surfaces this is the difficult case.

## Isolated points: as many equations as parameters

```@example cs
h(x, y) = (x^2 + y^2 - 4.0, y - sin(2x))         # circle ∩ sine curve

p = MDBM.MDBMProblem(h, (:x => -3:0.5:3, :y => -3:0.5:3))
MDBM.solve!(p, 12; verbosity = 0)
x, y = MDBM.getinterpolatedsolution(p)
[(x = round(a; digits = 6), y = round(b; digits = 6)) for (a, b) in zip(x, y)]
```

An isolated root is easier to lose than a curve: if the linear fit rejects it in the n-cubes of a
coarse grid, no neighbouring piece of the solution is left from which the neighbour check could find
it again. With as many equations as parameters (two or more) other defaults therefore apply:
`interpolationorder = 0`, which keeps every n-cube in which all equations change sign, and
`neighbourcheck = :every`. For 60 random smooth systems with three equations (299 roots, cells of 0.5 in
a box of 4, 8 halvings) the settings used for curves and surfaces lost 62 roots, these defaults none, with
2.3 times the evaluations. On a grid twice as coarse they still lost 22: a root between two
grid points at which no equation changes its sign cannot be seen.

### Example: order 0 finds the roots, order 1 and Newton make them precise

The circle of radius ``\sqrt5`` meets the curves ``\sin 3x=\cos 2y`` in 12 points of this box. With the settings
for curves and surfaces only 8 of them are found on the same grid; the default finds all.

```@example cs
h2(x, y) = (x^2 + y^2 - 5, sin(3x) - cos(2y))
box = (:x => -3:0.5:3, :y => -3:0.5:3)
asforcurves = MDBM.solve!(MDBM.MDBMProblem(h2, box), 8; interpolationorder = 1, neighbourcheck = :end, verbosity = 0)
points = MDBM.solve!(MDBM.MDBMProblem(h2, box), 8; verbosity = 0)               # default: order 0
roots(p) = unique(q -> round.(q; digits = 1), collect(zip(MDBM.getinterpolatedsolution(p)...)))
(order1 = length(roots(asforcurves)), order0 = length(roots(points)))
```

```@example cs
fig = Figure(size = (520, 480))
ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", aspect = DataAspect())
s = -3:0.02:3
contour!(ax, s, s, [h2(x, y)[1] for x in s, y in s]; levels = [0.0], color = :gray60)
contour!(ax, s, s, [h2(x, y)[2] for x in s, y in s]; levels = [0.0], color = :gray80)
scatter!(ax, roots(points); color = :transparent, strokecolor = :crimson, strokewidth = 2, markersize = 18, label = "order 0 (default)")
scatter!(ax, roots(asforcurves); color = :black, markersize = 8, label = "order 1")
Legend(fig[0, 1], ax; orientation = :horizontal, framevisible = false)
fig
```

The price is the accuracy: the points of order 0 are the centres of the n-cubes, with an error of up to half an n-cube,
and several neighbouring n-cubes report the same root (about 3 in two, 9 in three parameters).
The linear fit is therefore made at the end, when no root can be lost any more. It uses the stored values only:

```@example cs
residual(q) = maximum(abs, h2(q...))
centres = maximum(residual, zip(MDBM.getinterpolatedsolution(points)...))
MDBM.interpolate!(points; refit = true, interpolationorder = 1)
fitted = maximum(residual, zip(MDBM.getinterpolatedsolution(points)...))
(; centres, fitted)                                                   # largest residuals
```

If that is not enough, a few Newton steps from every point are better than further halvings: the points are close
enough to the roots, and the error is squared in every step instead of halved. With a Jacobian from central differences:

```@example cs
using LinearAlgebra
function newton(f, q; steps = 3, δ = 1e-6)
    q = collect(q)
    for _ in 1:steps
        J = reduce(hcat, [(collect(f((q + δ * e)...)) - collect(f((q - δ * e)...))) / 2δ for e in eachcol(I(length(q)))])
        q -= J \ collect(f(q...))
    end
    return Tuple(q)
end
polished = unique(q -> round.(q; digits = 6), [newton(h2, q) for q in zip(MDBM.getinterpolatedsolution(points)...)])
(number = length(polished), residual = maximum(residual, polished))
```

The roots have to be simple for this: at a double root the Jacobian is singular. With automatic differentiation
(`ForwardDiff.jacobian`) or a solver such as NonlinearSolve.jl the same is done in one line.

For isolated roots alone, when good starting points are known or the number of parameters is large,
Newton-type methods are the better tool.

## Contour levels other than zero

`contour_level_f` shifts the level without changing the function. [`solvelevels`](@ref) solves
several levels one after the other on the same stored values, so the initial grid is evaluated
once:

```@example cs
ellipse = MDBM.MDBMProblem((x, y) -> x^2 + 2y^2, (:x => -2:0.5:2, :y => -2:0.5:2))
rings = MDBM.solvelevels(ellipse, [0.25, 1.0, 2.25], 5; verbosity = 0)

fig = Figure(); ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x", ylabel = "y")
for r in rings
    MDBM.mdbmplot!(ax, MDBM.reconstruct(r))
end
fig
```

[`recreate`](@ref) does the same for one level at a time:

```@example cs
f2(x, y) = x^2 + y^2
p0 = MDBM.solve!(MDBM.MDBMProblem(f2, (:x => -3:1.0:3, :y => -3:1.0:3); contour_level_f = 4.0), 4; verbosity = 0)
p1 = MDBM.solve!(MDBM.recreate(p0; contour_level_f = 1.0), 4; verbosity = 0)   # reuses the stored values

fig = Figure(); ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x", ylabel = "y")
MDBM.mdbmplot!(ax, MDBM.reconstruct(p0); color = :black)
MDBM.mdbmplot!(ax, MDBM.reconstruct(p1); color = :red)
fig
```
