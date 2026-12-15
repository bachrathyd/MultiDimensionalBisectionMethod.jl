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

The roots that the initial grid resolves are returned. An isolated root is easier to lose than a
curve: if the linear fit misses it in the n-cubes of a coarse grid, no neighbouring piece of the
solution is left from which the neighbour check could find it again. For strongly nonlinear systems
on a coarse grid use

```julia
MDBM.solve!(p, 12; ncubetolerance = 1.0, neighbourcheck = :every)
```

In a test with seven systems and 60 to 300 random grid positions each, the default settings lost
the root in 0–30 % of the positions, these settings in 0–2 %, for less than twice the evaluations.

A root can be reported by two neighbouring n-cubes when it
lies on their common face; merge points that are closer than the cube size if you need each
root once.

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
