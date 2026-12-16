# Plotting

The package does not depend on a plotting library. It provides plot *data* in plain arrays,
recipes for Plots.jl, and — when a Makie backend is loaded — the functions `mdbmplot` and
`mdbmplot!`.

```@setup plt
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## Makie

Load a backend (`using GLMakie` for an interactive window, `using CairoMakie` for files and
notebooks); `MDBM.mdbmplot` then exists.

```@example plt
f(x, y) = x^2 + y^2 - 4.0
p = MDBM.solve!(MDBM.MDBMProblem(f, (:x => -3:1.5:3, :y => -3:1.5:3)), 3; verbosity = 0)

fig = Figure(size = (900, 320))
ax1 = Axis(fig[1, 1]; title = "default", aspect = DataAspect())
ax2 = Axis(fig[1, 2]; title = "connection = false", aspect = DataAspect())
ax3 = Axis(fig[1, 3]; title = "cubes, evaluated", aspect = DataAspect())
MDBM.mdbmplot!(ax1, p)
MDBM.mdbmplot!(ax2, p; connection = false, markersize = 6)
MDBM.mdbmplot!(ax3, p; cubes = true, evaluated = true, color = :red)
fig
```

What is drawn for a problem:

| Keyword | Meaning |
|---|---|
| `connection = :auto` (default) | lines for a curve, triangles for a surface or planar region, when there are at most 3 parameters; points otherwise |
| `connection = false` / `true` | points only / force the reconstruction |
| `points = true` | add the interpolated points of the n-cubes |
| `evaluated = true` | add the points where the function was evaluated |
| `cubes = true` | add the outlines of the n-cubes (2 parameters) |
| `gradient = :all`, `:scaled`, `:normal` | add arrows of the fitted gradients, see [below](@ref gradient-arrows) |
| `dims = (1, 3)` | which parameters to plot, for problems with more than 3 parameters or for projections |

Everything else (`color`, `linewidth`, …) goes to the Makie plot. A
[`Reconstruction`](@ref) can be plotted directly, which is the way to style it or to colour
it by a value:

```@example plt
R = MDBM.reconstruct(p)
angle = [atan(pt[2], pt[1]) for pt in R.points]                   # any value per point
segcolor = [angle[s[1]] for s in R.simplices]                     # one value per segment
fig, ax, plt = MDBM.mdbmplot(R; color = segcolor, linewidth = 4, axis = (aspect = DataAspect(),))
Colorbar(fig[1, 2], plt; label = "angle [rad]")
fig
```

For a surface, `color` may be a vector with one value per point, and `wireframe = true` adds
the triangle edges.

## Several solutions in one figure

`mdbmplot!` without an axis draws into the current axis (`Makie.current_axis()`), the last
one created by `mdbmplot` or `Axis`:

```@example plt
q = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x^2 + 2y^2 - 2.0, (:x => -3:1.5:3, :y => -3:1.5:3)), 4; verbosity = 0)
fig, ax, _ = MDBM.mdbmplot(p; color = :black, axis = (aspect = DataAspect(), xlabel = "x [–]", ylabel = "y [–]"))
MDBM.mdbmplot!(q; color = :red)
MDBM.mdbmplot!(q; connection = false, color = :blue, markersize = 5)
fig
```

With Plots.jl use `plot` and `plot!` (below); `mdbmplot` is for Makie only.

## Colour by the error indicator

`color = :error` colours the curve, surface or points by `log10` of the error indicator of
their n-cube ([`getcubeerror`](@ref)), the quantity that the adaptive refinement compares with
`abstol`; `mdbmplot` adds a colour bar. n-cubes without an estimate (no parent, e.g. found by
the neighbour check) are drawn in black; `nan_color = :red` changes that. On the initial grid no
n-cube has an estimate, so everything is black and there is no colour bar.

```@example plt
g(x, y) = x^2 + 2y^2 - 4.0 + 0.4sin(4x)
a = MDBM.solve!(MDBM.MDBMProblem(g, (:x => -3:1.0:3, :y => -3:1.0:3)), 30;
                abstol = 1e-4, refinementratio = 0.5, selection = :count, verbosity = 0)
MDBM.mdbmplot(a; color = :error, linewidth = 3, axis = (aspect = DataAspect(), xlabel = "x [–]", ylabel = "y [–]"))
```

The same as a text histogram, printed by `solve!` with `verbosity = 2`:

```@example plt
MDBM.errorhistogram(a; abstol = 1e-4)
```

A surface:

```@example plt
h(x, y, z) = x^2 + y^2 + z^2 - 4.0 + 0.5sin(3x) * cos(2y)
s = MDBM.solve!(MDBM.MDBMProblem(h, (:x => -3:1.0:3, :y => -3:1.0:3, :z => -3:1.0:3)), 30;
                abstol = 2e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
MDBM.mdbmplot(s; color = :error, axis = (xlabel = "x [–]", ylabel = "y [–]", zlabel = "z [–]"))
```

## Colour by the size of the n-cubes

`color = :cubesize` colours by `log10` of the size of the n-cube, the product of its edge
lengths, and shows where the mesh was refined. The name of an axis (`color = :x`) colours by
`log10` of the edge length along that axis. The lengths are in the units of the parameters; for an
axis whose ticks are not numbers the unit is the cell of the initial grid.

```@example plt
MDBM.mdbmplot(a; color = :cubesize, linewidth = 3, axis = (aspect = DataAspect(), xlabel = "x [–]", ylabel = "y [–]"))
```

## [Gradient arrows](@id gradient-arrows)

The method fits a linear model in every n-cube, so the gradients are known at every point of the
solution without further evaluations ([`getinterpolatedgradient`](@ref)). `gradient` draws them:

```@example plt
fig = Figure(size = (900, 400))
for (k, mode) in enumerate((:all, :scaled))
    ax = Axis(fig[1, k]; title = "gradient = :$mode", aspect = DataAspect(), xlabel = "x [–]", ylabel = "y [–]")
    MDBM.mdbmplot!(ax, a; gradient = mode)
end
fig
```

| `gradient` | Arrows |
|---|---|
| `:none` (default) | none |
| `:all` | one per equation and active constraint, all of the same length |
| `:scaled` | the same, with lengths proportional to the norm of the gradient |
| `:normal` | one per point, normal to the solution set in the plotted parameters |

The arrows point to larger values of the function: on a curve ``f=0`` to the side ``f>0``, on the
boundary of a region into the region. They are perpendicular to the curve *in the figure*, also if the two
axes have different units or a logarithmic scale; the physical components are returned by
`getinterpolatedgradient`.

For two equations every point has two gradients. If a parameter is left out of the figure, they are in
general not normal to the projected curve; `:normal` combines them into the vector that is:

```@example plt
system(x, y, z) = (x^2 + y^2 + z^2 - 1, z - x * y)
axes3 = (:x => -2:1.0:2, :y => -2:1.0:2, :z => -2:1.0:2)
c = MDBM.solve!(MDBM.MDBMProblem(system, axes3), 4; verbosity = 0)
fig = Figure(size = (900, 400))
ax1 = Axis3(fig[1, 1]; aspect = :data, title = "gradient = :all", xlabel = "x [–]", ylabel = "y [–]", zlabel = "z [–]")
ax2 = Axis(fig[1, 2]; aspect = DataAspect(), title = "gradient = :normal, dims = (1, 2)", xlabel = "x [–]", ylabel = "y [–]")
MDBM.mdbmplot!(ax1, c; gradient = :all, arrowlength = 0.2, arrowspacing = 0.1)
MDBM.mdbmplot!(ax2, c; dims = (1, 2), gradient = :normal)
axislegend(ax1)
fig
```

Its sign depends on the order of the equations. For a characteristic equation ``D(\mathrm{i}\omega)=0``,
written as ``(\mathrm{Re}\,D, \mathrm{Im}\,D)`` and plotted without ``\omega``, it points to the side with
more unstable roots; see [Stability lobes of turning](../case_studies/turning_lobes.md).

`arrowlength` and `arrowspacing` (the smallest distance between two arrows; `0` for an arrow at every n-cube)
are fractions of the shorter side of the axis. `arrowcolor` is one colour, or a vector with one per
equation. `connection = false, points = false` draws the arrows alone, for example on top of a
curve with its own colours. The arrows need the problem; a `Reconstruction` does not contain the gradients.

## Plots.jl

```julia
using Plots
plot(p)                              # curve / surface, or points
plot!(MDBM.CubeOutlines(p))          # n-cubes (2 parameters)
plot!(MDBM.EvaluatedPoints(p))       # evaluated points
plot(MDBM.reconstruct(p))            # the reconstruction alone
plot(p; connection = false)          # points only
plot!(q; color = :red)               # several solutions: plot! adds to the figure
scatter(MDBM.getinterpolatedsolution(p)...; zcolor = log10.(MDBM.getcubeerror(p)))  # by error
```

## Any other tool

[`linecoordinates`](@ref) gives a reconstructed curve as coordinate vectors with `NaN`
between the segments, [`cubeoutlines`](@ref) the n-cubes as `NaN`-separated rectangles, and
the fields of a `Reconstruction` are plain vectors:

```@example plt
xs, ys = MDBM.linecoordinates(R)
length(xs), R.points[1], R.simplices[1]
```

`R.points` and `R.simplices` (1-based vertex indices) are the vertex and face lists that mesh
formats and other programs expect.
