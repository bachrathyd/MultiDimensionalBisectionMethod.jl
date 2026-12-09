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

## Plots.jl

```julia
using Plots
plot(p)                              # curve / surface, or points
plot!(MDBM.CubeOutlines(p))          # n-cubes (2 parameters)
plot!(MDBM.EvaluatedPoints(p))       # evaluated points
plot(MDBM.reconstruct(p))            # the reconstruction alone
plot(p; connection = false)          # points only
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
