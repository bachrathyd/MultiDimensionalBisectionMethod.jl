# Side data

Often the boundary is not the only result: along a stability boundary one wants the vibration
frequency, inside a feasible region the response amplitude. If that quantity is expensive, it
should be computed only where it is needed.

`sidedata = s` gives a function `s(x...)` that is evaluated **only at the corner points of the
bracketing n-cubes at which every constraint is satisfied**, and stored. It takes no part in
finding the solution.

```@setup sd
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

```@example sd
inside(x, y) = 1.0 - x^2 - y^2 / 0.6                 # the region of interest: an ellipse
response(x, y) = 1 / sqrt((x - 0.4)^2 + y^2 + 0.02)  # "expensive" quantity with a peak

region = MDBM.MDBMProblem(nothing, (:x => -1.5:0.25:1.5, :y => -1.5:0.25:1.5);
                           constraint = inside,
                           sidedata = (x, y) -> (amplitude = response(x, y),))
MDBM.solve!(region, 20; abstol = 1e-2, refinementratio = 0.5, selection = :count, verbosity = 0)

(xs, ys), values = MDBM.getsidedata(region)
length(values), values[1]
```

The side-data function may return anything — a number, a tuple, a named tuple, a struct. Here
it is a named tuple, so the stored values are self-describing.

## Colouring the result

[`interpolatesidedata`](@ref) gives the stored quantity at the points of a reconstruction
(interpolated inside each n-cube from the stored corner values; nothing is evaluated):

```@example sd
R = MDBM.reconstruct(region)
amp = MDBM.interpolatesidedata(region, R; metric = v -> v.amplitude)

fig, ax, plt = MDBM.mdbmplot(R; color = amp, axis = (aspect = DataAspect(), xlabel = "x", ylabel = "y"))
Colorbar(fig[1, 2], plt; label = "amplitude")
fig
```

`metric` turns a stored value into the number to interpolate; by default it is the value
itself or its first component.

## Letting the side data drive the mesh

By default the side data has no influence on the refinement: the interior of the region above
stays coarse, and the peak of the response is poorly resolved. With `sidedatatol` an n-cube is
split in addition when the side data varies by more than that amount over its corners:

```@example sd
fine = MDBM.MDBMProblem(nothing, (:x => -1.5:0.25:1.5, :y => -1.5:0.25:1.5);
                         constraint = inside,
                         sidedata = (x, y) -> (amplitude = response(x, y),))
MDBM.solve!(fine, 20; abstol = 1e-2, refinementratio = 0.5, selection = :count,
            sidedatatol = 0.5, sidedatametric = v -> v.amplitude, verbosity = 0)

R2 = MDBM.reconstruct(fine)
fig, ax, plt = MDBM.mdbmplot(R2; color = MDBM.interpolatesidedata(fine, R2; metric = v -> v.amplitude),
                             axis = (aspect = DataAspect(), xlabel = "x", ylabel = "y"))
xs, ys = MDBM.cubeoutlines(fine)
lines!(ax, xs, ys; color = (:black, 0.4), linewidth = 0.4)
Colorbar(fig[1, 2], plt; label = "amplitude")
fig
```

## Along a curve

The same works when there is an equation: the side data is then stored at the corners of the
n-cubes along the curve. A typical use is a quantity that the function computes anyway (the
critical eigenvector, the frequency) and that would otherwise be thrown away. Since the
side-data function is called separately, share the expensive part between `f` and `s` through
a small cache if the cost matters, or recompute it only at the stored points.

A complete engineering case is in
[Stability chart of a delayed oscillator](@ref).
