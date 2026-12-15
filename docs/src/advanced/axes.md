# Periodic axes, range extension, step-by-step use

```@setup ax
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## The initial grid

An axis is given as `:name => ticks`, as a plain vector or range, or as a
[`GridAxis`](@ref). The ticks need not be equidistant: put more of them where you expect
detail.

```@example ax
f(x, y) = y - 1 / (1 + 25x^2)                              # sharp near x = 0
p = MDBM.MDBMProblem(f, (:x => [-3, -1, -0.3, 0, 0.3, 1, 3], :y => -0.5:0.5:1.5))
MDBM.solve!(p, 3; verbosity = 0)
fig, ax, _ = MDBM.mdbmplot(p; cubes = true); fig
```

Each initial cell is halved recursively; a refined grid value is interpolated linearly
between its two ticks. Order 2 (`interpolationorder = 2`) needs an equidistant neighbourhood:
across a tick at which the spacing changes the order-1 point is kept.

## A periodic parameter

For an angle or a phase, mark the axis as periodic. The first and the last tick are then the
same point: the neighbour check and the reconstruction continue through the seam.

```@example ax
polar(φ, r) = r - 1.5 - 0.3 * cos(3φ)
axes = (MDBM.GridAxis(range(-π, π; length = 9), :φ; periodic = true), :r => 0:0.5:3)
closed = MDBM.solve!(MDBM.MDBMProblem(polar, axes), 4; verbosity = 0)

curve = MDBM.reconstruct(closed)
length(MDBM.boundaryfacets(curve))             # 0: the curve is closed through φ = ±π
```

The function must be periodic itself; the method does not check it.

## Extending the range

When the box turns out to be too small, [`axesextend!`](@ref) adds ticks before or after an
axis. Everything computed so far is kept.

```@example ax
lem(x, y) = (x^2 + y^2)^2 - 4 * (x^2 - y^2)             # lemniscate
m = MDBM.MDBMProblem(lem, (:x => 0.5:0.5:1.5, :y => -0.5:0.5:0.5))     # too small a window
MDBM.solve!(m, 4; verbosity = 0)
before = length(m.fcache)

MDBM.axesextend!(m, :x; prepend = -2.5:0.5:0.0, append = 2.0:0.5:2.5)
MDBM.axesextend!(m, :y; prepend = -1.5:0.5:-1.0, append = 1.0:0.5:1.5)
MDBM.solve!(m, 4; verbosity = 0)                         # refines the new cells to the same size
(before = before, after = length(m.fcache))
```

## Continuation from a known piece

With `initialcubes = false` the new part of the grid is not examined cell by cell. Instead the
neighbour check follows the known piece of the solution into the new range, like a
continuation method that advances with n-cubes. This is the cheapest way to follow one branch
through a large box.

```@example ax
m = MDBM.MDBMProblem(lem, (:x => 0.5:0.5:1.5, :y => -0.5:0.5:0.5))
MDBM.solve!(m, 4; verbosity = 0)
MDBM.axesextend!(m, :x; prepend = -2.5:0.5:0.0, append = 2.0:0.5:2.5, initialcubes = false)
MDBM.axesextend!(m, :y; prepend = -1.5:0.5:-1.0, append = 1.0:0.5:1.5, initialcubes = false)

added = MDBM.checkneighbour!(m; neighbourmode = :facing)   # :facing also passes the self-crossing
fig, ax, _ = MDBM.mdbmplot(m; evaluated = true, markersize = 0, axis = (aspect = DataAspect(),))
fig
```

Only the branch connected to the known piece is found this way.

## The steps of `solve!` one by one

`solve!` is a loop over three functions, which can be called directly — for a custom stopping
rule, for output after every step, or to refine in one direction only.

```@example ax
m = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (:x => -3:1.0:3, :y => -3:1.0:3))
MDBM.interpolate!(m)                           # evaluate and fit the initial n-cubes
for step in 1:4
    MDBM.refine!(m)                            # halve the bracketing n-cubes
    MDBM.interpolate!(m)                       # evaluate the new corners, fit, drop the rest
end
MDBM.checkneighbour!(m)                        # look for parts lost on the way
length(m.ncubes)
```

`refine!(m; directions = [1])` or `directions = [:x]` halves along the first parameter only.
`refine!(m; directions = :auto, abstol = 1e-3)` with `interpolate!(m; directional = true)` and
`checkneighbour!(m; directional = true)` chooses the axes for every n-cube, as `solve!` does with a
tolerance; see [Halving only the axes that need it](@ref).

## The neighbour check

A coarse initial grid can miss a part of the solution: a thin loop that enters and leaves an
n-cube through the same face leaves no trace in the corner values. Once a neighbouring n-cube
is refined the part becomes visible, and the neighbour check follows it back.

| `neighbourcheck =` | When it runs |
|---|---|
| `:end` (default) | once, after the last step |
| `:every` | after every step — safer for adaptive runs, somewhat more evaluations |
| `:never` | not at all |

| `neighbourmode =` | Which neighbours are examined |
|---|---|
| `:signchange` (default) | those across a face on which every equation changes sign |
| `:facing` | all `2N` face neighbours |
| `:all` | all `3^N − 1` touching n-cubes — the most thorough and the most expensive |
