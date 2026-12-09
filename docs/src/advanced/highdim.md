# More than three parameters

Nothing in the package is limited to two or three parameters: the problem, the refinement,
the constraints and the reconstruction are written for any number of parameters `n`,
equations `m` and constraints. What changes is the cost.

```@setup hd
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## What it costs

- An n-cube has `2ⁿ` corners; halving it creates up to `3ⁿ − 2ⁿ` new points.
- The initial grid has `∏(ticks)` points and is evaluated in full: keep it coarse.
- The number of bracketing n-cubes grows by `2^(n−m)` per step: the dimension of the solution
  set, not that of the space, decides. A curve (`n − m = 1`) in five parameters is cheap; a
  four-dimensional set in five parameters is not.

A practical limit is five or six parameters. Beyond that, isolated solutions are better found
by Newton-type or global methods and a single curve by continuation.

## A curve in four parameters

Three equations in four parameters:

```@example hd
f4(x, y, z, w) = (x^2 + y^2 + z^2 + w^2 - 1.0,      # unit 3-sphere
                  z - 0.3x,                         # a hyperplane
                  w - 0.2 * sin(3y))                # a wavy hypersurface

p = MDBM.MDBMProblem(f4, ntuple(i -> -1.25:0.5:1.25, 4))
MDBM.solve!(p, 4; verbosity = 0)
x, y, z, w = MDBM.getinterpolatedsolution(p)
(ncubes = length(x), evaluations = length(p.fcache),
 largest_residual = maximum(maximum(abs, f4(q...)) for q in zip(x, y, z, w)))
```

The reconstruction works in any dimension; here it gives line segments in four-dimensional
space, and a closed curve has no free end:

```@example hd
curve = MDBM.reconstruct(p)
(segments = length(curve.simplices), open_ends = length(MDBM.boundaryfacets(curve)))
```

## Looking at the result

Plots show at most three coordinates. `dims` selects which parameters are drawn:

```@example hd
fig = Figure(size = (800, 350))
MDBM.mdbmplot!(Axis(fig[1, 1]; xlabel = "x", ylabel = "y"), curve; dims = (1, 2))
MDBM.mdbmplot!(Axis3(fig[1, 2]; xlabel = "x", ylabel = "y", zlabel = "w"), curve; dims = (1, 2, 4))
fig
```

For a solution set of dimension three or more (`n − m ≥ 3`) the reconstruction consists of
tetrahedra or higher simplices; plot the points, or slices.

## Settings that matter in higher dimensions

- **Acceptance tolerance.** An n-cube is kept if the closest point of its fitted solution
  lies within `1 + ncubetolerance` half sizes of its centre. The default grows with the number
  of parameters (0.5 up to three, 0.61, 0.75, 0.89 for four, five, six) so that every n-cube
  cut by its fitted model is kept.
- **Predictive splitting** (`predictive = true`) evaluates only the children that the
  parent's model predicts to bracket the solution. The saving grows with the dimension,
  because most of the `3ⁿ` new points of a split are not needed.
- **Order 2** needs `4ⁿ` points around every n-cube and becomes expensive: prefer more steps
  of order 1, or `MDBM.smooth` on the reconstruction.
- **Constraints** remove n-cubes before the function is evaluated; a cheap bounding
  constraint in a large box saves the most in high dimensions.
- **Neighbour mode** `:all` examines `3ⁿ − 1` neighbours per n-cube; stay with the default
  unless parts are missing.
- **A budget** (`evaluationlimit`, `timelimit`) is worth setting on every run.

## Memory

Each evaluated point is stored once, with an integer key of `8n` bytes and its value. One
million points in five parameters need roughly 100 MB. `Base.summarysize(problem)` reports
the actual size.
