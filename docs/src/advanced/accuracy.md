# Accuracy: order 2 and the smooth form

Three results of different accuracy can be read from the same computation.

| Result | Error in the cube size `h` | Extra evaluations |
|---|---|---|
| points of the n-cubes, order 0 | first order (`h/2`) | — |
| points of the n-cubes, order 1 (default); vertices of `reconstruct` | second order | — |
| points of the n-cubes, order 2 | third order | 30–60 % in two and three parameters |
| vertices of `smooth(reconstruct(p), p)` | third order | none |

```@setup ac
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## Measuring it

For a test function with a known solution the error can be measured directly. Here the
function is the signed distance from a circle, so `|f|` at a point is its distance from the
solution.

```@example ac
circle(x, y) = sqrt(x^2 + y^2) - 1.5
grid = (:x => -2:1.0:2, :y => -2:1.0:2)

function errors(steps; kwargs...)
    p = MDBM.solve!(MDBM.MDBMProblem(circle, grid), steps; verbosity = 0, kwargs...)
    x, y = MDBM.getinterpolatedsolution(p)
    S = MDBM.smooth(MDBM.reconstruct(p), p)
    (points = maximum(abs, circle.(x, y)), smooth = maximum(abs(circle(q...)) for q in S.points),
     evaluations = length(p.fcache))
end

[(steps = k, order1 = errors(k), order2 = errors(k; interpolationorder = 2)) for k in 2:5]
```

Per halving the error falls by about 4 for order 1 and by about 8 for order 2 and for the
smooth form.

For your own function there is no exact solution. Solve with `k` and `k + 1` steps (or with
two tolerances) and compare: the difference between the two results estimates the error of
the coarser one.

## Order 2

`interpolationorder = 2` selects the n-cubes as order 1 does and then improves each point
with a quadratic model fitted to the `4ⁿ` grid points of the n-cube and its neighbourhood (one
more grid point in every direction). The points of that neighbourhood which are not known yet
are evaluated; this is the extra cost.

The order-1 point is kept where the neighbourhood is incomplete or irregular: at the border
of the box, next to n-cubes of another size, and across a tick of a non-equidistant initial
grid. If the solution reaches such places the *largest* error stays second order there.

Use it when the points themselves are the result (root locations, a table of the curve) and
the function is smooth and not too expensive.

## The smooth form

[`smooth`](@ref) takes a reconstruction and returns a finer one, in two stages, without
evaluating the function:

1. **Corrected points.** A vertex of the reconstruction is a root of a *linear* interpolant
   along an edge, with an error of second order that varies from vertex to vertex. The values
   stored one cube size further out give the second difference along the edge, and with it the
   missing quadratic term; the vertices are moved onto the zero set of this completed model.
   Their error becomes third order, also if the ticks are not equidistant. An axis whose ticks
   are vectors may have a corner at every tick; no difference is taken across it.
2. **Curved pieces.** Every segment or triangle is replaced by a cubic Bézier curve or
   triangle through its vertices, tangent there to the solution set, and subdivided.

```@example ac
sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1.5
p = MDBM.solve!(MDBM.MDBMProblem(sphere, (-2:1.0:2, -2:1.0:2, -2:1.0:2)), 1; verbosity = 0)
R = MDBM.reconstruct(p)
S = MDBM.smooth(R, p; subdivisions = 4)

fig = Figure(size = (800, 380))
MDBM.mdbmplot!(Axis3(fig[1, 1]; title = "reconstruct: $(length(R.simplices)) triangles", aspect = :data), R; color = :lightsteelblue)
MDBM.mdbmplot!(Axis3(fig[1, 2]; title = "smooth", aspect = :data), S; color = :lightsteelblue)
fig
```

Limits, all local:

- A vertex without evaluated neighbours beyond its edge (at the border of the box, next to a
  much coarser n-cube) is corrected one-sidedly or not at all and stays second-order accurate.
- Vertices on a constraint boundary are not moved.
- At a kink of the solution the rounding is wrong; use `correct = true, subdivisions = 1` to
  get the corrected points without the curved pieces, or `correct = false` for the curved
  pieces on the original vertices.
- The pieces join continuously, and with nearly — not exactly — continuous tangents.

## Which one?

- For a **picture** or a mesh for further use: `reconstruct`, and `smooth` if it looks
  faceted. No evaluation is spent.
- For **accurate points** from a smooth, moderately expensive function: order 2.
- For an **expensive** function: more accuracy is bought most cheaply by `smooth`, then by
  adaptive refinement with a tighter tolerance.
