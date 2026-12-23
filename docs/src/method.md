# How it works

A short description of the algorithm, enough to choose the settings with understanding. The
full description with derivations and measurements is in the accompanying paper.

```@setup hw
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## One step

1. **Evaluate.** The function is evaluated at the corners of the n-cubes that have not been
   examined yet — all new points of a step as one batch.
2. **Fit and select.** In each n-cube a hyperplane is fitted to the corner values of every
   equation by least squares. The n-cube *brackets* the solution, and is kept, if the solution
   set of the fitted model passes through it or close to it; its **point** is the point of that
   set closest to the centre of the n-cube. The others are dropped and never looked at again.
3. **Refine.** The kept n-cubes are halved, and the step is repeated on the children: all of them in
   every direction, or, with a tolerance, those with the largest estimated error in the directions that
   reduce it.

After the last step the **neighbour check** examines the neighbours of the kept n-cubes, and
their neighbours, until nothing new is found: parts of the solution that the coarse levels
missed are recovered this way.

```@example hw
f(x, y) = x^2 + y^2 - 4.0
fig = Figure(size = (900, 300))
for (i, steps) in enumerate((0, 1, 3))
    p = MDBM.solve!(MDBM.MDBMProblem(f, (:x => -3:1.5:3, :y => -3:1.5:3)), steps; verbosity = 0)
    ax = Axis(fig[1, i]; title = "$steps step(s): $(length(p.fcache)) evaluations", aspect = DataAspect())
    MDBM.mdbmplot!(ax, p; cubes = true, evaluated = true, color = :red)
end
fig
```

The number of n-cubes grows by `2^(n−m)` per step — with the dimension of the solution set —
while a brute-force grid grows by `2ⁿ`. This is where the saving comes from, and why it grows with
the resolution.

## What is guaranteed, and what is not

The selection is a heuristic based on a local linear model; there is no proof that nothing is
missed. In practice:

- A part of the solution that crosses n-cube faces with a sign change is found, at the latest
  by the neighbour check, if any n-cube along it was found.
- A closed component that lies entirely inside one initial cell, or two branches so close
  that the corner values of an n-cube do not reveal them, can be missed. A finer initial grid
  is the remedy.
- A root without a sign change (even multiplicity, a tangential contact) is not found.
- A saddle whose corner values cancel exactly in the fit can be dropped by order 1; order 0
  (pure sign changes) keeps it.
- Order 1 looks for roots: poles and jumps of the function, which also change sign, are mostly
  dropped by the fit, and the rest is not refined (the jump test, `jumpcheck`). Order 0 returns
  every sign change. See [Jumps and poles: false sign changes](@ref).

## Constraints

With constraints `c ≥ 0` the point of an n-cube is the closest point to its centre that lies
on the fitted solution set *and* satisfies the fitted model of every constraint — a small
least-distance problem solved in every n-cube. An n-cube in which no such point exists is
dropped, and the function is not evaluated in n-cubes whose corners all violate a constraint.
The returned points satisfy the linear model of the constraints; for a curved constraint
boundary the true constraint can be violated by the discretization error (second order in the
cube size).

## Refinement to a tolerance

When an n-cube is halved, each child gets its own fitted model. The difference between the
parent's model and the child's, expressed as a distance, estimates the error that the split
removed; a quarter of it estimates the error that is left. Children whose estimate is above
the tolerance are split again. By default the error is estimated for every axis from the second differences of
the known values, and an n-cube is halved only along the axes that reduce it; see
[Halving only the axes that need it](@ref).

## Reconstruction

The points of the n-cubes are not connected directly. Instead, inside each n-cube the
solution of the multilinear interpolant is located on the edges (or faces) of the n-cube, and
these points are joined into segments, triangles or higher simplices. A point on a shared face
is computed once and used by both neighbours, so the pieces of neighbouring n-cubes fit — also between
n-cubes of different size and shape. For two equations the values along the border of a face decide whether it carries a
point. The faces share these values, so a curve that enters an n-cube also leaves it; two points on one face that cancel each other are left out.
Small gaps are still possible where an n-cube whose corner is only just cut is rejected by the linear fit, and for three or more equations
because a face carries only one point of the solution. [The surface has small holes](@ref) shows how to find and close them.

## Storage

Every grid point has integer coordinates on a virtual grid fine enough for 40 halvings of
each initial cell. Function values are kept in a hash table keyed by these integers, so a value
is never computed twice, and refined grid values are computed on demand rather than stored.

The n-cubes form a tree: its roots are the cells of the initial grid, and an n-cube that was split has one child for
every part. An n-cube knows its place in the tree, so its neighbour is reached in a few steps through the common ancestor,
without a search. The point and the linear model of an n-cube that was split are kept once in the tree; its children start
from them.
