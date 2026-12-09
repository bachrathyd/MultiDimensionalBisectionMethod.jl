```@meta
CurrentModule = MultiDimensionalBisectionMethod
```

# MultiDimensionalBisectionMethod.jl

The Multi-Dimensional Bisection Method (MDBM) finds the whole solution set — curves, surfaces,
volumes, regions — of `f(x) = 0`, `c(x) ≥ 0` in a box of the parameter space, for any number of
parameters, equations and constraints, from function values only.

```julia
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = x^2 + y^2 - 4.0
c(x, y) = x - y

problem = MDBM.MDBM_Problem(f, (:x => -5:2.5:5, :y => -5:2:5); constraint = c)
MDBM.solve!(problem, 5)

x, y  = MDBM.getinterpolatedsolution(problem)   # one point per bracketing n-cube
curve = MDBM.reconstruct(problem)               # line segments, cut at the constraint boundary
```

## How it works

1. The initial grid is evaluated; an n-cube is kept if the solution set of its fitted linear
   model passes close to it (order 1) or if every equation changes sign among its corners
   (order 0).
2. Kept n-cubes are halved and their new corners evaluated, all new points of a step as one
   batch (threads, or one call of a vectorized function).
3. The neighbour check follows the solution from the kept n-cubes into n-cubes that were
   missed.
4. `reconstruct` joins the result into segments, triangles, tetrahedra … inside the n-cubes.

The point of an n-cube is the closest point to its centre on the fitted solution set that
satisfies every constraint; no point with a negative constraint is returned.

## Data structures

Evaluated points and n-cubes are identified by integer coordinates on a fixed virtual grid
(40 halvings of every initial cell are possible; refined axis values are computed on demand,
not stored). Function and constraint values are kept in hash maps keyed by these integers, the
set of examined n-cubes in a hash set. A neighbour is found by adding the cube size to the
integer corner and looking the result up; a coarser neighbour by looking up the ancestors of
that position. See `paper/results.md`, section R19, for the comparison with a sorted vector and
a 2ⁿ-tree.

See [Choosing the settings](settings.md) and the [Reference](reference.md).
