# Troubleshooting and FAQ

## The result is empty

- **No sign change on the initial grid.** Evaluate the function on the grid yourself and look
  at the signs. If the solution is a small closed curve inside one cell, or the function
  touches zero without crossing it, no n-cube brackets it. Use a finer initial grid; for a
  function that only touches zero, reformulate it so that it changes sign.
- **The function returns `NaN`** at grid points: n-cubes with such a corner are dropped.
  `solve!` prints a note with their number.
- **A constraint excludes everything.** Remember the convention `c(x) ≥ 0`. Solve once
  without the constraint.

## A part of the solution is missing

In the order to try:

1. `neighbourcheck = :every` — the neighbour check after every step.
2. `neighbourmode = :facing` or `:all` — a wider search around the found n-cubes.
3. A finer initial grid.
4. `interpolationorder = 0` if the function is not smooth; or `requiresignchange = false`
   (the default) with a larger `ncubetolerance` if a smooth solution passes n-cube corners
   very closely.

`MDBM.boundaryfacets(MDBM.reconstruct(p))` lists the free ends of a reconstructed curve or
surface. For a closed solution inside the box it must be empty; a free end inside the box
marks a gap.

## The surface has small holes

A surface can cut off a tiny corner of an n-cube that the fitted plane misses; the n-cube is then rejected and its
triangle is missing. Of 100 random surfaces (`abstol = 1e-2`, mesh 0.2) 31 had such holes, the longest open edge was
0.0185, usually far below the tolerance. They matter if the surface has to be closed, for example for a volume or a
3D print. `ncubetolerance = 1` accepts more n-cubes: 1 of the 100 surfaces still had a hole, for 21 % more evaluations. For curves
in the plane (60 random ones) no gap was found.

Curves of two equations in three parameters have a gap where such an n-cube is missing on a coarse grid. Of 200 random curves
(initial grid 0.5) 45 had a gap at `abstol = 1e-1`, one at `1e-2` and none at `1e-3`. A smaller tolerance or
`ncubetolerance = 1` (6 of the 200 at `1e-1`, for 38 % more evaluations) closes them.

## There are scattered n-cubes that do not belong to the solution

- **A function that is not thread-safe**, run with several threads: shared work arrays are
  overwritten by concurrent calls. Run with one thread to check. See
  [Writing the function](@ref).
- **Poles or jumps**: a sign change without a root. Filter by `|f|` at the returned points
  ([Non-smooth and fractal sets](@ref)).
- **Noise**: below the noise level every n-cube in a band brackets a "root".

## The adaptive run does not stop

The tolerance cannot be reached: the function is noisy or not smooth at the scale of the
n-cubes, or the tolerance is below the resolution of the numbers. `solve!(p, k; …)` stops
after `k` steps in any case; set `evaluationlimit` as well, and check
`MDBM.predictstep(p).dimension`.

## It is slower than I expected

- The first call in a session includes compilation (0.1–0.6 s for the precompiled
  cases, several seconds for other number types or many parameters).
- Look at the summary line of `solve!` (`verbosity = 1`): if the number of evaluations is
  what you expect, the time is spent in your function. Profile the function alone.
- Start Julia with threads if the function is thread-safe and costs more than a few
  microseconds.
- For a very cheap function in two parameters, a brute-force grid may simply be faster
  ([Expensive functions](@ref)).

## `mdbmplot` is not defined

It lives in a package extension that loads together with Makie. Load a backend first:
`using GLMakie` or `using CairoMakie`.

## The curve looks jagged

`getinterpolatedsolution` returns one point per n-cube, unordered. Plot
`MDBM.reconstruct(p)` (the default of `mdbmplot(p)`), and `MDBM.smooth(R, p)` for a curved
version.

## How accurate is the result?

For a smooth function and order 1 the error of the points is of the order
`κ h² / 8`, with the curvature `κ` of the solution and the cube size `h`. The practical test
is to solve with one more step, or half the tolerance, and compare
([Accuracy: order 2 and the smooth form](@ref)).

## My parameters have different units and scales

The initial grid takes care of the scales for uniform refinement: each axis is halved the
same number of times. For adaptive refinement give one tolerance per parameter,
`abstol = (tol₁, tol₂, …)`, each in the unit of its parameter. A single number adds
distances along different axes and makes the mesh depend on the choice of units.

## Can the function return a complex number?

Return its real and imaginary parts as two equations: `(real(z), imag(z))`.

## Can I save a result and continue later?

The problem object holds the whole state. Any serialisation of Julia objects works for the
data; the functions themselves are part of the object, so the simplest route is to store the
evaluated points and values (`getevaluatedpoints`, `getevaluatedfunctionvalues`) or the
reconstruction (`R.points`, `R.simplices`).

## How do I export the surface to other software?

`R.points` is the list of vertices and `R.simplices` the list of faces (1-based vertex
indices). Any mesh package that accepts vertices and faces can write STL, OBJ or VTK from
them; a Wavefront OBJ file needs no package:

```julia
R = MDBM.reconstruct(problem)                 # a surface: three parameters, one equation
open("surface.obj", "w") do io
    for p in R.points
        println(io, "v ", p[1], " ", p[2], " ", p[3])
    end
    for (i, j, k) in R.simplices
        println(io, "f ", i, " ", j, " ", k)
    end
end
```

For a curve, `MDBM.polylines(R)` gives the point indices of every branch in order; write
`R.points[branch]` row by row for a CSV file.

## How do I cite the package?

See the [home page](index.md#Citing).

## Glossary

| Term | Meaning |
|---|---|
| parameter | one of the unknowns `x₁ … xₙ`; one axis of the grid |
| n-cube | a cell of the grid: an interval for one parameter, a rectangle for two, a box for three, and so on |
| bracketing n-cube | an n-cube that the solution passes through; only these are kept and refined |
| level | how many times an n-cube was halved; its edge is `2^-level` times the initial cell |
| interpolation order | 0: the centre of the n-cube; 1: a point on the fitted plane (default); 2: a point on a fitted quadratic surface |
| error indicator | the estimated distance of the point of an n-cube from the true solution; compared with `abstol` |
| neighbour check | search in the cells next to the bracketing n-cubes for parts of the solution that the grid missed |
| simplex | the simplest piece of a mesh: a segment (curve), a triangle (surface), a tetrahedron (volume) |
| boundary facet | a side of a simplex that belongs to no other simplex: an end point of a curve, a free edge of a surface |
| side data | anything your function computes besides the value that decides the solution; stored at the evaluated points |
| periodic axis | a parameter whose last tick is the same point as its first one (an angle, a phase) |
| box-counting dimension | how fast the number of bracketing n-cubes grows per halving: 1 for a curve, 2 for a surface, in between for a fractal set |

