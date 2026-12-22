# Coming from MDBM.jl v0.2

`MultiDimensionalBisectionMethod.jl` is the successor of `MDBM.jl`. The method and the main
function names are the same; the data structures were rewritten and the adaptive refinement,
the reconstruction and the constraints handling are new. Loading it as

```julia
import MultiDimensionalBisectionMethod as MDBM
```

keeps scripts that call `MDBM.solve!`, `MDBM.getinterpolatedsolution`, … close to unchanged.

## What to change

| v0.2 | Now | Remark |
|---|---|---|
| `using MDBM` | `import MultiDimensionalBisectionMethod as MDBM` | or `using MultiDimensionalBisectionMethod` |
| `MDBM_Problem(f, axes)` | `MDBMProblem(f, axes)` | the old name still works, with a deprecation warning |
| `[-10:10, -4:4]` | unchanged | unnamed axes are called `x1, x2, …` |
| `Axis(ticks, "x")` | `GridAxis(ticks, :x)` or `:x => ticks` | no clash with `Makie.Axis` |
| `solve!(p, n; checkneighbourNum = k)` | `neighbourcheck = :end`, `:every` or `:never` | |
| `doThreadprecomp`, `verbosity` | `verbosity = 0…3` | threads are used whenever Julia has them |
| `interpsubcubesolution!` | `reconstruct(p)` | segments, triangles, …; cut at the constraints |
| `extract_paths` | `polylines(reconstruct(p))` | ordered branches of a curve, as index chains |
| `getevaluatedpoints`, `getinterpolatedsolution`, … | unchanged | |
| `p.ncubes[i].posinterp`, `.gradient` | `getinterpolatedsolution(p, i)`, `getinterpolatedgradient(p)` | an n-cube now holds only its integer position |
| `connect`, `triangulation` | unchanged | `reconstruct` is preferred |
| Makie recipes on the problem | `mdbmplot(p)`, `mdbmplot!(ax, p)` | Plots.jl: `plot(p)` |

## What behaves differently

- **Constraints.** A point is moved onto `c = 0` only if the unconstrained point of the
  n-cube is infeasible; v0.2 pinned every n-cube that the boundary crossed. Constraints given
  as a tuple are evaluated in order, each only where the previous ones do not already exclude
  the n-cube.
- **Returned values** are converted to one floating-point type; a `Bool` counts as ±1.
- **Results.** For unconstrained problems with uniform refinement the bracketing n-cubes and
  their points are the same as in v0.2.2 (checked in the test suite). From four parameters on the
  default acceptance tolerance is larger and a few n-cubes more are kept (`ncubetolerance = 0.5` is the
  old value). A run with a cheap function is 12–150 times faster.

## What is new

Adaptive refinement with a tolerance, interpolation of order 2, the simplicial
reconstruction and its smooth form, side data, periodic axes, range extension, evaluation
budgets and step prediction, batched evaluation, and support for other number types. The
tutorials and the *Advanced usage* pages introduce each of them.
