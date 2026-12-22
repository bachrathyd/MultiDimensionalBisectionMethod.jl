```@meta
CurrentModule = MultiDimensionalBisectionMethod
```

# Internals

The functions and types on this page are **not** part of the public interface: they may
change in any release. They are documented for readers of the source code and for
contributors.

## Layout of the source

| File | Content |
|---|---|
| `grid.jl` | integer grid coordinates, `GridAxis`, `NCube`, axis values |
| `table.jl` | compact hash table of the stored values, with the grid points as keys |
| `problem.jl` | `MDBMProblem`, `MDBMCore`, conversion of the returned values |
| `tree.jl` | the tree of the n-cubes: which one was halved along which axes, search for neighbours, records for the children and the jump test |
| `parallel.jl` | loops on several threads, insertion into a table by several threads, calls of the user's functions |
| `stage.jl` | evaluation of a batch of n-cubes, the fits (order 0, 1, 2), constraints, error indicator |
| `refine.jl` | selection rules, splitting, level grading |
| `neighbours.jl` | neighbour check |
| `solve.jl` | the driver `solve!`, budget and prediction |
| `connect.jl` | the classic connection of n-cube points (`connect`, `triangulation`) |
| `reconstruct.jl` | simplicial reconstruction, constraint cutting, `smooth` |
| `output.jl`, `plotdata.jl` | result accessors, plot data and Plots.jl recipes |
| `interop.jl` | the interface for the wrappers in other languages (`python/`, `matlab/`) |
| `ext/…MakieExt.jl` | `mdbmplot` for Makie |

All numerical work is done on `MDBMCore`, which does not depend on the type of the user's
functions; it is therefore compiled once per problem size `(N, Nf, Nc)` and value type, and
precompiled for the common sizes with `Float64`. The driver `solve!` works with a copy of the problem
in which the types of the functions are hidden (`erased`), so that it is precompiled as well; only the loop over
the points of a step (`evaluateall`) is compiled for every new function.

## Check of the run time

The test suite ends with a check of the bookkeeping itself (`test/speed.jl`): run time and memory of six problems
with cheap functions, and the memory of the compiler during the first call, against limits. The time is measured
relative to a fixed piece of work on the same computer. About twice the run time or 1.3 times the memory of v1.3.3
makes the tests fail. After an intended change, set the limits in that file again. To run it alone:

```
julia --project -t 1 test/speed.jl
```

## Docstrings

```@autodocs
Modules = [MultiDimensionalBisectionMethod]
Public = false
Filter = t -> t !== MultiDimensionalBisectionMethod.FitOptions
```

## Interface for other languages

```@docs
MultiDimensionalBisectionMethod.Interop
```
