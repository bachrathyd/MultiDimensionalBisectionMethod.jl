# Expensive functions

When one evaluation takes milliseconds or more — an eigenvalue problem, a time simulation, a
finite-element run — the number of evaluations is the cost. This page collects what helps.

```@setup ex
import MultiDimensionalBisectionMethod as MDBM
```

## Threads

Start Julia with several threads (`julia -t auto`, or `JULIA_NUM_THREADS`). All new points of
a step are then evaluated by a threaded loop; nothing has to be changed in the code, but the
function must be thread-safe (see [Writing the function](@ref)).

The calls of your functions run in parallel, and since version 1.3.3 most of the bookkeeping of the method
does too (0.3–0.7 µs per evaluation on one thread). What remains serial bounds the speed-up for cheap functions:

| Cost of one call | Speed-up on 6 cores |
|---|---|
| 0.9 ms | 5.4 |
| 90 µs | 5.1 |
| 9 µs | 5.1 |
| 0.9 µs | 3.3 |
| no cost | 1.9 |

(Measured on a 6-core Intel i5-10400 for a sphere in three parameters.) For a function that
costs 10 µs or more the speed-up is close to the number of cores on such a machine. Adaptive runs with
few evaluations per step gain less: 4.4 at 90 µs and 2.7 at 9 µs for a peak refined to `1e-4` with 1025 evaluations.

With many cores the serial part weighs more. The following numbers were measured with version 1.3.1, whose
bookkeeping was slower and serial; they have not been repeated. On a two-socket machine with 72 threads
(2 × Xeon Gold 6154, 36 cores) the bookkeeping cost 1.5–3 µs per evaluated point at every
thread count, so the wall time was about `evaluations × (2 µs + cost / threads)`:

| Cost of one call | Speed-up on 72 threads |
|---|---|
| 10 ms | 65–70 |
| 1 ms | 62–64 |
| 100 µs | 26–35 |
| 10 µs | 4–7 |
| 1 µs | 1.3–1.6 |

A function dominated by dense linear algebra (eigenvalues of a 302 × 302 matrix, 0.1 s per
call) reached 18× on 72 threads, because the two hyperthreads of a core share its
floating-point units. Use all Julia threads with one BLAS thread
(`LinearAlgebra.BLAS.set_num_threads(1)`); 1 Julia thread with 72 BLAS threads was slower than
1 × 1. On a shared machine leave the busy cores free: with three cores used by another job,
68 threads were 10–25 % faster than 72. Below about 5 µs per call a brute-force grid evaluated on
72 threads can be faster than the method.

## One call per step: `vectorized`

If your code is faster on many points at once — a GPU kernel, a BLAS-level formulation, a
cluster job, an external program — give a batched function. It receives a vector of points
(tuples) and returns the vector of values:

```@example ex
f(x, y) = x^2 + y^2 - 4.0

calls = Ref(0)
function f_batch(points)                    # Vector of (x, y) tuples, sorted, without duplicates
    calls[] += 1
    return [f(p...) for p in points]        # replace by one call of your batched code
end

problem = MDBM.MDBMProblem(f, (:x => -3:3, :y => -3:3); vectorized = f_batch, Nf = 1)
MDBM.solve!(problem, 6; verbosity = 0)
(evaluations = length(problem.fcache), calls = calls[])
```

`f` is still given for single-point use and must agree with the batched function; `Nf = 1`
avoids the one call that would otherwise determine the number of equations.

The same can be written with [`MDBM.Batched`](@ref MultiDimensionalBisectionMethod.Batched), which also works for the constraints and the side data. Each
function gets one call per step:

```@example ex
c_batch(points) = [x - y for (x, y) in points]
problem = MDBM.MDBMProblem(MDBM.Batched(f_batch), (:x => -3:3, :y => -3:3); constraint = MDBM.Batched(c_batch))
MDBM.solve!(problem, 6; verbosity = 0)
(evaluations = length(problem.fcache), constraint = length(problem.ccache))
```

### On a GPU

The batched function can run a GPU kernel: copy the points to the device, evaluate, copy the
values back. With CUDA.jl:

```julia
using CUDA
g(x, y) = x^2 + y^2 - 4.0f0                          # broadcastable, Float32 on the GPU

function g_gpu(points)                               # Vector of (x, y) tuples
    x = CuArray(Float32[p[1] for p in points])
    y = CuArray(Float32[p[2] for p in points])
    return Array(g.(x, y))                           # one fused kernel; values back on the CPU
end

problem = MDBM.MDBMProblem(g, (:x => -3:3, :y => -3:3); vectorized = g_gpu, Nf = 1)
MDBM.solve!(problem, 6; verbosity = 2)
```

A custom kernel (`@cuda`, KernelAbstractions.jl) is used the same way. The method itself stays
on the CPU. Above, the values are `Float32`: the stored values and the fit are then in
`Float32` too, which limits the accuracy of the points to about `1e-7` relative. For more, use
`Float64` on the device, or keep the points in `Float64` and evaluate in `Float32` only where
that is enough. This code was checked with JLArrays.jl (the CPU reference implementation of
the GPU array interface, `JLArray` in place of `CuArray`); it gives the same n-cubes as the
plain `g`. One kernel launch per step pays off when a step has many points (thousands) or
the function is expensive.

With batched evaluation the number of *steps* matters, so prefer `refinementratio` close to 1
and `neighbourcheck = :end`.

## A budget

`timelimit` (seconds) and `evaluationlimit` bound one call of `solve!`. Before every step the
cost of the step is predicted from the previous ones, and the refinement stops if the
prediction exceeds what is left:

```@example ex
g(x, y) = sin(5x) * cos(4y) - 0.2
p = MDBM.MDBMProblem(g, (:x => -2:0.25:2, :y => -2:0.25:2))
MDBM.solve!(p, 20; evaluationlimit = 20_000, verbosity = 1)   # verbosity = 2 prints one line per step
```

The result is a consistent solution at the last completed step; call `solve!` again to
continue. A limit is compared with a prediction, which exists only after two completed steps:
the first two steps always run, and the final count can differ from the limit by the error of
the prediction (a few percent for a smooth solution). [`predictstep`](@ref) returns the prediction itself:

```@example ex
MDBM.predictstep(p)
```

With `verbosity ≥ 1` a step predicted to take more than `predictionthreshold` seconds (default
5) is announced before it starts, so a run that is about to take hours can be interrupted.

## Fewer evaluations for the same accuracy

- **Adaptive refinement** ([Adaptive refinement](@ref)) — the largest saving when the
  curvature of the solution varies.
- **Order 2** (`interpolationorder = 2`) — more accurate points from the same n-cubes, with
  some extra evaluations around them; see [Accuracy: order 2 and the smooth form](@ref).
- **`MDBM.smooth`** — third-order points and a curved surface from the values already stored,
  with no evaluation at all.
- **Predictive splitting** (`predictive = true`) — after a split, only the children that the
  parent's model predicts to contain the solution are evaluated; the neighbour check recovers
  any that were wrongly skipped. It saves evaluations on smooth solutions in three or more
  parameters.
- **Cheap constraints first** — an n-cube that a cheap constraint rules out is never passed to
  the expensive functions; see [Constraints and regions](@ref).
- **A coarser initial grid** costs fewer points on the initial grid, as long as it still
  resolves every branch.

## Nothing is evaluated twice

Every value is stored under the integer coordinates of its point. Consequently:

- a second `solve!` continues where the first stopped;
- `MDBM.solvelevels(problem, levels, steps)` (or `MDBM.recreate(problem; contour_level_f = …)`) computes further level sets on the stored
  values;
- `MDBM.axesextend!` enlarges the box without recomputing the old part;
- the stored points and values are available for your own post-processing:

```@example ex
xs, ys = MDBM.getevaluatedpoints(p)
values = MDBM.getevaluatedfunctionvalues(p)
length(xs), values[1]
```

## When the method does not pay off

The bookkeeping costs about 0.3–0.7 µs per evaluated point. Measured against evaluating the same
function on the full fine grid, the method was faster in every tested case once the function
cost more than about **25 ns per call on one thread** (about 0.1 µs on 12 threads, because
the brute-force grid parallelises better). The largest value belongs to the coarsest grid, 65 points per
parameter in three parameters; with 257 points it was 7 ns. For a function as cheap as a few floating-point
operations in two parameters, a brute-force grid and a contouring routine is the simpler tool.
