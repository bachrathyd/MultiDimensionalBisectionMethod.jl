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

Only the calls of your functions run in parallel. The bookkeeping of the method is serial and
costs 1–2 µs per evaluation, which bounds the speed-up:

| Cost of one call | Speed-up on 6 cores |
|---|---|
| 90 µs | 4.9 |
| 9 µs | 3.4 |
| 0.9 µs | 1.3 |
| 0.02 µs | 1.0 |

(Measured on a 6-core Intel i5-10400 for a sphere in three parameters.) For a function that
costs 0.1 ms or more the speed-up is close to the number of cores.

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
avoids the one call that would otherwise determine the number of equations. Constraints are
evaluated point by point.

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
- **A coarser initial grid** costs fewer points on the first, full grid, as long as it still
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

The bookkeeping costs about 1–2 µs per evaluated point. Measured against evaluating the same
function on the full fine grid, the method was faster in every tested case once the function
cost more than about **0.1 µs per call on one thread** (about 0.5 µs on 12 threads, because
the full grid parallelises perfectly). For a function as cheap as a few floating-point
operations in two parameters, a full grid and a contouring routine is the simpler tool.
