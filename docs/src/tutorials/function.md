# Writing the function

The method treats `f`, the constraints and the side-data function as black boxes. This page
lists what they may and may not do.

```@setup fn
import MultiDimensionalBisectionMethod as MDBM
```

## Arguments

The function receives the parameters as separate positional arguments, in the order of the
axes: for axes `(:x => …, :y => …, :z => …)` the call is `f(x, y, z)`. The names of the axes
are labels only; they are not matched to the argument names.

Extra, fixed parameters are passed with a closure:

```@example fn
model(x, y, a, b) = a * x^2 + b * y^2 - 1.0

a, b = 2.0, 0.5
problem = MDBM.MDBMProblem((x, y) -> model(x, y, a, b), (:x => -2:0.5:2, :y => -2:0.5:2))
MDBM.solve!(problem, 3; verbosity = 0)
length(problem.ncubes)
```

## Return values

| The function returns | Meaning |
|---|---|
| a real number | one equation |
| a tuple, an `SVector` or a vector of `m` real numbers | `m` equations (a `Vector` works but allocates) |
| `true` / `false` | taken as `+1` / `-1`, with a warning — see below |
| `NaN` or `±Inf` | "not defined here": the n-cubes that have such a corner are dropped |
| a complex number with non-zero imaginary part | error: return `(real(z), imag(z))` as two equations |
| anything else (`nothing`, `missing`, a string) | error with a message that says what was returned |

The values are converted to `Float64` as soon as they are returned. The function therefore
**need not be type-stable**: it may return an `Int` at one point and a `Float64` at another,
or a type the compiler cannot infer (non-constant globals, `Any` containers). The result is
the same; the cost is at most a few tenths of a microsecond per call.

The *number* of returned values must be the same at every point. It is found from one call
at the first grid point; give `Nf` (and `Nc` for constraints) to skip that call.

```@example fn
careless(x, y) = x > 0 ? x^2 + y^2 - 2 : 1        # an Int here, a Float64 there
p = MDBM.solve!(MDBM.MDBMProblem(careless, (:x => -2:1.0:2, :y => -2:1.0:2)), 4; verbosity = 0)
length(p.ncubes)
```

### Logical functions

A function that only says yes or no carries no information on *how far* the boundary is. The
boundary is then located by bisection alone: its error is up to half an n-cube, instead of
second order in the cube size. If a continuous signed quantity is available (a distance, a
margin, `1 - ρ` for a spectral radius), return that instead.

### Complex equations

A complex equation is two real equations:

```@example fn
D(λ) = λ^2 + 0.2λ + 1 - 0.5 * exp(-λ)                 # characteristic function, λ = σ + iω
fD(σ, ω) = (z = D(complex(σ, ω)); (real(z), imag(z)))

roots = MDBM.solve!(MDBM.MDBMProblem(fD, (:σ => -2:0.5:1, :ω => 0:0.5:8)), 10; verbosity = 0)
σ, ω = MDBM.getinterpolatedsolution(roots)
sort(collect(zip(round.(σ; digits = 5), round.(ω; digits = 5))); by = last)
```

## Thread safety

When Julia runs with several threads (`julia -t 6`), the new points of every step are
evaluated by a threaded loop. The function must then not write to shared storage:

```julia
const work = zeros(100)                    # shared work array
f_bad(x, y) = (work .= x; sum(work) - y)   # WRONG with threads: the calls overwrite each other

f_good(x, y) = (w = fill(x, 100); sum(w) - y)     # allocate per call, or use task-local storage
```

A data race does not raise an error; it corrupts values at random points, which shows up as
scattered spurious n-cubes. If the function cannot be made thread-safe, start Julia with one
thread or use the batched form (`vectorized`, see [Expensive functions](@ref)), which is called
from one task.

## Exceptions

An exception thrown by the function or a constraint at a point (for example `sin(1/x)` at
`x = 0`: `sin(Inf)` throws a `DomainError`) does not stop `solve!`: the value is stored as
`NaN`, so the n-cubes with that corner are dropped, and `solve!` warns (from `verbosity = 1`, unless `warnings = false`)
with the number of such points, the first point and its error. The catch costs a few ns per
evaluation. Handle the case in your function: return `NaN` (undefined) or the right finite
value there, which also keeps the stack trace of an unexpected error from being hidden:

```julia
safe(x, y) = try model(x, y) catch; NaN end
```

An `InterruptException` (Ctrl-C) and an error of the batched function (`vectorized`) still stop
`solve!`.

## What the method assumes

- A **sign change** of every equation marks the solution. An n-cube is kept if the solution
  of its fitted linear model passes through or close to it. A root without a sign change
  (a double root, `f = x²`) is not found; use `f = x` or a formulation that changes sign.
- A jump or a pole changes sign too and is reported like a root. Check `|f|` at the returned
  points if the function can have poles.
- The initial grid must resolve the solution: two branches inside one initial cell, or a
  closed curve smaller than a cell, may cancel in the corner values. See
  [Troubleshooting and FAQ](@ref).
