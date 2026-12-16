# Number types, units and user-defined parameters

The package separates two kinds of quantities, with different requirements.

| | What the method does with it | Requirement |
|---|---|---|
| **Parameter values** (the axis ticks, the arguments of your function) | interpolates linearly between two ticks | `+`, `-` and multiplication by a real number |
| **Function and constraint values** | compares with zero, fits a hyperplane, solves a small linear system, takes norms | a real floating-point number |

```@setup ty
import MultiDimensionalBisectionMethod as MDBM
```

## The parameters keep the type of the ticks

Refined grid values are computed as `t₁ + α (t₂ − t₁)` from two neighbouring ticks, in the
floating-point type of the ticks. `Float32` ticks therefore give `Float32` arguments at
*every* point, so a type-stable function stays type-stable:

```@example ty
f(x, y) = x^2 + y^2 - 2                       # no Float64 literal: Float32 in, Float32 out
p = MDBM.solve!(MDBM.MDBMProblem(f, (-2f0:1f0:2f0, -2f0:1f0:2f0)), 4; verbosity = 0)
x, y = MDBM.getinterpolatedsolution(p)
eltype(x), eltype(valtype(p.fcache))          # points and stored values
```

Integer and rational ticks are converted to `Float64`.

Because only `+`, `-` and a scalar product are used, a tick may be **anything with these
operations**: a vector (the parameter runs along a polygon), a complex number (a path in the
complex plane), a quantity with a unit, or your own struct.

```@example ty
struct Pose                                    # a user type: position and angle
    x::Float64
    θ::Float64
end
Base.:+(a::Pose, b::Pose) = Pose(a.x + b.x, a.θ + b.θ)
Base.:-(a::Pose, b::Pose) = Pose(a.x - b.x, a.θ - b.θ)
Base.:*(s::Real, a::Pose) = Pose(s * a.x, s * a.θ)

path = MDBM.GridAxis([Pose(-1, 1), Pose(-1, -1), Pose(1.5, -0.5)], :pose)
g(q::Pose, r) = hypot(q.x, q.θ) - r

p = MDBM.solve!(MDBM.MDBMProblem(g, (path, :r => 0.9:0.3:1.8)), 4; ncubetolerance = 0.0, verbosity = 0)
poses, r = MDBM.getinterpolatedsolution(p)
poses[1], r[1]
```

(`ncubetolerance = 0` keeps the points inside their n-cubes, so that nothing is extrapolated
across a corner of the path.) For such an axis the method has no notion of length: a
tolerance (`abstol`) counts one initial cell of that axis as one unit of length.

## The values: which type is stored

Everything your functions return is converted to **one** floating-point type as soon as it is
returned. That type is

- the type returned at the first grid point, if all returned values there share one
  floating-point type (`Float32`, `Float64`, `BigFloat`, `Double64`, …);
- `Float64` otherwise — integers, rationals, mixed types;
- whatever you give as `valuetype = T`.

The fitted models, the points and the error indicators are computed in this type.

| Returned | Stored as | Remark |
|---|---|---|
| `Float64`, `Int`, `Rational`, mixed | `Float64` | precompiled: no extra compile time |
| `Float32` | `Float32` | see the cost below |
| `BigFloat`, `Double64` | the same | works; much slower arithmetic |
| `Measurement` (Measurements.jl) | the same | the points carry the propagated uncertainty |
| `Bool` | `Float64` (±1) | with a warning |
| dual numbers, quantities with a unit | — | error with a clear message: return the plain value |

A function value cannot be a general "thing that can be added and scaled": the method must
decide on which side of zero it is and how far, so it needs an ordered real number.

### What another type costs

Measured for a sphere in three parameters (148 345 evaluations, one thread, Intel i5-10400):

| Stored type | First call in a session | Run time | Memory |
|---|---|---|---|
| `Float64` | 1.3 s | 0.57 s (3.9 µs per evaluation) | 31.6 MiB |
| `Float32` | 6.9 s | 0.46 s (3.1 µs per evaluation) | 24.5 MiB |
| `BigFloat` (9 373 evaluations) | 14 s | 70 µs per evaluation | — |

- The package is precompiled for `Float64`. Any other type is compiled at its first use, a
  one-time cost of a few seconds per session and per problem size.
- `Float32` saves about 20 % of time and memory, not a factor of two: the integer keys of the
  points dominate the storage.
- With `Float32` parameters the refinement is limited by the resolution of the numbers
  themselves: after about 15–18 halvings neighbouring grid values coincide. A tolerance below
  about `1e-6` times the size of the parameter is not meaningful.
- If your function is expensive, its own cost decides; the stored type is then irrelevant
  for speed.

To store `Float64` although the function returns `Float32` (or the reverse):

```@example ty
p64 = MDBM.MDBMProblem(f, (-2f0:1f0:2f0, -2f0:1f0:2f0); valuetype = Float64)
eltype(valtype(p64.fcache))
```

## Units

Ticks with units work for the solver and the reconstruction; the function must return a
plain number:

```julia
using Unitful
h(x, t) = ustrip(u"m", x) - 0.3 * ustrip(u"s", t)^2
p = MDBM.solve!(MDBM.MDBMProblem(h, ((-2:1.0:2)u"m", (0:1.0:3)u"s")), 4)
x, t = MDBM.getinterpolatedsolution(p)        # vectors of lengths and times
R = MDBM.reconstruct(p)                       # points are (length, time) tuples
```

The plot helpers (`mdbmplot`, `linecoordinates`, `cubeoutlines`) and `smooth` need plain
numbers; strip the units before plotting.

Whatever the units, a single number as `abstol` adds distances along different axes. With
parameters of different units give **one tolerance per parameter** — see
[Adaptive refinement](@ref).
