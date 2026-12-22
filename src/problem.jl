# Whatever the user's function returns (number, tuple, vector) is stored as an SVector of fixed
# length and element type, so the function need not be type-stable. A Bool counts as ±1 (a
# logical function then has a sign change at the boundary of the region where it is true); a
# complex number is accepted only with a zero imaginary part.
@inline toreal(::Type{FT}, v::Bool) where {FT} = v ? one(FT) : -one(FT)
@inline toreal(::Type{FT}, v::Real) where {FT} = FT(v)
toreal(::Type{FT}, v::Complex) where {FT} = iszero(imag(v)) ? FT(real(v)) :
                                            throw(ArgumentError("the function returned the complex value $v; give the real and the imaginary part as two equations, e.g. `(real(z), imag(z))`"))
toreal(::Type{FT}, v) where {FT} = throw(ArgumentError(outputmessage(v)))
outputmessage(v) = "the function returned a value of type $(typeof(v)); a real number, or a tuple or vector of real numbers, is needed" *
                   ((v === nothing || v === missing) ? " (return NaN where the function is not defined)" : "")

@inline tosv(::Val{0}, ::Type{FT}, y) where {FT} = SVector{0,FT}()
@inline tosv(::Val{0}, ::Type{FT}, y::Tuple{}) where {FT} = SVector{0,FT}()
@inline tosv(::Val{0}, ::Type{FT}, y::StaticVector{0}) where {FT} = SVector{0,FT}()
@inline tosv(::Val{1}, ::Type{FT}, y::Number) where {FT} = SVector{1,FT}(toreal(FT, y))
@inline tosv(::Val{M}, ::Type{FT}, y::NTuple{M,Any}) where {M,FT} = SVector{M,FT}(map(v -> toreal(FT, v), y))
@inline tosv(::Val{M}, ::Type{FT}, y::StaticVector{M}) where {M,FT} = SVector{M,FT}(map(v -> toreal(FT, v), Tuple(y)))
function tosv(::Val{M}, ::Type{FT}, y) where {M,FT}
    n = y isa Number ? 1 : (y isa Tuple || y isa AbstractArray) ? length(y) : throw(ArgumentError(outputmessage(y)))
    n == M || throw(DimensionMismatch("the function returned $n value$(n == 1 ? "" : "s") instead of $M; the number of values must be the same at every point"))
    return SVector{M,FT}(ntuple(i -> toreal(FT, y[i]), Val(M)))
end
noutputs(y) = y === nothing ? 0 : y isa Number ? 1 : (y isa Tuple || y isa AbstractArray) ? length(y) : throw(ArgumentError(outputmessage(y)))
hasbool(y) = y isa Bool || ((y isa Tuple || y isa AbstractArray) && any(v -> v isa Bool, y))
function firstoutput(@nospecialize(g), x0, what::String)
    applicable(g, x0...) || throw(ArgumentError("$what is called with one argument per axis, as `f(" * join(("x$i" for i in eachindex(x0)), ", ") *
                                                 ")` for the $(length(x0)) axes given, and has no method for that. For a function of one vector write `(x...) -> f(collect(x))`."))
    y = g(x0...)
    checkconvertible(y, what)
    hasbool(y) && @warn "$what returns a Bool: `true` is taken as +1 and `false` as -1. The boundary is then found by bisection alone, with an error of half an n-cube; return a continuous signed value where one is available, otherwise use `interpolationorder = 0` (with order 1 the jump test stops refining such a boundary)." maxlog = 1
    return noutputs(y), floattype(y)
end
# A real number type that is not a floating-point number must be convertible to Float64 (integers,
# rationals); a dual number or a number with a unit is not, and the bare MethodError would not say why.
function checkconvertible(y, what)
    for v in (y isa Number ? (y,) : (y isa Tuple || y isa AbstractArray) ? y : ())
        (v isa Number && !(v isa Real) && !(v isa Complex)) && throw(ArgumentError(outputmessage(v) * " (a quantity with a unit: return its plain value)"))
        (v isa AbstractFloat || v isa Bool || v isa Complex || !(v isa Real)) && continue
        applicable(Float64, v) && (try Float64(v); true catch; false end) && continue
        throw(ArgumentError("$what returns a value of type $(typeof(v)), which cannot be converted to a floating-point number; return its plain value"))
    end
end
# Floating-point type of a returned value: `nothing` if it has none (integers, Bool, mixed types, …).
floattype(y::AbstractFloat) = typeof(y)
floattype(y::Union{Tuple,AbstractArray}) = (isempty(y) || !(first(y) isa AbstractFloat)) ? nothing :
                                           all(v -> typeof(v) === typeof(first(y)), y) ? typeof(first(y)) : nothing
floattype(y) = nothing
# Type in which the values are stored: the common floating-point type of everything returned at the
# first grid point, Float64 otherwise.
function storagetype(types)
    isempty(types) && return Float64
    T = first(types)
    (T === nothing || any(S -> S !== T, types)) && return Float64
    return T === Float16 ? Float32 : T
end

"""
    Batched(g)

Marks a function that takes many points at once: `g(points::Vector{<:Tuple})` returns one value (a number or a
tuple) per point, in the order of `points`. It can be given to [`MDBMProblem`](@ref) in place of `f`, of any
constraint function and of the side-data function, also mixed with ordinary functions:

```julia
import MultiDimensionalBisectionMethod as MDBM

f(points) = [x^2 + y^2 - 4 for (x, y) in points]      # replace by one call of the batched code
c(points) = [x - y for (x, y) in points]
problem = MDBM.MDBMProblem(MDBM.Batched(f), (:x => -3:3, :y => -3:3); constraint = MDBM.Batched(c))
MDBM.solve!(problem, 4)
```

Every stage of the method then makes one call per function, with all new points in the order of the grid and without
duplicates, always from the task that called `solve!`. This suits a GPU kernel, a cluster job or a function
written in another language. An error thrown by `g` stops `solve!`; return `NaN` for the points where the function is not
defined. For a single point, `Batched(g)(x...)` calls `g([x])`.
"""
struct Batched{G}
    g::G
end
(b::Batched)(x...) = batchvalues(b.g, [x])[1]
function batchvalues(@nospecialize(g), points::Vector)
    values = g(points)
    length(values) == length(points) || throw(DimensionMismatch("the vectorized function returned $(length(values)) values for $(length(points)) points"))
    return values
end

struct CubeData{N,Nfc,FT,NL}
    "interpolated point in the local coordinate ξ ∈ [-1,1]^N of the cube"
    p::SVector{N,FT}
    "mean of the corner values = value of the fitted linear model at the cube centre"
    fbar::SVector{Nfc,FT}
    "gradients (columns) of the fitted linear models with respect to ξ"
    g::SMatrix{N,Nfc,FT,NL}
    "equations and pinned constraints that determine the point"
    active::SVector{Nfc,Bool}
    "error indicator in physical units"
    err::FT
    "range of each corner value over the corners (NaN: not fitted), for the jump test"
    rng::SVector{Nfc,FT}
    "the same without the most extreme corner (two or more parameters)"
    trng::SVector{Nfc,FT}
    "expected |second difference| of the values along each axis of this n-cube (Inf: not known)"
    dd::SMatrix{N,Nfc,FT,NL}
    "axes that `directions = :auto` halves next (bit mask)"
    axes::UInt16
    "faces on which every equation changes sign and every constraint is feasible somewhere: bit 2(d-1) + upper"
    sides::UInt32
    "its node in the tree of the n-cubes, see tree.jl"
    node::Int32
    "it was created by a split and starts from the model of that n-cube; not if the neighbour check found it"
    inherits::Bool
end
"Data of an n-cube that was not fitted yet."
function blankdata(::Val{N}, ::Val{Nfc}, ::Type{FT}, node::Integer) where {N,Nfc,FT}
    nanf = SVector{Nfc,FT}(ntuple(_ -> FT(NaN), Val(Nfc)))
    z = zero(SMatrix{N,Nfc,FT,N * Nfc})
    CubeData{N,Nfc,FT,N * Nfc}(zero(SVector{N,FT}), nanf, z, zero(SVector{Nfc,Bool}), FT(NaN), nanf, nanf,
        SMatrix{N,Nfc,FT}(ntuple(_ -> FT(Inf), Val(N * Nfc))), UInt16((1 << N) - 1), UInt32(0), Int32(node), true)
end

"Summary of one refinement step of `solve!` (step 0: the initial grid)."
struct StepSummary
    step::Int
    ncubes::Int
    new_f::Int
    new_c::Int
    seconds::Float64
end

struct StepLog
    kind::Symbol
    candidates::Int
    accepted::Int
    new_f::Int
    new_c::Int
    seconds::Float64
end

"""
State of the method that does not depend on the user's functions (grid, caches, cubes).
All the numerical work is done on this type, so it is compiled once per problem size
`(N, Nf, Nc)` and not once per user function.
"""
struct MDBMCore{N,Nf,Nc,Nfc,NL,FT,AX}
    axes::AX
    fcache::GridTable{PointKey{N},SVector{Nf,FT}}
    ccache::GridTable{PointKey{N},SVector{Nc,FT}}
    ncubes::Vector{NCube{N}}
    data::Vector{CubeData{N,Nfc,FT,NL}}
    fitted::Vector{Bool}
    "all n-cubes: the initial grid and the parts of the ones that were split"
    tree::CubeTree{N,Nfc,FT,NL}
    flevel::SVector{Nf,FT}
    clevel::SVector{Nc,FT}
    log::Vector{StepLog}
    steps::Vector{StepSummary}
    "evaluations of `f` or `c` that threw an error (stored as NaN): count, and the first (function, point, exception)"
    failures::Base.RefValue{Int}
    firstfailure::Vector{Any}
    "seconds per call of `f` and of the constraint functions in the last step (`evaluateall`)"
    callcost::Vector{Float64}
end

blankdata(::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, node::Integer) where {N,Nf,Nc,Nfc,NL,FT} = blankdata(Val(N), Val(Nfc), FT, node)

"""
    MDBMProblem(f, axes; constraint = nothing, sidedata = nothing, vectorized = nothing,
                Nf = nothing, Nc = nothing, contour_level_f = nothing, contour_level_c = nothing,
                valuetype = nothing)

The problem `f(x...) = 0` subject to `constraint(x...) >= 0` in the box spanned by `axes`.
Creating the problem evaluates nothing except one point (to find the number of equations);
[`solve!`](@ref) does the work.

# Arguments
- `axes`: one axis per parameter: a tuple or vector of pairs `:name => ticks`, of plain
  vectors or ranges, or of [`GridAxis`](@ref) objects. The ticks are the initial grid; they
  need not be equidistant. Unnamed axes are called `x1, x2, …`: `[-10:10, -4:4]` (integer
  ticks become `Float64`) is the same as `(:x1 => -10.0:10.0, :x2 => -4.0:4.0)`.
- `f`: called as `f(x1, …, xN)`, one argument per axis. It returns a number or a tuple/`SVector` of numbers; `f = nothing` gives a
  constraint-only problem (the region `c >= 0`). The values are converted to one
  floating-point type (see `valuetype`), so `f` may return integers, a different type at different points, or a
  type the compiler cannot infer; a `Vector` works too but allocates. A `Bool` is taken as
  ±1 (with a warning). Where `f` is `NaN` or `Inf` the n-cubes that have such a corner are
  not kept: return `NaN` where the function is not defined. The number of returned values
  must be the same at every point.

# Keywords
- `constraint`: one function returning a number or several numbers, or a tuple of such
  functions `(c1, c2, …)`. The functions of a tuple are evaluated in this order, each
  only in the n-cubes that are not entirely infeasible for the previous ones: put the
  cheap constraints first and the expensive ones last. The keyword may also be written
  `constraints`.
- `sidedata = s`: `s(x...)` is evaluated at the corner points of the bracketing n-cubes at
  which every constraint is non-negative, and stored (see [`getsidedata`](@ref)). It
  takes no part in the method; use it for quantities needed only in the feasible region.
- `valuetype`: the floating-point type in which the function and constraint values, the
  fits and the points are stored. By default it is the type returned at the first grid
  point if that is one floating-point type for all values (`Float32`, `BigFloat`, …), and
  `Float64` otherwise (integers, mixed types, or when `Nf`/`Nc` are given so that no first
  call is made). The parameters keep the type of the axis ticks: `Float32` ticks give
  `Float32` arguments at every point.
- `Nf`, `Nc`: number of equations / constraints. If not given they are found from one
  evaluation at the first grid point.
- `vectorized = fv`: `fv(points::Vector{<:Tuple})` returns the values of `f` at all
  `points`; each stage then makes one call instead of a threaded loop over `f`. The same without a second
  form of `f`, and for the constraints and the side data: [`Batched`](@ref).

- `contour_level_f`, `contour_level_c`: solve `f = level` (and `c >= level`) instead of
  zero; a number, or one value per equation / constraint. Several levels on the same stored
  values: [`solvelevels`](@ref) (or [`recreate`](@ref)).

`f`, the constraints and the side-data function are called from several threads when Julia runs with more than one,
and must be thread-safe (no shared work arrays); batched functions (`vectorized`, `Batched`) are not.

The fields `ncubes` (the bracketing n-cubes) and `fcache`, `ccache` (the stored values) can be
read, e.g. `length(problem.fcache)` is the number of function evaluations.

# Examples
```julia
import MultiDimensionalBisectionMethod as MDBM

# a curve: one equation, two parameters
circle = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (:x => -3:1.0:3, :y => -3:1.0:3))

# a curve in space: two equations, three parameters
curve = MDBM.MDBMProblem((x, y, z) -> (x^2 + y^2 + z^2 - 1, z - 0.3x),
                         (-1.5:0.5:1.5, -1.5:0.5:1.5, -1.5:0.5:1.5))

# part of a curve: cheap constraint first, expensive one second
part = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (:x => -3:1.0:3, :y => -3:1.0:3);
                        constraint = ((x, y) -> x, (x, y) -> y - sin(5x)))

# a region: no equation
region = MDBM.MDBMProblem(nothing, (:x => -2:0.5:2, :y => -2:0.5:2);
                          constraint = (x, y) -> 1 - x^2 - y^2)

MDBM.solve!(circle, 5)
```

See also [`solve!`](@ref), [`GridAxis`](@ref), [`getinterpolatedsolution`](@ref),
[`reconstruct`](@ref).
"""
struct MDBMProblem{N,Nf,Nc,Nfc,NL,FT,AX,F,C,V,G,A,S}
    f::F
    "constraint functions in the order of evaluation"
    c::C
    fvec::V
    "components of the constraint vector returned by each constraint function"
    cgroups::NTuple{G,UnitRange{Int}}
    "function of the side data (or `nothing`) and its values at the feasible corner points"
    sidedata::A
    sidecache::Dict{PointKey{N},S}
    core::MDBMCore{N,Nf,Nc,Nfc,NL,FT,AX}
end
@inline function Base.getproperty(m::MDBMProblem, s::Symbol)
    (s === :f || s === :c || s === :fvec || s === :cgroups || s === :sidedata || s === :sidecache || s === :core) && return getfield(m, s)
    return getfield(getfield(m, :core), s)
end
Base.propertynames(m::MDBMProblem) = (fieldnames(MDBMProblem)..., fieldnames(MDBMCore)...)

# In a function of the user the compiler does not know the type of a problem that was made there: the number of equations
# and constraints follows from the values. It would then infer the whole package for abstract types, about three seconds
# at the first call. The two functions below stop it at the entry points.
"`f`, called without looking into it from the outside."
@inline hidden(f) = Base.inferencebarrier(f)
"`f(m, args...)`; the type of the result is known if that of `m` is (the body of a generated function is made for concrete types only)."
@generated ifconcrete(f, m, args...) = (m; :(f(m, args...)))

"""
The same problem without the types of the user's functions. The steps of the solution work with this one: they are compiled
once per size of the problem (the usual ones when the package is installed) and not again for every new function. Only the
loops over the points (`evaluateall`, `storevalues!`, `sidevalues!`) are compiled for the function that they call.
"""
erased(@nospecialize(m::MDBMProblem)) = erased(m.core, m.cgroups, m.sidecache, m.f, m.c, m.fvec, m.sidedata)
erased(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT,AX}, groups::NTuple{G,UnitRange{Int}}, sidecache::Dict{PointKey{N},S}, @nospecialize(f), @nospecialize(c),
    @nospecialize(fvec), @nospecialize(sidedata)) where {N,Nf,Nc,Nfc,NL,FT,AX,G,S} =
    MDBMProblem{N,Nf,Nc,Nfc,NL,FT,AX,Any,NTuple{G,Any},Any,G,Any,S}(f, c, fvec, groups, sidedata, sidecache, core)

function MDBMProblem(@nospecialize(f), axes; @nospecialize(constraint=nothing), @nospecialize(constraints=nothing),
    @nospecialize(vectorized=nothing), @nospecialize(sidedata=nothing), Nf=nothing, Nc=nothing,
    contour_level_f=nothing, contour_level_c=nothing, valuetype::Union{Nothing,Type}=nothing)
    ax = Tuple(toaxis(a, i) for (i, a) in enumerate(axes))
    N = length(ax)
    x0 = map(a -> axisvalue(a, Int64(0)), ax)
    seen = Any[]                                    # floating-point types returned at the first grid point
    first!(g, what) = ((n, T) = firstoutput(g, x0, what); push!(seen, T); n)
    nf = Nf === nothing ? (f === nothing ? 0 : first!(f, "the function")) : Nf
    (constraint === nothing || constraints === nothing) || throw(ArgumentError("give the constraints either as `constraint = …` or as `constraints = …`, not both"))
    constraint = constraint === nothing ? constraints : constraint
    cs = constraint === nothing ? () : constraint isa Tuple ? constraint : (constraint,)
    sizes = Nc === nothing ? map(c -> first!(c, "a constraint"), cs) : Nc isa Integer ? (length(cs) == 1 ? (Nc,) :
                                                                                 throw(ArgumentError("give Nc as a tuple, one entry per constraint function"))) : Tuple(Nc)
    length(sizes) == length(cs) || throw(ArgumentError("Nc needs one entry per constraint function"))
    stops = cumsum(collect(Int, sizes))
    groups = ntuple(g -> (stops[g]-sizes[g]+1):stops[g], length(cs))
    nc = isempty(stops) ? 0 : stops[end]
    nf + nc > 0 || throw(ArgumentError("neither a function nor a constraint returns a value"))
    nf <= N || throw(ArgumentError("the function returns $nf values for $N parameters: there cannot be more equations than parameters"))
    FT = valuetype === nothing ? storagetype(seen) : valuetype
    (FT isa Type && FT <: AbstractFloat && isconcretetype(FT) && FT !== Float16) ||
        throw(ArgumentError("valuetype = $FT: the values are stored in a floating-point type such as Float64, Float32 or BigFloat (Float16 is too short for the grid)"))
    core = MDBMCore(Val(N), Val(nf), Val(nc), FT, ax, contour_level_f, contour_level_c)
    S = sidedata === nothing ? Nothing : Base.promote_op(sidedata, map(typeof, x0)...)
    S = isconcretetype(S) ? S : Any
    return MDBMProblem(f, cs, vectorized, groups, sidedata, Dict{PointKey{N},S}(), core)
end

function MDBMCore(::Val{N}, ::Val{nf}, ::Val{nc}, ::Type{FT}, ax, level_f, level_c) where {N,nf,nc,FT}
    nfc = nf + nc
    initial = vec([NCube{N}(ntuple(d -> Int64(I[d] - 1) << MAXLEVEL, N), ntuple(d -> Int8(0), N))
                   for I in CartesianIndices(ntuple(d -> ncells(ax[d]), N))])
    fl = level_f === nothing ? zero(SVector{nf,FT}) : tosv(Val(nf), FT, level_f)
    cl = level_c === nothing ? zero(SVector{nc,FT}) : tosv(Val(nc), FT, level_c)
    MDBMCore{N,nf,nc,nfc,N * nfc,FT,typeof(ax)}(ax,
        GridTable{PointKey{N},SVector{nf,FT}}(), GridTable{PointKey{N},SVector{nc,FT}}(),
        initial, [blankdata(Val(N), Val(nfc), FT, i) for i in eachindex(initial)], fill(false, length(initial)),
        CubeTree{N,nfc,FT,N * nfc}(ntuple(d -> ncells(ax[d]), N)), fl, cl, StepLog[], StepSummary[], Ref(0), Any[], fill(Inf, 1 + nc))
end

"""
    recreate(mdbm; contour_level_f = nothing, contour_level_c = nothing)

New problem on the initial grid that shares the function-value caches of `mdbm`,
e.g. to compute another contour level without re-evaluating known points.

# Examples
```julia
p4 = solve!(MDBMProblem((x, y) -> x^2 + y^2, (-3:1.0:3, -3:1.0:3); contour_level_f = 4.0), 4)
p1 = solve!(recreate(p4; contour_level_f = 1.0), 4)     # the stored values are used again
```
"""
function recreate(m::MDBMProblem{N,Nf,Nc,Nfc,NL,FT}; contour_level_f=nothing, contour_level_c=nothing) where {N,Nf,Nc,Nfc,NL,FT}
    fresh = MDBMCore(Val(N), Val(Nf), Val(Nc), FT, m.axes, contour_level_f, contour_level_c)
    core = typeof(m.core)(m.axes, m.fcache, m.ccache, fresh.ncubes, fresh.data, fresh.fitted,
        fresh.tree, fresh.flevel, fresh.clevel, StepLog[], StepSummary[], m.core.failures, m.core.firstfailure, m.core.callcost)
    return MDBMProblem(m.f, m.c, m.fvec, m.cgroups, m.sidedata, m.sidecache, core)
end

@inline coordinates(m::MDBMCore, key::PointKey) = map(axisvalue, m.axes, key)

"Finest level of the n-cubes along each axis (0 without n-cubes)."
finestlevels(core::MDBMCore{N}) where {N} =
    ntuple(d -> isempty(core.ncubes) ? 0 : Int(maximum(c -> c.level[d], core.ncubes)), Val(N))

"Number of points of the brute-force grid that has the finest step of the n-cubes along every axis."
bruteforcepoints(core::MDBMCore) =
    prod(Float64(ncells(ax)) * 2.0^L + !ax.periodic for (ax, L) in zip(core.axes, finestlevels(core)); init=1.0)

function efficiencyline(io::IO, core::MDBMCore, nc::Int)
    bf = bruteforcepoints(core)
    ev = length(core.fcache) + (nc > 0 ? length(core.ccache) : 0)
    pct = 100 * length(core.fcache) / bf
    print(io, "  equivalent brute-force grid: ", fmtcount(bf), " points; f evaluations ", length(core.fcache),
        " = ", round(pct; sigdigits=3), " % of it (", round(bf / max(length(core.fcache), 1); sigdigits=3), "× fewer)")
    nc > 0 && print(io, ", c evaluations ", length(core.ccache))
    return ev
end
fmtcount(x::Float64) = x < 1e7 ? string(round(Int, x)) : string(round(x; sigdigits=3))

function Base.show(io::IO, m::MDBMProblem{N,Nf,Nc}) where {N,Nf,Nc}
    core = m.core
    println(io, "Multi-Dimensional Bisection Method problem")
    println(io, "  parameters: ", N, ", equations: ", Nf, ", constraints: ", Nc)
    for (ax, L) in zip(core.axes, finestlevels(core))
        print(io, "  ", ax)
        if eltype(ax.ticks) <: Real
            h = minimum(abs, diff(ax.ticks)) / 2.0^L
            print(io, "; finest step ", round(h; sigdigits=3), " (level ", L, ")")
        else
            print(io, "; finest level ", L)
        end
        println(io)
    end
    print(io, "  bracketing n-cubes: ", length(m.ncubes))
    isempty(m.ncubes) || print(io, " (levels ", minimum(c -> minimum(c.level), m.ncubes), "…", maximum(c -> maximum(c.level), m.ncubes), ")")
    print(io, "\n  evaluations: f ", length(m.fcache))
    Nc > 0 && print(io, ", c ", length(m.ccache))
    println(io)
    efficiencyline(io, core, Nc)
end

"""
    axesextend!(mdbm, axis; prepend = [], append = [], initialcubes = true)

Extend the examined range along the parameter `axis` (index or name) by new grid ticks before
and/or after the present ones. Everything computed so far is kept.

With `initialcubes = true` the n-cubes of the new part of the initial grid are added
unevaluated; continue with `solve!`. With `initialcubes = false` nothing is added: use it
to follow the known part of the solution into the new range with `checkneighbour!`.
# Examples
```julia
problem = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (:x => 0:0.5:1, :y => 0:0.5:3)), 3)
axesextend!(problem, :x; prepend = -3:0.5:-0.5, append = 1.5:0.5:3)    # the whole range in x
solve!(problem, 3)                                                     # new cells refined, old values kept

axesextend!(problem, :y; prepend = -3:0.5:-0.5, initialcubes = false)  # follow the known curve only
checkneighbour!(problem)
```
"""
function axesextend!(m::MDBMProblem{N}, axis; prepend=(), append=(), initialcubes::Bool=true) where {N}
    core = m.core
    d = axis isa Integer ? Int(axis) : findfirst(a -> a.name == Symbol(axis), core.axes)
    (d !== nothing && 1 <= d <= N) || throw(ArgumentError("no axis $axis"))
    ax = core.axes[d]
    ax.periodic && throw(ArgumentError("axis $(ax.name) is periodic: its range is the whole period and cannot be extended"))
    T = eltype(ax.ticks)
    pre = T[x for x in prepend]
    post = T[x for x in append]
    new = vcat(pre, ax.ticks, post)
    if T <: Real
        all(isfinite, new) || throw(ArgumentError("the new ticks must be finite"))
        (issorted(new) && allunique(new)) || (issorted(new; rev=true) && allunique(new)) ||
            throw(ArgumentError("the extended axis must be strictly monotonic"))
    end
    oldcells = ncells(ax)
    np = length(pre)
    if np > 0
        shift = Int64(np) << MAXLEVEL
        sh(key) = Base.setindex(key, key[d] + shift, d)
        rekey!(core.fcache, sh)
        rekey!(core.ccache, sh)
        rekey!(m.sidecache, sh)
        for i in eachindex(core.ncubes)
            core.ncubes[i] = NCube{N}(sh(core.ncubes[i].corner), core.ncubes[i].level)
        end
    end
    extendroots!(core.tree, d, np, length(post))
    empty!(ax.ticks)
    append!(ax.ticks, new)
    initialcubes || return m
    newcells = vcat(collect(0:np-1), collect(np+oldcells:ncells(ax)-1))
    ranges = ntuple(k -> k == d ? newcells : collect(0:ncells(core.axes[k])-1), N)
    for I in Iterators.product(ranges...)
        n, nc = rootat(core.tree, ntuple(k -> Int64(I[k]) << MAXLEVEL, N))
        push!(core.ncubes, nc)
        push!(core.data, blankdata(core, n))
        push!(core.fitted, false)
    end
    return m
end
function rekey!(cache::AbstractDict, sh)
    items = collect(cache)
    empty!(cache)
    for (k, v) in items
        cache[sh(k)] = v
    end
    return cache
end
