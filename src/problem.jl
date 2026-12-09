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
function firstoutput(g, x0, what::String)
    y = g(x0...)
    hasbool(y) && @warn "$what returns a Bool: `true` is taken as +1 and `false` as -1. The boundary is then found by bisection alone, with an error of half an n-cube; return a continuous signed value where one is available." maxlog = 1
    return noutputs(y)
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
    "interpolated point of the parent cube in the ξ of this cube (NaN: no parent)"
    parent::SVector{N,FT}
    "linear model of the parent cube expressed in the ξ of this cube (NaN: no parent)"
    pfbar::SVector{Nfc,FT}
    pg::SMatrix{N,Nfc,FT,NL}
    "error indicator of the parent cube (NaN: no parent)"
    perr::FT
    "error indicator in physical units"
    err::FT
end
function blankdata(::Val{N}, ::Val{Nfc}, ::Type{FT}) where {N,Nfc,FT}
    nanv = SVector{N,FT}(ntuple(_ -> FT(NaN), Val(N)))
    nanf = SVector{Nfc,FT}(ntuple(_ -> FT(NaN), Val(Nfc)))
    z = zero(SMatrix{N,Nfc,FT,N * Nfc})
    CubeData{N,Nfc,FT,N * Nfc}(zero(SVector{N,FT}), nanf, z, zero(SVector{Nfc,Bool}), nanv, nanf, z, FT(NaN), FT(NaN))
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
struct MDBM_Core{N,Nf,Nc,Nfc,NL,FT,AX}
    axes::AX
    fcache::Dict{PointKey{N},SVector{Nf,FT}}
    ccache::Dict{PointKey{N},SVector{Nc,FT}}
    ncubes::Vector{NCube{N}}
    data::Vector{CubeData{N,Nfc,FT,NL}}
    fitted::Vector{Bool}
    "every cube that has ever been examined (accepted, rejected or split)"
    visited::Set{NCube{N}}
    flevel::SVector{Nf,FT}
    clevel::SVector{Nc,FT}
    log::Vector{StepLog}
    steps::Vector{StepSummary}
end

blankdata(::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}) where {N,Nf,Nc,Nfc,NL,FT} = blankdata(Val(N), Val(Nfc), FT)

"""
    MDBM_Problem(f, axes; constraint = nothing, vectorized = nothing,
                 Nf = nothing, Nc = nothing, contour_level_f = nothing, contour_level_c = nothing)

Problem `f(x...) = 0` subject to `constraint(x...) >= 0` on the grid `axes`.

- `axes`: collection of `GridAxis`, of vectors/ranges, or of pairs `:name => ticks`.
- `f` returns a number or a tuple/`SVector` of numbers; `f = nothing` gives a
  constraint-only problem (the region `c >= 0`). The values are converted to `FT`
  (`Float64`), so `f` may return integers, a different type at different points, or a
  type the compiler cannot infer; a `Vector` works too but allocates. A `Bool` is taken as
  ±1 (with a warning). Where `f` is `NaN` or `Inf` the n-cubes that have such a corner are
  not kept: return `NaN` where the function is not defined. The number of returned values
  must be the same at every point.
- `constraint`: one function returning a number or several numbers, or a tuple of such
  functions `(c1, c2, …)`. The functions of a tuple are evaluated in this order, each
  only in the n-cubes that are not entirely infeasible for the previous ones: put the
  cheap constraints first and the expensive ones last. (A value `NaN` returned by a
  constraint in a tuple is taken as "not evaluated yet" and is computed again.)
- `sidedata = s`: `s(x...)` is evaluated at the corner points of the bracketing n-cubes at
  which every constraint is non-negative, and stored (see [`getsidedata`](@ref)). It
  takes no part in the method; use it for quantities needed only in the feasible region.
- `Nf`, `Nc`: number of equations / constraints. If not given they are found from one
  evaluation at the first grid point.
- `vectorized = fv`: `fv(points::Vector{<:Tuple})` returns the values of `f` at all
  `points`; each stage then makes one call instead of a threaded loop over `f`.

Without `vectorized`, `f` and `constraint` are called from several threads and must be
thread-safe.
"""
struct MDBM_Problem{N,Nf,Nc,Nfc,NL,FT,AX,F,C,V,G,A,S}
    f::F
    "constraint functions in the order of evaluation"
    c::C
    fvec::V
    "components of the constraint vector returned by each constraint function"
    cgroups::NTuple{G,UnitRange{Int}}
    "function of the side data (or `nothing`) and its values at the feasible corner points"
    sidedata::A
    sidecache::Dict{PointKey{N},S}
    core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT,AX}
end
@inline function Base.getproperty(m::MDBM_Problem, s::Symbol)
    (s === :f || s === :c || s === :fvec || s === :cgroups || s === :sidedata || s === :sidecache || s === :core) && return getfield(m, s)
    return getfield(getfield(m, :core), s)
end
Base.propertynames(m::MDBM_Problem) = (fieldnames(MDBM_Problem)..., fieldnames(MDBM_Core)...)

function MDBM_Problem(f, axes; constraint=nothing, vectorized=nothing, sidedata=nothing, Nf=nothing, Nc=nothing,
    contour_level_f=nothing, contour_level_c=nothing, FT::Type=Float64)
    ax = Tuple(toaxis(a, i) for (i, a) in enumerate(axes))
    N = length(ax)
    x0 = map(a -> axisvalue(a, Int64(0)), ax)
    nf = Nf === nothing ? (f === nothing ? 0 : firstoutput(f, x0, "the function")) : Nf
    cs = constraint === nothing ? () : constraint isa Tuple ? constraint : (constraint,)
    sizes = Nc === nothing ? map(c -> firstoutput(c, x0, "a constraint"), cs) : Nc isa Integer ? (length(cs) == 1 ? (Nc,) :
                                                                                 throw(ArgumentError("give Nc as a tuple, one entry per constraint function"))) : Tuple(Nc)
    length(sizes) == length(cs) || throw(ArgumentError("Nc needs one entry per constraint function"))
    stops = cumsum(collect(Int, sizes))
    groups = ntuple(g -> (stops[g]-sizes[g]+1):stops[g], length(cs))
    nc = isempty(stops) ? 0 : stops[end]
    nf + nc > 0 || throw(ArgumentError("neither a function nor a constraint returns a value"))
    core = MDBM_Core(Val(N), Val(nf), Val(nc), FT, ax, contour_level_f, contour_level_c)
    S = sidedata === nothing ? Nothing : Base.promote_op(sidedata, map(typeof, x0)...)
    S = isconcretetype(S) ? S : Any
    return MDBM_Problem(f, cs, vectorized, groups, sidedata, Dict{PointKey{N},S}(), core)
end

function MDBM_Core(::Val{N}, ::Val{nf}, ::Val{nc}, ::Type{FT}, ax, level_f, level_c) where {N,nf,nc,FT}
    nfc = nf + nc
    initial = vec([NCube{N}(ntuple(d -> Int64(I[d] - 1) << MAXLEVEL, N), ntuple(d -> Int8(0), N))
                   for I in CartesianIndices(ntuple(d -> ncells(ax[d]), N))])
    blank = blankdata(Val(N), Val(nfc), FT)
    fl = level_f === nothing ? zero(SVector{nf,FT}) : tosv(Val(nf), FT, level_f)
    cl = level_c === nothing ? zero(SVector{nc,FT}) : tosv(Val(nc), FT, level_c)
    MDBM_Core{N,nf,nc,nfc,N * nfc,FT,typeof(ax)}(ax,
        Dict{PointKey{N},SVector{nf,FT}}(), Dict{PointKey{N},SVector{nc,FT}}(),
        initial, fill(blank, length(initial)), fill(false, length(initial)), Set{NCube{N}}(), fl, cl, StepLog[], StepSummary[])
end

"""
    recreate(mdbm; contour_level_f = nothing, contour_level_c = nothing)

New problem on the initial grid that shares the function-value caches of `mdbm`,
e.g. to compute another contour level without re-evaluating known points.
"""
function recreate(m::MDBM_Problem{N,Nf,Nc,Nfc,NL,FT}; contour_level_f=nothing, contour_level_c=nothing) where {N,Nf,Nc,Nfc,NL,FT}
    fresh = MDBM_Core(Val(N), Val(Nf), Val(Nc), FT, m.axes, contour_level_f, contour_level_c)
    core = typeof(m.core)(m.axes, m.fcache, m.ccache, fresh.ncubes, fresh.data, fresh.fitted,
        fresh.visited, fresh.flevel, fresh.clevel, StepLog[], StepSummary[])
    return MDBM_Problem(m.f, m.c, m.fvec, m.cgroups, m.sidedata, m.sidecache, core)
end

@inline coordinates(m::MDBM_Core, key::PointKey) = map(axisvalue, m.axes, key)

function Base.show(io::IO, m::MDBM_Problem{N,Nf,Nc}) where {N,Nf,Nc}
    println(io, "Multi-Dimensional Bisection Method problem")
    println(io, "  parameters: ", N, ", equations: ", Nf, ", constraints: ", Nc)
    for ax in m.axes
        println(io, "  ", ax)
    end
    print(io, "  bracketing n-cubes: ", length(m.ncubes))
    isempty(m.ncubes) || print(io, " (levels ", minimum(c -> minimum(c.level), m.ncubes), "…", maximum(c -> maximum(c.level), m.ncubes), ")")
    print(io, "\n  evaluations: f ", length(m.fcache), ", c ", length(m.ccache))
end

"""
    axesextend!(mdbm, axis; prepend = [], append = [], initialcubes = true)

Extend the examined range along the parameter `axis` (index or name) by new grid ticks before
and/or after the present ones. Everything computed so far is kept.

With `initialcubes = true` the n-cubes of the new part of the initial grid are added
unevaluated; continue with `solve!`. With `initialcubes = false` nothing is added: use it
to follow the known part of the solution into the new range with `checkneighbour!`.
"""
function axesextend!(m::MDBM_Problem{N}, axis; prepend=(), append=(), initialcubes::Bool=true) where {N}
    core = m.core
    d = axis isa Integer ? Int(axis) : findfirst(a -> a.name == Symbol(axis), core.axes)
    (d !== nothing && 1 <= d <= N) || throw(ArgumentError("no axis $axis"))
    ax = core.axes[d]
    T = eltype(ax.ticks)
    pre = T[x for x in prepend]
    post = T[x for x in append]
    new = vcat(pre, ax.ticks, post)
    if T <: Real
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
        old = collect(core.visited)
        empty!(core.visited)
        for nc in old
            push!(core.visited, NCube{N}(sh(nc.corner), nc.level))
        end
    end
    empty!(ax.ticks)
    append!(ax.ticks, new)
    initialcubes || return m
    blank = blankdata(core)
    newcells = vcat(collect(0:np-1), collect(np+oldcells:ncells(ax)-1))
    ranges = ntuple(k -> k == d ? newcells : collect(0:ncells(core.axes[k])-1), N)
    for I in Iterators.product(ranges...)
        push!(core.ncubes, NCube{N}(ntuple(k -> Int64(I[k]) << MAXLEVEL, N), ntuple(_ -> Int8(0), N)))
        push!(core.data, blank)
        push!(core.fitted, false)
    end
    return m
end
function rekey!(cache::Dict, sh)
    items = collect(cache)
    empty!(cache)
    for (k, v) in items
        cache[sh(k)] = v
    end
    return cache
end
