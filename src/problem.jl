# Whatever the user's function returns (number, tuple, vector, nothing) is stored as an
# SVector of fixed length.
@inline tosv(::Val{0}, ::Type{FT}, y) where {FT} = SVector{0,FT}()
@inline tosv(::Val{1}, ::Type{FT}, y::Number) where {FT} = SVector{1,FT}(y)
@inline tosv(::Val{M}, ::Type{FT}, y) where {M,FT} = SVector{M,FT}(y)
noutputs(y) = y === nothing ? 0 : length(y)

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
end

blankdata(::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}) where {N,Nf,Nc,Nfc,NL,FT} = blankdata(Val(N), Val(Nfc), FT)

"""
    MDBM_Problem(f, axes; constraint = nothing, vectorized = nothing,
                 Nf = nothing, Nc = nothing, contour_level_f = nothing, contour_level_c = nothing)

Problem `f(x...) = 0` subject to `constraint(x...) >= 0` on the grid `axes`.

- `axes`: collection of `GridAxis`, of vectors/ranges, or of pairs `:name => ticks`.
- `f` returns a number or a tuple/`SVector` of numbers; `f = nothing` gives a
  constraint-only problem (the region `c >= 0`).
- `Nf`, `Nc`: number of equations / constraints. If not given they are found from one
  evaluation at the first grid point.
- `vectorized = fv`: `fv(points::Vector{<:Tuple})` returns the values of `f` at all
  `points`; each stage then makes one call instead of a threaded loop over `f`.

Without `vectorized`, `f` and `constraint` are called from several threads and must be
thread-safe.
"""
struct MDBM_Problem{N,Nf,Nc,Nfc,NL,FT,AX,F,C,V}
    f::F
    c::C
    fvec::V
    core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT,AX}
end
@inline function Base.getproperty(m::MDBM_Problem, s::Symbol)
    (s === :f || s === :c || s === :fvec || s === :core) && return getfield(m, s)
    return getfield(getfield(m, :core), s)
end
Base.propertynames(m::MDBM_Problem) = (fieldnames(MDBM_Problem)..., fieldnames(MDBM_Core)...)

function MDBM_Problem(f, axes; constraint=nothing, vectorized=nothing, Nf=nothing, Nc=nothing,
    contour_level_f=nothing, contour_level_c=nothing, FT::Type=Float64)
    ax = Tuple(toaxis(a, i) for (i, a) in enumerate(axes))
    N = length(ax)
    x0 = map(a -> axisvalue(a, Int64(0)), ax)
    nf = Nf === nothing ? (f === nothing ? 0 : noutputs(f(x0...))) : Nf
    nc = Nc === nothing ? (constraint === nothing ? 0 : noutputs(constraint(x0...))) : Nc
    nf + nc > 0 || throw(ArgumentError("neither a function nor a constraint returns a value"))
    core = MDBM_Core(Val(N), Val(nf), Val(nc), FT, ax, contour_level_f, contour_level_c)
    return MDBM_Problem(f, constraint, vectorized, core)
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
        initial, fill(blank, length(initial)), fill(false, length(initial)), Set{NCube{N}}(), fl, cl, StepLog[])
end

"""
    recreate(mdbm; contour_level_f = nothing, contour_level_c = nothing)

New problem on the initial grid that shares the function-value caches of `mdbm`,
e.g. to compute another contour level without re-evaluating known points.
"""
function recreate(m::MDBM_Problem{N,Nf,Nc,Nfc,NL,FT}; contour_level_f=nothing, contour_level_c=nothing) where {N,Nf,Nc,Nfc,NL,FT}
    fresh = MDBM_Core(Val(N), Val(Nf), Val(Nc), FT, m.axes, contour_level_f, contour_level_c)
    core = typeof(m.core)(m.axes, m.fcache, m.ccache, fresh.ncubes, fresh.data, fresh.fitted,
        fresh.visited, fresh.flevel, fresh.clevel, StepLog[])
    return MDBM_Problem(m.f, m.c, m.fvec, core)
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
