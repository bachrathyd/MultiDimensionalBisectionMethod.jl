# Integer coordinates on a fixed virtual grid: an initial cell spans UNIT = 2^MAXLEVEL
# integer steps, so MAXLEVEL halvings are possible without renumbering anything and
# without storing the refined axis values.
const MAXLEVEL = 40
const UNIT = Int64(1) << MAXLEVEL
const PointKey{N} = NTuple{N,Int64}

"""
    GridAxis(ticks, name = :x; periodic = false)

One axis of the parameter space with its initial grid `ticks` (at least two values).
Refined grid values are not stored; they are interpolated linearly between the ticks.
The ticks may be numbers of any real type (they keep it: `Float32` ticks give `Float32`
parameter values), or any objects that can be added, subtracted and multiplied by a number —
vectors, complex numbers, quantities with units, user types; the parameter then runs along the
polygon through the ticks. Real ticks must be strictly monotone.

`periodic = true` identifies the last tick with the first one (an angle, a phase): the
neighbour check and the reconstruction continue through the seam.

An axis can also be given to [`MDBMProblem`](@ref) as `:name => ticks` or as a plain vector.

# Examples
```julia
GridAxis(-3:0.5:3, :x)
GridAxis([0.0, 0.1, 0.3, 1.0, 3.0], :gain)                  # not equidistant
GridAxis(range(-π, π; length = 9), :φ; periodic = true)
GridAxis([[0.0, 0.0], [1.0, 0.0], [1.0, 2.0]], :path)       # along a polygon in the plane
```
"""
struct GridAxis{T}
    ticks::Vector{T}
    name::Symbol
    periodic::Bool
    function GridAxis(ticks::AbstractVector, name=:x; periodic::Bool=false)
        length(ticks) >= 2 || throw(ArgumentError("an axis needs at least two ticks"))
        t = eltype(ticks) <: Real ? float.(collect(ticks)) : collect(ticks)
        if eltype(t) <: Real
            all(isfinite, t) || throw(ArgumentError("the ticks of axis $name must be finite"))
            (allunique(t) && (issorted(t) || issorted(t; rev=true))) ||
                throw(ArgumentError("the ticks of axis $name must be strictly increasing (or strictly decreasing)"))
        end
        new{eltype(t)}(t, Symbol(name), periodic)
    end
end
GridAxis(p::Pair; kw...) = GridAxis(p.second, p.first; kw...)
GridAxis(a::GridAxis) = a
toaxis(a::GridAxis, i) = a
toaxis(a::Pair, i) = GridAxis(a)
toaxis(a::AbstractVector, i) = GridAxis(a, Symbol(:x, i))
ncells(ax::GridAxis) = length(ax.ticks) - 1
Base.show(io::IO, ax::GridAxis) = print(io, "GridAxis ", ax.name, ": ", length(ax.ticks), " ticks, ",
    first(ax.ticks), " … ", last(ax.ticks), ax.periodic ? " (periodic)" : "")

# Linear interpolation between two ticks. The weight takes the floating-point type of the ticks, so
# that an axis of Float32 (BigFloat, …) values gives the function arguments of that one type. A tick
# may be anything that can be added, subtracted and multiplied by a real number (vector, struct, …).
@inline tickweight(::T, α::Base.IEEEFloat) where {T<:AbstractFloat} = T(α)
@inline tickweight(::AbstractArray{T}, α::Base.IEEEFloat) where {T<:AbstractFloat} = T(α)
@inline tickweight(_, α) = α
@inline lerp(t1, t2, α) = t1 + tickweight(t1, α) * (t2 - t1)

"Value of the axis at the integer grid coordinate `I` (exact at the initial ticks)."
@inline function axisvalue(ax::GridAxis, I::Int64)
    cell = clamp(I >> MAXLEVEL, 0, ncells(ax) - 1)
    r = I - (cell << MAXLEVEL)
    @inbounds t1 = ax.ticks[cell+1]
    @inbounds t2 = ax.ticks[cell+2]
    r == 0 && return t1
    r == UNIT && return t2
    return lerp(t1, t2, r / UNIT)
end
"Value of the axis at a fractional grid coordinate (linear extrapolation outside the range)."
@inline function axisvalue(ax::GridAxis, u::AbstractFloat)
    cell = clamp(floor(Int64, u / UNIT), 0, ncells(ax) - 1)
    @inbounds t1 = ax.ticks[cell+1]
    @inbounds t2 = ax.ticks[cell+2]
    return lerp(t1, t2, u / UNIT - cell)
end

"""
    NCube{N}

An n-cube of the grid: integer `corner` (lower corner) and refinement `level` per axis.
Its edge along axis `d` spans `2^(MAXLEVEL - level[d])` integer steps.
"""
struct NCube{N}
    corner::NTuple{N,Int64}
    level::NTuple{N,Int8}
end
Base.hash(nc::NCube, h::UInt) = hash(nc.level, hash(nc.corner, h))
Base.:(==)(a::NCube{N}, b::NCube{N}) where {N} = a.corner == b.corner && a.level == b.level
@inline cubesize(nc::NCube{N}) where {N} = ntuple(d -> UNIT >> nc.level[d], Val(N))
"Key of corner `b` (bit `d-1` of `b` set: upper side along axis `d`)."
@inline function cornerkey(nc::NCube{N}, b::Integer) where {N}
    ntuple(d -> nc.corner[d] + (((b >> (d - 1)) & 1) == 1 ? (UNIT >> nc.level[d]) : Int64(0)), Val(N))
end
@inline cornersign(::Val{N}, ::Type{FT}, b::Integer) where {N,FT} =
    SVector{N,FT}(ntuple(d -> ((b >> (d - 1)) & 1) == 1 ? one(FT) : -one(FT), Val(N)))

"Ancestor obtained by coarsening every axis `k` times, or `nothing` above level 0."
@inline function ancestor(nc::NCube{N}, k::Integer) where {N}
    minimum(nc.level) >= k || return nothing
    lev = ntuple(d -> Int8(nc.level[d] - k), Val(N))
    cor = ntuple(d -> (nc.corner[d] >> (MAXLEVEL - lev[d])) << (MAXLEVEL - lev[d]), Val(N))
    return NCube{N}(cor, lev)
end
