# The tree of the splits. `core.splits` stores every n-cube that was split, with the axes that were
# halved (a bit mask) and the axes whose halving created it. The n-cubes that were not split are the
# leaves: they fill the whole grid without overlap, whatever their shapes are. The leaves are the
# current n-cubes and the parts that were examined and rejected (or not examined, see `carve!`).

const SplitTree{N} = Dict{NCube{N},Tuple{UInt16,UInt16}}

@inline hasaxis(mask::UInt16, d::Int) = (mask >> (d - 1)) & 0x1 == 0x1
@inline allaxes(::Val{N}) where {N} = UInt16((1 << N) - 1)

"The child, after halving the axes of `mask`, that contains the grid cell with the lower corner `x`."
@inline function childat(nc::NCube{N}, mask::UInt16, x::NTuple{N,Int64}) where {N}
    lev = ntuple(d -> Int8(nc.level[d] + hasaxis(mask, d)), Val(N))
    return NCube{N}(ntuple(d -> (x[d] >> (MAXLEVEL - lev[d])) << (MAXLEVEL - lev[d]), Val(N)), lev)
end
"The n-cube of which `nc` is a child after halving the axes of `mask`."
@inline parentof(nc::NCube{N}, mask::UInt16) where {N} =
    (lev = ntuple(d -> Int8(nc.level[d] - hasaxis(mask, d)), Val(N));
    NCube{N}(ntuple(d -> (nc.corner[d] >> (MAXLEVEL - lev[d])) << (MAXLEVEL - lev[d]), Val(N)), lev))

@inline rootcube(x::NTuple{N,Int64}) where {N} = NCube{N}(ntuple(d -> (x[d] >> MAXLEVEL) << MAXLEVEL, Val(N)), ntuple(_ -> Int8(0), Val(N)))

"The leaf that contains the grid cell with the lower corner `x`."
@inline function leafat(splits::SplitTree{N}, x::NTuple{N,Int64}) where {N}
    nc = rootcube(x)
    while true
        s = get(splits, nc, nothing)
        s === nothing && return nc
        nc = childat(nc, s[1], x)
    end
end

"Append to `out` the leaves below `nc` that overlap the box `lo ≤ x < hi`."
function leavesin!(out::Vector{NCube{N}}, splits::SplitTree{N}, nc::NCube{N}, lo::NTuple{N,Int64}, hi::NTuple{N,Int64}) where {N}
    s = get(splits, nc, nothing)
    if s === nothing
        push!(out, nc)
        return out
    end
    for b in 0:(1<<N)-1
        b & ~Int(s[1]) == 0 || continue
        lev = ntuple(d -> Int8(nc.level[d] + hasaxis(s[1], d)), Val(N))
        cor = ntuple(d -> nc.corner[d] + (((b >> (d - 1)) & 1) == 1 ? UNIT >> lev[d] : Int64(0)), Val(N))
        all(d -> cor[d] < hi[d] && cor[d] + (UNIT >> lev[d]) > lo[d], 1:N) && leavesin!(out, splits, NCube{N}(cor, lev), lo, hi)
    end
    return out
end

@inline contains(a::NCube{N}, b::NCube{N}) where {N} =
    all(d -> a.level[d] <= b.level[d] && (b.corner[d] >> (MAXLEVEL - a.level[d])) << (MAXLEVEL - a.level[d]) == a.corner[d], 1:N)

"""
Split the rejected leaf `leaf` in the tree until its part `target` is a leaf. The other parts
become leaves that were not examined; the neighbour check examines them if the solution leads there.
"""
function carve!(splits::SplitTree{N}, leaf::NCube{N}, target::NCube{N}, origin::UInt16) where {N}
    while leaf != target
        mask = UInt16(0)
        for d in 1:N
            leaf.level[d] < target.level[d] && (mask |= UInt16(1) << (d - 1))
        end
        splits[leaf] = (mask, origin)
        origin = mask
        leaf = childat(leaf, mask, target.corner)
    end
    return origin
end

"Axes whose halving created the leaf at `nc` (found from the root)."
function originof(splits::SplitTree{N}, nc::NCube{N}) where {N}
    a, origin = rootcube(nc.corner), UInt16(0)
    while a != nc
        s = get(splits, a, nothing)
        s === nothing && return origin
        origin = s[1]
        a = childat(a, origin, nc.corner)
    end
    return origin
end
