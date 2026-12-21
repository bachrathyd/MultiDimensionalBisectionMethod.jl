# Hash table of the grid points and n-cubes. Compared with a `Dict` the keys and the values are dense arrays in the
# order of insertion, and the index holds four bytes per slot: less memory, no moving of the values when the table
# grows, and one cheap hash per lookup (the lookups of the corner values are a large part of the bookkeeping).

# The coordinates are multiples of large powers of two. The product carries their information into the upper bits, the
# shift brings it back into the lower ones, which select the slot.
@inline mixbits(h::UInt64, x::UInt64) = (y = (h ⊻ x) * 0x9e3779b97f4a7c15; y ⊻ (y >> 32))
@inline gridhash(k::NTuple{N,Int64}, h::UInt64=0x2545f4914f6cdd1d) where {N} = foldl((a, x) -> mixbits(a, x % UInt64), k; init=h)
@inline gridhash(nc::NCube, h::UInt64=0x2545f4914f6cdd1d) =
    mixbits(gridhash(nc.corner, h), foldl((a, l) -> bitrotate(a, 6) ⊻ (l % UInt64), nc.level; init=UInt64(0)))
Base.hash(nc::NCube, h::UInt) = gridhash(nc, h % UInt64) % UInt

"""
    GridTable{K,V}

Dictionary with grid points or n-cubes as keys: `keys` and `vals` in the order of insertion and an open-addressing
index `slots` into them (linear probing, at most half full). Entries can be changed but not deleted one by one.
Reading from several threads at the same time is safe, writing is not.
"""
mutable struct GridTable{K,V} <: AbstractDict{K,V}
    keys::Vector{K}
    vals::Vector{V}
    slots::Vector{Int32}
end
const EMPTYSLOTS = 16
GridTable{K,V}() where {K,V} = GridTable{K,V}(K[], V[], zeros(Int32, EMPTYSLOTS))

Base.length(t::GridTable) = length(t.keys)
Base.iterate(t::GridTable, i::Int=1) = i > length(t.keys) ? nothing : (@inbounds(t.keys[i] => t.vals[i]), i + 1)

"Slot of `k` (or the free slot where it belongs) and its position in the arrays (0: not in the table)."
@inline function findslot(t::GridTable{K}, k::K) where {K}
    slots, tkeys = t.slots, t.keys
    mask = length(slots) - 1
    s = (gridhash(k) % Int) & mask
    @inbounds while true
        i = slots[s+1]
        (i == 0 || tkeys[i] == k) && return s + 1, Int(i)
        s = (s + 1) & mask
    end
end
@inline Base.haskey(t::GridTable{K}, k::K) where {K} = findslot(t, k)[2] != 0
@inline function Base.get(t::GridTable{K}, k::K, default) where {K}
    i = findslot(t, k)[2]
    return i == 0 ? default : @inbounds t.vals[i]
end
@inline function Base.getindex(t::GridTable{K}, k::K) where {K}
    i = findslot(t, k)[2]
    i == 0 && throw(KeyError(k))
    return @inbounds t.vals[i]
end
# keys of another type (e.g. `Int32` coordinates) as in a `Dict`
Base.haskey(t::GridTable{K}, k) where {K} = haskey(t, convert(K, k)::K)
Base.get(t::GridTable{K}, k, default) where {K} = get(t, convert(K, k)::K, default)
Base.getindex(t::GridTable{K}, k) where {K} = getindex(t, convert(K, k)::K)

function Base.setindex!(t::GridTable{K}, v, key) where {K}
    k = convert(K, key)::K
    s, i = findslot(t, k)
    if i != 0
        @inbounds t.vals[i] = v
        return t
    end
    push!(t.keys, k)
    push!(t.vals, v)
    @inbounds t.slots[s] = length(t.keys)
    2 * length(t.keys) > length(t.slots) && reslot!(t, 2 * length(t.slots))
    return t
end
"Position of `k` in the arrays; a new point is added with the value `v`."
@inline function position!(t::GridTable{K}, k::K, v) where {K}
    s, i = findslot(t, k)
    i == 0 || return i
    push!(t.keys, k)
    push!(t.vals, v)
    n = length(t.keys)
    @inbounds t.slots[s] = n
    2n > length(t.slots) && reslot!(t, (length(t.slots) < 2^16 ? 4 : 2) * length(t.slots))
    return n
end
"Remove the entries after the first `n`."
function truncate!(t::GridTable, n::Int)
    resize!(t.keys, n)
    resize!(t.vals, n)
    return reslot!(t, length(t.slots))
end
function reslot!(t::GridTable, n::Int)
    t.slots = slots = zeros(Int32, n)
    mask = n - 1
    @inbounds for (i, k) in enumerate(t.keys)
        s = (gridhash(k) % Int) & mask
        while slots[s+1] != 0
            s = (s + 1) & mask
        end
        slots[s+1] = i
    end
    return t
end
function Base.sizehint!(t::GridTable, n::Integer; kwargs...)
    2n > length(t.slots) && reslot!(t, nextpow(2, 2 * Int(n)))
    return t
end
function Base.empty!(t::GridTable)
    empty!(t.keys)
    empty!(t.vals)
    t.slots = zeros(Int32, EMPTYSLOTS)
    return t
end
tablebytes(t::GridTable) = sizeof(t.keys) + sizeof(t.vals) + sizeof(t.slots)
