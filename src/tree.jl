# The tree of the n-cubes. Its roots are the cells of the initial grid; an n-cube that was split has 2^k children for its
# k halved axes, stored one after the other. The n-cubes without children are the leaves: they fill the whole grid without
# overlap, whatever their shapes are. The leaves are the current n-cubes and the parts that were examined and rejected (or
# not examined, see `carve!`). The nodes do not store the position of their n-cube: it follows from the way through the
# tree. No search in a table is needed: an n-cube knows its node, and the way to the n-cube next to it is short.

"An n-cube of the tree; the numbers refer to positions in `CubeTree`, 0: there is none."
struct Node
    parent::Int32
    "the first child"
    child::Int32
    "what is kept of the n-cube when it is split"
    record::Int32
    "the halved axes (bit mask)"
    axes::UInt16
    "`EXAMINED`: its function values were evaluated and tested; `WAITING`: it is on the list of the neighbour check"
    state::UInt8
end
const EXAMINED, WAITING = 0x01, 0x02
Node(parent) = Node(parent, 0, 0, 0, 0)

"""
What is kept of an n-cube that was split: its point and linear model, from which its children start (`seedof`), and the
ranges of the corner values for the jump test (see `CubeData` for the fields).
"""
struct SplitRecord{N,Nfc,FT,NL}
    p::SVector{N,FT}
    fbar::SVector{Nfc,FT}
    g::SMatrix{N,Nfc,FT,NL}
    err::FT
    rng::SVector{Nfc,FT}
    trng::SVector{Nfc,FT}
    dd::SMatrix{N,Nfc,FT,NL}
end

mutable struct CubeTree{N,Nfc,FT,NL}
    nodes::Vector{Node}
    "nodes of the cells of the initial grid and the number of cells along the axes"
    roots::Vector{Int32}
    cells::NTuple{N,Int}
    records::Vector{SplitRecord{N,Nfc,FT,NL}}
end
CubeTree{N,Nfc,FT,NL}(cells::NTuple{N,Int}) where {N,Nfc,FT,NL} =
    CubeTree{N,Nfc,FT,NL}(fill(Node(0), prod(cells)), collect(Int32, 1:prod(cells)), cells, SplitRecord{N,Nfc,FT,NL}[])
treebytes(t::CubeTree) = sizeof(t.nodes) + sizeof(t.roots) + sizeof(t.records)

@inline hasaxis(mask::UInt16, d::Int) = (mask >> (d - 1)) & 0x1 == 0x1
@inline allaxes(::Val{N}) where {N} = UInt16((1 << N) - 1)

@inline examined(t::CubeTree, n::Integer) = @inbounds t.nodes[n].state & EXAMINED != 0
@inline function setstate!(t::CubeTree, n::Integer, state::UInt8)
    @inbounds v = t.nodes[n]
    @inbounds t.nodes[n] = Node(v.parent, v.child, v.record, v.axes, state)
    return
end
"Axes whose halving created the n-cube of the node `n` (0: initial grid)."
@inline origin(t::CubeTree, n::Integer) = (p = @inbounds t.nodes[n].parent; p == 0 ? UInt16(0) : @inbounds t.nodes[p].axes)

"Halve the axes `mask` of the leaf `n` without a record; returns the node of the first child (see also `splitround!`)."
function split!(t::CubeTree, n::Integer, mask::UInt16)
    c = length(t.nodes) + 1
    v = t.nodes[n]
    t.nodes[n] = Node(v.parent, c, 0, mask, v.state)
    resize!(t.nodes, c - 1 + (1 << count_ones(mask)))
    fill!(@view(t.nodes[c:end]), Node(n))
    return c
end

"The child, after halving the axes of `mask`, that contains the grid cell with the lower corner `x`."
@inline function childat(nc::NCube{N}, mask::UInt16, x::NTuple{N,Int64}) where {N}
    lev = ntuple(d -> Int8(nc.level[d] + hasaxis(mask, d)), Val(N))
    return NCube{N}(ntuple(d -> (x[d] >> (MAXLEVEL - lev[d])) << (MAXLEVEL - lev[d]), Val(N)), lev)
end
"Its number among the children, from 0."
@inline function childnumber(nc::NCube{N}, mask::UInt16, x::NTuple{N,Int64}) where {N}
    k = 0
    for d in 1:N
        hasaxis(mask, d) && (k = 2k + ((x[d] >> (MAXLEVEL - nc.level[d] - 1)) & 1))
    end
    return k
end
"The child with the number `k` (from 0) after halving the axes of `mask`."
@inline function childcube(nc::NCube{N}, mask::UInt16, k::Int) where {N}
    lev = ntuple(d -> Int8(nc.level[d] + hasaxis(mask, d)), Val(N))
    return NCube{N}(ntuple(d -> nc.corner[d] + (hasaxis(mask, d) && (k >> count_ones(mask >> d)) & 1 == 1 ? UNIT >> lev[d] : Int64(0)), Val(N)), lev)
end
"The n-cube of which `nc` is a child after halving the axes of `mask`."
@inline parentof(nc::NCube{N}, mask::UInt16) where {N} =
    (lev = ntuple(d -> Int8(nc.level[d] - hasaxis(mask, d)), Val(N));
    NCube{N}(ntuple(d -> (nc.corner[d] >> (MAXLEVEL - lev[d])) << (MAXLEVEL - lev[d]), Val(N)), lev))

@inline contains(a::NCube{N}, b::NCube{N}) where {N} =
    all(ntuple(d -> a.level[d] <= b.level[d] && (b.corner[d] >> (MAXLEVEL - a.level[d])) << (MAXLEVEL - a.level[d]) == a.corner[d], Val(N)))

"The cell of the initial grid that contains `x`: its node and the n-cube."
@inline function rootat(t::CubeTree{N}, x::NTuple{N,Int64}) where {N}
    c = ntuple(d -> x[d] >> MAXLEVEL, Val(N))
    i = 0
    for d in N:-1:1
        i = i * t.cells[d] + c[d]
    end
    return Int(t.roots[i+1]), NCube{N}(ntuple(d -> c[d] << MAXLEVEL, Val(N)), ntuple(_ -> Int8(0), Val(N)))
end

"The leaf that contains the grid cell with the lower corner `x`: its node and the n-cube."
@inline function leafat(t::CubeTree{N}, x::NTuple{N,Int64}) where {N}
    return leafbelow(t, x, rootat(t, x)...)
end
"The same, for a cell near the n-cube `nc` with the node `n`."
@inline function leafat(t::CubeTree{N}, x::NTuple{N,Int64}, n::Int, nc::NCube{N}) where {N}
    samecell(nc, x) || return leafat(t, x)
    @inbounds while truncated(x, nc.level).corner != nc.corner
        n = Int(t.nodes[n].parent)
        nc = parentof(nc, t.nodes[n].axes)
    end
    return leafbelow(t, x, n, nc)
end
@inline function leafbelow(t::CubeTree{N}, x::NTuple{N,Int64}, n::Int, nc::NCube{N}) where {N}
    @inbounds while t.nodes[n].child != 0
        v = t.nodes[n]
        n = v.child + childnumber(nc, v.axes, x)
        nc = childat(nc, v.axes, x)
    end
    return n, nc
end

# separate functions: a closure over `nc`, which changes in the loops below, would make it type-unstable
@inline samecell(a::NCube, b::NCube) = samecell(a, b.corner)
@inline samecell(a::NCube{N}, x::NTuple{N,Int64}) where {N} = all(ntuple(d -> a.corner[d] >> MAXLEVEL == x[d] >> MAXLEVEL, Val(N)))
@inline coarser(a::NCube{N}, b::NCube{N}, mask::UInt16) where {N} = all(ntuple(d -> !hasaxis(mask, d) || a.level[d] < b.level[d], Val(N)))
"The smallest n-cube of the tree that contains `target` (its node and the n-cube). The search starts at the node `n` of `nc`."
@inline function locate(t::CubeTree{N}, target::NCube{N}, n::Int, nc::NCube{N}) where {N}
    if samecell(nc, target)
        @inbounds while !contains(nc, target)
            n = Int(t.nodes[n].parent)
            nc = parentof(nc, t.nodes[n].axes)
        end
    else
        n, nc = rootat(t, target.corner)
    end
    return descend(t, target, n, nc)
end
"The same from a node `n` whose n-cube `nc` contains `target`."
@inline function descend(t::CubeTree{N}, target::NCube{N}, n::Int, nc::NCube{N}) where {N}
    @inbounds while true
        v = t.nodes[n]
        (v.child != 0 && coarser(nc, target, v.axes)) || return n, nc
        n = v.child + childnumber(nc, v.axes, target.corner)
        nc = childat(nc, v.axes, target.corner)
    end
end
"""
The same for the n-cube `target` next to `nc` along the axis `d` (`upper`: on the upper side). The way up ends where an
n-cube was halved along `d` and `nc` is in the other half: only the levels are needed on this way.
"""
@inline function locateface(t::CubeTree{N}, target::NCube{N}, n::Int, nc::NCube{N}, d::Int, upper::Bool) where {N}
    lev = nc.level
    @inbounds while true
        p = Int(t.nodes[n].parent)
        p == 0 && return descend(t, target, rootat(t, target.corner)...)
        mask = t.nodes[p].axes
        if hasaxis(mask, d) && ((nc.corner[d] >> (MAXLEVEL - lev[d])) & 1 == 1) != upper
            off = 1 << count_ones(mask >> d)
            return descend(t, target, upper ? n + off : n - off, truncated(target.corner, lev))
        end
        lev = coarserlevel(lev, mask)
        n = p
    end
end
@inline truncated(x::NTuple{N,Int64}, lev::NTuple{N,Int8}) where {N} = NCube{N}(ntuple(d -> (x[d] >> (MAXLEVEL - lev[d])) << (MAXLEVEL - lev[d]), Val(N)), lev)
@inline coarserlevel(lev::NTuple{N,Int8}, mask::UInt16) where {N} = ntuple(d -> Int8(lev[d] - hasaxis(mask, d)), Val(N))
@inline locate(t::CubeTree, target::NCube) = locate(t, target, rootat(t, target.corner)...)

"Append to `out` the leaves (node, n-cube) of the node `n` of `nc` that overlap the box `lo ≤ x < hi`."
function leavesin!(out::Vector{Tuple{Int,NCube{N}}}, t::CubeTree{N}, n::Int, nc::NCube{N}, lo::NTuple{N,Int64}, hi::NTuple{N,Int64}) where {N}
    v = t.nodes[n]
    if v.child == 0
        push!(out, (n, nc))
        return out
    end
    lev = ntuple(d -> Int8(nc.level[d] + hasaxis(v.axes, d)), Val(N))
    for b in 0:(1<<N)-1
        b & ~Int(v.axes) == 0 || continue
        cor = ntuple(d -> nc.corner[d] + (((b >> (d - 1)) & 1) == 1 ? UNIT >> lev[d] : Int64(0)), Val(N))
        all(ntuple(d -> cor[d] < hi[d] && cor[d] + (UNIT >> lev[d]) > lo[d], Val(N))) &&
            leavesin!(out, t, v.child + childnumber(nc, v.axes, cor), NCube{N}(cor, lev), lo, hi)
    end
    return out
end

"""
Split the rejected leaf `leaf` with the node `n` until its part `target` is a leaf, and return the node of the part. The
other parts become leaves that were not examined; the neighbour check examines them if the solution leads there.
"""
function carve!(t::CubeTree{N}, n::Int, leaf::NCube{N}, target::NCube{N}) where {N}
    while leaf != target
        mask = UInt16(0)
        for d in 1:N
            leaf.level[d] < target.level[d] && (mask |= UInt16(1) << (d - 1))
        end
        n = split!(t, n, mask) + childnumber(leaf, mask, target.corner)
        leaf = childat(leaf, mask, target.corner)
    end
    return n
end

"""
New cells of the initial grid, `before` and `after` the old ones along the axis `d`. They are not examined yet. The other
nodes keep their numbers.
"""
function extendroots!(t::CubeTree{N}, d::Int, before::Int, after::Int) where {N}
    old = reshape(t.roots, t.cells)
    cells = Base.setindex(t.cells, before + t.cells[d] + after, d)
    roots = zeros(Int32, cells)
    for I in CartesianIndices(roots)
        k = I[d] - before
        if 1 <= k <= t.cells[d]
            roots[I] = old[Base.setindex(Tuple(I), k, d)...]
        else
            push!(t.nodes, Node(0))
            roots[I] = length(t.nodes)
        end
    end
    t.roots, t.cells = vec(roots), cells
    return t
end

"The n-cubes that were examined (accepted, rejected or split)."
function examinedcubes(t::CubeTree{N}) where {N}
    out = NCube{N}[]
    function visit(n, nc)
        v = t.nodes[n]
        examined(t, n) && push!(out, nc)
        v.child == 0 && return
        lev = ntuple(d -> Int8(nc.level[d] + hasaxis(v.axes, d)), Val(N))
        for b in 0:(1<<N)-1
            b & ~Int(v.axes) == 0 || continue
            cor = ntuple(d -> nc.corner[d] + (((b >> (d - 1)) & 1) == 1 ? UNIT >> lev[d] : Int64(0)), Val(N))
            visit(v.child + childnumber(nc, v.axes, cor), NCube{N}(cor, lev))
        end
    end
    for I in CartesianIndices(t.cells)
        visit(rootat(t, ntuple(d -> Int64(I[d] - 1) << MAXLEVEL, Val(N)))...)
    end
    return out
end
