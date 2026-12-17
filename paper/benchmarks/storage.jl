# Storage of the evaluated points and neighbour queries: hash map, sorted vector, 2^N-tree.
#
# The package uses hash maps (Dict / Set keyed by integer grid coordinates). This script measures
# the alternatives on the real point sets and access patterns of MDBM runs:
#   A. point store  key -> value:   build in the batches of the refinement steps, then look up
#      every corner of every final n-cube (2^N lookups per n-cube);
#   B. neighbour query on a mesh of mixed cube sizes: for every n-cube and every face, find the
#      n-cube on the other side (same size or coarser).
# Run: julia --project=. -t 1 paper/benchmarks/storage.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf
const UNIT, MAXLEVEL = MDBM.UNIT, MDBM.MAXLEVEL

# ---------------------------------------------------------------- A. point stores
abstract type Store end

struct HashStore{N} <: Store            # what the package does
    d::Dict{NTuple{N,Int64},Float64}
end
HashStore{N}() where {N} = HashStore{N}(Dict{NTuple{N,Int64},Float64}())
insertbatch!(s::HashStore, ks, vs) = (sizehint!(s.d, length(s.d) + length(ks)); for i in eachindex(ks); s.d[ks[i]] = vs[i]; end)
@inline lookup(s::HashStore, k) = s.d[k]

struct LinearHashStore{N} <: Store      # hash map keyed by one integer (linear index of the finest grid)
    d::Dict{Int64,Float64}
    stride::NTuple{N,Int64}
    shift::Int
end
@inline lin(s::LinearHashStore{N}, k) where {N} = sum(ntuple(d -> (k[d] >> s.shift) * s.stride[d], Val(N)))
insertbatch!(s::LinearHashStore, ks, vs) = (sizehint!(s.d, length(s.d) + length(ks)); for i in eachindex(ks); s.d[lin(s, ks[i])] = vs[i]; end)
@inline lookup(s::LinearHashStore, k) = s.d[lin(s, k)]

mutable struct SortedStore{N} <: Store  # sorted key vector + binary search (MDBM.jl up to v0.1)
    keys::Vector{NTuple{N,Int64}}
    vals::Vector{Float64}
end
SortedStore{N}() where {N} = SortedStore{N}(NTuple{N,Int64}[], Float64[])
function insertbatch!(s::SortedStore{N}, ks, vs) where {N}      # ks sorted: one merge per batch
    n, m = length(s.keys), length(ks)
    K = Vector{NTuple{N,Int64}}(undef, n + m); V = Vector{Float64}(undef, n + m)
    i = j = k = 1
    @inbounds while i <= n && j <= m
        if s.keys[i] < ks[j]
            K[k] = s.keys[i]; V[k] = s.vals[i]; i += 1
        else
            K[k] = ks[j]; V[k] = vs[j]; j += 1
        end
        k += 1
    end
    @inbounds while i <= n; K[k] = s.keys[i]; V[k] = s.vals[i]; i += 1; k += 1; end
    @inbounds while j <= m; K[k] = ks[j]; V[k] = vs[j]; j += 1; k += 1; end
    s.keys = K; s.vals = V
    return
end
@inline lookup(s::SortedStore, k) = @inbounds s.vals[searchsortedfirst(s.keys, k)]

struct TreeStore{N,C} <: Store          # 2^N-tree over the bits of the coordinates (quadtree, octree, …)
    child::Vector{NTuple{C,Int32}}      # node -> children (0: none); at the last level: index of the value
    vals::Vector{Float64}
    depth::Int
    shift::Int
end
TreeStore{N}(depth, shift) where {N} = TreeStore{N,1 << N}([ntuple(_ -> Int32(0), 1 << N)], Float64[], depth, shift)
@inline function childindex(k::NTuple{N,Int64}, bit::Int, shift::Int) where {N}
    c = 0
    for d in 1:N
        c |= Int(((k[d] >> shift) >> bit) & 1) << (d - 1)
    end
    return c + 1
end
function insertbatch!(s::TreeStore{N,C}, ks, vs) where {N,C}
    for i in eachindex(ks)
        node = 1
        for bit in s.depth-1:-1:1
            c = childindex(ks[i], bit, s.shift)
            nxt = s.child[node][c]
            if nxt == 0
                push!(s.child, ntuple(_ -> Int32(0), C))
                nxt = Int32(length(s.child))
                s.child[node] = Base.setindex(s.child[node], nxt, c)
            end
            node = nxt
        end
        c = childindex(ks[i], 0, s.shift)
        push!(s.vals, vs[i])
        s.child[node] = Base.setindex(s.child[node], Int32(length(s.vals)), c)
    end
end
@inline function lookup(s::TreeStore, k)
    node = 1
    @inbounds for bit in s.depth-1:-1:1
        node = s.child[node][childindex(k, bit, s.shift)]
    end
    return @inbounds s.vals[s.child[node][childindex(k, 0, s.shift)]]
end

best(f, n=3) = minimum(@elapsed(f()) for _ in 1:n)

function pointstores(io, name, m, steps)
    N = length(m.axes)
    keys = sort!(collect(Base.keys(m.fcache)))
    shift = MAXLEVEL - steps                                         # finest grid: one integer step per finest cell
    level(k) = minimum(d -> min(trailing_zeros(k[d] >> shift), steps), 1:N)   # refinement step that introduced the point
    batches = [sort!([k for k in keys if steps - level(k) == r]) for r in 0:steps]
    vals = [fill(1.0, length(b)) for b in batches]
    queries = [MDBM.cornerkey(nc, b) for nc in m.ncubes for b in 0:(1<<N)-1]
    maxc = maximum(k -> maximum(k) >> shift, keys) + 1
    depth = max(1, ceil(Int, log2(maxc + 1)))
    stride = ntuple(d -> Int64(maxc + 1)^(d - 1), N)
    makers = (("hash map (tuple key)", () -> HashStore{N}()), ("hash map (linear index)", () -> LinearHashStore{N}(Dict{Int64,Float64}(), stride, shift)),
        ("sorted vector", () -> SortedStore{N}()), ("2^N-tree", () -> TreeStore{N}(depth, shift)))
    for (sname, make) in makers
        s = make(); foreach(i -> insertbatch!(s, batches[i], vals[i]), eachindex(batches))            # compile
        tb = best(() -> (s2 = make(); foreach(i -> insertbatch!(s2, batches[i], vals[i]), eachindex(batches))))
        tl = best(() -> (acc = 0.0; for q in queries; acc += lookup(s, q); end; acc))
        mem = Base.summarysize(s) / 2^20
        line = @sprintf("points;%s;%d;%d;%d;%s;%.1f;%.1f;%.1f", name, N, length(keys), length(queries), sname, 1e9 * tb / length(keys), 1e9 * tl / length(queries), mem)
        println(io, line); println(line)
    end
end

# ---------------------------------------------------------------- B. neighbour queries on mixed cube sizes
# hash: Dict cube -> index, coarser neighbours through the ancestors (what the package does)
function neighbours_hash(cubes::Vector{MDBM.NCube{N}}, core) where {N}
    index = Dict{MDBM.NCube{N},Int}(nc => i for (i, nc) in enumerate(cubes))
    return () -> begin
        found = 0
        for nc in cubes, d in 1:N, up in (false, true)
            nb = MDBM.shifted(core, nc, ntuple(k -> k == d ? (up ? 1 : -1) : 0, Val(N)))
            nb === nothing && continue
            j = get(index, nb, 0); k = 1
            while j == 0
                a = MDBM.ancestor(nb, k); a === nothing && break
                j = get(index, a, 0); k += 1
            end
            found += j != 0
        end
        found
    end
end
# sorted vector of cubes, binary search at every level
function neighbours_sorted(cubes::Vector{MDBM.NCube{N}}, core) where {N}
    key(nc) = (nc.corner, nc.level)
    sorted = sort(cubes; by=key)
    ks = key.(sorted)
    find(nc) = (i = searchsortedfirst(ks, key(nc)); i <= length(ks) && ks[i] == key(nc) ? i : 0)
    return () -> begin
        found = 0
        for nc in cubes, d in 1:N, up in (false, true)
            nb = MDBM.shifted(core, nc, ntuple(k -> k == d ? (up ? 1 : -1) : 0, Val(N)))
            nb === nothing && continue
            j = find(nb); k = 1
            while j == 0
                a = MDBM.ancestor(nb, k); a === nothing && break
                j = find(a); k += 1
            end
            found += j != 0
        end
        found
    end
end
# 2^N-tree of the cubes: descend from the root towards the neighbour's position until a leaf cube is met
function neighbours_tree(cubes::Vector{MDBM.NCube{N}}, core) where {N}
    C = 1 << N
    child = [ntuple(_ -> Int32(0), C)]; leaf = Int32[0]              # leaf[node] = index of the cube that is this node
    roots = Dict{NTuple{N,Int64},Int32}()                             # one tree per initial cell
    function nodeof!(nc, create)
        r = ntuple(d -> nc.corner[d] >> MAXLEVEL, Val(N))
        node = get(roots, r, Int32(0))
        if node == 0
            create || return Int32(0)
            push!(child, ntuple(_ -> Int32(0), C)); push!(leaf, 0); node = Int32(length(child)); roots[r] = node
        end
        for l in 1:Int(maximum(nc.level))
            c = 1
            for d in 1:N
                c += Int((nc.corner[d] >> (MAXLEVEL - l)) & 1) << (d - 1)
            end
            nxt = child[node][c]
            if nxt == 0
                create || return node                                 # deepest existing node on the way
                push!(child, ntuple(_ -> Int32(0), C)); push!(leaf, 0); nxt = Int32(length(child))
                child[node] = Base.setindex(child[node], nxt, c)
            end
            leaf[nxt] != 0 && !create && return nxt
            node = nxt
        end
        return node
    end
    for (i, nc) in enumerate(cubes)
        leaf[nodeof!(nc, true)] = i
    end
    return () -> begin
        found = 0
        for nc in cubes, d in 1:N, up in (false, true)
            nb = MDBM.shifted(core, nc, ntuple(k -> k == d ? (up ? 1 : -1) : 0, Val(N)))
            nb === nothing && continue
            node = nodeof!(nb, false)
            found += node != 0 && leaf[node] != 0
        end
        found
    end
end

function neighbourqueries(io, name, m)
    cubes = m.ncubes; N = length(m.axes)
    nq = 2N * length(cubes)
    for (sname, make) in (("hash map + ancestors", neighbours_hash), ("sorted vector + binary search", neighbours_sorted), ("2^N-tree descent", neighbours_tree))
        tbuild = best(() -> make(cubes, m.core))
        q = make(cubes, m.core); nfound = q()
        tq = best(q)
        line = @sprintf("neighbours;%s;%d;%d;%d;%s;%.1f;%.1f;%d", name, N, length(cubes), nq, sname, 1e9 * tbuild / length(cubes), 1e9 * tq / nq, nfound)
        println(io, line); println(line)
    end
end

nsphere(x...) = norm(x) - 1.0
needle(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0
bump(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
ax(n, s=1.0) = [-2.0:s:2.0 for _ in 1:n]
open(joinpath(@__DIR__, "results", "storage.csv"), "w") do io
    println(io, "kind;case;N;items;queries;structure;build_ns_per_item;query_ns;memory_MiB_or_found")
    for (name, n, steps) in (("circle 2D, 12 steps", 2, 12), ("sphere 3D, 6 steps", 3, 6), ("3-sphere 4D, 3 steps", 4, 3))
        m = MDBM.solve!(MDBM.MDBMProblem(nsphere, ax(n)), steps; verbosity=0, jumpcheck=0, neighbourcheck=:never)
        pointstores(io, name, m, steps)
    end
    for (name, f, axes, tol) in (("peak curve 2D, adaptive 1e-6", bump, ax(2, 0.5), 1e-6), ("needle 3D, adaptive 1e-3", needle, ax(3, 0.5), 1e-3))
        m = MDBM.solve!(MDBM.MDBMProblem(f, axes), 80; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=tol, selection=:count)
        neighbourqueries(io, name, m)
    end
end
