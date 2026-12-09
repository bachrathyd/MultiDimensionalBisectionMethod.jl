"""
    connect(mdbm; mode = :signchange)

Edges (pairs of cube indices) between face-neighbouring bracketing cubes.
`mode = :signchange` connects only across faces on which every equation changes sign;
`mode = :touching` connects every pair of face neighbours. A neighbour may be a coarser
cube (adaptive refinement).

This is the classic connection of the points of the n-cubes (one point per n-cube); it needs a
neighbour search and can leave gaps where n-cubes of different size meet. Prefer
[`reconstruct`](@ref), which builds the pieces inside the n-cubes.

# Examples
```julia
x, y = getinterpolatedsolution(problem)
for (i, j) in connect(problem)
    # segment from (x[i], y[i]) to (x[j], y[j])
end
```
"""
connect(m::MDBMProblem; kwargs...) = connect(m.core; kwargs...)
function connect(m::MDBMCore{N}; mode::Symbol=:signchange) where {N}
    mode in (:signchange, :touching) || throw(ArgumentError("unknown connection mode $mode"))
    index = Dict{NCube{N},Int}()
    sizehint!(index, length(m.ncubes))
    for (i, nc) in enumerate(m.ncubes)
        index[nc] = i
    end
    edges = Tuple{Int,Int}[]
    for (i, nc) in enumerate(m.ncubes)
        for d in 1:N, upper in (false, true)
            mode === :signchange && !facesignchange(m, nc, d, upper) && continue
            nb = shifted(m, nc, ntuple(k -> k == d ? (upper ? 1 : -1) : 0, Val(N)))
            nb === nothing && continue
            j = get(index, nb, 0)
            k = 1
            while j == 0
                a = ancestor(nb, k)
                a === nothing && break
                j = get(index, a, 0)
                k += 1
            end
            (j == 0 || j == i) && continue
            push!(edges, minmax(i, j))
        end
    end
    return unique!(sort!(edges))
end

"""
    triangulation(edges)

Triangles (triples of n-cube indices) from the 4-cycles of the edge graph returned by
[`connect`](@ref); each cycle gives two triangles. This is the classic way to draw a surface
from the points of the n-cubes (uniform refinement only); [`reconstruct`](@ref) gives a
watertight surface also for n-cubes of different size.

# Examples
```julia
x, y, z = getinterpolatedsolution(problem)
faces = triangulation(connect(problem))      # indices into x, y, z
```
"""
function triangulation(edges::Vector{Tuple{Int,Int}})
    isempty(edges) && return Tuple{Int,Int,Int}[]
    n = maximum(e -> e[2], edges)
    L = [Int[] for _ in 1:n]
    for (a, b) in edges
        push!(L[a], b)
        push!(L[b], a)
    end
    tri = Tuple{Int,Int,Int}[]
    for i in 1:n, j in L[i]
        i > j || continue
        for k in L[j]
            i > k || continue
            for q in L[k]
                (q != j && j > q) || continue
                if i in L[q]
                    push!(tri, (i, j, k))
                    push!(tri, (k, i, q))
                end
            end
        end
    end
    return tri
end
