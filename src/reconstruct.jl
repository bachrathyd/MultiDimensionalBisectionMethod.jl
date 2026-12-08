# Simplicial reconstruction of the solution set inside the n-cubes.
#
# The solution of Nf equations has dimension d = N - Nf. In a k-dimensional face of an n-cube
# (k = Nf … N) the linear fit of the corner values of that face gives:
#   k = Nf : one point (the root of the fitted system in the face), kept if it lies in the face;
#   k > Nf : one representative point, defined only if a sub-face has a point.
# Every chain  n-cube ⊃ (N-1)-face ⊃ … ⊃ Nf-face  of faces with a point is a simplex with d + 1
# vertices. A face is shared by neighbouring n-cubes of the same size and is computed once, so the
# simplices of neighbouring n-cubes join without gaps and no neighbour search is needed.

struct Face{N}
    corner::NTuple{N,Int64}
    "refinement level along the free axes; 0 along the fixed axes, so that the key is unique"
    level::NTuple{N,Int8}
    "bit d-1 set: axis d is free"
    free::UInt16
end
@inline isfree(F::Face, d::Int) = (F.free >> (d - 1)) & 0x1 == 0x1
@inline facedim(F::Face) = count_ones(F.free)
@inline cubeface(nc::NCube{N}) where {N} = Face{N}(nc.corner, nc.level, UInt16((1 << N) - 1))
@inline function facet(F::Face{N}, d::Int, upper::Bool) where {N}
    cor = upper ? Base.setindex(F.corner, F.corner[d] + (UNIT >> F.level[d]), d) : F.corner
    return Face{N}(cor, Base.setindex(F.level, Int8(0), d), F.free & ~(UInt16(1) << (d - 1)))
end
"Child `b` of a face: the half-size face at the corner selected by the bits of `b` (free axes only)."
@inline function childface(F::Face{N}, b::Int) where {N}
    cor = ntuple(d -> F.corner[d] + (isfree(F, d) && ((b >> (d - 1)) & 1) == 1 ? (UNIT >> (F.level[d] + 1)) : Int64(0)), Val(N))
    lev = ntuple(d -> isfree(F, d) ? Int8(F.level[d] + 1) : Int8(0), Val(N))
    return Face{N}(cor, lev, F.free)
end
@inline facecorner(F::Face{N}, b::Int) where {N} =
    ntuple(d -> F.corner[d] + (((b >> (d - 1)) & 1) == 1 ? (UNIT >> F.level[d]) : Int64(0)), Val(N))

# An exact zero at a grid node is replaced by a tiny positive value (the same for every face that
# contains the node). The interpolants stay continuous, and a root that would lie exactly on the
# common boundary of several faces moves into exactly one of them.
@inline nodevalue(core::MDBM_Core, key, tiny::SVector) = (v = fvalue(core, key); ifelse.(v .== 0, oftype(v, tiny), v))

"Linear fit of the equations on the corners of the face and its solution point closest to the face centre (ξ = 0 along the fixed axes)."
function facefit(core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, F::Face{N}, tiny::SVector{Nf,FT}=zero(SVector{Nf,FT})) where {N,Nf,Nc,Nfc,NL,FT}
    Nf == 0 && return true, zero(SVector{N,FT})
    fbar = zero(SVector{Nf,FT})
    G = zero(SMatrix{N,Nf,FT})
    n = 0
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        v = nodevalue(core, facecorner(F, b), tiny)
        sgn = SVector{N,FT}(ntuple(d -> isfree(F, d) ? (((b >> (d - 1)) & 1) == 1 ? one(FT) : -one(FT)) : zero(FT), Val(N)))
        fbar += v
        G += sgn * v'
        n += 1
    end
    ok, ξ, _, _ = minnormpoint(G / n, fbar / n, SVector{Nf,Bool}(ntuple(_ -> true, Val(Nf))))
    return ok, ξ
end
@inline insideface(ξ) = all(x -> abs(x) <= 1 + 1e-9, ξ)

"Value and gradients (columns) of the multilinear interpolant of the corner values of the face at ξ."
function multilinear(core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, F::Face{N}, ξ::SVector{N,FT}, tiny::SVector{Nf,FT}) where {N,Nf,Nc,Nfc,NL,FT}
    r = zero(SVector{Nf,FT})
    J = zero(SMatrix{N,Nf,FT})
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        v = nodevalue(core, facecorner(F, b), tiny)
        t = SVector{N,FT}(ntuple(d -> isfree(F, d) ? (1 + (((b >> (d - 1)) & 1) == 1 ? ξ[d] : -ξ[d])) / 2 : one(FT), Val(N)))
        g = SVector{N,FT}(ntuple(Val(N)) do j
            isfree(F, j) || return zero(FT)
            w = (((b >> (j - 1)) & 1) == 1 ? one(FT) : -one(FT)) / 2
            for d in 1:N
                d == j || (w *= t[d])
            end
            w
        end)
        r += prod(t) * v
        J += g * v'
    end
    return r, J
end

"""
Point of a face of the lowest dimension (`Nf` free axes, `Nf` equations).

- `Nf = 1` (an edge): linear root if the two end values have different signs, zero counting as
  positive, so that a grid node lying exactly on the solution gives a consistent topology.
- `Nf > 1`: root of the multilinear interpolant of the corner values (Newton iteration from the
  root of the linear fit). The interpolant is continuous across neighbouring faces, so a root
  cannot be lost between two faces as it can with independent linear fits.
"""
function leafpoint(core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, F::Face{N}, tiny::SVector{Nf,FT}) where {N,Nf,Nc,Nfc,NL,FT}
    Nf == 0 && return true, zero(SVector{N,FT})
    if Nf == 1
        d = trailing_zeros(F.free) + 1
        a = fvalue(core, F.corner)[1]
        b = fvalue(core, facecorner(F, 1 << (d - 1)))[1]
        (a < 0) == (b < 0) && return false, zero(SVector{N,FT})
        return true, setindex(zero(SVector{N,FT}), clamp(2 * a / (a - b) - 1, -one(FT), one(FT)), d)
    end
    ok, ξ = facefit(core, F, tiny)
    ok || return false, ξ
    all1 = SVector{Nf,Bool}(ntuple(_ -> true, Val(Nf)))
    for _ in 1:12
        r, J = multilinear(core, F, ξ, tiny)
        ok, step, _, _ = minnormpoint(J, r, all1)
        ok || return false, ξ
        ξ += step
        maximum(abs, ξ) > 3 && return false, ξ
        maximum(abs, step) < 1e-13 && break
    end
    return all(x -> abs(x) <= 1 + 1e-13, ξ), ξ
end

struct ReconstructionBuilder{N,D1,Nf}
    tiny::SVector{Nf,Float64}
    cache::Dict{Face{N},Int}                  # face -> vertex index (0: no point)
    u::Vector{SVector{N,Float64}}             # vertices in grid coordinates
    vdim::Vector{Int8}                        # dimension of the face a vertex belongs to
    simplices::Vector{NTuple{D1,Int}}
    cube::Vector{Int}
end

function newvertex!(B::ReconstructionBuilder{N}, F::Face{N}, ξ) where {N}
    u = SVector{N,Float64}(ntuple(d -> F.corner[d] + (isfree(F, d) ? (1 + ξ[d]) / 2 * (UNIT >> F.level[d]) : 0.0), Val(N)))
    return newvertex!(B, F, u, nothing)
end
function newvertex!(B::ReconstructionBuilder{N}, F::Face{N}, u::SVector{N,Float64}, ::Nothing) where {N}
    push!(B.u, u)
    push!(B.vdim, Int8(facedim(F)))
    return length(B.u)
end

function cornersknown(core::MDBM_Core{N}, F::Face{N}) where {N}
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        haskey(core.fcache, facecorner(F, b)) || return false
    end
    return true
end
function isrefined(B::ReconstructionBuilder{N}, F::Face{N}) where {N}
    any(d -> isfree(F, d) && F.level[d] >= MAXLEVEL - 1, 1:N) && return false
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        haskey(B.cache, childface(F, b)) && return true
    end
    return false
end

"""
Points of a face of the lowest dimension (`Nf`). If finer n-cubes have already put points on
the halves of this face, those are used, so that a coarse n-cube ends in the points of its
finer neighbours.
"""
function leaf!(out::Vector{Int}, B::ReconstructionBuilder{N}, core::MDBM_Core{N,Nf}, F::Face{N}) where {N,Nf}
    if Nf > 0 && isrefined(B, F)
        fixed = ~Int(F.free)
        okc, ξc = leafpoint(core, F, B.tiny)
        for b in 0:(1<<N)-1
            (b & fixed) == 0 || continue
            c = childface(F, b)
            if haskey(B.cache, c) || cornersknown(core, c)
                leaf!(out, B, core, c)
            elseif okc && all(d -> !isfree(F, d) || (ξc[d] >= 0) == (((b >> (d - 1)) & 1) == 1), 1:N)
                # this part of the face has no finer data: the root of the coarse face, if it lies here
                v = newvertex!(B, F, ξc)
                B.cache[c] = v
                push!(out, v)
            else
                B.cache[c] = 0
            end
        end
        return out
    end
    v = get(B.cache, F, -1)
    if v == -1
        ok, ξ = leafpoint(core, F, B.tiny)
        v = ok ? newvertex!(B, F, ξ) : 0
        B.cache[F] = v
    end
    v > 0 && push!(out, v)
    return out
end

"""
Sum and number of the points that represent the facet `G` of a face: its own point, or, if
finer n-cubes have subdivided it, the points of its registered parts.
"""
function facetpoints!(B::ReconstructionBuilder{N}, core::MDBM_Core{N,Nf}, G::Face{N}, tmp::Vector{Int}) where {N,Nf}
    acc = zero(SVector{N,Float64})
    n = 0
    if facedim(G) == Nf
        empty!(tmp)
        leaf!(tmp, B, core, G)
        for w in tmp
            acc += B.u[w]
            n += 1
        end
    elseif isrefined(B, G)
        fixed = ~Int(G.free)
        for b in 0:(1<<N)-1
            (b & fixed) == 0 || continue
            c = childface(G, b)
            haskey(B.cache, c) || continue
            a, m = facetpoints!(B, core, c, tmp)
            acc += a
            n += m
        end
    else
        w = vertexof!(B, core, G, tmp)
        if w > 0
            acc += B.u[w]
            n += 1
        end
    end
    return acc, n
end

"Representative point of a face of dimension > Nf: the fitted point if it lies in the face, else the mean of the points of its facets."
function vertexof!(B::ReconstructionBuilder{N}, core::MDBM_Core{N,Nf}, F::Face{N}, tmp::Vector{Int}) where {N,Nf}
    v = get(B.cache, F, -1)
    v != -1 && return v
    acc = zero(SVector{N,Float64})
    n = 0
    for d in 1:N
        isfree(F, d) || continue
        for upper in (false, true)
            a, m = facetpoints!(B, core, facet(F, d, upper), tmp)
            acc += a
            n += m
        end
    end
    if n == 0
        v = 0
    else
        ok, ξ = facefit(core, F)
        v = ok && insideface(ξ) ? newvertex!(B, F, ξ) : newvertex!(B, F, acc / n, nothing)
    end
    B.cache[F] = v
    return v
end

function chains!(B::ReconstructionBuilder{N,D1}, core::MDBM_Core{N,Nf}, F::Face{N}, buf::MVector{D1,Int}, depth::Int,
    icube::Int, tmp::Vector{Int}, tmp2::Vector{Int}) where {N,Nf,D1}
    if facedim(F) == Nf
        empty!(tmp2)
        leaf!(tmp2, B, core, F)
        for w in tmp2
            buf[depth] = w
            push!(B.simplices, Tuple(buf))
            push!(B.cube, icube)
        end
        return
    end
    v = vertexof!(B, core, F, tmp)
    v == 0 && return
    buf[depth] = v
    for d in 1:N
        isfree(F, d) || continue
        descend!(B, core, facet(F, d, false), buf, depth + 1, icube, tmp, tmp2)
        descend!(B, core, facet(F, d, true), buf, depth + 1, icube, tmp, tmp2)
    end
    return
end

# A facet that finer n-cubes have subdivided is replaced by its registered parts, so that the
# coarse n-cube joins the simplices of its finer neighbours on that facet.
function descend!(B::ReconstructionBuilder{N,D1}, core::MDBM_Core{N,Nf}, G::Face{N}, buf::MVector{D1,Int}, depth::Int,
    icube::Int, tmp::Vector{Int}, tmp2::Vector{Int}) where {N,Nf,D1}
    if facedim(G) > Nf && isrefined(B, G)
        fixed = ~Int(G.free)
        for b in 0:(1<<N)-1
            (b & fixed) == 0 || continue
            c = childface(G, b)
            haskey(B.cache, c) && descend!(B, core, c, buf, depth, icube, tmp, tmp2)
        end
    else
        chains!(B, core, G, buf, depth, icube, tmp, tmp2)
    end
    return
end

"""
    Reconstruction

Result of [`reconstruct`](@ref): `points` (physical coordinates), `facedim[i]` (dimension of
the face on which point `i` lies: `N` for the point of an n-cube), `simplices` (tuples of
`N - Nf + 1` point indices: segments for a curve, triangles for a surface, …) and
`cube[j]` (index of the n-cube of simplex `j`).
"""
struct Reconstruction{D1,PT}
    points::Vector{PT}
    facedim::Vector{Int8}
    simplices::Vector{NTuple{D1,Int}}
    cube::Vector{Int}
end
Base.show(io::IO, R::Reconstruction{D1}) where {D1} =
    print(io, "Reconstruction: ", length(R.points), " points, ", length(R.simplices), " simplices of dimension ", D1 - 1)

"""
    reconstruct(mdbm) -> Reconstruction

Simplicial approximation of the solution set of the equations built inside the bracketing
n-cubes from the function values already computed (no new evaluation, no neighbour search).
Constraints are not used: the simplices of an n-cube that is cut by a constraint boundary
are not clipped. For a constraint-only problem the result is a mesh of the bracketing n-cubes.
"""
reconstruct(m::MDBM_Problem) = reconstruct(m.core)
function reconstruct(core::MDBM_Core{N,Nf}) where {N,Nf}
    return _reconstruct(core, Val(N - Nf + 1))
end
function _reconstruct(core::MDBM_Core{N,Nf}, ::Val{D1}) where {N,Nf,D1}
    scale = zero(SVector{Nf,Float64})
    for v in values(core.fcache)
        scale = max.(scale, abs.(v - core.flevel))
    end
    B = ReconstructionBuilder{N,D1,Nf}(1e-12 * scale, Dict{Face{N},Int}(), SVector{N,Float64}[], Int8[], NTuple{D1,Int}[], Int[])
    buf = zero(MVector{D1,Int})
    tmp = Int[]
    tmp2 = Int[]
    # finer n-cubes first: their points on shared faces are adopted by the coarser n-cubes
    order = sortperm(core.ncubes; by=nc -> -Int(maximum(nc.level)))
    for i in order
        core.fitted[i] || continue
        chains!(B, core, cubeface(core.ncubes[i]), buf, 1, i, tmp, tmp2)
    end
    points = [ntuple(d -> axisvalue(core.axes[d], u[d]), Val(N)) for u in B.u]
    return Reconstruction{D1,eltype(points)}(points, B.vdim, B.simplices, B.cube)
end

"""
    boundaryfacets(R::Reconstruction)

The facets (simplices of one dimension less, as sorted index tuples) that belong to exactly
one simplex: the boundary of the reconstructed set. For a closed curve or surface inside the
domain it is empty; anything else there is a gap.
"""
boundaryfacets(R::Reconstruction{D1}) where {D1} = _boundaryfacets(R, Val(D1 - 1))
function _boundaryfacets(R::Reconstruction{D1}, ::Val{D0}) where {D1,D0}
    count = Dict{NTuple{D0,Int},Int}()
    for s in R.simplices, skip in 1:D1
        f = NTuple{D0,Int}(sort!([s[j] for j in 1:D1 if j != skip]))
        count[f] = get(count, f, 0) + 1
    end
    return sort!([f for (f, c) in count if c == 1])
end
