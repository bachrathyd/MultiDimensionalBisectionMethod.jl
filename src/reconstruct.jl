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
@inline gridhash(F::Face, h::UInt64=0x2545f4914f6cdd1d) =
    mixbits(gridhash(F.corner, h), foldl((a, l) -> bitrotate(a, 6) ⊻ (l % UInt64), F.level; init=UInt64(F.free) << 48))
Base.hash(F::Face, h::UInt) = gridhash(F, h % UInt64) % UInt
Base.:(==)(a::Face{N}, b::Face{N}) where {N} = a.corner == b.corner && a.level == b.level && a.free == b.free
@inline isfree(F::Face, d::Int) = (F.free >> (d - 1)) & 0x1 == 0x1
@inline facedim(F::Face) = count_ones(F.free)
@inline cubeface(nc::NCube{N}) where {N} = Face{N}(nc.corner, nc.level, UInt16((1 << N) - 1))
@inline function facet(F::Face{N}, d::Int, upper::Bool) where {N}
    cor = upper ? Base.setindex(F.corner, F.corner[d] + (UNIT >> F.level[d]), d) : F.corner
    return Face{N}(cor, Base.setindex(F.level, Int8(0), d), F.free & ~(UInt16(1) << (d - 1)))
end
@inline facecorner(F::Face{N}, b::Int) where {N} =
    ntuple(d -> F.corner[d] + (((b >> (d - 1)) & 1) == 1 ? (UNIT >> F.level[d]) : Int64(0)), Val(N))

mutable struct ReconstructionBuilder{N,D1,Nf,Nc,FT}
    tiny::SVector{Nf,FT}
    mixed::Bool                               # the current n-cube has a finer neighbour: its faces may be divided
    vface::Vector{Face{N}}                    # face on which a vertex lies
    cache::GridTable{Face{N},Int32}                  # face -> vertex index (0: no point)
    edges::GridTable{Face{N},Bool}            # is a leaf at this edge finer along it? (see `edgedivided!`)
    u::Vector{SVector{N,Float64}}             # vertices in grid coordinates
    vdim::Vector{Int8}                        # dimension of the face a vertex belongs to
    simplices::Vector{NTuple{D1,Int}}
    cube::Vector{Int}
    # values at mid-points of coarse faces that no n-cube has evaluated, interpolated from the face
    vf::Dict{PointKey{N},SVector{Nf,FT}}
    vc::Dict{PointKey{N},SVector{Nc,FT}}
    # the n-cube in work, its node and the function values at its corners
    nc::NCube{N}
    node::Int
    vals::Vector{SVector{Nf,FT}}
    # what is known of its 3^N faces (number of the face: see `facetcode`), so that each is looked up once in the cache:
    # the vertex (0: no point) or `UNKNOWN`, `WHOLE`, `DIVIDED`; its place in the cache; the parts of a divided face
    state::Vector{Int}
    place::Vector{Int}
    parts::Vector{Vector{Face{N}}}
end
const UNKNOWN, WHOLE, DIVIDED = -3, -1, -2              # `WHOLE`: not divided, the vertex is not computed yet

"Number of the n-cube itself as a face; 0, i.e. nothing is stored per n-cube, where the table of its 3^N faces would be too large."
@inline cubecode(::Val{N}) where {N} = N <= 6 ? 3^N : 0

"Number of a facet of the face with the number `code`: digits in base 3, one per axis (0: lower side, 1: upper side, 2: free), plus 1. 0: no face of the n-cube in work."
@inline facetcode(code::Int, d::Int, upper::Bool) = code == 0 ? 0 : code - (upper ? 1 : 2) * 3^(d - 1)

function startcube!(B::ReconstructionBuilder{N,D1,Nf}, core::MDBMCore{N}, i::Int, mixed::Bool) where {N,D1,Nf}
    B.nc, B.node = core.ncubes[i], core.data[i].node
    B.mixed = mixed && hasfinerneighbour(core, B.nc, B.node)
    fill!(B.state, UNKNOWN)
    F = cubeface(B.nc)
    Nf > 0 && cubecode(Val(N)) > 0 && for b in 0:(1<<N)-1
        B.vals[b+1] = fval(B, core, facecorner(F, b))
    end
    return F
end

"Function value at the corner `b` of the face `F`; `own`: a face of the n-cube in work."
@inline function facevalue(B::ReconstructionBuilder{N}, core::MDBMCore, F::Face{N}, b::Int, own::Bool) where {N}
    own || return fval(B, core, facecorner(F, b))
    q = b
    for d in 1:N
        q |= (!isfree(F, d) && F.corner[d] != B.nc.corner[d]) << (d - 1)
    end
    return @inbounds B.vals[q+1]
end

# Function values for the reconstruction: the evaluated value, or the interpolated one at a
# mid-point of a coarse face (see `ensurechild!`).
@inline fval(B::ReconstructionBuilder{N,D1,0,Nc,FT}, core::MDBMCore, key) where {N,D1,Nc,FT} = SVector{0,FT}()
@inline function fval(B::ReconstructionBuilder, core::MDBMCore, key)
    v = get(core.fcache, key, nothing)
    return v === nothing ? B.vf[key] : v - core.flevel
end
@inline cval(B::ReconstructionBuilder{N,D1,Nf,0,FT}, core::MDBMCore, key) where {N,D1,Nf,FT} = SVector{0,FT}()
@inline function cval(B::ReconstructionBuilder, core::MDBMCore, key)
    v = get(core.ccache, key, nothing)
    return (v === nothing || any(isnan, v)) ? B.vc[key] : v - core.clevel
end
@inline hasf(B::ReconstructionBuilder{N,D1,0}, core::MDBMCore, key) where {N,D1} = true
@inline hasf(B::ReconstructionBuilder, core::MDBMCore, key) = haskey(core.fcache, key) || haskey(B.vf, key)
@inline hasc(B::ReconstructionBuilder{N,D1,Nf,0}, core::MDBMCore, key) where {N,D1,Nf} = true
@inline function hasc(B::ReconstructionBuilder, core::MDBMCore, key)
    v = get(core.ccache, key, nothing)
    return (v !== nothing && !any(isnan, v)) || haskey(B.vc, key)
end

# An exact zero at a grid node is replaced by a tiny positive value (the same for every face that
# contains the node). The interpolants stay continuous, and a root that would lie exactly on the
# common boundary of several faces moves into exactly one of them.
@inline nodevalue(B::ReconstructionBuilder, core::MDBMCore, F::Face, b::Int, own::Bool) =
    (v = facevalue(B, core, F, b, own); ifelse.(abs.(v) .<= B.tiny, B.tiny, v))

"""
Make sure that every corner of the part `c` of the face `G` has function and
constraint values. A corner that no n-cube has evaluated (where the edges of n-cubes of
different shape cross) gets the multilinear interpolant of the corner values of `G`.
The coarse n-cube then sees on that part exactly its own model, and a finer neighbour, where
there is one, sees the evaluated values; every point has one value for all n-cubes.
"""
function ensurechild!(B::ReconstructionBuilder{N,D1,Nf,Nc,FT}, core::MDBMCore{N}, G::Face{N}, c::Face{N}) where {N,D1,Nf,Nc,FT}
    fixed = ~Int(c.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        key = facecorner(c, b)
        needf = !hasf(B, core, key)
        needc = !hasc(B, core, key)
        (needf || needc) || continue
        f = zero(SVector{Nf,FT})
        cc = zero(SVector{Nc,FT})
        gfixed = ~Int(G.free)
        for bg in 0:(1<<N)-1
            (bg & gfixed) == 0 || continue
            w = one(FT)
            for d in 1:N
                isfree(G, d) || continue
                t = (key[d] - G.corner[d]) / (UNIT >> G.level[d])
                w *= ((bg >> (d - 1)) & 1) == 1 ? t : 1 - t
            end
            w == 0 && continue
            gk = facecorner(G, bg)
            needf && (f += w * fval(B, core, gk))
            needc && (cc += w * cval(B, core, gk))
        end
        needf && (B.vf[key] = f)
        needc && (B.vc[key] = cc)
    end
    return
end

"Linear fit of the equations on the corners of the face and its solution point closest to the face centre (ξ = 0 along the fixed axes)."
function facefit(B::ReconstructionBuilder{N,D1,Nf,Nc,FT}, core::MDBMCore{N}, F::Face{N}, own::Bool) where {N,D1,Nf,Nc,FT}
    Nf == 0 && return true, zero(SVector{N,FT})
    fbar = zero(SVector{Nf,FT})
    G = zero(SMatrix{N,Nf,FT})
    n = 0
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        v = nodevalue(B, core, F, b, own)
        sgn = SVector{N,FT}(ntuple(d -> isfree(F, d) ? (((b >> (d - 1)) & 1) == 1 ? one(FT) : -one(FT)) : zero(FT), Val(N)))
        fbar += v
        G += sgn * v'
        n += 1
    end
    ok, ξ, _, _ = minnormpoint(G / n, fbar / n, SVector{Nf,Bool}(ntuple(_ -> true, Val(Nf))))
    return ok, ξ
end
@inline insideface(ξ) = all(x -> abs(x) <= 1 + roundoff(eltype(ξ), 1e-9), ξ)

"Value and gradients (columns) of the multilinear interpolant of the corner values of the face at ξ."
function multilinear(B::ReconstructionBuilder{N,D1,Nf,Nc,FT}, core::MDBMCore{N}, F::Face{N}, ξ::SVector{N,FT}, own::Bool) where {N,D1,Nf,Nc,FT}
    r = zero(SVector{Nf,FT})
    J = zero(SMatrix{N,Nf,FT})
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        v = nodevalue(B, core, F, b, own)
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
Point of a face of the lowest dimension (`Nf` free axes, `Nf` equations): the root, inside the
face, of the multilinear interpolant of the corner values of all equations, found by Newton's
iteration from the root of the linear fit. For `Nf = 1` the interpolant is linear and the root
is taken directly; it exists if the two end values have different signs. For `Nf = 2 < N` see `squareroot`.

The interpolant is continuous across neighbouring faces, so a root cannot be lost between two
faces as it can with independent linear fits. An exact zero at a node counts as positive
(`nodevalue`), which gives a consistent topology when a grid node lies on the solution.
"""
function leafpoint(B::ReconstructionBuilder{N,D1,Nf,Nc,FT}, core::MDBMCore{N}, F::Face{N}, own::Bool) where {N,D1,Nf,Nc,FT}
    Nf == 0 && return true, zero(SVector{N,FT})
    if Nf == 1
        d = trailing_zeros(F.free) + 1
        a = facevalue(B, core, F, 0, own)[1]
        b = facevalue(B, core, F, 1 << (d - 1), own)[1]
        (a < 0) == (b < 0) && return false, zero(SVector{N,FT})
        return true, setindex(zero(SVector{N,FT}), clamp(2 * a / (a - b) - 1, -one(FT), one(FT)), d)
    end
    if Nf == 2 && N > 2                                  # for isolated points no neighbour has to agree
        d = trailing_zeros(F.free) + 1
        e = trailing_zeros(F.free & (F.free - UInt16(1))) + 1
        v(b) = SVector{2,FT}(nodevalue(B, core, F, b, own))
        ok, s, t = squareroot(v(0), v(1 << (d - 1)), v(1 << (e - 1)), v((1 << (d - 1)) | (1 << (e - 1))))
        return ok, setindex(setindex(zero(SVector{N,FT}), 2s - 1, d), 2t - 1, e)
    end
    ok, ξ = facefit(B, core, F, own)
    ok || return false, ξ
    all1 = SVector{Nf,Bool}(ntuple(_ -> true, Val(Nf)))
    for _ in 1:12
        r, J = multilinear(B, core, F, ξ, own)
        ok, step, _, _ = minnormpoint(J, r, all1)
        ok || return false, ξ
        ξ += step
        maximum(abs, ξ) > 3 && return false, ξ
        maximum(abs, step) < 1e-13 && break
    end
    return all(x -> abs(x) <= 1 + 1e-13, ξ), ξ
end

@inline crossproduct(a, b) = a[1] * b[2] - a[2] * b[1]
"""
Do two bilinear functions with the values `a`, `b`, `c`, `d` at the corners (0, 0), (1, 0), (0, 1), (1, 1) of a square have a root that a change of
the values cannot remove? Then the root is returned too. The number of turns of the values around the border decides. It depends on the values along the
edges only, which the faces of an n-cube share, so a curve that enters an n-cube also leaves it. Two roots that cancel each other are ignored.
"""
function squareroot(a::SVector{2,FT}, b::SVector{2,FT}, c::SVector{2,FT}, d::SVector{2,FT}) where {FT}
    turns = 0
    for (p, q) in ((a, b), (b, d), (d, c), (c, a))
        (p[2] < 0) == (q[2] < 0) && continue
        x = crossproduct(p, q)
        turns += p[2] < 0 ? Int(x > 0) : -Int(x < 0)
    end
    turns == 0 && return false, zero(FT), zero(FT)
    u, v, w = b - a, c - a, a - b - c + d                  # f = a + u s + v t + w s t
    A, B, C = crossproduct(u, w), crossproduct(a, w) + crossproduct(u, v), crossproduct(a, v)
    disc = sqrt(max(B * B - 4 * A * C, zero(FT)))
    q = -(B + (B < 0 ? -disc : disc)) / 2
    best, sbest, tbest = FT(Inf), FT(0.5), FT(0.5)
    for s in (q / A, C / q)
        isfinite(s) || continue
        g, h = a + s * u, v + s * w
        t = -dot(g, h) / dot(h, h)
        isfinite(t) || continue
        out = max(-s, s - 1, -t, t - 1, zero(FT))          # the one inside, and with the right orientation if both are
        crossproduct(u + t * w, h) * turns > 0 || (out += one(FT))
        out < best && ((best, sbest, tbest) = (out, s, t))
    end
    return true, clamp(sbest, zero(FT), one(FT)), clamp(tbest, zero(FT), one(FT))
end

function newvertex!(B::ReconstructionBuilder{N}, F::Face{N}, ξ) where {N}
    u = SVector{N,Float64}(ntuple(d -> F.corner[d] + (isfree(F, d) ? (1 + ξ[d]) / 2 * (UNIT >> F.level[d]) : 0.0), Val(N)))
    return newvertex!(B, F, u, nothing)
end
function newvertex!(B::ReconstructionBuilder{N}, F::Face{N}, u::SVector{N,Float64}, ::Nothing) where {N}
    push!(B.u, u)
    push!(B.vface, F)
    push!(B.vdim, Int8(facedim(F)))
    return length(B.u)
end

"""
The part of the face `F` that contains its unit cell with the lower corner `x` and that no leaf of the
split tree around `F` divides. Along every free axis it has the finest level of the leaves that
touch the cell. The leaves fill the grid, so every n-cube that shares the cell finds the same part.
The search starts at the n-cube in work, which is near the face.
"""
function facepart(B::ReconstructionBuilder{N}, core::MDBMCore{N,Nf}, F::Face{N}, x::NTuple{N,Int64}) where {N,Nf}
    lev = ntuple(_ -> Int8(0), Val(N))
    span = ntuple(d -> Int64(ncells(core.axes[d])) << MAXLEVEL, Val(N))
    periodic = ntuple(d -> core.axes[d].periodic, Val(N))
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1                                  # the cells on both sides along the fixed axes
        b & fixed == b || continue
        y = cellbeside(F, x, b, span, periodic)
        all(ntuple(d -> 0 <= y[d] < span[d], Val(N))) && (lev = finerlevel(F, lev, leafat(core.tree, y, B.node, B.nc)[2].level))
    end
    P = facepart(F, x, lev)
    (Nf == 2 && facedim(F) == 2 && N > 2) || return P
    # A leaf that touches only an edge of this part and is finer along the edge gives a value in the middle of the edge. The other faces at
    # the edge see it, so this one is divided there as well. Without that the number of points on the border of an n-cube may be odd.
    while true
        lev = P.level
        for d in 1:N
            isfree(F, d) && (edgedivided!(B, core, edgeof(P, d, false)) || edgedivided!(B, core, edgeof(P, d, true))) &&
                (lev = Base.setindex(lev, Int8(lev[d] + 1), d))
        end
        lev == P.level && return P
        P = facepart(F, x, lev)
    end
end
"The lower or the upper edge along the axis `d` of the two-dimensional face `P`."
@inline edgeof(P::Face{N}, d::Int, upper::Bool) where {N} = facet(P, trailing_zeros(P.free & ~(UInt16(1) << (d - 1))) + 1, upper)
"Is a leaf that touches the edge `E` finer than `E` along it? Every edge belongs to several faces, so the answer is stored."
function edgedivided!(B::ReconstructionBuilder{N}, core::MDBMCore{N}, E::Face{N}) where {N}
    stored = get(B.edges, E, nothing)
    stored === nothing || return stored
    span = ntuple(d -> Int64(ncells(core.axes[d])) << MAXLEVEL, Val(N))
    periodic = ntuple(d -> core.axes[d].periodic, Val(N))
    d = trailing_zeros(E.free) + 1
    divided = false
    for b in 0:(1<<N)-1
        (b >> (d - 1)) & 1 == 0 || continue
        y = cellbeside(E, E.corner, b, span, periodic)
        all(ntuple(k -> 0 <= y[k] < span[k], Val(N))) || continue
        leafat(core.tree, y, B.node, B.nc)[2].level[d] > E.level[d] && (divided = true; break)
    end
    B.edges[E] = divided
    return divided
end

# separate functions: a closure over a variable that changes in the loop above would make it type-unstable
@inline facepart(F::Face{N}, x::NTuple{N,Int64}, lev::NTuple{N,Int8}) where {N} =
    Face{N}(ntuple(d -> isfree(F, d) ? (x[d] >> (MAXLEVEL - lev[d])) << (MAXLEVEL - lev[d]) : x[d], Val(N)), lev, F.free)
@inline finerlevel(F::Face{N}, a::NTuple{N,Int8}, b::NTuple{N,Int8}) where {N} = ntuple(d -> isfree(F, d) ? max(a[d], b[d]) : Int8(0), Val(N))
@inline cellbeside(F::Face{N}, x::NTuple{N,Int64}, b::Int, span::NTuple{N,Int64}, periodic::NTuple{N,Bool}) where {N} = ntuple(Val(N)) do d
    y = x[d] - (isfree(F, d) ? 0 : (b >> (d - 1)) & 1)
    periodic[d] && !isfree(F, d) ? mod(y, span[d]) : y
end

"A leaf of the split tree that touches `nc` is finer along some axis."
function hasfinerneighbour(core::MDBMCore{N}, nc::NCube{N}, node::Int) where {N}
    for I in CartesianIndices(ntuple(_ -> -1:1, Val(N)))
        off = Tuple(I)
        all(==(0), off) && continue
        nb = shifted(core, nc, off)
        nb === nothing && continue
        n, a = locate(core.tree, nb, node, nc)
        core.tree.nodes[n].child == 0 && continue            # inside a leaf of the same shape or a larger one
        a == nb && return true
        # any leaf inside `nb` that is finer, or one that contains it: the first one tells which
        all(leafat(core.tree, nb.corner, node, nc)[2].level .<= nc.level) || return true
    end
    return false
end

"The parts of the face `F` that the n-cubes around it divide; the values at their corners are made available."
function faceparts!(parts::Vector{Face{N}}, B::ReconstructionBuilder{N}, core::MDBMCore{N}, F::Face{N}) where {N}
    faceparts!(empty!(parts), B, core, F, F)
    foreach(c -> ensurechild!(B, core, F, c), parts)
    return parts
end
function faceparts!(parts::Vector{Face{N}}, B::ReconstructionBuilder{N}, core::MDBMCore{N,Nf}, F::Face{N}, R::Face{N}) where {N,Nf}
    c = facepart(B, core, F, R.corner)
    if all(d -> c.level[d] <= R.level[d], 1:N)
        c in parts || push!(parts, c)                    # a part may be larger than R along one axis
        return parts
    end
    lev = dividedlevels(B, core, R, c)
    for b in 0:(1<<N)-1
        all(d -> (b >> (d - 1)) & 1 == 0 || lev[d] > R.level[d], 1:N) || continue
        cor = ntuple(d -> R.corner[d] + ((b >> (d - 1)) & 1 == 1 ? UNIT >> lev[d] : Int64(0)), Val(N))
        part = Face{N}(cor, lev, F.free)
        # half by half: a value that nobody has evaluated is linear between its neighbours on the edge
        Nf == 2 && facedim(F) == 2 && ensurechild!(B, core, R, part)
        faceparts!(parts, B, core, F, part)
    end
    return parts
end

"The levels after the next division of the part `R`, where the n-cubes around it have the levels of `c`."
function dividedlevels(B::ReconstructionBuilder{N}, core::MDBMCore{N,Nf}, R::Face{N}, c::Face{N}) where {N,Nf}
    lev = ntuple(d -> Int8(R.level[d] + (c.level[d] > R.level[d])), Val(N))
    (Nf == 2 && facedim(R) == 2 && sum(lev) - sum(R.level) == 2) || return lev
    # one axis at a time, first the one whose dividing line ends in known values: the smaller n-cubes there see this line as an edge
    e = 0
    most = -1
    for d in 1:N
        lev[d] > R.level[d] || continue
        n = knownmiddles(B, core, R, d)
        n > most && ((e, most) = (d, n))
    end
    return Base.setindex(R.level, lev[e], e)
end

"How many corners in the middle of the edges of `R` along the axis `d` have values?"
function knownmiddles(B::ReconstructionBuilder{N}, core::MDBMCore{N}, R::Face{N}, d::Int) where {N}
    count(0:(1<<N)-1) do b
        b & (~Int(R.free) | (1 << (d - 1))) == 0 || return false
        k = facecorner(R, b)
        hasf(B, core, Base.setindex(k, k[d] + (UNIT >> (R.level[d] + 1)), d))
    end
end

"The vertex of the face (0: no point), `WHOLE` or `DIVIDED`, and the place of the face in the cache (0: it has none)."
function facestate!(B::ReconstructionBuilder{N}, core::MDBMCore{N}, F::Face{N}, code::Int) where {N}
    code > 0 && B.state[code] != UNKNOWN && return B.state[code], B.place[code]
    s, p = WHOLE, 0
    if facedim(F) < N                                    # the n-cube itself is not shared
        p = position!(B.cache, F, Int32(WHOLE))
        s = Int(B.cache.vals[p])                         # with a point of its own it was not divided
        if s == WHOLE && B.mixed && F.free != 0 && facepart(B, core, F, F.corner) != F
            s = DIVIDED
            code > 0 && faceparts!(B.parts[code], B, core, F)
        end
    end
    code > 0 && ((B.state[code], B.place[code]) = (s, p))
    return s, p
end
partsof(B::ReconstructionBuilder{N}, core::MDBMCore{N}, F::Face{N}, code::Int) where {N} =
    code > 0 ? B.parts[code] : faceparts!(Face{N}[], B, core, F)
function setvertex!(B::ReconstructionBuilder, code::Int, place::Int, v::Int)
    place > 0 && (B.cache.vals[place] = v)
    code > 0 && (B.state[code] = v)
    return v
end

"""
Points of a face of the lowest dimension (`Nf`). A face that the n-cubes around it divide is
replaced by its parts, so that n-cubes of different size or shape end in the same points.
"""
function leaf!(out::Vector{Int}, B::ReconstructionBuilder{N}, core::MDBMCore{N,Nf}, F::Face{N}, code::Int) where {N,Nf}
    v, place = facestate!(B, core, F, code)
    if v == DIVIDED
        for c in partsof(B, core, F, code)
            leaf!(out, B, core, c, 0)
        end
        return out
    end
    if v == WHOLE
        ok, ξ = leafpoint(B, core, F, code > 0)
        v = setvertex!(B, code, place, ok ? newvertex!(B, F, ξ) : 0)
    end
    v > 0 && push!(out, v)
    return out
end

"""
Sum and number of the points that represent the facet `G` of a face: its own point, or, if
the n-cubes around it divide it, the points of its parts.
"""
function facetpoints!(B::ReconstructionBuilder{N}, core::MDBMCore{N,Nf}, G::Face{N}, code::Int, tmp::Vector{Int}) where {N,Nf}
    acc = zero(SVector{N,Float64})
    n = 0
    if facedim(G) == Nf
        empty!(tmp)
        leaf!(tmp, B, core, G, code)
        for w in tmp
            acc += B.u[w]
            n += 1
        end
    elseif facestate!(B, core, G, code)[1] == DIVIDED
        for c in partsof(B, core, G, code)
            a, m = facetpoints!(B, core, c, 0, tmp)
            acc += a
            n += m
        end
    else
        w = vertexof!(B, core, G, code, tmp)
        if w > 0
            acc += B.u[w]
            n += 1
        end
    end
    return acc, n
end

"Representative point of a face of dimension > Nf: the fitted point if it lies in the face, else the mean of the points of its facets."
function vertexof!(B::ReconstructionBuilder{N}, core::MDBMCore{N,Nf}, F::Face{N}, code::Int, tmp::Vector{Int}) where {N,Nf}
    v, place = facestate!(B, core, F, code)
    v >= 0 && return v
    acc = zero(SVector{N,Float64})
    n = 0
    for d in 1:N
        isfree(F, d) || continue
        for upper in (false, true)
            a, m = facetpoints!(B, core, facet(F, d, upper), facetcode(code, d, upper), tmp)
            acc += a
            n += m
        end
    end
    if n == 0
        v = 0
    else
        ok, ξ = facefit(B, core, F, code > 0)
        v = ok && insideface(ξ) ? newvertex!(B, F, ξ) : newvertex!(B, F, acc / n, nothing)
    end
    return setvertex!(B, code, place, v)
end

function chains!(B::ReconstructionBuilder{N,D1}, core::MDBMCore{N,Nf}, F::Face{N}, code::Int, buf::MVector{D1,Int}, depth::Int,
    icube::Int, tmp::Vector{Int}, tmp2::Vector{Int}) where {N,Nf,D1}
    if facedim(F) == Nf
        empty!(tmp2)
        leaf!(tmp2, B, core, F, code)
        for w in tmp2
            buf[depth] = w
            push!(B.simplices, Tuple(buf))
            push!(B.cube, icube)
        end
        return
    end
    v = vertexof!(B, core, F, code, tmp)
    v == 0 && return
    buf[depth] = v
    for d in 1:N, upper in (false, true)
        isfree(F, d) && descend!(B, core, facet(F, d, upper), facetcode(code, d, upper), buf, depth + 1, icube, tmp, tmp2)
    end
    return
end

# A facet that the n-cubes around it divide is replaced by its parts, so that n-cubes of different
# size or shape have the same simplices on their common part.
function descend!(B::ReconstructionBuilder{N,D1}, core::MDBMCore{N,Nf}, G::Face{N}, code::Int, buf::MVector{D1,Int}, depth::Int,
    icube::Int, tmp::Vector{Int}, tmp2::Vector{Int}) where {N,Nf,D1}
    if facedim(G) > Nf && facestate!(B, core, G, code)[1] == DIVIDED
        for c in partsof(B, core, G, code)
            descend!(B, core, c, 0, buf, depth, icube, tmp, tmp2)
        end
    else
        chains!(B, core, G, code, buf, depth, icube, tmp, tmp2)
    end
    return
end

"""
    Reconstruction

The result of [`reconstruct`](@ref) and [`smooth`](@ref): the solution set as a mesh of
simplices (segments for a curve, triangles for a surface, tetrahedra for a volume).

# Fields
- `points`: the vertices, each an `SVector` of the parameter values (in the type of the axes).
- `simplices`: tuples of `N - Nf + 1` indices into `points`; 2 for a segment, 3 for a triangle.
  For one equation the order of the indices gives a consistent orientation.
- `cube[j]`: index of the n-cube (in `problem.ncubes`) in which simplex `j` lies.
- `facedim[i]`: dimension of the face of the n-cube on which point `i` lies (`N`: inside).
- `names`: the names of the parameters, used as axis labels.
- `twin[i]`: for a periodic parameter, the index of the copy of point `i` on the other side of
  the seam (`i` itself otherwise). The copies are separate points so that a plot has no line
  across the whole range; [`boundaryfacets`](@ref) and [`polylines`](@ref) treat them as one.
- `grid`: the points in grid coordinates (used by [`smooth`](@ref)).

# Examples
```julia
R = reconstruct(problem)
xs = [p[1] for p in R.points]                       # first parameter of every vertex
segments = [(R.points[i], R.points[j]) for (i, j) in R.simplices]    # a curve
```

See also [`linecoordinates`](@ref) and [`mdbmplot`](@ref) for plotting.
"""
struct Reconstruction{D1,PT,GT}
    points::Vector{PT}
    facedim::Vector{Int8}
    simplices::Vector{NTuple{D1,Int}}
    cube::Vector{Int}
    "names of the parameters (axis labels)"
    names::Vector{Symbol}
    """
    `twin[i]`: the point that point `i` is identical with across the seam of a periodic
    parameter (`i` itself if there is none). The two copies are kept as separate points so
    that plots have no line across the whole range; `boundaryfacets` and other topological
    queries use `twin`.
    """
    twin::Vector{Int}
    "the points in grid coordinates (used by `smooth`)"
    grid::Vector{GT}
end
Base.show(io::IO, R::Reconstruction{D1}) where {D1} =
    print(io, "Reconstruction: ", length(R.points), " points, ", length(R.simplices), " simplices of dimension ", D1 - 1)

"""
    reconstruct(mdbm; constraints = :cut) -> Reconstruction

Simplicial approximation of the solution set built inside the bracketing n-cubes from the
function values already computed (no new evaluation, no neighbour search).

Treatment of the constraints (any number of parameters, equations and constraints):
- `:cut` (default): the constraint values are interpolated to the points and every simplex is
  cut where the linear interpolant of a constraint along its edges is zero. New points are
  created on the boundary (`facedim = -1`); the simplices stay undistorted.
- `:snap`: no point is created. A point at which a constraint is negative is moved onto
  `c = 0` within the solution set (the constraint is appended to the equations at that point,
  with the gradients fitted in the n-cubes around it), and simplices without any feasible
  point are dropped. The simplices at the boundary are distorted, the number of points and
  simplices does not grow.
- `:none`: the constraints are ignored.
For a constraint-only problem the result is a mesh of the feasible region.
# Examples
```julia
problem = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3:1.0:3, -3:1.0:3)), 4)
R = reconstruct(problem)
R.points[1]                  # coordinates of a vertex
R.simplices[1]               # the two vertex indices of a segment
length(boundaryfacets(R))    # 0: the curve is closed
lines = polylines(R)         # ordered branches
```

See also [`Reconstruction`](@ref), [`smooth`](@ref), [`polylines`](@ref),
[`boundaryfacets`](@ref), [`interpolatesidedata`](@ref).
"""
reconstruct(m::MDBMProblem; kwargs...) = ifconcrete(reconstruct, m.core, values(kwargs))::Reconstruction
reconstruct(core::MDBMCore, options::NamedTuple) = reconstruct(core; options...)
function reconstruct(core::MDBMCore{N,Nf}; constraints::Symbol=:cut, clip::Union{Nothing,Bool}=nothing) where {N,Nf}
    clip === false && (constraints = :none)
    constraints in (:cut, :snap, :none) || throw(ArgumentError("constraints must be :cut, :snap or :none"))
    return _reconstruct(core, Val(N - Nf + 1), constraints)
end
function _reconstruct(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, ::Val{D1}, constraints::Symbol) where {N,Nf,Nc,Nfc,NL,FT,D1}
    checksolved(core)
    # Typical magnitude of every equation: the median of the stored values, which a pole does not spoil.
    scale = SVector{Nf,FT}(ntuple(Val(Nf)) do j
        a = sizehint!(FT[], length(core.fcache))
        for v in values(core.fcache)
            isfinite(v[j]) && push!(a, abs(v[j] - core.flevel[j]))
        end
        isempty(a) && return zero(FT)
        md = partialsort!(a, (length(a) + 1) >> 1)
        md > 0 ? md : maximum(a)
    end)
    # A value counts as zero below 1e-12 of it. After many halvings the values of a whole n-cube are that small:
    # then the limit follows the smallest n-cubes, down to the round-off of the function.
    tiny = FT(1e-12) * scale
    if maximum(nc -> maximum(nc.level), core.ncubes; init=0) > 24
        for nc in core.ncubes
            big = zero(SVector{Nf,FT})
            for b in 0:(1<<N)-1
                v = get(core.fcache, facecorner(cubeface(nc), b), nothing)
                v === nothing || (big = max.(big, abs.(SVector{Nf,FT}(v) - SVector{Nf,FT}(core.flevel))))
            end
            tiny = min.(tiny, max.(4 * eps(FT) .* scale, FT(1e-3) .* big))
        end
    end
    mixed = any(nc -> nc.level != core.ncubes[1].level, core.ncubes)
    B = ReconstructionBuilder{N,D1,Nf,Nc,FT}(tiny, false, Face{N}[], GridTable{Face{N},Int32}(), GridTable{Face{N},Bool}(), SVector{N,Float64}[], Int8[],
        NTuple{D1,Int}[], Int[], Dict{PointKey{N},SVector{Nf,FT}}(), Dict{PointKey{N},SVector{Nc,FT}}(),
        NCube{N}(ntuple(_ -> Int64(0), Val(N)), ntuple(_ -> Int8(0), Val(N))), 0, Vector{SVector{Nf,FT}}(undef, 1 << N),
        fill(UNKNOWN, cubecode(Val(N))), zeros(Int, cubecode(Val(N))), [Face{N}[] for _ in 1:cubecode(Val(N))])
    # room for the usual numbers of points and simplices: a larger array, copied when it is full, costs more than it saves
    n = length(core.ncubes)
    sizehint!(B.cache, 4n)
    foreach(v -> sizehint!(v, (D1 + 1) * n), (B.u, B.vface, B.vdim))
    foreach(v -> sizehint!(v, (D1 <= 3 ? 2 * factorial(D1) : 24) * n), (B.simplices, B.cube))
    buf = zero(MVector{D1,Int})
    tmp = Int[]
    tmp2 = Int[]
    # finer n-cubes first: the values that are not known are interpolated over the smallest faces
    order = mixed ? sortperm(core.ncubes; by=nc -> -sum(Int, nc.level)) : collect(eachindex(core.ncubes))
    for i in order
        core.fitted[i] || continue
        chains!(B, core, startcube!(B, core, i, mixed), cubecode(Val(N)), buf, 1, i, tmp, tmp2)
    end
    u, vdim, simplices, cube = B.u, B.vdim, B.simplices, B.cube
    Nf == 1 && D1 == N && N >= 2 && orient!(simplices, cube, u, core)
    # points on the two sides of the seam of a periodic parameter are the same point
    twin = collect(1:length(u))
    span = ntuple(d -> core.axes[d].periodic ? Int64(ncells(core.axes[d])) << MAXLEVEL : Int64(0), Val(N))
    if any(>(0), span)
        for (F, v) in B.cache
            v > 0 || continue
            cor = F.corner
            onseam = false
            for d in 1:N
                if span[d] > 0 && !isfree(F, d) && cor[d] == span[d]
                    cor = Base.setindex(cor, Int64(0), d)
                    onseam = true
                end
            end
            onseam || continue
            v0 = get(B.cache, Face{N}(cor, F.level, F.free), 0)
            v0 > 0 && (twin[v] = v0)
        end
    end
    if Nc > 0 && constraints === :cut
        simplices, cube = clipconstraints!(u, vdim, twin, simplices, cube, core, B)
    elseif Nc > 0 && constraints === :snap
        simplices, cube = snapconstraints!(u, simplices, cube, core, B)
    end
    u, vdim, simplices, cube, twin = weldpoints(u, vdim, simplices, cube, twin, core)
    u, vdim, simplices, twin = compactpoints(u, vdim, simplices, twin)
    points = [ntuple(d -> axisvalue(core.axes[d], x[d]), Val(N)) for x in u]
    return Reconstruction{D1,eltype(points),SVector{N,Float64}}(points, vdim, simplices, cube, Symbol[ax.name for ax in core.axes], twin, u)
end

# Merge the points that coincide and drop the simplices that collapse. Where the solution passes
# through an edge or a corner of a cell, the points found on the faces that meet there are the
# same point up to round-off; left apart they give segments of zero length and points with more
# than two segments. Two points are merged if they are closer than 1e-8 of the edge of their
# n-cubes (round-off gives about 1e-11). The points are looked up in a hash map of small boxes.
function weldpoints(u::Vector{SVector{N,Float64}}, vdim::Vector, simplices::Vector{NTuple{D1,Int}}, cube::Vector{Int}, twin::Vector{Int}, core::MDBMCore{N}) where {N,D1}
    n = length(u)
    scale = zeros(n)                                 # largest edge of the n-cubes that use the point
    for (s, ic) in zip(simplices, cube)
        h = Float64(UNIT >> minimum(core.ncubes[ic].level))
        for i in s
            scale[i] = max(scale[i], h)
        end
    end
    hmax = maximum(scale; init=0.0)
    hmax > 0 || return u, vdim, simplices, cube, twin
    rel = 1e-8
    # at very deep levels the resolution of the grid coordinates themselves (Float64) is coarser
    least = 4 * eps(maximum(x -> maximum(abs, x), u))
    tolmax = max(rel * hmax, least)
    q = 4 * tolmax                                   # box size; grid planes fall on box centres
    parent = collect(1:n)
    root(i) = (while parent[i] != i; parent[i] = parent[parent[i]]; i = parent[i]; end; i)
    head = GridTable{NTuple{N,Int64},Int32}()
    sizehint!(head, n)
    next = zeros(Int, n)
    merged = false
    for i in 1:n
        scale[i] > 0 || continue
        x = u[i]
        lo = ntuple(d -> round(Int64, (x[d] - tolmax) / q), Val(N))
        hi = ntuple(d -> round(Int64, (x[d] + tolmax) / q), Val(N))
        for K in CartesianIndices(ntuple(d -> lo[d]:hi[d], Val(N)))
            j = get(head, Tuple(K), 0)
            while j != 0
                if maximum(abs, u[j] - x) <= max(rel * max(scale[i], scale[j]), least)
                    ri, rj = root(i), root(j)
                    if ri != rj
                        parent[max(ri, rj)] = min(ri, rj)
                        merged = true
                    end
                end
                j = next[j]
            end
        end
        key = ntuple(d -> round(Int64, x[d] / q), Val(N))
        next[i] = get(head, key, 0)
        head[key] = i
    end
    merged || return u, vdim, simplices, cube, twin
    rep = [root(i) for i in 1:n]
    vd = copy(vdim)
    tw = copy(twin)
    for i in 1:n
        r = rep[i]
        vd[r] = min(vd[r], vdim[i])
        twin[i] != i && (tw[r] = rep[twin[i]])
    end
    # Simplices that become the same one after the merge are of two kinds. Two copies of a real
    # piece that lies in the common face of two n-cubes: one copy is kept. A fold (the two lay on
    # the two sides of a common facet and their last points were merged): both are removed, so
    # that their outer neighbours meet. The choice is the one that leaves fewer facets with an odd
    # number of simplices; if both leave the same number, one copy stays unless a facet would then
    # carry three or more simplices.
    sortedkey(t) = Tuple(sort(SVector{D1,Int}(t)))
    times = GridTable{NTuple{D1,Int},Int}()
    for s in simplices
        t = map(i -> rep[i], s)
        allunique(t) || continue                     # collapsed to a lower dimension
        k = sortedkey(t)
        times[k] = get(times, k, 0) + 1
    end
    others = facetcounts(times, Val(D1 - 1))
    newsimplices = NTuple{D1,Int}[]
    newcube = Int[]
    for (s, ic) in zip(simplices, cube)
        t = map(i -> rep[i], s)
        allunique(t) || continue
        k = sortedkey(t)
        c = get(times, k, 0)
        c == 0 && continue                           # already decided
        times[k] = 0
        if c > 1 && D1 > 1
            o = ntuple(j -> others[dropindex(k, j)] - 1, Val(D1))     # other simplices at the facets
            oddkept = count(iseven, o)               # facets left with an odd number if one copy stays
            oddgone = count(isodd, o)                # ... if none stays
            (oddkept < oddgone || (oddkept == oddgone && all(<=(1), o))) || continue
        end
        push!(newsimplices, t)
        push!(newcube, ic)
    end
    return u, vd, newsimplices, newcube, tw
end

@inline dropindex(k::NTuple{D1,Int}, j::Int) where {D1} = ntuple(i -> k[i < j ? i : i + 1], Val(D1 - 1))

# Number of different simplices at every facet (only if a simplex occurs more than once).
function facetcounts(times::GridTable{NTuple{D1,Int},Int}, ::Val{D0}) where {D1,D0}
    n = GridTable{NTuple{D0,Int},Int}()
    any(>(1), times.vals) || return n
    for k in keys(times), j in 1:D1
        F = dropindex(k, j)
        n[F] = get(n, F, 0) + 1
    end
    return n
end

# Drop the points that no simplex uses (the infeasible ones that the constraints cut away).
function compactpoints(u::Vector, vdim::Vector, simplices::Vector{NTuple{D1,Int}}, twin::Vector{Int}) where {D1}
    used = falses(length(u))
    for s in simplices, i in s
        used[i] = true
    end
    all(used) && return u, vdim, simplices, twin
    new = cumsum(used)
    keep = findall(used)
    tw = Int[used[twin[i]] ? new[twin[i]] : new[i] for i in keep]
    return u[keep], vdim[keep], NTuple{D1,Int}[map(i -> new[i], s) for s in simplices], tw
end

"""
One equation (a hypersurface): order the vertices of every simplex so that its normal points in
the direction of the gradient fitted in its n-cube, i.e. towards f > 0. All simplices are then
oriented consistently (needed for shading, and it tells the two sides apart).
"""
function orient!(simplices::Vector{NTuple{D1,Int}}, cube::Vector{Int}, u::Vector{SVector{N,Float64}}, core::MDBMCore{N}) where {N,D1}
    for j in eachindex(simplices)
        s = simplices[j]
        nc = core.ncubes[cube[j]]
        g = SVector{N,Float64}(ntuple(d -> core.data[cube[j]].g[d, 1] * 2.0 / (UNIT >> nc.level[d]), Val(N)))
        E = hcat(ntuple(k -> (u[s[k+1]] - u[s[1]]) / UNIT, Val(N - 1))..., g * UNIT)
        if det(E) < 0
            simplices[j] = (s[2], s[1], ntuple(k -> s[k+2], Val(D1 - 2))...)
        end
    end
    return simplices
end

"Multilinear interpolation of the constraint values from the corners of the face `F` to the grid coordinate `u`."
function constraintat(B::ReconstructionBuilder, core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, F::Face{N}, u::SVector{N,Float64}) where {N,Nf,Nc,Nfc,NL,FT}
    c = zero(SVector{Nc,FT})
    fixed = ~Int(F.free)
    for b in 0:(1<<N)-1
        (b & fixed) == 0 || continue
        w = one(FT)
        for d in 1:N
            isfree(F, d) || continue
            t = (u[d] - F.corner[d]) / (UNIT >> F.level[d])
            w *= ((b >> (d - 1)) & 1) == 1 ? t : 1 - t
        end
        w == 0 && continue
        c += w * cval(B, core, facecorner(F, b))
    end
    return c
end

"""
Cut the simplices at the zero level of every constraint. A simplex with vertices on both sides
is bisected at the zero of the linear interpolant on one of its sign-changing edges (the one
with the smallest index pair, so that neighbouring simplices cut a common face in the same
way, also across a periodic seam), and the two parts are treated again; parts without a positive vertex are dropped.
"""
function clipconstraints!(u::Vector{SVector{N,Float64}}, vdim::Vector{Int8}, twin::Vector{Int}, simplices::Vector{NTuple{D1,Int}}, cube::Vector{Int},
    core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, B::ReconstructionBuilder) where {N,Nf,Nc,Nfc,NL,FT,D1}
    cv = [constraintat(B, core, B.vface[i], u[i]) for i in eachindex(u)]
    stack = Tuple{NTuple{D1,Int},Int}[]
    for l in 1:Nc
        cuts = Dict{Tuple{Int,Int},Int}()
        out = NTuple{D1,Int}[]
        outcube = Int[]
        append!(stack, zip(simplices, cube))
        while !isempty(stack)
            s, ic = pop!(stack)
            npos = count(i -> cv[i][l] > 0, s)
            nneg = count(i -> cv[i][l] < 0, s)
            if nneg == 0
                push!(out, s)
                push!(outcube, ic)
                continue
            end
            npos == 0 && continue
            best = ((typemax(Int), typemax(Int)), (typemax(Int), typemax(Int)))
            jp = jq = 0
            for a in 1:D1, b in 1:D1
                (cv[s[a]][l] > 0 && cv[s[b]][l] < 0) || continue
                key = (minmax(twin[s[a]], twin[s[b]]), minmax(s[a], s[b]))
                if key < best
                    best, jp, jq = key, a, b
                end
            end
            m = get(cuts, best[2], 0)
            if m == 0
                p, q = s[jp], s[jq]
                t = cv[p][l] / (cv[p][l] - cv[q][l])
                push!(u, u[p] + t * (u[q] - u[p]))
                push!(cv, setindex(cv[p] + t * (cv[q] - cv[p]), zero(FT), l))
                push!(vdim, Int8(-1))
                m = length(u)
                push!(twin, m)
                cuts[best[2]] = m
            end
            push!(stack, (Base.setindex(s, m, jq), ic))
            push!(stack, (Base.setindex(s, m, jp), ic))
        end
        jointwins!(twin, cuts, u, core)
        simplices, cube = out, outcube
    end
    return simplices, cube
end

# The new points on the far side of a periodic seam are the same as those on the near side: they lie on
# edges between the same points (`twin`) and at the same position, up to the period.
function jointwins!(twin::Vector{Int}, cuts::Dict{Tuple{Int,Int},Int}, u::Vector{SVector{N,Float64}}, core::MDBMCore{N}) where {N}
    span = ntuple(d -> core.axes[d].periodic ? Float64(Int64(ncells(core.axes[d])) << MAXLEVEL) : Inf, Val(N))
    any(isfinite, span) || return
    near = Dict{Tuple{Int,Int},Vector{Int}}()
    onfarside(x) = any(d -> x[d] == span[d], 1:N)
    for ((p, q), m) in cuts
        onfarside(u[m]) || push!(get!(() -> Int[], near, minmax(twin[p], twin[q])), m)
    end
    for ((p, q), m) in cuts
        onfarside(u[m]) || continue
        x = SVector{N,Float64}(ntuple(d -> u[m][d] == span[d] ? 0.0 : u[m][d], Val(N)))
        for k in get(near, minmax(twin[p], twin[q]), ())
            maximum(abs, u[k] - x) <= 1e-6 * UNIT && (twin[m] = k)
        end
    end
    return
end

# Lengths along the axes. The parameter is a smooth function of the length along its axis, but not of the grid coordinate if the initial cells
# are unequal: that one has a kink at every tick, and derivatives taken in two cells must not be averaged in it.
"Distances of the ticks from the first one along the axis: of vectors, complex numbers, … along the polygon (unit: the first cell), of ticks without a `norm` the cells are counted."
ticklengths(ax::GridAxis{<:Real}) = [Float64(t) - Float64(first(ax.ticks)) for t in ax.ticks]
function ticklengths(ax::GridAxis)
    len = try
        d = [norm(ax.ticks[k+1] - ax.ticks[k]) for k in 1:ncells(ax)]
        Float64[x / d[1] for x in d]
    catch e
        e isa InterruptException && rethrow()
        Float64[]
    end
    (isempty(len) || !all(x -> isfinite(x) && x > 0, len)) && return collect(0.0:ncells(ax))
    return cumsum([0.0; len])
end
const TickLengths{N} = NTuple{N,Vector{Float64}}
ticklengths(core::MDBMCore) = map(ticklengths, core.axes)
@inline function axislength(t::Vector{Float64}, u::Float64)
    cell = clamp(floor(Int64, u / UNIT), 0, length(t) - 2)
    @inbounds return t[cell+1] + (u / UNIT - cell) * (t[cell+2] - t[cell+1])
end
"The inverse of `axislength`: the grid coordinate at the length `s`."
@inline function gridcoordinate(t::Vector{Float64}, s::Float64)
    cell = clamp(searchsortedlast(t, s; rev=last(t) < 0), 1, length(t) - 1)
    @inbounds return (cell - 1 + (s - t[cell]) / (t[cell+1] - t[cell])) * UNIT
end
@inline axislengths(T::TickLengths{N}, u) where {N} = SVector{N,Float64}(ntuple(d -> axislength(T[d], Float64(u[d])), Val(N)))
@inline gridcoordinates(T::TickLengths{N}, s) where {N} = SVector{N,Float64}(ntuple(d -> gridcoordinate(T[d], s[d]), Val(N)))
"Grid position `u` after a step `s`, given as lengths along the axes; a coordinate without a step is not changed."
@inline function movedby(T::TickLengths{N}, u::SVector{N,Float64}, s) where {N}
    v = gridcoordinates(T, axislengths(T, u) + s)
    return SVector{N,Float64}(ntuple(d -> s[d] == 0 ? u[d] : v[d], Val(N)))
end
"Lengths of the initial cell that contains the n-cube (negative along an axis with decreasing ticks)."
@inline celllengths(T::TickLengths{N}, nc::NCube{N}) where {N} =
    SVector{N,Float64}(ntuple(d -> (k = nc.corner[d] >> MAXLEVEL; T[d][k+2] - T[d][k+1]), Val(N)))
"Mean of `celllengths` over the n-cubes that use each point: the unit in which steps and projections at the point are taken."
pointlengths(R::Reconstruction, core::MDBMCore) = pointlengths(length(R.grid), R.simplices, R.cube, core, ticklengths(core))
function pointlengths(np::Int, simplices::Vector{NTuple{D1,Int}}, cube::Vector{Int}, core::MDBMCore{N}, T::TickLengths{N}) where {N,D1}
    L = fill(zero(SVector{N,Float64}), np)
    cnt = zeros(Int, np)
    for (s, ic) in zip(simplices, cube)
        len = celllengths(T, core.ncubes[ic])
        for i in s
            L[i] += len
            cnt[i] += 1
        end
    end
    return [cnt[i] > 0 ? L[i] / cnt[i] : ones(SVector{N,Float64}) for i in eachindex(L)]
end

"Mean of the gradients (in units of `L`, see [`pointlengths`](@ref)) fitted in the n-cubes that use each point."
function vertexgradients(simplices::Vector{NTuple{D1,Int}}, cube::Vector{Int}, core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, T::TickLengths{N}, L::Vector{SVector{N,Float64}}) where {N,Nf,Nc,Nfc,NL,FT,D1}
    G = fill(zero(SMatrix{N,Nfc,FT,NL}), length(L))
    cnt = zeros(Int, length(L))
    for (s, ic) in zip(simplices, cube)
        nc = core.ncubes[ic]
        scale = 2 * UNIT ./ (celllengths(T, nc) .* cubesize(nc))                       # dξ/ds, s: length along the axis
        for i in s
            G[i] += core.data[ic].g .* FT.(scale .* L[i])
            cnt[i] += 1
        end
    end
    for i in eachindex(G)
        cnt[i] > 0 && (G[i] /= cnt[i])
    end
    return G
end

"Gradients of the equations (columns, in units of `pointlengths`) at the points of `R`: the mean of the fitted gradients of the n-cubes that use the point."
function meancubegradients(R::Reconstruction, core::MDBMCore{N,Nf}) where {N,Nf}
    G = vertexgradients(R.simplices, R.cube, core, ticklengths(core), pointlengths(R, core))
    return [SMatrix{N,Nf,Float64}(g[:, SVector{Nf,Int}(ntuple(identity, Val(Nf)))]) for g in G]
end

"""
Values and gradients (columns, in units of `pointlengths`) of the equations at the
positions `grid` of the points of `R`, from stored function values only. In every n-cube that
uses a point the multilinear interpolant of the corner values is taken at the point itself;
with `curvature = true` it is completed, along each axis, by the second difference of the
stored values one cell further out, where they exist (the term the multilinear interpolant
lacks). The mean over the n-cubes is the result. The fitted gradient of an n-cube belongs to
its centre, this one to the point: with the second differences the gradient is of second
order and the value of third order in the cell size.
"""
function pointmodels(grid::Vector{SVector{N,Float64}}, R::Reconstruction, core::MDBMCore{N,Nf}; curvature::Bool=true, L=pointlengths(R, core)) where {N,Nf}
    T = ticklengths(core)
    r = fill(zero(SVector{Nf,Float64}), length(grid))
    A = fill(zero(SMatrix{N,Nf,Float64}), length(grid))
    cnt = zeros(Int, length(grid))
    seen = Set{Tuple{Int,Int}}()
    for (s, ic) in zip(R.simplices, R.cube), i in s
        (i, ic) in seen && continue
        push!(seen, (i, ic))
        ri, Ai = cubemodel(core, T, core.ncubes[ic], grid[i], curvature)
        r[i] += ri
        A[i] += Ai
        cnt[i] += 1
    end
    for i in eachindex(A)
        cnt[i] > 0 && (r[i] /= cnt[i]; A[i] = A[i] .* L[i] / cnt[i])
    end
    return r, A
end
pointgradients(R::Reconstruction, core::MDBMCore; kwargs...) = pointmodels(R.grid, R, core; kwargs...)[2]

function cubemodel(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, T::TickLengths{N}, nc::NCube{N}, u::SVector{N,Float64}, curvature::Bool) where {N,Nf,Nc,Nfc,NL,FT}
    size = cubesize(nc)
    lower = axislengths(T, nc.corner)
    edge = celllengths(T, nc) .* size / UNIT
    t = clamp.((axislengths(T, u) - lower) ./ edge, -0.5, 1.5)   # a point outside the n-cube may lie in a cell of another length
    r = zero(SVector{Nf,Float64})
    J = zero(MMatrix{N,Nf,Float64})
    for b in 0:(1<<N)-1
        key = cornerkey(nc, b)
        v = SVector{Nf,Float64}(fvalue(core, key))
        wall = 1.0
        for e in 1:N
            wall *= ((b >> (e - 1)) & 1) == 1 ? t[e] : 1 - t[e]
        end
        r += wall * v
        for d in 1:N
            upper = ((b >> (d - 1)) & 1) == 1
            wgt = 1.0
            for e in 1:N
                e == d && continue
                wgt *= ((b >> (e - 1)) & 1) == 1 ? t[e] : 1 - t[e]
            end
            J[d, :] += (upper ? wgt : -wgt) / edge[d] * v
            (curvature && !upper) || continue
            dd = seconddifference(core, key, d, size[d], v)
            r -= wgt * t[d] * (1 - t[d]) / 2 * dd
            J[d, :] += wgt * (t[d] - 0.5) / edge[d] * dd
        end
    end
    return r, SMatrix{N,Nf,Float64}(J)
end

# Position on an axis as a number: the parameter itself, or the grid coordinate if the ticks are not real numbers (vectors, poses). Such an
# axis may have a corner at every tick, so there a difference must not reach into the next initial cell.
@inline axisposition(ax::GridAxis{<:Real}, I::Int64) = Float64(axisvalue(ax, I))
@inline axisposition(ax::GridAxis, I::Int64) = I / UNIT
@inline smoothacross(ax::GridAxis{<:Real}, I::Int64) = true
@inline smoothacross(ax::GridAxis, I::Int64) = I & (UNIT - 1) != 0

"""
Second derivative along axis `d`, times the squared length of the edge that starts at `key`,
from the stored values at the two ends of the edge and one edge length beyond them (divided
differences in the physical coordinate, so unequal initial cells are allowed). Zero if neither
outer value can be used.
"""
function seconddifference(core::MDBMCore{N,Nf}, key::PointKey{N}, d::Int, len::Int64, v::SVector{Nf,Float64}) where {N,Nf}
    ax = core.axes[d]
    k1 = Base.setindex(key, key[d] + len, d)
    km = Base.setindex(key, key[d] - len, d)
    kp = Base.setindex(key, key[d] + 2 * len, d)
    x0 = axisposition(ax, key[d])
    x1 = axisposition(ax, k1[d])
    f1 = SVector{Nf,Float64}(fvalue(core, k1))
    slope = (f1 - v) / (x1 - x0)
    acc = zero(SVector{Nf,Float64})
    n = 0
    if haskey(core.fcache, km) && smoothacross(ax, key[d])
        xm = axisposition(ax, km[d])
        acc += 2 * (slope - (v - SVector{Nf,Float64}(fvalue(core, km))) / (x0 - xm)) / (x1 - xm)
        n += 1
    end
    if haskey(core.fcache, kp) && smoothacross(ax, k1[d])
        xp = axisposition(ax, kp[d])
        acc += 2 * ((SVector{Nf,Float64}(fvalue(core, kp)) - f1) / (xp - x1) - slope) / (xp - x0)
        n += 1
    end
    return n == 0 ? acc : acc / n * (x1 - x0)^2
end

"""
Positions of the points of `R` moved onto the zero set of the completed model of
[`pointmodels`](@ref): Newton steps of smallest length, `u ← u - A (AᵀA)⁻¹ r`. No function is
evaluated. A point on the boundary of the examined range stays on it, a point on a constraint
boundary is not moved, and a step longer than half of the smallest n-cube at the point is not
taken.
"""
function correctedgrid(R::Reconstruction, core::MDBMCore{N,Nf}; iterations::Int=2) where {N,Nf}
    grid = copy(R.grid)
    top = ntuple(d -> Float64(Int64(ncells(core.axes[d])) << MAXLEVEL), Val(N))
    limit = fill(Inf, length(grid))
    T = ticklengths(core)
    L = pointlengths(R, core)
    for (s, ic) in zip(R.simplices, R.cube)
        nc = core.ncubes[ic]
        edge = celllengths(T, nc) .* cubesize(nc) / UNIT
        for i in s
            limit[i] = min(limit[i], minimum(edge ./ L[i]) / 2)
        end
    end
    for _ in 1:iterations
        r, A = pointmodels(grid, R, core; L)
        for i in eachindex(grid)
            (R.facedim[i] < 0 || R.twin[i] != i || !isfinite(limit[i])) && continue
            free = SVector{N,Float64}(ntuple(d -> (R.grid[i][d] == 0 || R.grid[i][d] == top[d]) ? 0.0 : 1.0, Val(N)))
            As = A[i] .* free
            M = As' * As
            abs(det(M)) > 1e-300 || continue
            δ = -(As * (M \ r[i]))
            maximum(abs, δ) <= limit[i] || continue
            grid[i] = movedby(T, grid[i], δ .* L[i])
        end
    end
    for i in eachindex(grid)                                       # the two sides of a periodic seam move together
        j = R.twin[i]
        j == i || (grid[i] = R.grid[i] + (grid[j] - R.grid[j]))
    end
    return grid
end

"""
Move every point at which a constraint is negative onto the constraint boundary within the
solution set: the smallest displacement δ with  G_fᵀδ = 0  and  g_cᵀδ = -c  for the violated
constraints (the constraint appended to the equations), with the interpolated constraint value
and the mean fitted gradients at the point. Simplices without a feasible point are dropped.
"""
function snapconstraints!(u::Vector{SVector{N,Float64}}, simplices::Vector{NTuple{D1,Int}}, cube::Vector{Int},
    core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, B::ReconstructionBuilder) where {N,Nf,Nc,Nfc,NL,FT,D1}
    cv = [constraintat(B, core, B.vface[i], u[i]) for i in eachindex(u)]
    feasible0 = [all(>=(0), c) for c in cv]
    T = ticklengths(core)
    L = pointlengths(length(u), simplices, cube, core, T)
    G = vertexgradients(simplices, cube, core, T, L)
    for i in eachindex(u)
        feasible0[i] && continue
        c = cv[i]
        for _ in 1:3                                              # the violated set may change after a move
            any(<(0), c) || break
            mask = SVector{Nfc,Bool}(ntuple(j -> j <= Nf ? true : c[j-Nf] < 0, Val(Nfc)))
            rhs = SVector{Nfc,FT}(ntuple(j -> j <= Nf ? zero(FT) : (c[j-Nf] < 0 ? c[j-Nf] : zero(FT)), Val(Nfc)))
            ok, δ, _, _, _ = minnormpoint(G[i], rhs, mask)
            if !ok                                                # more rows than free dimensions: the constraints alone
                mask = SVector{Nfc,Bool}(ntuple(j -> j > Nf && c[j-Nf] < 0, Val(Nfc)))
                ok, δ, _, _, _ = minnormpoint(G[i], rhs, mask)
                ok || break
            end
            u[i] = movedby(T, u[i], δ .* L[i])
            c += SVector{Nc,FT}(ntuple(l -> dot(G[i][:, Nf+l], δ), Val(Nc)))
        end
    end
    keep = [any(i -> feasible0[i], s) for s in simplices]
    return simplices[keep], cube[keep]
end

"""
    smooth(R::Reconstruction, mdbm; subdivisions = 4, correct = true) -> Reconstruction

Curved version of a reconstructed curve or surface: every segment or triangle is replaced by
`subdivisions` (per edge) pieces on a cubic Bézier curve / triangle that passes through its
vertices and is tangent, there, to the solution set. The control point next to a vertex is a
third of the edge projected onto the tangent space at that vertex (the construction of "PN
triangles", with the projector of the gradients in place of a normal vector, so it holds for
any number of equations). No function is evaluated.

The gradients at the vertices come from the stored values of the n-cubes around each vertex
(`pointmodels`). With `correct = true` the vertices are first moved onto the zero set of the
same local model, which contains the second differences of the stored values: the points of a
reconstruction are roots of linear interpolants, with an error of second order in the cell
size that changes from point to point, and a smooth surface through such points is wavy. After
the correction the error is of third order, also with unequal ticks. `correct = false` keeps the vertices.
At a kink of the solution, or at a corner of an axis whose ticks are vectors, the rounding is wrong; `subdivisions = 1` avoids it. Regions (no equation) and sets of dimension
above 2 are returned unchanged.
# Examples
```julia
sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1.5
problem = solve!(MDBMProblem(sphere, (-2:1.0:2, -2:1.0:2, -2:1.0:2)), 2)
R = reconstruct(problem)
S = smooth(R, problem)                               # corrected points, 4 pieces per edge
maximum(abs(sphere(p...)) for p in R.points)         # second order in the cube size
maximum(abs(sphere(p...)) for p in S.points)         # third order
P = smooth(R, problem; subdivisions = 1)             # the corrected points only
```

See also [`reconstruct`](@ref).
"""
smooth(R::Reconstruction, m::MDBMProblem; kwargs...) = hidden(smooth)(R, m.core; kwargs...)::typeof(R)
function smooth(R::Reconstruction{D1,PT,GT}, core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}; subdivisions::Integer=4, correct::Bool=true) where {D1,PT,GT,N,Nf,Nc,Nfc,NL,FT}
    subdivisions >= 1 || throw(ArgumentError("subdivisions must be at least 1"))
    (Nf == 0 || D1 < 2 || D1 > 3) && return R
    if correct
        grid = correctedgrid(R, core)
        points = PT[ntuple(d -> axisvalue(core.axes[d], x[d]), Val(N)) for x in grid]
        R = Reconstruction{D1,PT,GT}(points, R.facedim, R.simplices, R.cube, R.names, R.twin, grid)
    end
    subdivisions == 1 && return R
    return smoothpatches(R, core, pointgradients(R, core), Int(subdivisions))
end
"`smooth` with given gradients `A[i]` (columns, any scaling of a column, in units of `pointlengths`) at the points of `R`."
function smoothpatches(R::Reconstruction{D1}, core::MDBMCore{N,Nf}, Agrad::Vector{<:SMatrix{N,Nf}}, n::Int) where {D1,N,Nf}
    T = ticklengths(core)
    w = [axislengths(T, x) for x in R.grid]
    L = pointlengths(R, core)
    # projector onto the tangent space of the fitted solution set at every point
    P = map(Agrad) do A
        M = A' * A
        abs(det(M)) > 1e-300 ? SMatrix{N,N,Float64}(I) - A * (M \ A') : SMatrix{N,N,Float64}(I)
    end
    # control point next to vertex a on the edge a-b: a third of the chord, projected onto the tangent space at a
    control(a, b) = w[a] + L[a] .* (P[a] * ((w[b] - w[a]) ./ L[a])) / 3
    newgrid = copy(R.grid)
    edgepoints = Dict{Tuple{Int,Int,Int},Int}()                    # (a, b, k): point at k/n from a towards b, a < b
    function edgepoint(a, b, k)
        a > b && return edgepoint(b, a, n - k)
        k == 0 && return a
        k == n && return b
        return get!(edgepoints, (a, b, k)) do
            t = k / n
            x = (1 - t)^3 * w[a] + 3 * (1 - t)^2 * t * control(a, b) + 3 * (1 - t) * t^2 * control(b, a) + t^3 * w[b]
            push!(newgrid, gridcoordinates(T, x))
            length(newgrid)
        end
    end
    simplices = NTuple{D1,Int}[]
    cube = Int[]
    if D1 == 2
        for (s, ic) in zip(R.simplices, R.cube), k in 1:n
            push!(simplices, (edgepoint(s[1], s[2], k - 1), edgepoint(s[1], s[2], k)))
            push!(cube, ic)
        end
    else
        for (s, ic) in zip(R.simplices, R.cube)
            a, b, c = s
            b210, b120, b201, b102, b021, b012 = control(a, b), control(b, a), control(a, c), control(c, a), control(b, c), control(c, b)
            E = (b210 + b120 + b201 + b102 + b021 + b012) / 6
            b111 = E + (E - (w[a] + w[b] + w[c]) / 3) / 2
            idx = Dict{Tuple{Int,Int},Int}()                       # (i, j): barycentric (n-i-j, i, j)/n
            for i in 0:n, j in 0:n-i
                k = n - i - j
                idx[(i, j)] = if j == 0
                    edgepoint(a, b, i)
                elseif i == 0
                    edgepoint(a, c, j)
                elseif k == 0
                    edgepoint(b, c, j)
                else
                    sa, sb, sc = k / n, i / n, j / n
                    x = sa^3 * w[a] + sb^3 * w[b] + sc^3 * w[c] + 3 * sa^2 * sb * b210 + 3 * sa * sb^2 * b120 + 3 * sa^2 * sc * b201 +
                        3 * sa * sc^2 * b102 + 3 * sb^2 * sc * b021 + 3 * sb * sc^2 * b012 + 6 * sa * sb * sc * b111
                    push!(newgrid, gridcoordinates(T, x))
                    length(newgrid)
                end
            end
            for i in 0:n-1, j in 0:n-1-i
                push!(simplices, (idx[(i, j)], idx[(i + 1, j)], idx[(i, j + 1)]))
                push!(cube, ic)
                if i + j < n - 1
                    push!(simplices, (idx[(i + 1, j)], idx[(i + 1, j + 1)], idx[(i, j + 1)]))
                    push!(cube, ic)
                end
            end
        end
    end
    points = [ntuple(d -> axisvalue(core.axes[d], x[d]), Val(N)) for x in newgrid]
    nnew = length(newgrid) - length(R.grid)
    return Reconstruction{D1,eltype(points),SVector{N,Float64}}(points, vcat(R.facedim, fill(Int8(-2), nnew)), simplices, cube, R.names,
        vcat(R.twin, length(R.twin)+1:length(newgrid)), newgrid)
end

"""
    polylines(R::Reconstruction) -> Vector{Vector{Int}}

The branches of a reconstructed curve as ordered chains of point indices: `R.points[line]` are the
points of one branch in order. A closed branch ends with its first index. A chain ends at a free
end, at the border of the box, or at a point where more than two segments meet (a branching or
crossing); the chains that meet there all contain that point. Across the seam of a periodic
parameter a chain continues: the two copies of the seam point follow each other.

```julia
R = reconstruct(problem)
for line in polylines(R)
    xs = [R.points[i][1] for i in line]      # one coordinate along the branch
end
```
"""
function polylines(R::Reconstruction{2})
    root(i) = R.twin[i]
    inc = Dict{Int,Vector{Int}}()                       # canonical point -> its segments
    for (j, (a, b)) in enumerate(R.simplices)
        root(a) == root(b) && continue                  # a segment of zero length
        push!(get!(inc, root(a), Int[]), j)
        push!(get!(inc, root(b), Int[]), j)
    end
    used = falses(length(R.simplices))
    lines = Vector{Int}[]
    function walk(start::Int, j::Int)
        line = Int[]
        c = start
        while true
            used[j] = true
            a, b = R.simplices[j]
            root(a) == c || ((a, b) = (b, a))
            (isempty(line) || line[end] != a) && push!(line, a)
            push!(line, b)
            c = root(b)
            (length(inc[c]) == 2 && c != start) || break
            k = findfirst(i -> !used[i], inc[c])
            k === nothing && break
            j = inc[c][k]
        end
        push!(lines, line)
    end
    for c in sort!(collect(keys(inc)))                  # open branches: from every end and branching point
        length(inc[c]) == 2 && continue
        for j in inc[c]
            used[j] || walk(c, j)
        end
    end
    for j in eachindex(R.simplices)                     # what is left are closed branches
        (used[j] || root(R.simplices[j][1]) == root(R.simplices[j][2])) && continue
        walk(root(R.simplices[j][1]), j)
    end
    return lines
end
polylines(R::Reconstruction) = throw(ArgumentError("polylines needs a reconstructed curve (segments); this reconstruction has simplices of $(length(first(R.simplices, 1)) == 0 ? "another" : length(R.simplices[1])) points"))

"""
    boundaryfacets(R::Reconstruction)

The facets (simplices of one dimension less, as sorted index tuples) that belong to exactly
one simplex: the boundary of the reconstructed set. For a closed curve or surface inside the
domain it is empty; anything else there is a gap. Points that are identical across the seam
of a periodic parameter count as one (`R.twin`), so a set that closes through the seam is closed.
# Examples
```julia
R = reconstruct(problem)
ends = boundaryfacets(R)            # for a curve: the 1-tuples of the end points
isempty(ends)                       # true for a closed curve inside the box
[R.points[e[1]] for e in ends]      # where the curve leaves the box (or has a gap)
```

See also [`polylines`](@ref).
"""
boundaryfacets(R::Reconstruction{D1}) where {D1} = _boundaryfacets(R, Val(D1 - 1))
function _boundaryfacets(R::Reconstruction{D1}, ::Val{D0}) where {D1,D0}
    count = Dict{NTuple{D0,Int},Int}()
    for s in R.simplices, skip in 1:D1
        f = NTuple{D0,Int}(sort!([R.twin[s[j]] for j in 1:D1 if j != skip]))
        count[f] = get(count, f, 0) + 1
    end
    return sort!([f for (f, c) in count if c == 1])
end

"""
    interpolatesidedata(mdbm, R::Reconstruction; metric = defaultsidemetric) -> Vector{Float64}

The stored side data at the points of a reconstruction, for colouring it: for every simplex the
values stored at the corners of its n-cube are interpolated multilinearly to its points, and a
point used by several n-cubes gets the mean. Nothing is evaluated. `NaN` where no value exists.
In an n-cube with missing corners the least-squares plane through the values stored at its
corners and one cube size further out is used instead, which reproduces a linear quantity up to
the boundary of the region.

# Examples
```julia
R = reconstruct(problem)
amplitude = interpolatesidedata(problem, R; metric = v -> v.amplitude)
mdbmplot(R; color = amplitude)              # with a Makie backend loaded
```

See also [`getsidedata`](@ref).
"""
function interpolatesidedata(m::MDBMProblem{N}, R::Reconstruction; metric=defaultsidemetric) where {N}
    core = m.core
    acc = zeros(length(R.grid))
    cnt = zeros(Int, length(R.grid))
    ts = SVector{N,Float64}[]
    vs = Float64[]
    for (s, ic) in zip(R.simplices, R.cube)
        nc = core.ncubes[ic]
        vals = ntuple(b -> sidevalue(m, cornerkey(nc, b - 1), metric), Val(1 << N))
        nv = count(!isnan, vals)
        if nv < (1 << N)
            # corners are missing (infeasible ones): also use the values stored one cube size further out
            empty!(ts)
            empty!(vs)
            for J in CartesianIndices(ntuple(_ -> -1:2, Val(N)))
                key = ntuple(d -> nc.corner[d] + J[d] * (UNIT >> nc.level[d]), Val(N))
                v = sidevalue(m, key, metric)
                isnan(v) && continue
                push!(ts, SVector{N,Float64}(ntuple(d -> Float64(J[d]), Val(N))))
                push!(vs, v)
            end
            isempty(vs) && continue
        end
        for i in s
            u = R.grid[i]
            t = SVector{N,Float64}(ntuple(d -> clamp((u[d] - nc.corner[d]) / (UNIT >> nc.level[d]), 0.0, 1.0), Val(N)))
            acc[i] += nv == (1 << N) ? multilinearvalue(vals, t) : planevalue(ts, vs, t)
            cnt[i] += 1
        end
    end
    return [cnt[i] > 0 ? acc[i] / cnt[i] : NaN for i in eachindex(acc)]
end

@inline sidevalue(m::MDBMProblem, key, metric) = (v = get(m.sidecache, key, nothing); v === nothing ? NaN : Float64(metric(v)))

# Multilinear interpolant of the corner values of an n-cube at the local position t ∈ [0,1]^N.
function multilinearvalue(vals::NTuple{M,Float64}, t::SVector{N,Float64}) where {M,N}
    r = 0.0
    for b in 0:M-1
        w = 1.0
        for d in 1:N
            w *= ((b >> (d - 1)) & 1) == 1 ? t[d] : 1 - t[d]
        end
        r += w * vals[b+1]
    end
    return r
end

# Least-squares plane through the values `vs` at the local positions `ts`, evaluated at `t`. It
# reproduces a linear function; a direction in which the positions do not vary gets no slope.
function planevalue(ts::Vector{SVector{N,Float64}}, vs::Vector{Float64}, t::SVector{N,Float64}) where {N}
    tm = sum(ts) / length(ts)
    vm = sum(vs) / length(vs)
    A = zero(SMatrix{N,N,Float64})
    rhs = zero(SVector{N,Float64})
    for (ti, vi) in zip(ts, vs)
        dt = ti - tm
        w = 1 / (1 + sum(abs2, ti - t))              # the nearer values count more
        A += w * dt * dt'
        rhs += w * dt * (vi - vm)
    end
    grad = (A + 1e-9 * SMatrix{N,N,Float64}(I)) \ rhs
    return vm + dot(grad, t - tm)
end
