"""
    refine!(mdbm; directions = :all, refinementratio = 1.0, abstol = 0.0, selection = :minmax,
            maxleveldiff = 1, globalleveldiff = 0, jumpcheck = 0)

Halve the selected cubes along `directions`. The children are not evaluated; call
[`interpolate!`](@ref) afterwards. Returns the number of cubes that were split.

`directions`:
- `:all` — every axis;
- `:auto` — for each cube the axes whose halving reduces its error most. Needs the option
  `directional = true` in `interpolate!` and `checkneighbour!` (`solve!` sets it); a cube without
  that information is halved along every axis;
- a list of axes, as numbers or names (`[2, 3]`, `[:w, :omega]`) — these axes in every selected
  cube (an axis may be repeated). The error along the other axes is not reduced.

With `refinementratio = 1` and `abstol = 0` every cube is split. Otherwise a cube is split
if its error indicator is at least `abstol` and at least the threshold of the rule
`selection`:
- `:minmax`  — `r·min + (1-r)·max` of the errors (`r = refinementratio`),
- `:meanmax` — `r·mean + (1-r)·max`,
- `:count`   — the largest `r` fraction of the cubes.

`also`: a vector of flags, one per n-cube; flagged n-cubes are split in addition (used by
`solve!` for the refinement driven by the side data).

`jumpcheck = k > 0`: an n-cube whose sign change comes from a jump or a pole of the function
(see [`jumpcubes`](@ref), with `levels = k`) is not split.

Level balancing (only relevant when not every cube is split):
Grading needs n-cubes that are halved along every axis; it is switched off for other `directions`.
- `maxleveldiff > 0`: a cube that touches a cube more than `maxleveldiff` levels finer is
  split as well (`1` gives the usual 2:1 grading); `0` switches it off;
- `globalleveldiff > 0`: no cube stays more than that many levels behind the finest one.
# Examples
```julia
problem = MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3:1.0:3, -3:1.0:3))
interpolate!(problem)                       # evaluate and fit the initial n-cubes
for _ in 1:4
    refine!(problem)                        # halve every bracketing n-cube
    interpolate!(problem)                   # evaluate the new corners, fit, drop the rest
end
refine!(problem; directions = [1])          # halve along the first parameter only
interpolate!(problem)
for _ in 1:4                                # only the axes that need it
    refine!(problem; directions = :auto, abstol = 1e-3)
    interpolate!(problem; directional = true)
end
```

See also [`solve!`](@ref), [`interpolate!`](@ref), [`checkneighbour!`](@ref).
"""
refine!(m::MDBMProblem; kwargs...) = hidden(refine!)(m.core; kwargs...)::Int
function refine!(m::MDBMCore; kwargs...)
    n, children = split!(m; kwargs...)
    appendunfitted!(m, children)
    return n
end
"The work of `refine!`; the children are returned and not stored (`solve!` fits them directly)."
split!(m::MDBMCore; directions=:all, kwargs...) = split!(m, splitrounds(m, directions); kwargs...)
function split!(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, rounds::Union{Symbol,Vector{UInt16}}; refinementratio::Real=1.0, abstol::Real=0.0,
    selection::Symbol=:minmax, maxleveldiff::Integer=1, globalleveldiff::Integer=0,
    also::Union{Nothing,AbstractVector{Bool}}=nothing, jumpcheck::Integer=0) where {N,Nf,Nc,Nfc,NL,FT}
    isotropic(m, rounds) || (maxleveldiff = 0)
    n = length(m.ncubes)
    sel = copy(m.fitted)
    if refinementratio < 1 || abstol > 0
        errs = FT[d.err for d in m.data]
        fin = [sel[i] && isfinite(errs[i]) for i in 1:n]
        if any(fin)
            e = errs[fin]
            r = FT(refinementratio)
            thr = if selection === :minmax
                r * minimum(e) + (1 - r) * maximum(e)
            elseif selection === :meanmax
                r * (sum(e) / length(e)) + (1 - r) * maximum(e)
            elseif selection === :count
                partialsort!(e, clamp(ceil(Int, length(e) * r), 1, length(e)); rev=true)
            else
                throw(ArgumentError("unknown selection rule $selection"))
            end
            for i in 1:n
                fin[i] && (sel[i] = errs[i] >= thr && errs[i] >= abstol)
            end
        end
    end
    if also !== nothing                                 # n-cubes selected by another criterion (side data)
        for i in 1:n
            m.fitted[i] && also[i] && (sel[i] = true)
        end
    end
    if jumpcheck > 0 && Nf > 0
        threaded(i -> (@inbounds sel[i] && isjump(m, i, jumpcheck) && (sel[i] = false)), n, PARALLELCUBES)
    end
    if !all(sel)
        spread = maximum(nc -> maximum(nc.level), m.ncubes) - minimum(nc -> maximum(nc.level), m.ncubes)
        maxleveldiff > 0 && spread + 1 > maxleveldiff && balance!(sel, m, maxleveldiff)
        if globalleveldiff > 0
            top = maximum(i -> maximum(m.ncubes[i].level) + sel[i], 1:n)
            for i in 1:n
                m.fitted[i] && maximum(m.ncubes[i].level) < top - globalleveldiff && (sel[i] = true)
            end
        end
    end
    if rounds === :auto
        # the axes found by the fit; a cube selected by the side data is halved along every axis
        masks = UInt16[m.data[i].axes for i in 1:n]
        also === nothing || (masks[also] .= allaxes(Val(N)))
        for i in 1:n
            sel[i] && !cansplit(m.ncubes[i], masks[i]) && (sel[i] = false)
        end
        idx = findall(sel)
        return splitcubes!(m, idx, masks[idx]; each=true)
    end
    for i in 1:n
        sel[i] && !all(mask -> cansplit(m.ncubes[i], mask), rounds) && (sel[i] = false)
    end
    return splitcubes!(m, findall(sel), rounds)
end

@inline cansplit(nc::NCube{N}, mask::UInt16) where {N} = all(d -> !hasaxis(mask, d) || nc.level[d] < MAXLEVEL, 1:N)

"`directions` as `:auto` or a list of bit masks of axes that are halved one after the other (a repeated axis needs several)."
splitrounds(m::MDBMProblem, directions) = splitrounds(m.core, directions)
function splitrounds(m::MDBMCore{N}, directions) where {N}
    directions === :auto && return :auto
    directions === :all && return UInt16[allaxes(Val(N))]
    (directions isa Symbol || directions isa Integer) && (directions = (directions,))
    directions isa AbstractString && (directions = (Symbol(directions),))
    rounds = UInt16[]
    for a in directions
        d = a isa Integer ? Int(a) : findfirst(ax -> ax.name === Symbol(a), collect(m.axes))
        (d !== nothing && 1 <= d <= N) || throw(ArgumentError("directions: there is no axis $a; use :auto, :all, or a list of " *
                                                             "axis numbers (1 to $N) or names ($(join([ax.name for ax in m.axes], ", ")))"))
        k = findfirst(r -> !hasaxis(r, d), rounds)
        k === nothing ? push!(rounds, UInt16(1) << (d - 1)) : (rounds[k] |= UInt16(1) << (d - 1))
    end
    isempty(rounds) && throw(ArgumentError("directions is empty"))
    return rounds
end
"Every axis is halved equally often."
isotropic(::MDBMCore{N}, rounds) where {N} = rounds !== :auto && all(==(allaxes(Val(N))), rounds)

"""
Halve the n-cubes `idx`. `masks` are the rounds of axes that are halved, one after the other, in all
of them; with `each = true` there is one round and `masks[k]` belongs to the n-cube `idx[k]`
(`directions = :auto`). The n-cubes are removed; returns their number and the children.
"""
function splitcubes!(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, idx::Vector{Int}, masks::Vector{UInt16}; each::Bool=false) where {N,Nf,Nc,Nfc,NL,FT}
    isempty(idx) && return 0, Candidates{N,Nfc,FT,NL}()
    function parent(k)
        dt = m.data[idx[k]]
        return m.ncubes[idx[k]], dt.node, SplitRecord{N,Nfc,FT,NL}(dt.p, dt.fbar, dt.g, dt.err, dt.rng, dt.trng, dt.dd)
    end
    children = splitround!(m.tree, parent, length(idx), each ? masks : fill(masks[1], length(idx)))
    each || for mask in @view masks[2:end]
        # the n-cubes between two halvings were not fitted: they get the model of the one that was, in their coordinates
        cubes, nodes = children.cubes, children.nodes
        function between(k)
            s = seedof(m.tree, cubes[k], nodes[k])
            nanf = SVector{Nfc,FT}(ntuple(_ -> FT(NaN), Val(Nfc)))
            return cubes[k], nodes[k], SplitRecord{N,Nfc,FT,NL}(s.parent, s.pfbar, s.pg, s.perr, nanf, nanf, s.dd)
        end
        children = splitround!(m.tree, between, length(cubes), fill(mask, length(cubes)))
    end
    if length(idx) == length(m.ncubes)
        foreach(empty!, (m.ncubes, m.data, m.fitted))
    else
        foreach(v -> deleteat!(v, idx), (m.ncubes, m.data, m.fitted))
    end
    return length(idx), children
end

# Halve n n-cubes once: `parent(k)` gives the n-cube, its node and its record. The places of the children in the arrays are
# known in advance, so that the blocks can be written on several threads.
function splitround!(tree::CubeTree{N,Nfc,FT,NL}, parent::F, n::Int, masks::Vector{UInt16}) where {N,Nfc,FT,NL,F}
    offset = Vector{Int}(undef, n)                             # children of the n-cubes before
    total = 0
    for k in 1:n
        offset[k] = total
        total += 1 << count_ones(masks[k])
    end
    n0, r0 = length(tree.nodes), length(tree.records)
    n0 + total <= typemax(Int32) || error("too many n-cubes for the tree (2^31)")
    resize!(tree.nodes, n0 + total)
    resize!(tree.records, r0 + n)
    cubes, nodes = Vector{NCube{N}}(undef, total), Vector{Int32}(undef, total)
    overblocks(n) do block
        @inbounds for k in block
            nc, i, record = parent(k)
            o, mask, v = offset[k], masks[k], tree.nodes[i]
            tree.records[r0+k] = record
            tree.nodes[i] = Node(v.parent, n0 + o + 1, r0 + k, mask, v.state)
            for r in 0:(1<<count_ones(mask))-1                 # the first axis changes slowest
                tree.nodes[n0+o+r+1] = Node(i)
                nodes[o+r+1] = n0 + o + r + 1
                cubes[o+r+1] = childcube(nc, mask, r)
            end
        end
    end
    return Candidates{N,Nfc,FT,NL}(cubes, nodes, Bool[], SMatrix{N,Nfc,FT,NL}[])
end

"""
Extend the selection `sel` so that, after the split, no cube touches (face, edge or corner)
a cube more than `maxdiff` levels finer. Coarser neighbours are found from the finer side
through the ancestors of the shifted cube.
"""
function balance!(sel::Vector{Bool}, m::MDBMCore{N}, maxdiff::Integer) where {N}
    isempty(m.ncubes) && return sel
    # A cube can only be more than `maxdiff` levels finer than a touching cube (all of which are
    # at least at the coarsest level) if its level after the split exceeds coarsest + maxdiff.
    # Only those cubes start the search; cubes selected on the way are added to the queue as
    # before. The result is the same as with every cube in the queue; on a mesh with a narrow
    # spread of levels (smooth sets, uniform refinement) the queue is empty and nothing is built.
    minlev = minimum(nc -> maximum(nc.level), m.ncubes)
    queue = [i for i in eachindex(m.ncubes) if maximum(m.ncubes[i].level) + sel[i] > minlev + maxdiff]
    isempty(queue) && return sel
    index = zeros(Int32, length(m.tree.nodes))           # node -> n-cube of the list
    for i in eachindex(m.ncubes)
        index[m.data[i].node] = i
    end
    offsets = [Tuple(I) .- 2 for I in CartesianIndices(ntuple(_ -> 3, Val(N))) if any(!=(2), Tuple(I))]
    while !isempty(queue)
        i = pop!(queue)
        nc = m.ncubes[i]
        li = maximum(nc.level) + sel[i]
        for off in offsets
            nb = shifted(m, nc, off)
            nb === nothing && continue
            n, a = locate(m.tree, nb, Int(m.data[i].node), nc)
            j = Int(index[n])                            # a larger n-cube of the list that contains the shifted one
            (j == 0 || a == nb || !m.fitted[j] || sel[j]) && continue
            if li - maximum(a.level) > maxdiff && evenlycoarser(a, nb)
                sel[j] = true
                push!(queue, j)
            end
        end
    end
    return sel
end
"`b` is `a` after halving every axis equally often."
@inline evenlycoarser(a::NCube{N}, b::NCube{N}) where {N} = all(ntuple(d -> b.level[d] - a.level[d] == b.level[1] - a.level[1], Val(N)))

"""
    balancestep!(mdbm; maxleveldiff = 1) -> number of n-cubes split

One pass of level grading on its own: split every evaluated n-cube that touches an n-cube
more than `maxleveldiff` levels finer (no error criterion). The children are not evaluated;
call [`interpolate!`](@ref) afterwards, and repeat until it returns 0 (a pass reduces a
level difference by one). Used by `solve!` with `balancecheck = :end`. For n-cubes that were
always halved along every axis.
"""
balancestep!(m::MDBMProblem; kwargs...) = hidden(balancestep!)(m.core; kwargs...)::Int
function balancestep!(m::MDBMCore{N}; maxleveldiff::Integer=1) where {N}
    maxleveldiff > 0 || return 0
    sel = fill(false, length(m.ncubes))
    balance!(sel, m, maxleveldiff)
    for i in eachindex(sel)
        sel[i] && !cansplit(m.ncubes[i], allaxes(Val(N))) && (sel[i] = false)
    end
    n, children = splitcubes!(m, findall(sel), [allaxes(Val(N))])
    appendunfitted!(m, children)
    return n
end

"""
Range (largest minus smallest value) of each equation over the corners of `nc`; `nothing` if a
corner is not stored. `trim = true` (two or more parameters): without the one corner that is
farthest out, so that a single corner next to a pole does not decide the range.
"""
function cornerrange(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}; trim::Bool=false) where {N,Nf,Nc,Nfc,NL,FT}
    inf = SVector{Nf,FT}(ntuple(_ -> FT(Inf), Val(Nf)))
    lo1, lo2, hi1, hi2 = inf, inf, -inf, -inf             # smallest two and largest two values
    for b in 0:(1<<N)-1
        v = get(m.fcache, cornerkey(nc, b), nothing)
        v === nothing && return nothing
        lo2 = ifelse.(v .< lo1, lo1, min.(lo2, v))
        lo1 = min.(lo1, v)
        hi2 = ifelse.(v .> hi1, hi1, max.(hi2, v))
        hi1 = max.(hi1, v)
    end
    (trim && N >= 2) || return hi1 - lo1
    return min.(hi2 - lo1, hi1 - lo2)
end

"""
Range of the corner values of the n-cube `nc` with the node `n` (trimmed or not): stored when it was split, else
from its corners; `nothing` if unknown.
"""
@inline function storedrange(m::MDBMCore, n::Integer, nc::NCube, trim::Bool)
    r = n == 0 ? Int32(0) : @inbounds m.tree.nodes[n].record
    (r == 0 || !all(isfinite, @inbounds m.tree.records[r].rng)) && return cornerrange(m, nc; trim=trim)
    return @inbounds firstequations(m, trim ? m.tree.records[r].trng : m.tree.records[r].rng)
end
@inline firstequations(::MDBMCore{N,Nf}, v::SVector) where {N,Nf} = SVector{Nf}(ntuple(j -> v[j], Val(Nf)))

"The node of the ancestor `a` of the n-cube `nc` with the node `n`; 0: the n-cubes were not split in this way."
@inline function ancestornode(t::CubeTree, n::Integer, nc::NCube, a::NCube)
    n = Int(n)
    @inbounds while nc != a
        n = Int(t.nodes[n].parent)
        n == 0 && return 0
        nc = parentof(nc, t.nodes[n].axes)
        contains(a, nc) || return 0
    end
    return n
end

"""
Range `rc` of the function over the corners of `nc` divided by that over its ancestor `levels`
levels up (trimmed, see `cornerrange`), the largest over the equations; `NaN` if the
ancestor's range is not known. About `2^-levels` at a root of a smooth function, 1 at a
jump, more than 1 at a pole.
"""
function rangeratio(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, rc, a::Union{Nothing,NCube{N}}, n::Integer, nc::NCube{N}) where {N,Nf,Nc,Nfc,NL,FT}
    (a === nothing || rc === nothing || !all(isfinite, rc)) && return FT(NaN)
    ra = storedrange(m, ancestornode(m.tree, n, nc, a), a, true)
    ra === nothing && return FT(NaN)
    r = FT(NaN)
    for j in 1:Nf
        if isfinite(ra[j]) && ra[j] > 0
            q = rc[j] / ra[j]
            r = isnan(r) ? q : max(r, q)
        end
    end
    return r
end

"""
The range of the function over the corners has not halved in `levels` levels, neither for the
`i`-th n-cube nor for its parent.
"""
function isjump(m::MDBMCore{N}, i::Integer, levels::Integer) where {N}
    nc, n = m.ncubes[i], m.data[i].node
    rc = firstequations(m, m.data[i].rng)
    all(isfinite, rc) || (rc = cornerrange(m, nc))
    if !all(==(nc.level[1]), nc.level)
        rc === nothing && return false
        flatrange(m, rc, n, nc, levels) || return false
        p = m.tree.nodes[n].parent
        p == 0 && return false
        np = parentof(nc, m.tree.nodes[p].axes)
        rp = storedrange(m, p, np, false)
        return rp !== nothing && flatrange(m, rp, p, np, levels)
    end
    rangeratio(m, rc, ancestor(nc, levels), n, nc) >= 0.5 || return false
    p = ancestor(nc, 1)
    p === nothing && return false
    rp = storedrange(m, ancestornode(m.tree, n, nc, p), p, false)
    return rangeratio(m, rp, ancestor(p, levels), n, nc) >= 0.5
end

"""
The range of the function over the corners of the `i`-th n-cube is at least 1.5 times the range over one of the
n-cubes that were halved on the way to it, as at a pole. It needs one halving only, where `isjump` needs several.
"""
function growsrange(m::MDBMCore{N,Nf}, i::Integer) where {N,Nf}
    a, rc = m.ncubes[i], m.data[i].rng
    all(isfinite, rc) || return false
    n = m.tree.nodes[m.data[i].node].parent
    while n != 0
        a = parentof(a, m.tree.nodes[n].axes)
        ra = storedrange(m, n, a, false)
        ra !== nothing && any(j -> 0 < ra[j] <= rc[j] / 1.5, 1:Nf) && return true
        n = m.tree.nodes[n].parent
    end
    return false
end

# The same question for an n-cube whose axes were not halved equally often. Halving an axis along which
# the function hardly changes does not reduce the range, so the number of halvings says nothing: the
# n-cube is compared with the closest ancestor for which a linear function with the ancestor's own
# gradient predicts at most 2^-levels of its range (with equally halved axes: `levels` levels up).
function flatrange(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, rc, n::Integer, nc::NCube{N}, levels::Integer) where {N,Nf,Nc,Nfc,NL,FT}
    a = nc
    k = 0
    n = m.tree.nodes[n].parent
    while n != 0
        a = parentof(a, m.tree.nodes[n].axes)
        p, n = n, m.tree.nodes[n].parent
        k += 1
        k * N >= levels || continue
        ra = storedrange(m, p, a, true)
        ra === nothing && continue
        flat = false                                     # a smooth function: the range has shrunk, here already
        for j in 1:Nf
            (isfinite(rc[j]) && isfinite(ra[j]) && ra[j] > 0 && rc[j] >= ra[j] / 2) && (flat = true)
        end
        flat || return false
        share = cornergradient(m, p, a)
        share === nothing && return false
        done = true
        for j in 1:Nf
            total = sum(abs, share[:, j])
            left = leftover(share, j, a.level, nc.level)
            left <= ldexp(total, -levels) * (1 + FT(1e-6)) || (done = false)
        end
        done && return true
    end
    return false
end
@inline leftover(share::SMatrix{N,Nf,FT}, j::Int, la::NTuple{N,Int8}, ln::NTuple{N,Int8}) where {N,Nf,FT} =
    sum(ntuple(d -> ldexp(abs(share[d, j]), Int(la[d]) - Int(ln[d])), Val(N)))
function cornergradient(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, n::Integer, nc::NCube{N}) where {N,Nf,Nc,Nfc,NL,FT}
    r = m.tree.nodes[n].record
    if r != 0 && all(isfinite, m.tree.records[r].rng)     # from its fit
        return SMatrix{N,Nf,FT}(ntuple(i -> @inbounds(m.tree.records[r].g[i]), Val(N * Nf)))
    end
    G = zero(SMatrix{N,Nf,FT})
    for b in 0:(1<<N)-1
        v = get(m.fcache, cornerkey(nc, b), nothing)
        v === nothing && return nothing
        G += cornersign(Val(N), FT, b) * v'
    end
    return G
end
