"Sign condition of the equations (and feasibility of the constraints) on one face of a cube, given by the cube or its corner values."
facesignchange(m::MDBMCore, nc::NCube, dir::Int, upper::Bool) = facesignchange(m, cornervalues(m, nc), dir, upper)
function facesignchange(m::MDBMCore{N,Nf,Nc,Nfc}, vals::Tuple, dir::Int, upper::Bool) where {N,Nf,Nc,Nfc}
    anypos = zero(SVector{Nfc,Bool})
    anyneg = zero(SVector{Nfc,Bool})
    for b in 0:(1<<N)-1
        (((b >> (dir - 1)) & 1) == 1) == upper || continue
        @inbounds v = vals[b+1]
        anypos = anypos .| (v .>= 0)
        anyneg = anyneg .| (v .<= 0)
    end
    for j in 1:Nf
        (anypos[j] & anyneg[j]) || return false
    end
    for j in Nf+1:Nfc
        anypos[j] || return false
    end
    return true
end

"Shift the cube by `offset` cube sizes; `nothing` if it leaves a non-periodic range."
function shifted(m::MDBMCore{N}, nc::NCube{N}, offset::NTuple{N,Int}) where {N}
    cor = nc.corner
    for d in 1:N
        offset[d] == 0 && continue
        s = UNIT >> nc.level[d]
        c = cor[d] + offset[d] * s
        span = Int64(ncells(m.axes[d])) << MAXLEVEL
        if m.axes[d].periodic
            c = mod(c, span)
        elseif c < 0 || c + s > span
            return nothing
        end
        cor = Base.setindex(cor, c, d)
    end
    return NCube{N}(cor, nc.level)
end

"""
    checkneighbour!(mdbm; neighbourmode = :signchange, maxiteration = 0, jumpcheck = 0, kwargs...)

Continuation-like search for lost parts of the solution: the neighbours of the bracketing
cubes are examined front by front until no new bracketing cube is found (or
`maxiteration` fronts, if positive). Every front is evaluated as one batch.

`neighbourmode`:
- `:signchange` — only across the faces on which every equation changes sign,
- `:facing`     — all `2N` face neighbours,
- `:all`        — all `3^N - 1` touching neighbours.

With `jumpcheck = k > 0` the n-cubes that [`jumpcubes`](@ref) flags (with `levels = k`) do not
start a search: a frozen false branch is not extended by n-cubes without history.

A neighbour is examined with the size of the cube from which it is reached, or the part of it that
was not examined before where the cubes have different shapes. With `directional = true` (see
[`FitOptions`](@ref)) it takes over the error estimate along the axes from that cube.

Returns the number of cubes added. Other keywords: see [`FitOptions`](@ref).
# Examples
```julia
solve!(problem, 5; neighbourcheck = :never)
added = checkneighbour!(problem)                          # the default search
added = checkneighbour!(problem; neighbourmode = :all)    # a wider one, if parts are still missing
```

See also [`solve!`](@ref) (keywords `neighbourcheck`, `neighbourmode`).
"""
function checkneighbour!(m::MDBMProblem; neighbourmode::Symbol=:signchange, maxiteration::Integer=0, jumpcheck::Integer=0, kwargs...)
    hidden(checkneighbour!)(erased(m), fitoptions(; also=(:neighbourmode, :maxiteration, :jumpcheck), interpolationorder=defaultorder(m), kwargs...); neighbourmode=neighbourmode,
        maxiteration=maxiteration, jumpcheck=jumpcheck)::Int
end
function checkneighbour!(m::MDBMProblem{N,Nf,Nc,Nfc,NL,FT}, opt::FitOptions; neighbourmode::Symbol=:signchange,
    maxiteration::Integer=0, jumpcheck::Integer=0) where {N,Nf,Nc,Nfc,NL,FT}
    neighbourmode in (:signchange, :facing, :all) || throw(ArgumentError("unknown neighbour mode $neighbourmode"))
    jumpcheck >= 0 || throw(ArgumentError("jumpcheck must be ≥ 0, got $jumpcheck"))
    core = m.core
    seeds = copy(core.fitted)
    if jumpcheck > 0 && Nf > 0
        threaded(i -> (@inbounds seeds[i] && isjump(core, i, jumpcheck) && (seeds[i] = false)), length(seeds), PARALLELCUBES)
    end
    front = findall(seeds)
    # n-cubes that wait for their evaluation: one that is reached by the search is evaluated here
    waiting = Dict{Int32,Int}()
    all(core.fitted) || for i in eachindex(core.fitted)
        core.fitted[i] || (waiting[core.data[i].node] = i)
    end
    taken = Int[]
    active = falses(0)
    added = 0
    it = 0
    while !isempty(front) && (maxiteration == 0 || it < maxiteration)
        it += 1
        c = neighbourcandidates(core, front, active, waiting, taken, neighbourmode, opt.directional)
        isempty(c) && break
        accepted = stage!(m, c, opt, :neighbour)
        isempty(active) || activate!(active, core.tree, view(core.data, accepted))
        added += length(accepted)
        front = collect(accepted)
    end
    if !isempty(taken)
        sort!(taken)
        deleteat!(core.ncubes, taken)
        deleteat!(core.data, taken)
        deleteat!(core.fitted, taken)
    end
    return added
end

"The faces with a sign change as a bit mask: bit 2(d-1) + upper."
@inline function sidemask(core::MDBMCore{N}, vals) where {N}
    m = UInt32(0)
    for d in 1:N, upper in (false, true)
        m |= UInt32(facesignchange(core, vals, d, upper)) << (2 * (d - 1) + upper)
    end
    return m
end

"""
Parts of the neighbours of the n-cubes `front` (their numbers) that were not examined yet, with what they need for
the fit. `active` (one flag per node of the tree: a current n-cube) is filled when it is needed for the first time.
"""
function neighbourcandidates(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, front::Vector{Int}, active::BitVector, waiting::Dict{Int32,Int},
    taken::Vector{Int}, mode::Symbol, directional::Bool) where {N,Nf,Nc,Nfc,NL,FT}
    c = Candidates{N,Nfc,FT,NL}()
    tree = core.tree
    found = Tuple{Int,NCube{N}}[]
    unknown = SMatrix{N,Nfc,FT,NL}(ntuple(_ -> FT(Inf), Val(NL)))
    function add(n, cube, inherits, dd)
        setstate!(tree, n, WAITING)
        push!(c.cubes, cube)
        push!(c.nodes, n)
        push!(c.inherits, inherits)
        push!(c.dd, dd)
        return
    end
    # `nb`: the n-cube `i` shifted by `off`; `n`, `a`: the smallest one of the tree that contains it
    @inline function examine(i, off, nb, n, a)
        a == nb && tree.nodes[n].state != 0 && return     # examined, or on the list already
        dt = core.data[i]
        # the leaves of the tree that touch the cube inside the shifted cube
        s = cubesize(nb)
        lo = ntuple(d -> off[d] < 0 ? nb.corner[d] + s[d] - 1 : nb.corner[d], Val(N))
        hi = ntuple(d -> off[d] > 0 ? nb.corner[d] + 1 : nb.corner[d] + s[d], Val(N))
        for (n, leaf) in leavesin!(empty!(found), tree, n, a, lo, hi)
            state = tree.nodes[n].state
            state & WAITING != 0 && continue
            if !isempty(waiting) && (w = pop!(waiting, n % Int32, 0)) != 0
                push!(taken, w)
                add(n, leaf, core.data[w].inherits, core.data[w].dd)
                continue
            end
            target = NCube{N}(ntuple(d -> max(leaf.corner[d], nb.corner[d]), Val(N)), ntuple(d -> max(leaf.level[d], nb.level[d]), Val(N)))
            if state & EXAMINED != 0
                target == leaf && continue                # examined: a current n-cube or a rejected one
                isempty(active) && activate!(active, tree, @view core.data[core.fitted])
                n <= length(active) && active[n] && continue    # the neighbour is a larger current n-cube
            end
            target == leaf || (n = carve!(tree, n, leaf, target))
            add(n, target, false, directional ? dt.dd : unknown)
        end
        return
    end
    function consider(i, off)
        nb = shifted(core, core.ncubes[i], off)
        nb === nothing || examine(i, off, nb, locate(tree, nb, Int(core.data[i].node), core.ncubes[i])...)
        return
    end
    function considerface(i, d, upper)
        nc, n = core.ncubes[i], Int(core.data[i].node)
        off = ntuple(k -> k == d ? (upper ? 1 : -1) : 0, Val(N))
        nb = shifted(core, nc, off)
        nb === nothing || examine(i, off, nb, locateface(tree, nb, n, nc, d, upper)...)
        return
    end
    if mode === :all
        offsets = [Tuple(I) .- 2 for I in CartesianIndices(ntuple(_ -> 3, Val(N))) if any(!=(2), Tuple(I))]
        for i in front, off in offsets
            consider(i, off)
        end
    else
        # bit 2(d-1) + upper: the neighbour on that side is examined. Most of them were examined before: with several threads
        # these are sorted out first
        faces(i) = mode === :facing ? ~UInt32(0) : core.data[i].sides
        several = length(blocks(length(front))) > 1
        open::Vector{UInt32} = several ? reduce(vcat, overblocks(b -> UInt32[openfaces(core, front[k], faces(front[k])) for k in b], length(front))) : UInt32[]
        for (k, i) in enumerate(front)
            mask = several ? open[k] : faces(i)
            for d in 1:N, upper in (false, true)
                (mask >> (2 * (d - 1) + upper)) & 0x1 == 0x1 && considerface(i, d, upper)
            end
        end
    end
    return c
end

function activate!(active::BitVector, tree::CubeTree, data)
    n = length(active)
    resize!(active, length(tree.nodes))
    active[n+1:end] .= false
    foreach(d -> active[d.node] = true, data)
    return active
end

"The faces of `mask` behind which the n-cube of the same size and shape as the `i`-th one was not examined yet."
function openfaces(core::MDBMCore{N}, i::Int, mask::UInt32) where {N}
    nc, n = core.ncubes[i], Int(core.data[i].node)
    for d in 1:N, upper in (false, true)
        bit = UInt32(1) << (2 * (d - 1) + upper)
        mask & bit == 0 && continue
        nb = shifted(core, nc, ntuple(k -> k == d ? (upper ? 1 : -1) : 0, Val(N)))
        if nb !== nothing
            q, a = locateface(core.tree, nb, n, nc, d, upper)
            (a == nb && core.tree.nodes[q].state != 0) || continue
        end
        mask &= ~bit
    end
    return mask
end
