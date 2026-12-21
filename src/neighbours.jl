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
    checkneighbour!(m, fitoptions(; also=(:neighbourmode, :maxiteration, :jumpcheck), interpolationorder=defaultorder(m), kwargs...); neighbourmode=neighbourmode,
        maxiteration=maxiteration, jumpcheck=jumpcheck)
end
function checkneighbour!(m::MDBMProblem{N,Nf,Nc,Nfc,NL,FT}, opt::FitOptions; neighbourmode::Symbol=:signchange,
    maxiteration::Integer=0, jumpcheck::Integer=0) where {N,Nf,Nc,Nfc,NL,FT}
    neighbourmode in (:signchange, :facing, :all) || throw(ArgumentError("unknown neighbour mode $neighbourmode"))
    jumpcheck >= 0 || throw(ArgumentError("jumpcheck must be ≥ 0, got $jumpcheck"))
    core = m.core
    seeds = copy(core.fitted)
    if jumpcheck > 0 && Nf > 0
        Threads.@threads for i in eachindex(seeds)
            @inbounds seeds[i] && isjump(core, i, jumpcheck) && (seeds[i] = false)
        end
    end
    idx = findall(seeds)
    front, frontdata = view(core.ncubes, idx), view(core.data, idx)
    # n-cubes that wait for their evaluation: one that is reached by the search is evaluated here
    waiting = Dict{NCube{N},Int}()
    all(core.fitted) || for i in eachindex(core.fitted)
        core.fitted[i] || (waiting[core.ncubes[i]] = i)
    end
    taken = Int[]
    active = Set{NCube{N}}()
    added = 0
    it = 0
    while !isempty(front) && (maxiteration == 0 || it < maxiteration)
        it += 1
        cands, parents = neighbourcandidates(core, front, frontdata, active, waiting, taken, neighbourmode, opt.directional)
        isempty(cands) && break
        outc, outd = stage!(m, cands, parents, opt, :neighbour)
        appendcubes!(core, outc, outd)
        isempty(active) || union!(active, outc)
        added += length(outc)
        idx = collect(length(core.ncubes)-length(outc)+1:length(core.ncubes))          # the n-cubes just added
        front, frontdata = view(core.ncubes, idx), view(core.data, idx)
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
Parts of the neighbours of the cubes in `front` that were not examined yet, and their data before
the fit. `active` (the set of the current n-cubes) is filled when it is needed for the first time.
"""
function neighbourcandidates(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, front::AbstractVector{NCube{N}}, frontdata::AbstractVector{CubeData{N,Nfc,FT,NL}},
    active::Set{NCube{N}}, waiting::Dict{NCube{N},Int}, taken::Vector{Int}, mode::Symbol, directional::Bool) where {N,Nf,Nc,Nfc,NL,FT}
    cands = NCube{N}[]
    parents = CubeData{N,Nfc,FT,NL}[]
    seen = Set{NCube{N}}()
    found = NCube{N}[]
    blank = blankdata(core)
    function consider(i, off)
        nc = front[i]
        nb = shifted(core, nc, off)
        (nb === nothing || nb in core.visited || nb in seen) && return
        # the leaves of the tree that touch the cube inside the shifted cube
        s = cubesize(nb)
        lo = ntuple(d -> off[d] < 0 ? nb.corner[d] + s[d] - 1 : nb.corner[d], Val(N))
        hi = ntuple(d -> off[d] > 0 ? nb.corner[d] + 1 : nb.corner[d] + s[d], Val(N))
        for leaf in leavesin!(empty!(found), core.splits, rootcube(nb.corner), lo, hi)
            leaf in seen && continue
            if !isempty(waiting) && (w = pop!(waiting, leaf, 0)) != 0
                push!(taken, w)
                push!(seen, leaf)
                push!(cands, leaf)
                push!(parents, core.data[w])
                continue
            end
            target = NCube{N}(ntuple(d -> max(leaf.corner[d], nb.corner[d]), Val(N)), ntuple(d -> max(leaf.level[d], nb.level[d]), Val(N)))
            if leaf in core.visited
                target == leaf && continue                # examined: a current n-cube or a rejected one
                isempty(active) && union!(active, @view core.ncubes[core.fitted])
                leaf in active && continue                # the neighbour is a larger current n-cube
            end
            origin = target == leaf ? originof(core.splits, leaf) : carve!(core.splits, leaf, target, originof(core.splits, leaf))
            push!(seen, target)
            push!(cands, target)
            dd = directional ? frontdata[i].dd : blank.dd
            push!(parents, CubeData{N,Nfc,FT,NL}(blank.p, blank.fbar, blank.g, blank.active, blank.parent, blank.pfbar, blank.pg, blank.perr,
                blank.err, blank.rng, blank.trng, dd, blank.axes, origin))
        end
        return
    end
    if mode === :all
        offsets = [Tuple(I) .- 2 for I in CartesianIndices(ntuple(_ -> 3, Val(N))) if any(!=(2), Tuple(I))]
        for i in eachindex(front), off in offsets
            consider(i, off)
        end
    else
        # bit 2(d-1) + upper: the neighbour on that side is examined
        sides = reduce(vcat, overblocks(length(front)) do block
            UInt32[mode === :facing ? UInt32((1 << 2N) - 1) : sidemask(core, cornervalues(core, front[i])) for i in block]
        end)
        for i in eachindex(front), d in 1:N, upper in (false, true)
            (sides[i] >> (2 * (d - 1) + upper)) & 0x1 == 0x1 || continue
            consider(i, ntuple(k -> k == d ? (upper ? 1 : -1) : 0, Val(N)))
        end
    end
    return cands, parents
end
