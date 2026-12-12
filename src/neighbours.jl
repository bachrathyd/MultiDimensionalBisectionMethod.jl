"Sign condition of the equations (and feasibility of the constraints) on one face of a cube."
function facesignchange(m::MDBMCore{N,Nf,Nc,Nfc}, nc::NCube{N}, dir::Int, upper::Bool) where {N,Nf,Nc,Nfc}
    anypos = zero(SVector{Nfc,Bool})
    anyneg = zero(SVector{Nfc,Bool})
    for b in 0:(1<<N)-1
        (((b >> (dir - 1)) & 1) == 1) == upper || continue
        key = cornerkey(nc, b)
        v = vcat(fvalue(m, key), cvalue(m, key))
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

"The region of `nc` already belongs to a coarser cube of the current set."
function coveredbycoarser(active::Set{NCube{N}}, nc::NCube{N}) where {N}
    k = 1
    while true
        a = ancestor(nc, k)
        a === nothing && return false
        a in active && return true
        k += 1
    end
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
    checkneighbour!(m, fitoptions(; also=(:neighbourmode, :maxiteration, :jumpcheck), kwargs...); neighbourmode=neighbourmode,
        maxiteration=maxiteration, jumpcheck=jumpcheck)
end
function checkneighbour!(m::MDBMProblem{N,Nf,Nc,Nfc,NL,FT}, opt::FitOptions; neighbourmode::Symbol=:signchange,
    maxiteration::Integer=0, jumpcheck::Integer=0) where {N,Nf,Nc,Nfc,NL,FT}
    neighbourmode in (:signchange, :facing, :all) || throw(ArgumentError("unknown neighbour mode $neighbourmode"))
    jumpcheck >= 0 || throw(ArgumentError("jumpcheck must be ≥ 0, got $jumpcheck"))
    core = m.core
    seeds = copy(core.fitted)
    active = Set(core.ncubes[seeds])    # n-cubes that have not been evaluated yet do not block the search
    if jumpcheck > 0 && Nf > 0
        Threads.@threads for i in eachindex(seeds)
            @inbounds seeds[i] && isjump(core, i, jumpcheck) && (seeds[i] = false)
        end
    end
    front = core.ncubes[seeds]
    occupied = Set{NCube{N}}()          # every ancestor of a current cube
    addancestors!(occupied, front)
    blank = blankdata(core)
    added = 0
    it = 0
    while !isempty(front) && (maxiteration == 0 || it < maxiteration)
        it += 1
        cands = neighbourcandidates(core, front, active, occupied, neighbourmode)
        isempty(cands) && break
        outc, outd = stage!(m, cands, fill(blank, length(cands)), opt, :neighbour)
        appendcubes!(core, outc, outd)
        union!(active, outc)
        addancestors!(occupied, outc)
        added += length(outc)
        front = outc
    end
    return added
end

function addancestors!(occupied::Set{NCube{N}}, cubes) where {N}
    for nc in cubes
        k = 1
        while true
            a = ancestor(nc, k)
            (a === nothing || a in occupied) && break
            push!(occupied, a)
            k += 1
        end
    end
    return occupied
end

"Unexamined neighbours of the cubes in `front` that neither lie in a coarser cube nor contain a finer one."
function neighbourcandidates(core::MDBMCore{N}, front::Vector{NCube{N}}, active::Set{NCube{N}}, occupied::Set{NCube{N}},
    mode::Symbol) where {N}
    cands = NCube{N}[]
    seen = Set{NCube{N}}()
    function consider(nb)
        (nb === nothing || nb in core.visited || nb in seen || nb in occupied || coveredbycoarser(active, nb)) && return
        push!(seen, nb)
        push!(cands, nb)
        return
    end
    if mode === :all
        offsets = [Tuple(I) .- 2 for I in CartesianIndices(ntuple(_ -> 3, Val(N))) if any(!=(2), Tuple(I))]
        for nc in front, off in offsets
            consider(shifted(core, nc, off))
        end
    else
        for nc in front, d in 1:N, upper in (false, true)
            mode === :signchange && !facesignchange(core, nc, d, upper) && continue
            consider(shifted(core, nc, ntuple(k -> k == d ? (upper ? 1 : -1) : 0, Val(N))))
        end
    end
    return cands
end
