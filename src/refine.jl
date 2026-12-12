"""
    refine!(mdbm; directions = 1:N, refinementratio = 1.0, abstol = 0.0, selection = :minmax,
            maxleveldiff = 1, globalleveldiff = 0, jumpcheck = 0)

Halve the selected cubes along `directions` (a direction may be repeated). The children
are not evaluated; call [`interpolate!`](@ref) afterwards. Returns the number of cubes
that were split.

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
```

See also [`solve!`](@ref), [`interpolate!`](@ref), [`checkneighbour!`](@ref).
"""
refine!(m::MDBMProblem; kwargs...) = refine!(m.core; kwargs...)
function refine!(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}; directions=1:N, refinementratio::Real=1.0, abstol::Real=0.0,
    selection::Symbol=:minmax, maxleveldiff::Integer=1, globalleveldiff::Integer=0,
    also::Union{Nothing,AbstractVector{Bool}}=nothing, jumpcheck::Integer=0) where {N,Nf,Nc,Nfc,NL,FT}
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
                sort(e; rev=true)[clamp(ceil(Int, length(e) * r), 1, length(e))]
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
        Threads.@threads for i in 1:n
            @inbounds sel[i] && isjump(m, i, jumpcheck) && (sel[i] = false)
        end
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
    for i in 1:n
        sel[i] && any(d -> m.ncubes[i].level[d] >= MAXLEVEL, directions) && (sel[i] = false)
    end
    return splitcubes!(m, findall(sel), directions)
end

"""
Halve the n-cubes `idx` along `directions`. The children replace them, carry the parent's
model in their local coordinates and are not evaluated yet. Returns the number of cubes split.
"""
function splitcubes!(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, idx::Vector{Int}, directions) where {N,Nf,Nc,Nfc,NL,FT}
    isempty(idx) && return 0

    # Every child carries, in its own local coordinate, the interpolated point and the
    # linear model of its parent: ξ_parent = (ξ_child ∓ 1)/2 along a split direction.
    children = NCube{N}[]
    seeds = CubeData{N,Nfc,FT,NL}[]
    work = [(m.ncubes[i], m.data[i].p, m.data[i].fbar, m.data[i].g, m.data[i].err) for i in idx]
    for dir in directions
        next = similar(work, 0)
        sizehint!(next, 2 * length(work))
        for (nc, ξ, fb, G, pe) in work
            lev = Base.setindex(nc.level, Int8(nc.level[dir] + 1), dir)
            row = SVector{Nfc,FT}(ntuple(j -> G[dir, j] / 2, Val(Nfc)))
            Gh = SMatrix{N,Nfc,FT,NL}(ntuple(i -> (i - 1) % N + 1 == dir ? G[i] / 2 : G[i], Val(NL)))
            push!(next, (NCube{N}(nc.corner, lev), setindex(ξ, 2 * ξ[dir] + 1, dir), fb - row, Gh, pe))
            upper = Base.setindex(nc.corner, nc.corner[dir] + (UNIT >> lev[dir]), dir)
            push!(next, (NCube{N}(upper, lev), setindex(ξ, 2 * ξ[dir] - 1, dir), fb + row, Gh, pe))
        end
        work = next
    end
    blank = blankdata(m)
    for (nc, ξ, fb, G, pe) in work
        push!(children, nc)
        push!(seeds, CubeData{N,Nfc,FT,NL}(blank.p, blank.fbar, blank.g, blank.active, ξ, fb, G, pe, FT(NaN), blank.rng, blank.trng))
    end

    for i in idx                                # the children's jump test needs these ranges
        d = m.data[i]
        all(isfinite, d.rng) && (m.ranges[m.ncubes[i]] = (d.rng, d.trng))
    end
    deleteat!(m.ncubes, idx)
    deleteat!(m.data, idx)
    deleteat!(m.fitted, idx)
    append!(m.ncubes, children)
    append!(m.data, seeds)
    append!(m.fitted, fill(false, length(children)))
    return length(idx)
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
    index = Dict{NCube{N},Int}()
    sizehint!(index, length(m.ncubes))
    for (i, nc) in enumerate(m.ncubes)
        index[nc] = i
    end
    offsets = [Tuple(I) .- 2 for I in CartesianIndices(ntuple(_ -> 3, Val(N))) if any(!=(2), Tuple(I))]
    while !isempty(queue)
        i = pop!(queue)
        nc = m.ncubes[i]
        li = maximum(nc.level) + sel[i]
        for off in offsets
            nb = shifted(m, nc, off)
            nb === nothing && continue
            k = 1
            while true
                a = ancestor(nb, k)
                a === nothing && break
                j = get(index, a, 0)
                if j != 0
                    if m.fitted[j] && !sel[j] && li - maximum(a.level) > maxdiff
                        sel[j] = true
                        push!(queue, j)
                    end
                    break
                end
                k += 1
            end
        end
    end
    return sel
end

"""
    balancestep!(mdbm; maxleveldiff = 1, directions = 1:N) -> number of n-cubes split

One pass of level grading on its own: split every evaluated n-cube that touches an n-cube
more than `maxleveldiff` levels finer (no error criterion). The children are not evaluated;
call [`interpolate!`](@ref) afterwards, and repeat until it returns 0 (a pass reduces a
level difference by one). Used by `solve!` with `balancecheck = :end`.
"""
balancestep!(m::MDBMProblem; kwargs...) = balancestep!(m.core; kwargs...)
function balancestep!(m::MDBMCore{N}; maxleveldiff::Integer=1, directions=1:N) where {N}
    maxleveldiff > 0 || return 0
    sel = fill(false, length(m.ncubes))
    balance!(sel, m, maxleveldiff)
    for i in eachindex(sel)
        sel[i] && any(d -> m.ncubes[i].level[d] >= MAXLEVEL, directions) && (sel[i] = false)
    end
    return splitcubes!(m, findall(sel), directions)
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
Range of the corner values of `nc` (trimmed or not), from the table of split n-cubes, else
from the stored corners; `nothing` if unknown.
"""
@inline function storedrange(m::MDBMCore, nc::NCube, trim::Bool)
    r = get(m.ranges, nc, nothing)
    r === nothing || return trim ? r[2] : r[1]
    return cornerrange(m, nc; trim=trim)
end

"""
Range `rc` of the function over the corners of `nc` divided by that over its ancestor `levels`
levels up (trimmed, see `cornerrange`), the largest over the equations; `NaN` if the
ancestor's range is not known. About `2^-levels` at a root of a smooth function, 1 at a
jump, more than 1 at a pole.
"""
function rangeratio(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, rc, nc::NCube{N}, levels::Integer) where {N,Nf,Nc,Nfc,NL,FT}
    (rc === nothing || !all(isfinite, rc)) && return FT(NaN)
    a = ancestor(nc, levels)
    a === nothing && return FT(NaN)
    ra = storedrange(m, a, true)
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
rangeratio(m::MDBMCore, nc::NCube, levels::Integer) = rangeratio(m, storedrange(m, nc, false), nc, levels)

"The range of the function over the corners has not halved in `levels` levels, neither for the `i`-th n-cube nor for its parent."
function isjump(m::MDBMCore, i::Integer, levels::Integer)
    nc = m.ncubes[i]
    rc = m.data[i].rng
    all(isfinite, rc) || (rc = cornerrange(m, nc))
    rangeratio(m, rc, nc, levels) >= 0.5 || return false
    p = ancestor(nc, 1)
    return p !== nothing && rangeratio(m, p, levels) >= 0.5
end
