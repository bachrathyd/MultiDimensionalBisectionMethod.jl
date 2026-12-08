"""
    refine!(mdbm; directions = 1:N, refinementratio = 1.0, abstol = 0.0, selection = :minmax)

Halve the selected cubes along `directions` (a direction may be repeated). The children
are not evaluated; call [`interpolate!`](@ref) afterwards. Returns the number of cubes
that were split.

With `refinementratio = 1` and `abstol = 0` every cube is split. Otherwise a cube is split
if its error indicator is at least `abstol` and at least the threshold of the rule
`selection`:
- `:minmax`  — `r·min + (1-r)·max` of the errors (`r = refinementratio`),
- `:meanmax` — `r·mean + (1-r)·max`,
- `:count`   — the largest `r` fraction of the cubes.
"""
refine!(m::MDBM_Problem; kwargs...) = refine!(m.core; kwargs...)
function refine!(m::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}; directions=1:N, refinementratio::Real=1.0, abstol::Real=0.0,
    selection::Symbol=:minmax) where {N,Nf,Nc,Nfc,NL,FT}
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
    for i in 1:n
        sel[i] && any(d -> m.ncubes[i].level[d] >= MAXLEVEL, directions) && (sel[i] = false)
    end
    idx = findall(sel)
    isempty(idx) && return 0

    children = NCube{N}[]
    parents = SVector{N,FT}[]
    work = [(m.ncubes[i], m.data[i].p) for i in idx]
    for dir in directions
        next = similar(work, 0)
        sizehint!(next, 2 * length(work))
        for (nc, ξ) in work
            lev = Base.setindex(nc.level, Int8(nc.level[dir] + 1), dir)
            push!(next, (NCube{N}(nc.corner, lev), setindex(ξ, 2 * ξ[dir] + 1, dir)))
            upper = Base.setindex(nc.corner, nc.corner[dir] + (UNIT >> lev[dir]), dir)
            push!(next, (NCube{N}(upper, lev), setindex(ξ, 2 * ξ[dir] - 1, dir)))
        end
        work = next
    end
    for (nc, ξ) in work
        push!(children, nc)
        push!(parents, ξ)
    end

    blankg = zero(SMatrix{N,Nfc,FT,NL})
    deleteat!(m.ncubes, idx)
    deleteat!(m.data, idx)
    deleteat!(m.fitted, idx)
    append!(m.ncubes, children)
    append!(m.data, [CubeData{N,Nfc,FT,NL}(zero(SVector{N,FT}), blankg, p, FT(NaN)) for p in parents])
    append!(m.fitted, fill(false, length(children)))
    return length(idx)
end
