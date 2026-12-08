"""
    solve!(mdbm, iteration; kwargs...)

Run `iteration` refinement steps and the neighbour check.

Keywords
- interpolation: `interpolationorder`, `normp`, `ncubetolerance`, `requiresignchange`,
  `constraintpinning`, `errorindicator` (see [`FitOptions`](@ref));
- refinement: `directions`, `refinementratio`, `abstol`, `selection`, `maxleveldiff`,
  `globalleveldiff` (see [`refine!`](@ref));
- neighbours: `neighbourcheck` = `:end` (once after the last step), `:every` (after every
  step) or `:never`; `neighbourmode`, `maxneighbouriteration` (see [`checkneighbour!`](@ref));
- `verbosity`: `0` silent, `1` one summary line, `2` one line per step, `3` one line per stage.
"""
function solve!(m::MDBM_Problem{N}, iteration::Integer;
    directions=1:N, refinementratio::Real=1.0, abstol::Real=0.0, selection::Symbol=:minmax,
    maxleveldiff::Integer=1, globalleveldiff::Integer=0,
    neighbourcheck::Symbol=:end, neighbourmode::Symbol=:signchange, maxneighbouriteration::Integer=0,
    verbosity::Integer=1, kwargs...) where {N}
    neighbourcheck in (:end, :every, :never) || throw(ArgumentError("unknown neighbourcheck $neighbourcheck"))
    opt = FitOptions(; kwargs...)
    t0 = time()
    log0 = length(m.log)
    interpolate!(m, opt)
    report(m, verbosity, 0, log0)
    for k in 1:iteration
        logk = length(m.log)
        nsplit = refine!(m.core; directions=directions, refinementratio=refinementratio, abstol=abstol, selection=selection,
            maxleveldiff=maxleveldiff, globalleveldiff=globalleveldiff)
        if nsplit == 0
            verbosity >= 1 && println("  no cube needs refinement; stopped before step $k")
            break
        end
        interpolate!(m, opt; kind=:refine)
        neighbourcheck === :every && checkneighbour!(m, opt; neighbourmode=neighbourmode, maxiteration=maxneighbouriteration)
        report(m, verbosity, k, logk)
    end
    if neighbourcheck === :end
        logk = length(m.log)
        checkneighbour!(m, opt; neighbourmode=neighbourmode, maxiteration=maxneighbouriteration)
        report(m, verbosity, -1, logk)
    end
    if verbosity >= 1
        println("MDBM: ", length(m.ncubes), " n-cubes, ", length(m.fcache), " f and ", length(m.ccache),
            " c evaluations, ", round(time() - t0; digits=3), " s")
    end
    return m
end

report(m::MDBM_Problem, args...) = report(m.core, args...)
function report(m::MDBM_Core, verbosity::Integer, step::Integer, from::Int)
    verbosity >= 2 || return
    new = @view m.log[from+1:end]
    label = step == 0 ? "initial grid" : step < 0 ? "neighbour check" : "step $step"
    println("  ", rpad(label, 16), "cubes: ", lpad(length(m.ncubes), 8), "   new f: ", lpad(sum(s -> s.new_f, new; init=0), 8),
        "   new c: ", lpad(sum(s -> s.new_c, new; init=0), 8), "   ", round(sum(s -> s.seconds, new; init=0.0); digits=4), " s")
    if verbosity >= 3
        for s in new
            println("      ", rpad(s.kind, 12), "candidates ", s.candidates, " → accepted ", s.accepted,
                ", f ", s.new_f, ", c ", s.new_c, ", ", round(s.seconds; digits=4), " s")
        end
    end
    return
end
