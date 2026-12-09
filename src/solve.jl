"""
    solve!(mdbm, iteration; kwargs...)

Run `iteration` refinement steps and the neighbour check.

Keywords
- interpolation: `interpolationorder`, `normp`, `ncubetolerance`, `requiresignchange`,
  `constraintpinning`, `errorindicator`, `inheritederror` (see [`FitOptions`](@ref));
- refinement: `directions`, `refinementratio`, `abstol`, `selection`, `maxleveldiff`,
  `globalleveldiff` (see [`refine!`](@ref));
- neighbours: `neighbourcheck` = `:end` (once after the last step), `:every` (after every
  step) or `:never`; `neighbourmode`, `maxneighbouriteration` (see [`checkneighbour!`](@ref));
- side data: with `sidedatatol > 0` an n-cube is refined in addition if the side data varies
  by more than `sidedatatol` over its corners (largest minus smallest value of
  `sidedatametric(s)`, by default the value itself or its first component). The default 0
  switches this off: the side data then has no influence on the mesh. Use it with an
  adaptive rule (`abstol`, `refinementratio`);
- budget: `timelimit` (seconds) and `evaluationlimit` for this call. Before a step the cost
  of the step is predicted from the previous ones (see [`predictstep`](@ref)); the
  refinement stops if the prediction exceeds what is left of the budget;
- `verbosity`: `0` silent, `1` one summary line, `2` one line per step, `3` one line per
  stage. From `verbosity = 1` on, a step that is predicted to take at least
  `predictionthreshold` seconds (default 5) is announced before it starts.
"""
function solve!(m::MDBM_Problem{N}, iteration::Integer;
    directions=1:N, refinementratio::Real=1.0, abstol::Real=0.0, selection::Symbol=:minmax,
    maxleveldiff::Integer=1, globalleveldiff::Integer=0,
    neighbourcheck::Symbol=:end, neighbourmode::Symbol=:signchange, maxneighbouriteration::Integer=0,
    timelimit::Real=Inf, evaluationlimit::Real=Inf, predictionthreshold::Real=5.0,
    sidedatatol::Real=0.0, sidedatametric=defaultsidemetric,
    verbosity::Integer=1, kwargs...) where {N}
    neighbourcheck in (:end, :every, :never) || throw(ArgumentError("unknown neighbourcheck $neighbourcheck"))
    opt = FitOptions(; kwargs...)
    if opt.predictive && neighbourcheck === :end && (refinementratio < 1 || abstol > 0)
        # A child that was wrongly skipped must be found again before the next selection, otherwise
        # it re-enters only at the end, without a parent, and is not refined to the tolerance.
        neighbourcheck = :every
        verbosity >= 1 && println("  predictive adaptive refinement: the neighbour check runs after every step")
    end
    t0 = time()
    evals0 = length(m.fcache) + length(m.ccache)
    log0 = length(m.log)
    if !all(m.fitted)
        interpolate!(m, opt)
        summarize!(m.core, log0)
        report(m, verbosity, 0, log0)
    end
    for k in 1:iteration
        p = predictstep(m)
        if p !== nothing
            if time() - t0 + p.seconds >= timelimit
                verbosity >= 1 && println("  stopped before step $k: predicted ", round(p.seconds; sigdigits=3), " s exceeds the time limit")
                break
            elseif length(m.fcache) + length(m.ccache) - evals0 + p.evaluations > evaluationlimit
                verbosity >= 1 && println("  stopped before step $k: predicted ", p.evaluations, " evaluations exceed the evaluation limit")
                break
            end
            if verbosity >= 1 && p.seconds >= predictionthreshold
                println("  step $k is predicted to take about ", round(p.seconds; sigdigits=2), " s (", p.evaluations, " evaluations, ",
                    p.ncubes, " n-cubes; growth ", round(p.growth; digits=2), " per step)")
            end
        end
        logk = length(m.log)
        also = sidedatatol > 0 && m.sidedata !== nothing ? sideselection(m, sidedatatol, sidedatametric) : nothing
        nsplit = refine!(m.core; directions=directions, refinementratio=refinementratio, abstol=abstol, selection=selection,
            maxleveldiff=maxleveldiff, globalleveldiff=globalleveldiff, also=also)
        if nsplit == 0
            verbosity >= 1 && println("  no cube needs refinement; stopped before step $k")
            break
        end
        interpolate!(m, opt; kind=:refine)
        neighbourcheck === :every && checkneighbour!(m, opt; neighbourmode=neighbourmode, maxiteration=maxneighbouriteration)
        summarize!(m.core, logk)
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
        nbad = count(v -> !all(isfinite, v), values(m.fcache))
        nbad > 0 && println("  note: the function is NaN or Inf at ", nbad, " of the evaluated points; n-cubes with such a corner are not kept")
    end
    return m
end

function summarize!(core::MDBM_Core, from::Int)
    new = @view core.log[from+1:end]
    push!(core.steps, StepSummary(length(core.steps), length(core.ncubes), sum(s -> s.new_f, new; init=0),
        sum(s -> s.new_c, new; init=0), sum(s -> s.seconds, new; init=0.0)))
    return core
end

"""
    predictstep(mdbm) -> (growth, dimension, ncubes, evaluations, seconds) or `nothing`

Prediction for the next refinement step from the last two steps of `solve!`.

`growth` is the ratio of the numbers of bracketing n-cubes of the last two steps and
`dimension = log2(growth)`. With uniform refinement this is the running box-counting
dimension of the solution set: the number of n-cubes of size `h` behaves as `h^(-D)`. It
equals `N - Nf` for a smooth solution set that is resolved by the mesh and is larger for a
fractal one or while new parts are still being found. The number of new evaluations and the
time of the last step are multiplied by `growth` to predict the next step. With adaptive
refinement `growth` is only the observed growth factor.
"""
predictstep(m::MDBM_Problem) = predictstep(m.core)
function predictstep(core::MDBM_Core)
    s = core.steps
    length(s) >= 2 || return nothing
    a, b = s[end-1], s[end]
    (a.ncubes > 0 && b.ncubes > 0) || return nothing
    g = b.ncubes / a.ncubes
    return (growth=g, dimension=log2(g), ncubes=round(Int, b.ncubes * g), evaluations=round(Int, (b.new_f + b.new_c) * g),
        seconds=b.seconds * g)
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

defaultsidemetric(s::Real) = float(s)
defaultsidemetric(s) = float(first(s))

"Flags of the n-cubes over whose corners the side data varies by more than `tol`."
function sideselection(m::MDBM_Problem{N}, tol::Real, metric) where {N}
    core = m.core
    flags = fill(false, length(core.ncubes))
    for (i, nc) in enumerate(core.ncubes)
        core.fitted[i] || continue
        lo, hi, cnt = Inf, -Inf, 0
        for b in 0:(1<<N)-1
            v = get(m.sidecache, cornerkey(nc, b), nothing)
            v === nothing && continue
            x = metric(v)
            lo, hi, cnt = min(lo, x), max(hi, x), cnt + 1
        end
        flags[i] = cnt >= 2 && hi - lo > tol
    end
    return flags
end
