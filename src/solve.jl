const SOLVEKEYWORDS = (:directions, :refinementratio, :abstol, :selection, :maxleveldiff, :globalleveldiff, :neighbourcheck,
    :neighbourmode, :maxneighbouriteration, :timelimit, :evaluationlimit, :predictionthreshold, :sidedatatol, :sidedatametric, :verbosity)

"""
    solve!(problem::MDBMProblem, steps::Integer; kwargs...) -> problem

Refine the n-cubes that bracket the solution `steps` times and run the neighbour check. The
problem is modified and returned; calling `solve!` again continues from the present state
(nothing is evaluated twice).

With the default keywords every bracketing n-cube is halved in every step (uniform
refinement). With `abstol` (and `refinementratio`, `selection`) only the n-cubes whose
estimated error is above the tolerance are halved, and `steps` is the upper limit of the number
of steps: the refinement stops earlier when no n-cube is above the tolerance.

This is the method of `CommonSolve.solve!` for an [`MDBMProblem`](@ref).

# Arguments
- `problem`: the problem, see [`MDBMProblem`](@ref).
- `steps`: number of refinement steps (upper limit in an adaptive run); `0` evaluates the
  initial grid only.

# Keywords
- interpolation: `interpolationorder`, `normp`, `ncubetolerance`, `requiresignchange`,
  `constraintpinning`, `errorindicator`, `inheritederror` (see [`FitOptions`](@ref));
- `abstol`: requested accuracy of the points. A number is a distance in the parameter space
  and therefore assumes parameters of comparable scale and unit; for parameters of different
  units give one tolerance per parameter, `abstol = (0.01, 5.0)`, each in the unit of its
  parameter. The estimated error is then measured relative to these tolerances (use the
  same ones in later calls on the same problem);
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
# Examples
```julia
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
grid = (:x => -2:0.5:2, :y => -2:0.5:2)

uniform = MDBM.solve!(MDBM.MDBMProblem(f, grid), 6)                 # six halvings everywhere

adaptive = MDBM.solve!(MDBM.MDBMProblem(f, grid), 50;               # refine to a tolerance
                       abstol = 1e-4, refinementratio = 0.5, selection = :count)

MDBM.solve!(uniform, 2; verbosity = 2)                              # two more steps, one line per step

budget = MDBM.solve!(MDBM.MDBMProblem(f, grid), 20; evaluationlimit = 5_000)
```

See also [`MDBMProblem`](@ref), [`getinterpolatedsolution`](@ref), [`reconstruct`](@ref),
[`FitOptions`](@ref), [`refine!`](@ref), [`checkneighbour!`](@ref), [`predictstep`](@ref).
"""
function solve!(m::MDBMProblem{N}, iteration::Integer;
    directions=1:N, refinementratio::Real=1.0, abstol::Union{Real,Tuple,AbstractVector}=0.0, selection::Symbol=:minmax,
    maxleveldiff::Integer=1, globalleveldiff::Integer=0,
    neighbourcheck::Symbol=:end, neighbourmode::Symbol=:signchange, maxneighbouriteration::Integer=0,
    timelimit::Real=Inf, evaluationlimit::Real=Inf, predictionthreshold::Real=5.0,
    sidedatatol::Real=0.0, sidedatametric=defaultsidemetric,
    verbosity::Integer=1, kwargs...) where {N}
    neighbourcheck in (:end, :every, :never) || throw(ArgumentError("unknown neighbourcheck $neighbourcheck"))
    if abstol isa Real
        opt = fitoptions(; also=SOLVEKEYWORDS, kwargs...)
    else
        # one tolerance per parameter: distances are measured in units of these tolerances
        (length(abstol) == N && all(t -> t isa Real && t > 0, abstol)) ||
            throw(ArgumentError("abstol must be a positive number or $N positive numbers, one per parameter"))
        opt = fitoptions(; also=SOLVEKEYWORDS, errorscale=collect(Float64, abstol), kwargs...)
        abstol = 1.0
    end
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
    adaptive = refinementratio < 1 || abstol > 0
    k = 0
    stopped = false                         # budget exhausted
    while true
    while k < iteration
        k += 1
        p = predictstep(m)
        if p !== nothing
            if time() - t0 + p.seconds >= timelimit
                verbosity >= 1 && println("  stopped before step $k: predicted ", round(p.seconds; sigdigits=3), " s exceeds the time limit")
                stopped = true
                break
            elseif length(m.fcache) + length(m.ccache) - evals0 + p.evaluations > evaluationlimit
                verbosity >= 1 && println("  stopped before step $k: predicted ", p.evaluations, " evaluations exceed the evaluation limit")
                stopped = true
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
    neighbourcheck === :end || break
    logk = length(m.log)
    added = checkneighbour!(m, opt; neighbourmode=neighbourmode, maxiteration=maxneighbouriteration)
    report(m, verbosity, -1, logk)
    # The n-cubes found by the neighbour check have no parent and therefore no error estimate.
    # In an adaptive run they are refined like the others, with the steps that are left.
    (added > 0 && adaptive && k < iteration && !stopped) || break
    end
    if verbosity >= 1 && isempty(m.ncubes)
        println("  note: no bracketing n-cube was found. The initial grid may be too coarse to show a sign change (a closed curve inside ",
            "one cell), the function may touch zero without changing sign, or a constraint may exclude everything.")
    end
    if verbosity >= 1
        println("MDBM: ", length(m.ncubes), " n-cubes, ", length(m.fcache), " f and ", length(m.ccache),
            " c evaluations, ", round(time() - t0; digits=3), " s")
        nbad = count(v -> !all(isfinite, v), values(m.fcache))
        nbad > 0 && println("  note: the function is NaN or Inf at ", nbad, " of the evaluated points; n-cubes with such a corner are not kept")
    end
    return m
end

function summarize!(core::MDBMCore, from::Int)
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
# Examples
```julia
solve!(problem, 6; verbosity = 0)
p = predictstep(problem)
p.dimension        # ≈ 1 for a smooth curve, larger for a fractal set or with noise
p.evaluations      # expected number of evaluations of a seventh step
```

See also the keywords `timelimit`, `evaluationlimit` of [`solve!`](@ref).
"""
predictstep(m::MDBMProblem) = predictstep(m.core)
function predictstep(core::MDBMCore)
    s = core.steps
    length(s) >= 2 || return nothing
    a, b = s[end-1], s[end]
    (a.ncubes > 0 && b.ncubes > 0) || return nothing
    g = b.ncubes / a.ncubes
    return (growth=g, dimension=log2(g), ncubes=round(Int, b.ncubes * g), evaluations=round(Int, (b.new_f + b.new_c) * g),
        seconds=b.seconds * g)
end

report(m::MDBMProblem, args...) = report(m.core, args...)
function report(m::MDBMCore, verbosity::Integer, step::Integer, from::Int)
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
function sideselection(m::MDBMProblem{N}, tol::Real, metric) where {N}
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
