const SOLVEKEYWORDS = (:directions, :refinementratio, :abstol, :selection, :maxleveldiff, :globalleveldiff, :balancecheck, :jumpcheck, :neighbourcheck,
    :neighbourmode, :maxneighbouriteration, :timelimit, :evaluationlimit, :predictionthreshold, :sidedatatol, :sidedatametric, :verbosity, :warnings)

"""
    solve!(problem::MDBMProblem, steps::Integer; kwargs...) -> problem

Refine the n-cubes that bracket the solution `steps` times and run the neighbour check. The
problem is modified and returned; calling `solve!` again continues from the present state
(nothing is evaluated twice).

With the default keywords every bracketing n-cube is halved in every step (uniform
refinement). With `abstol` (and `refinementratio`, `selection`) only the n-cubes whose
estimated error is above the tolerance are halved, each along the axes that need it
(`directions`), and `steps` is the upper limit of the number of steps: the refinement stops
earlier when no n-cube is above the tolerance.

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
- `directions`: the axes that are halved. `:auto` (the default of an adaptive run): each n-cube is
  halved along the axes whose halving reduces its error most, so that the n-cubes become long
  where the solution needs a finer step in one parameter only; `directionratio` (default 0.5) is
  the share of the best axis from which on an axis is halved too. `:all` (the default of a uniform
  run): every axis. A list of axis numbers or names, `[2, 3]` or `[:w, :omega]`: only these, in
  every n-cube; the error that only the other axes could reduce stays;
- refinement: `refinementratio`, `abstol`, `selection`, `maxleveldiff`, `globalleveldiff` (see
  [`refine!`](@ref));
- level grading of an adaptive run with `directions = :all` (other n-cubes are not graded, and
  [`reconstruct`](@ref) does not need it): `balancecheck` = `:end` (default: no grading during the
  refinement, one grading at the end; the final mesh is graded to `maxleveldiff`), `:every`
  (the n-cubes are graded in every step, which also acts as a safeguard of the error
  indicator; the behaviour of v1.0.0, up to 2× slower where the levels spread widely) or
  `:never` (the same as `maxleveldiff = 0`);
- false sign changes: `jumpcheck = :auto` (default: 4 with interpolation order 1 and 2, 0 with
  order 0), `k` or `0` (off): an n-cube whose sign change comes from a jump or a pole of the
  function is not refined any more, see [`jumpcubes`](@ref). The n-cubes stay in the result,
  `solve!` warns about them (with `verbosity ≥ 1`); remove them with
  `dropcubes!(problem, jumpcubes(problem; levels = k))`. The test uses only stored values;
  it costs about 0.5 % of the run time of a cheap function;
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
- `errormetric`: how the error is measured for the adaptive refinement when the parameters
  have different units or scales: a symmetric positive definite matrix `W` (distance
  `√(Δxᵀ W Δx)`; `Diagonal(1 ./ tol.^2)` with `abstol = 1` is the same as `abstol = tol`) or
  a function `(Δx, x) -> distance` (for example a tolerance that depends on the position
  `x`); compared with the number `abstol`. See [`FitOptions`](@ref);
- `verbosity`: `0` silent, `1` one summary line, `2` one line per step, the equivalent full
  grid with the fraction of it that was evaluated, and a histogram of the error indicators
  ([`errorhistogram`](@ref); in a terminal it is redrawn in place after every step), `3` also one
  line per stage (no redrawing). From `verbosity = 1` on, a step that is predicted to take at least
  `predictionthreshold` seconds (default 5) is announced before it starts;
- `warnings`: `false` switches off the warnings about jumps and poles and about errors thrown by
  the function (default `true`; printed from `verbosity = 1` on). The result is the same and
  the other output stays.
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

# y is ten times more important than x; tolerance relative to the distance from the origin
weighted = MDBM.solve!(MDBM.MDBMProblem(f, grid), 50; abstol = 1e-3, refinementratio = 0.5,
                       selection = :count, errormetric = [1.0 0.0; 0.0 100.0])
relative = MDBM.solve!(MDBM.MDBMProblem(f, grid), 50; abstol = 1e-2, refinementratio = 0.5,
                       selection = :count, errormetric = (dx, x) -> sqrt(sum(abs2, dx)) / (0.1 + hypot(x...)))
```

See also [`MDBMProblem`](@ref), [`getinterpolatedsolution`](@ref), [`reconstruct`](@ref),
[`FitOptions`](@ref), [`refine!`](@ref), [`checkneighbour!`](@ref), [`predictstep`](@ref),
[`solvelevels`](@ref).
"""
function solve!(m::MDBMProblem{N}, iteration::Integer;
    directions=nothing, refinementratio::Real=1.0, abstol::Union{Real,Tuple,AbstractVector}=0.0, selection::Symbol=:minmax,
    maxleveldiff::Integer=1, globalleveldiff::Integer=0, balancecheck::Symbol=:end, jumpcheck::Union{Integer,Symbol}=:auto,
    neighbourcheck::Symbol=:end, neighbourmode::Symbol=:signchange, maxneighbouriteration::Integer=0,
    timelimit::Real=Inf, evaluationlimit::Real=Inf, predictionthreshold::Real=5.0,
    sidedatatol::Real=0.0, sidedatametric=defaultsidemetric,
    verbosity::Integer=1, warnings::Bool=true, kwargs...) where {N}
    neighbourcheck in (:end, :every, :never) || throw(ArgumentError("unknown neighbourcheck $neighbourcheck"))
    balancecheck in (:end, :every, :never) || throw(ArgumentError("unknown balancecheck $balancecheck"))
    (jumpcheck === :auto || (jumpcheck isa Integer && jumpcheck >= 0)) ||
        throw(ArgumentError("jumpcheck must be :auto, 0 (off) or the number of levels of the test"))
    adaptive = refinementratio < 1 || any(>(0), abstol)
    directions === nothing && (directions = adaptive ? :auto : :all)
    rounds = splitrounds(m, directions)
    isotropic(m.core, rounds) || (maxleveldiff = 0)
    steplevel = balancecheck === :every ? maxleveldiff : 0        # grading inside the refinement loop
    kwargs = (; directional=rounds === :auto, kwargs...)
    if abstol isa Real
        opt = fitoptions(; also=SOLVEKEYWORDS, kwargs...)
    else
        # one tolerance per parameter: distances are measured in units of these tolerances
        (length(abstol) == N && all(t -> t isa Real && t > 0, abstol)) ||
            throw(ArgumentError("abstol must be a positive number or $N positive numbers, one per parameter"))
        opt = fitoptions(; also=SOLVEKEYWORDS, errorscale=collect(Float64, abstol), kwargs...)
        abstol = 1.0
    end
    # order 1 and 2 find roots: n-cubes on a jump or a pole are not refined; order 0 keeps every sign change
    jumpcheck === :auto && (jumpcheck = opt.interpolationorder == 0 ? 0 : 4)
    if opt.predictive && neighbourcheck === :end && (refinementratio < 1 || abstol > 0)
        # A child that was wrongly skipped must be found again before the next selection, otherwise
        # it re-enters only at the end, without a parent, and is not refined to the tolerance.
        neighbourcheck = :every
        verbosity >= 1 && println("  predictive adaptive refinement: the neighbour check runs after every step")
    end
    t0 = time()
    evals0 = length(m.fcache) + length(m.ccache)
    fail0 = m.core.failures[]
    live = LiveHistogram(stdout, verbosity == 2 && canredraw(stdout), abstol)
    log0 = length(m.log)
    if !all(m.fitted)
        interpolate!(m, opt)
        summarize!(m.core, log0)
        erase!(live)
        report(m, verbosity, 0, log0)
        draw!(live, m.core)
    end
    k = 0
    stopped = false                         # budget exhausted
    while true
    while k < iteration
        k += 1
        p = predictstep(m)
        if p !== nothing
            if time() - t0 + p.seconds >= timelimit
                verbosity >= 1 && (erase!(live); println("  stopped before step $k: predicted ", round(p.seconds; sigdigits=3), " s exceeds the time limit"))
                stopped = true
                break
            elseif length(m.fcache) + length(m.ccache) - evals0 + p.evaluations > evaluationlimit
                verbosity >= 1 && (erase!(live); println("  stopped before step $k: predicted ", p.evaluations, " evaluations exceed the evaluation limit"))
                stopped = true
                break
            end
            if verbosity >= 1 && p.seconds >= predictionthreshold
                erase!(live)
                println("  step $k is predicted to take about ", round(p.seconds; sigdigits=2), " s (", p.evaluations, " evaluations, ",
                    p.ncubes, " n-cubes; growth ", round(p.growth; digits=2), " per step)")
                draw!(live, m.core)
            end
        end
        logk = length(m.log)
        also = sidedatatol > 0 && m.sidedata !== nothing ? sideselection(m, sidedatatol, sidedatametric) : nothing
        nsplit = refine!(m.core; directions=directions, refinementratio=refinementratio, abstol=abstol, selection=selection,
            maxleveldiff=steplevel, globalleveldiff=globalleveldiff, also=also, jumpcheck=jumpcheck)
        if nsplit == 0
            verbosity >= 1 && (erase!(live); println("  no cube needs refinement; stopped before step $k"))
            break
        end
        interpolate!(m, opt; kind=:refine)
        neighbourcheck === :every && checkneighbour!(m, opt; neighbourmode=neighbourmode, maxiteration=maxneighbouriteration, jumpcheck=jumpcheck)
        summarize!(m.core, logk)
        erase!(live)
        report(m, verbosity, k, logk)
        draw!(live, m.core)
    end
    added = 0
    if neighbourcheck === :end
        logk = length(m.log)
        added = checkneighbour!(m, opt; neighbourmode=neighbourmode, maxiteration=maxneighbouriteration, jumpcheck=jumpcheck)
        erase!(live)
        report(m, verbosity, -1, logk)
        draw!(live, m.core)
    end
    # The n-cubes found by the neighbour check have no parent and therefore no error estimate.
    # In an adaptive run they are refined like the others, with the steps that are left.
    added > 0 && adaptive && k < iteration && !stopped && continue
    graded = 0
    if balancecheck === :end && maxleveldiff > 0
        # grade the final mesh: each pass reduces the largest level difference by one
        logk = length(m.log)
        while (s = balancestep!(m.core; maxleveldiff=maxleveldiff)) > 0
            graded += s
            interpolate!(m, opt; kind=:balance)
        end
        erase!(live)
        report(m, verbosity, -2, logk)
        draw!(live, m.core)
    end
    # n-cubes split by the grading may still be above the tolerance
    (graded > 0 && adaptive && k < iteration && !stopped && abovetolerance(m.core, abstol)) || break
    end
    erase!(live)                            # the summary prints the final histogram
    nfail = m.core.failures[] - fail0
    if warnings && verbosity >= 1 && nfail > 0
        name, x, e = m.core.firstfailure[1]
        @warn string("the ", name === :f ? "function" : "constraint", " threw an error at ", nfail, " point(s); these values were ",
            "stored as NaN and the n-cubes with such a corner are dropped. Handle it in your function (return NaN or a finite ",
            "value there). First error, at ", x, ":\n", sprint(showerror, e))
    end
    if verbosity >= 1 && isempty(m.ncubes)
        println("  note: no bracketing n-cube was found. The initial grid may be too coarse to show a sign change (a closed curve inside ",
            "one cell), the function may touch zero without changing sign, or a constraint may exclude everything.")
    end
    if verbosity >= 1
        Nc = length(m.ccache) > 0 || ncons(m) > 0
        println("MDBM: ", length(m.ncubes), " n-cubes, ", length(m.fcache), " f", Nc ? string(" and ", length(m.ccache), " c") : "",
            " evaluations, ", round(time() - t0; digits=3), " s")
        if verbosity >= 2
            efficiencyline(stdout, m.core, ncons(m))
            println()
            errorhistogram(stdout, m.core; abstol=abstol)
        end
        nbad = count(v -> !all(isfinite, v), values(m.fcache))
        nbad > 0 && println("  note: the function is NaN or Inf at ", nbad, " of the evaluated points; n-cubes with such a corner are not kept")
        if warnings && jumpcheck > 0
            nj = count(jumpcubes(m.core; levels=jumpcheck))
            nj > 0 && @warn string(nj, " of the ", length(m.ncubes), " n-cubes look like a jump or a pole of the function (a sign change ",
                "that does not shrink with the n-cube) and were not refined further. Remove them with ",
                "`dropcubes!(problem, jumpcubes(problem))`; to keep and refine them use `interpolationorder = 0` or `jumpcheck = 0`. ",
                "See \"Jumps and poles\" in the documentation.")
        end
    end
    return m
end

ncons(::MDBMProblem{N,Nf,Nc}) where {N,Nf,Nc} = Nc

"Some fitted n-cube has an error estimate at or above `abstol`."
abovetolerance(core::MDBMCore, abstol::Real) =
    any(i -> core.fitted[i] && isfinite(core.data[i].err) && core.data[i].err >= abstol, eachindex(core.ncubes))

"""
    solvelevels(problem, levels, steps; kwargs...) -> Vector of problems

Solve `f = level` for every entry of `levels`, one after the other, with the keywords of
[`solve!`](@ref). Returns one solved problem per level, in the order of `levels`.

The problems share the stored values: a point evaluated for one level is not evaluated again
for another, so the initial grid is evaluated once and the levels close to each other share
most of their evaluations. `problem` is the template (its axes, functions and keywords); its
own n-cubes are not changed, but it shares the stored values and therefore sees the new ones.

An entry of `levels` is what `contour_level_f` accepts: a number for one equation, a tuple
with one value per equation for several. For a problem without equations (`f = nothing`) the
levels are those of the constraints, `c >= level`. The constraint level of `problem` is kept.

# Examples
```julia
import MultiDimensionalBisectionMethod as MDBM

prob = MDBM.MDBMProblem((x, y) -> x^2 + 2y^2, (:x => -2:0.5:2, :y => -2:0.5:2))
rings = MDBM.solvelevels(prob, [0.25, 1.0, 2.25], 5; verbosity = 0)
MDBM.getinterpolatedsolution(rings[2])        # points of x² + 2y² = 1
length(prob.fcache)                           # evaluations of all three levels together
```

See also [`recreate`](@ref), [`MDBMProblem`](@ref) (`contour_level_f`).
"""
function solvelevels(m::MDBMProblem{N,Nf,Nc}, levels, steps::Integer; kwargs...) where {N,Nf,Nc}
    isempty(levels) && throw(ArgumentError("give at least one level"))
    out = typeof(m)[]
    for level in levels
        p = Nf > 0 ? recreate(m; contour_level_f=level, contour_level_c=m.clevel) : recreate(m; contour_level_c=level)
        push!(out, solve!(p, steps; kwargs...))
    end
    return out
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
    label = step == 0 ? "initial grid" : step == -2 ? "level grading" : step < 0 ? "neighbour check" : "step $step"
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
