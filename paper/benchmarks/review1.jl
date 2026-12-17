# Measurements for the revision after review round 1 (paper/reviews/round1_*.md).
# Counts are deterministic. Run:  julia --project=. -t 1 paper/benchmarks/review1.jl [part ...]
# Parts: workprecision ablation limits dcurves
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf, Random

const RES = joinpath(@__DIR__, "results")
include(joinpath(@__DIR__, "..", "..", "examples", "sidedata_delayed_oscillator.jl"))   # ζ, τ, spectral_radius, gain_limit, b_max

# --- test problems: function, distance of a point from the exact set, initial mesh -----------
bump(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
dbump(x, y) = abs(bump(x, y)) / hypot(0.9 * cos(3x) - 64 * (x - 0.31) * exp(-40 * (x - 0.31)^2), 1.0)      # first order
circle(x, y) = hypot(x, y) - 1.0
dcircle(x, y) = abs(hypot(x, y) - 1.0)                                                                  # exact
sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1.0
dsphere(x, y, z) = abs(sqrt(x^2 + y^2 + z^2) - 1.0)                                                     # exact
needle(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0
dneedle(x, y, z) = abs(needle(x, y, z)) * sqrt(x^2 + (4y)^2 + (4z)^2) / norm((x, 16y, 16z))             # first order
ring(x, y, z) = (sqrt(x^2 + y^2 + z^2) - 1.0, z - 0.3x)                                                 # circle of radius 1 in the plane z = 0.3 x
function dring(x, y, z)                                                                                 # exact
    nrm = hypot(0.3, 1.0)
    dp = (z - 0.3x) / nrm
    q = (x + 0.3dp / nrm, y, z - dp / nrm)
    return hypot(dp, norm(q) - 1.0)
end
Dfun(δ, b, ω) = (δ - ω^2 - b * cos(τ * ω), 2ζ * ω + b * sin(τ * ω))                                     # D-curves of the delayed oscillator
function dD(δ, b, ω)                                                                                    # first order, exact Jacobian
    J = [1.0 -cos(τ * ω) (-2ω + b * τ * sin(τ * ω)); 0.0 sin(τ * ω) (2ζ + b * τ * cos(τ * ω))]
    return norm(J' * ((J * J') \ collect(Dfun(δ, b, ω))))
end
const CASES = (
    (name="peak", f=bump, d=dbump, axes=(-2.0:0.5:2.0, -2.0:0.5:2.0), steps=3:9, tols=10.0 .^ (-2:-0.5:-5)),
    (name="circle", f=circle, d=dcircle, axes=(-2.0:1.0:2.0, -2.0:1.0:2.0), steps=3:9, tols=10.0 .^ (-2:-0.5:-5)),
    (name="sphere", f=sphere, d=dsphere, axes=(-2.0:1.0:2.0, -2.0:1.0:2.0, -2.0:1.0:2.0), steps=2:6, tols=10.0 .^ (-1.5:-0.25:-3.5)),
    (name="needle", f=needle, d=dneedle, axes=(-2.0:0.5:2.0, -2.0:0.5:2.0, -2.0:0.5:2.0), steps=2:6, tols=10.0 .^ (-1.5:-0.25:-3.5)),
    (name="ring", f=ring, d=dring, axes=(-2.0:1.0:2.0, -2.0:1.0:2.0, -2.0:1.0:2.0), steps=3:9, tols=10.0 .^ (-2:-0.5:-5)),
    (name="dcurves", f=Dfun, d=dD, axes=(-1.0:0.5:5.0, -1.5:0.5:1.5, 0.0625:0.125:2.5625), steps=1:6, tols=10.0 .^ (-1.5:-0.5:-4.5)),
)
adaptivekw(tol) = (refinementratio=0.5, abstol=tol, selection=:count, verbosity=0, jumpcheck=0)

function pointerrors(m, d)
    s = MDBM.getinterpolatedsolution(m)
    return [d(getindex.(s, i)...) for i in eachindex(s[1])]
end
function degrees(R)
    deg = zeros(Int, length(R.points))
    for s in R.simplices, i in s
        deg[i] += 1
    end
    return deg
end

# ---------------------------------------------------------------------------------------------
function workprecision()
    open(joinpath(RES, "review1_workprecision.csv"), "w") do io
        println(io, "case,mode,parameter,ncubes,evaluations,maxerror,meanerror,maxerror_reconstruction,maxindicator,cubes_above_tol,cubes_no_parent,minlevel,maxlevel")
        for c in CASES
            function row(mode, par; kw...)
                m = MDBM.MDBMProblem(c.f, c.axes)
                MDBM.solve!(m, mode == "uniform" ? par : 80; verbosity=0, jumpcheck=0, kw...)
                e = pointerrors(m, c.d)
                R = MDBM.reconstruct(m)
                er = maximum(p -> c.d(p...), R.points)
                η = MDBM.getcubeerror(m)
                fin = filter(isfinite, η)
                lv = MDBM.getcubelevel(m)
                tol = mode == "uniform" ? NaN : par
                str = @sprintf("%s,%s,%.4g,%d,%d,%.3e,%.3e,%.3e,%.3e,%d,%d,%d,%d", c.name, mode, par, length(m.ncubes), length(m.fcache), maximum(e), sum(e) / length(e), er,
                    isempty(fin) ? NaN : maximum(fin), mode == "uniform" ? 0 : count(>(tol), e), count(!isfinite, η), minimum(lv), maximum(lv))
                println(io, str)
                println(str)
            end
            foreach(k -> row("uniform", k), c.steps)
            foreach(t -> row("adaptive", t; adaptivekw(t)...), c.tols)
        end
    end
end

# inherited error and level grading: the four combinations
function ablation()
    open(joinpath(RES, "review1_ablation.csv"), "w") do io
        println(io, "case,tolerance,directions,inheritederror,maxleveldiff,ncubes,evaluations,maxerror")
        for (name, tol) in (("peak", 1e-3), ("peak", 1e-4), ("peak", 1e-5), ("needle", 3e-3), ("needle", 1e-3), ("dcurves", 1e-3), ("dcurves", 1e-4)), inh in (0.25, 0.0), bal in (1, 0), dirs in (:all, :auto)
            c = CASES[findfirst(q -> q.name == name, CASES)]
            m = MDBM.solve!(MDBM.MDBMProblem(c.f, c.axes), 80; adaptivekw(tol)..., inheritederror=inh, maxleveldiff=bal, directions=dirs)
            str = @sprintf("%s,%g,%s,%g,%d,%d,%d,%.3e", name, tol, dirs, inh, bal, length(m.ncubes), length(m.fcache), maximum(pointerrors(m, c.d)))
            println(io, str)
            println(str)
        end
    end
end

# two-sided error of the reconstructed polyline of the peak curve: exact curve -> segments and vertices -> exact curve
function twosided()
    g(x) = 0.3 * sin(3x) + 0.8 * exp(-40 * (x - 0.31)^2)
    xs = range(-2, 2; length=8001)
    function dseg(q, a, b)
        ab = b .- a
        t = sum(abs2, ab) == 0 ? 0.0 : clamp(sum((q .- a) .* ab) / sum(abs2, ab), 0, 1)
        return norm(q .- (a .+ t .* ab))
    end
    for (mode, par) in (("uniform", 6), ("uniform", 7), ("adaptive", 1e-3), ("adaptive", 1e-4))
        m = MDBM.MDBMProblem(bump, (-2.0:0.5:2.0, -2.0:0.5:2.0))
        mode == "uniform" ? MDBM.solve!(m, par; verbosity=0, jumpcheck=0) : MDBM.solve!(m, 80; adaptivekw(par)...)
        R = MDBM.reconstruct(m)
        tocurve = maximum(p -> dbump(p...), R.points)
        fromcurve = maximum(x -> minimum(s -> dseg((x, g(x)), R.points[s[1]], R.points[s[2]]), R.simplices), xs)
        @printf("twosided peak %s %g: evaluations %d, vertices -> curve %.3e, curve -> polyline %.3e, n-cube points -> curve %.3e\n", mode, par, length(m.fcache), tocurve, fromcurve,
            maximum(pointerrors(m, dbump)))
    end
end

# ---------------------------------------------------------------------------------------------
function limits()
    S(f, ax, k; kw...) = MDBM.solve!(MDBM.MDBMProblem(f, ax), k; verbosity=0, jumpcheck=0, kw...)
    one = ([-1.0, 1.0], [-1.0, 1.0])
    println("saddle x*y - 0.05, one initial cell, 5 steps: order 1 -> ", length(S((x, y) -> x * y - 0.05, one, 5).ncubes), " n-cubes; order 0 -> ",
        length(S((x, y) -> x * y - 0.05, one, 5; interpolationorder=0).ncubes), "; order 1 on the mesh -1:0.5:1 -> ", length(S((x, y) -> x * y - 0.05, (-1.0:0.5:1.0, -1.0:0.5:1.0), 5).ncubes),
        "; order 1, mesh -1:0.4:1 -> ", length(S((x, y) -> x * y - 0.05, (-1.0:0.4:1.0, -1.0:0.4:1.0), 5).ncubes))
    println("cross x*y, one initial cell, 0 steps: order 1 keeps ", length(S((x, y) -> x * y, one, 0).ncubes), " n-cube; after 5 steps ", length(S((x, y) -> x * y, one, 5).ncubes))
    ev(x, y) = (x^2 + y^2 - 1)^2
    println("even root (x²+y²-1)², mesh 0.5, 5 steps: order 1 -> ", length(S(ev, (-2.0:0.5:2.0, -2.0:0.5:2.0), 5).ncubes), ", order 0 -> ", length(S(ev, (-2.0:0.5:2.0, -2.0:0.5:2.0), 5; interpolationorder=0).ncubes))
    pole(x, y) = 1 / (x - 0.3) + 0 * y
    mp = S(pole, (-2.0:0.5:2.0, -2.0:0.5:2.0), 4)
    vals = abs.(first.(MDBM.getevaluatedfunctionvalues(mp)))
    println("pole 1/(x-0.3), 4 steps: ", length(mp.ncubes), " n-cubes kept; |f| at the evaluated points: smallest ", minimum(vals), ", median ", sort(vals)[end÷2])
    # curved constraint
    cc(x, y) = 1 - (x - 2)^2 - (y - 0.3)^2
    mc = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3.0:1.0:3.0, -3.0:1.0:3.0); constraint=cc), 5; verbosity=0, jumpcheck=0)
    s = MDBM.getinterpolatedsolution(mc)
    Rc = MDBM.reconstruct(mc)
    println("circle with a curved constraint, 5 steps (h = ", 1 / 32, "): smallest true constraint value at the points of the n-cubes ", minimum(cc.(s...)), ", at the points of the reconstruction ",
        minimum(p -> cc(p...), Rc.points))
    # noise
    noise(x, y) = 2 * (hash((x, y)) % 1_000_000) / 1_000_000 - 1
    for a in (0.0, 1e-3)
        f(x, y) = hypot(x, y) - 1.0 + a * noise(x, y)
        m = MDBM.MDBMProblem(f, (-2.0:1.0:2.0, -2.0:1.0:2.0))
        MDBM.solve!(m, 7; verbosity=0, jumpcheck=0)
        cnt = Int[]
        for k in 8:11
            MDBM.solve!(m, 1; verbosity=0, jumpcheck=0)
            push!(cnt, length(m.ncubes))
        end
        println("noise amplitude $a: n-cubes after steps 8..11: ", cnt, " (h = ", 2.0^-8, " … ", 2.0^-11, "), growth ", round.(cnt[2:end] ./ cnt[1:end-1]; digits=2),
            ", largest point error ", maximum(pointerrors(m, dcircle)))
        ma = MDBM.solve!(MDBM.MDBMProblem(f, (-2.0:1.0:2.0, -2.0:1.0:2.0)), 14; adaptivekw(1e-4)...)
        η = MDBM.getcubeerror(ma)
        println("   adaptive, tolerance 1e-4, at most 14 steps: ", length(ma.ncubes), " n-cubes, ", count(>(1e-4), η), " above the tolerance, levels ", extrema(MDBM.getcubelevel(ma)),
            ", evaluations ", length(ma.fcache), ", largest point error ", maximum(pointerrors(ma, dcircle)))
    end
    # acceptance tolerance in n = 4, 5: n-cubes cut by a hyperplane that are not kept (initial mesh 4^n, no refinement)
    for n in (3, 4, 5, 6), tol in (0.5, NaN)
        lost = 0
        cut = 0
        rng = Random.MersenneTwister(1)
        for q in 1:(n == 6 ? 6 : 20)
            # random directions, and every second one the least favourable direction (1, a, …, a), a = 1/(√n + 1)
            g = iseven(q) ? [j == 1 + q ÷ 2 % n ? 1.0 : 1 / (sqrt(n) + 1) for j in 1:n] .* rand(rng, (-1, 1), n) : randn(rng, n)
            g ./= norm(g)
            c0 = 0.3 * randn(rng)
            f = (x...) -> sum(g .* x) - c0
            m = MDBM.MDBMProblem(f, ntuple(_ -> -2.0:1.0:2.0, n))
            isnan(tol) ? MDBM.interpolate!(m) : MDBM.interpolate!(m; ncubetolerance=tol)
            kept = Set(nc.corner for nc in m.ncubes)
            for I in Iterators.product(ntuple(_ -> 0:3, n)...)
                vmin = sum(min(g[j] * (I[j] - 2), g[j] * (I[j] - 1)) for j in 1:n) - c0
                vmax = sum(max(g[j] * (I[j] - 2), g[j] * (I[j] - 1)) for j in 1:n) - c0
                if vmin < -1e-12 && vmax > 1e-12
                    cut += 1
                    (Tuple(Int64.(I) .* MDBM.UNIT) in kept) || (lost += 1)
                end
            end
        end
        println("hyperplanes in n = $n, acceptance tolerance ", isnan(tol) ? "default" : tol, ": ", lost, " of ", cut, " cut n-cubes not kept")
    end
end

# ---------------------------------------------------------------------------------------------
function dcurves()
    ax = (:δ => -1.0:0.5:5.0, :b => -1.5:0.5:1.5, :ω => 0.0625:0.125:2.5625)
    for tol in (1e-2, 1e-3, 1e-4)
        m = MDBM.solve!(MDBM.MDBMProblem(Dfun, ax), 60; adaptivekw(tol)...)
        R = MDBM.reconstruct(m)
        e = pointerrors(m, dD)
        er = [dD(p...) for p in R.points]
        deg = degrees(R)
        pl = MDBM.polylines(R)
        η = MDBM.getcubeerror(m)
        @printf("dcurves tol %.0e: n-cubes %d, evaluations %d, points %d, segments %d, branches %d (closed %d), open ends %d, largest degree %d, shortest segment %.2e\n", tol, length(m.ncubes), length(m.fcache),
            length(R.points), length(R.simplices), length(pl), count(p -> p[1] == p[end], pl), length(MDBM.boundaryfacets(R)), maximum(deg),
            minimum(s -> norm(collect(R.points[s[1]]) .- collect(R.points[s[2]])), R.simplices))
        @printf("    error of the n-cube points: max %.3e (%.2f tol), above tol: %d; reconstruction points: max %.3e (%.2f tol); n-cubes without parent: %d; levels %s; points per branch %s\n",
            maximum(e), maximum(e) / tol, count(>(tol), e), maximum(er), maximum(er) / tol, count(!isfinite, η), string(extrema(MDBM.getcubelevel(m))), string(length.(pl)))
    end
    # per-parameter tolerance
    m = MDBM.solve!(MDBM.MDBMProblem(Dfun, ax), 60; refinementratio=0.5, abstol=(2e-3, 2e-3, 5e-4), selection=:count, verbosity=0, jumpcheck=0)
    println("dcurves with abstol = (2e-3, 2e-3, 5e-4): n-cubes ", length(m.ncubes), ", evaluations ", length(m.fcache))
    # with the frequency range starting at zero
    m0 = MDBM.solve!(MDBM.MDBMProblem(Dfun, (:δ => -1.0:0.5:5.0, :b => -1.5:0.5:1.5, :ω => 0.0:0.125:2.5)), 60; adaptivekw(1e-3)...)
    R0 = MDBM.reconstruct(m0)
    println("dcurves with ω ticks 0:0.125:2.5: n-cubes ", length(m0.ncubes), ", evaluations ", length(m0.fcache), ", reconstruction points with ω = 0: ", count(p -> p[3] == 0, R0.points),
        ", largest degree ", maximum(degrees(R0)), ", branches ", length(MDBM.polylines(R0)))
    # semi-discretization against the exact stability boundary at b = ±0.5 (bisection in δ)
    function bis(f, a, b)
        fa = f(a)
        for _ in 1:60
            c = (a + b) / 2
            fc = f(c)
            (fa * fc <= 0) ? (b = c) : (a = c; fa = fc)
        end
        return (a + b) / 2
    end
    ω1 = bis(w -> 2ζ * w + 0.5 * sin(w * τ), 1.5, 1.6)
    δ1 = ω1^2 + 0.5 * cos(ω1 * τ)
    ω2 = bis(w -> 2ζ * w + 0.5 * sin(w * τ), 0.9, 1.0)
    δ2 = ω2^2 + 0.5 * cos(ω2 * τ)
    println("exact boundary at b = 0.5: δ = ", δ2, " (ω = ", ω2, ") and δ = ", δ1, " (ω = ", ω1, ")")
    for r in (12, 24, 48, 96, 192)
        t = @elapsed for _ in 1:200
            spectral_radius(1.7, 0.3; r=r)
        end
        @printf("   r = %3d: matrix %d x %d, %.0f µs per call, error of the left boundary %+.2e, of the right boundary %+.2e\n", r, r + 2, r + 2, 1e6 * t / 200,
            bis(d -> spectral_radius(d, 0.5; r=r) - 1, 1.2, 1.6) - δ2, bis(d -> spectral_radius(d, 0.5; r=r) - 1, 1.7, 2.2) - δ1)
    end
end

const PARTS = (; workprecision, ablation, twosided, limits, dcurves)
for name in (isempty(ARGS) ? keys(PARTS) : Symbol.(ARGS))
    println("=== ", name)
    PARTS[name]()
end
