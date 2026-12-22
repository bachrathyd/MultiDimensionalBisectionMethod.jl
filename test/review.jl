# Test sets proposed in the third review round: one parameter, many dimensions, guards, randomized properties.
using Random
import RecipesBase

@testset "1D problems (N = 1)" begin
    # Roots of sin(x) on [0.5, 10.0]: exact roots at π, 2π, 3π
    p = MDBM.solve!(MDBM.MDBMProblem(sin, (:x => 0.5:0.5:10.0,)), 12; verbosity=0)
    (xs,) = MDBM.getinterpolatedsolution(p)
    roots = sort(unique(r -> round(r; digits=3), xs))
    @test length(roots) == 3
    @test maximum(abs.(roots .- [π, 2π, 3π])) < 1e-6
    R = MDBM.reconstruct(p)
    @test R isa MDBM.Reconstruction{1}
    @test length(R.simplices) == 3

    # 1D constraint-only interval: 1 - x^2 >= 0 -> [-1, 1]
    q = MDBM.solve!(MDBM.MDBMProblem(nothing, (:x => -2.0:0.5:2.0,); constraint=x -> 1 - x^2), 20;
        abstol=1e-4, verbosity=0)
    Rq = MDBM.reconstruct(q)
    len = sum(s -> abs(Rq.points[s[2]][1] - Rq.points[s[1]][1]), Rq.simplices)
    @test isapprox(len, 2.0; atol=1e-3)
end

@testset "smooth with subdivisions = 1 returns corrected points" begin
    circle(x, y) = hypot(x, y) - 1.5
    p = MDBM.solve!(MDBM.MDBMProblem(circle, (-2.0:1.0:2.0, -2.0:1.0:2.0)), 2; verbosity=0)
    R = MDBM.reconstruct(p)
    P = MDBM.smooth(R, p; subdivisions=1)
    @test length(P.simplices) == length(R.simplices)
    @test length(P.points) == length(R.points)
    @test maximum(q -> abs(circle(q...)), P.points) < maximum(q -> abs(circle(q...)), R.points) / 10
end

@testset "NaN and Inf corners dropped for order 0 and for constraints" begin
    # Order 0 with NaN in f
    f_nan(x, y) = (x < 0 && y < 0) ? NaN : x^2 + y^2 - 1.0
    p0 = MDBM.solve!(MDBM.MDBMProblem(f_nan, (-2.0:0.5:2.0, -2.0:0.5:2.0)), 4;
        interpolationorder=0, verbosity=0)
    @test all(nc -> all(b -> all(isfinite, MDBM.fvalue(p0.core, MDBM.cornerkey(nc, b))), 0:3), p0.ncubes)

    # Order 1 with NaN in constraint
    c_nan(x, y) = x < 0 ? NaN : 1.0
    p1 = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1.0, (-2.0:0.5:2.0, -2.0:0.5:2.0);
        constraint=c_nan), 4; verbosity=0)
    @test all(nc -> all(b -> all(isfinite, MDBM.cvalue(p1.core, MDBM.cornerkey(nc, b))), 0:3), p1.ncubes)
    x1, _ = MDBM.getinterpolatedsolution(p1)
    @test minimum(x1) >= 0.0
end

@testset "periodic axis with constraint cutting the seam" begin
    # Annulus-like region r <= 1.5 + 0.3 cos(φ) on periodic φ ∈ [0, 2π]
    axes = (MDBM.GridAxis(range(0, 2π; length=9), :φ; periodic=true), :r => 0.0:0.5:3.0)
    m = MDBM.solve!(MDBM.MDBMProblem(nothing, axes; constraint=(φ, r) -> 1.5 + 0.3 * cos(φ) - r), 3; verbosity=0)
    R = MDBM.reconstruct(m)
    bnd = MDBM.boundaryfacets(R)
    # Every boundary edge must lie on r = 0 or on r ≈ 1.5 + 0.3 cos(φ), NEVER along the interior seam φ = 0/2π
    for (i, j) in bnd
        p, q = R.points[i], R.points[j]
        on_bottom = (abs(p[2]) < 1e-9 && abs(q[2]) < 1e-9)
        on_top = (abs(1.5 + 0.3 * cos(p[1]) - p[2]) < 2e-2 && abs(1.5 + 0.3 * cos(q[1]) - q[2]) < 2e-2)
        @test on_bottom || on_top
    end
end

@testset "Float32 with interpolationorder = 2" begin
    f32(x, y) = (x - 0.1f0)^2 + (y + 0.07f0)^2 - 1.5f0^2
    ax32 = (-2.0f0:1.0f0:2.0f0, -2.0f0:1.0f0:2.0f0)
    p1 = MDBM.solve!(MDBM.MDBMProblem(f32, ax32), 3; interpolationorder=1, verbosity=0)
    p2 = MDBM.solve!(MDBM.MDBMProblem(f32, ax32), 3; interpolationorder=2, verbosity=0)
    err(p) = ((x, y) = MDBM.getinterpolatedsolution(p); maximum(abs, f32.(x, y)))
    @test eltype(MDBM.getinterpolatedsolution(p2)[1]) === Float32
    @test err(p2) < err(p1) / 5
end

@testset "decreasing axis ticks" begin
    f(x, y) = x^2 + y^2 - 1.5^2
    inc = MDBM.solve!(MDBM.MDBMProblem(f, (-2.0:0.5:2.0, -2.0:0.5:2.0)), 4; verbosity=0)
    dec = MDBM.solve!(MDBM.MDBMProblem(f, (2.0:-0.5:-2.0, -2.0:0.5:2.0)), 4; verbosity=0)
    @test length(dec.ncubes) == length(inc.ncubes)
    xd, yd = MDBM.getinterpolatedsolution(dec)
    @test maximum(abs.(hypot.(xd, yd) .- 1.5)) < 1e-3
    # Gradient in physical units must still be ≈ (2x, 2y)
    G = MDBM.getinterpolatedgradient(dec)
    @test maximum(i -> norm(G[i][:, 1] - SVector(2xd[i], 2yd[i])), eachindex(xd)) < 0.1
    @test isempty(MDBM.boundaryfacets(MDBM.reconstruct(dec)))
end

@testset "6 parameters and 5 equations (curve in R^6)" begin
    # Circle in (x1, x2) embedded in R^6 via 4 linear hyperplanes
    f6(x1, x2, x3, x4, x5, x6) = (x1^2 + x2^2 - 1.0, x3 - 0.2x1, x4 + 0.1x2, x5 - 0.15x1, x6 - 0.05)
    ax6 = ntuple(_ -> -1.5:1.5:1.5, 6)
    p6 = MDBM.solve!(MDBM.MDBMProblem(f6, ax6), 3; verbosity=0)
    @test !isempty(p6.ncubes)
    sol = MDBM.getinterpolatedsolution(p6)
    @test maximum(abs.(sol[1] .^ 2 .+ sol[2] .^ 2 .- 1.0)) < 5e-2
    @test maximum(abs.(sol[6] .- 0.05)) < 1e-12
    R6 = MDBM.reconstruct(p6)
    @test R6 isa MDBM.Reconstruction{2}
    @test isempty(MDBM.boundaryfacets(R6))
end

@testset "getevaluatedconstraintvalues and ordered constraints" begin
    c1(x, y) = 1.0 - x^2 - y^2
    c2(x, y) = x + y
    p = MDBM.solve!(MDBM.MDBMProblem(nothing, (-2.0:0.5:2.0, -2.0:0.5:2.0); constraint=(c1, c2)), 2; verbosity=0)
    cv = MDBM.getevaluatedconstraintvalues(p)
    xe, ye = MDBM.getevaluatedpoints(p)
    @test length(cv) == length(xe) == length(p.ccache)
    @test all(i -> cv[i][1] ≈ c1(xe[i], ye[i]), eachindex(cv))
    @test any(v -> isnan(v[2]), cv) # c2 skipped outside c1 >= 0
    @test all(i -> isnan(cv[i][2]) || cv[i][2] ≈ c2(xe[i], ye[i]), eachindex(cv))
end

@testset "axesextend! guards and errorhistogram limits" begin
    p = MDBM.solve!(MDBM.MDBMProblem((φ, r) -> r - 1.0, (MDBM.GridAxis(range(0, 2π; length=5), :φ; periodic=true), :r => 0.0:0.5:2.0)), 2; verbosity=0)
    @test_throws ArgumentError MDBM.axesextend!(p, :φ; append=[3π])
    @test_throws ArgumentError MDBM.axesextend!(p, :r; append=[Inf])
    @test_throws ArgumentError MDBM.solve!(p, 1; refinementratio=-0.5, verbosity=0)
    @test_throws ArgumentError MDBM.solve!(p, 1; abstol=-1e-3, verbosity=0)
    # errorhistogram with explicit limits
    s = sprint(io -> MDBM.errorhistogram(io, p; limits=(1e-6, 1.0), abstol=1e-3))
    @test occursin("error indicator", s)
end

@testset "randomized property-based: random ellipses (topology, length, error)" begin
    rng = MersenneTwister(2026)
    for _ in 1:10
        cx, cy = 0.2 * (rand(rng) - 0.5), 0.2 * (rand(rng) - 0.5)
        a, b = 0.5 + 0.6 * rand(rng), 0.5 + 0.6 * rand(rng)
        θ = π * rand(rng)
        sθ, cθ = sincos(θ)
        f(x, y) = begin
            u = cθ * (x - cx) + sθ * (y - cy)
            v = -sθ * (x - cx) + cθ * (y - cy)
            (u / a)^2 + (v / b)^2 - 1.0
        end
        p = MDBM.solve!(MDBM.MDBMProblem(f, (-2.0:0.5:2.0, -2.0:0.5:2.0)), 40;
            abstol=1e-3, refinementratio=0.5, selection=:count, verbosity=0)
        R = MDBM.reconstruct(p)
        @test isempty(MDBM.boundaryfacets(R))
        lines = MDBM.polylines(R)
        @test length(lines) == 1 && lines[1][1] == lines[1][end]
        @test length(lines[1]) - 1 == length(R.simplices)
        # Ramanujan perimeter approximation (accurate to < 1e-4 for these aspect ratios)
        h = ((a - b) / (a + b))^2
        perim_ref = π * (a + b) * (1 + 3h / (10 + sqrt(4 - 3h)))
        perim = sum(s -> hypot((R.points[s[2]] .- R.points[s[1]])...), R.simplices)
        @test isapprox(perim, perim_ref; rtol=2e-3)
    end
end

@testset "randomized property-based: axis scaling invariance" begin
    rng = MersenneTwister(42)
    f0(x, y) = y - 0.4 * sin(2.5x) - 0.5 * exp(-25 * (x - 0.2)^2)
    ref = MDBM.solve!(MDBM.MDBMProblem(f0, (-2.0:0.5:2.0, -2.0:0.5:2.0)), 50;
        abstol=(1e-3, 1e-3), refinementratio=0.5, selection=:count, verbosity=0)
    for _ in 1:5
        sx, sy = 10.0^(6 * rand(rng) - 3), 10.0^(6 * rand(rng) - 3)
        p = MDBM.solve!(MDBM.MDBMProblem((x, y) -> f0(x / sx, y / sy), ((-2.0:0.5:2.0) .* sx, (-2.0:0.5:2.0) .* sy)), 50;
            abstol=(1e-3 * sx, 1e-3 * sy), refinementratio=0.5, selection=:count, verbosity=0)
        @test Set(p.ncubes) == Set(ref.ncubes)
    end
end

@testset "threaded determinism" begin
    f(x, y, z) = x^2 + 2y^2 + 3z^2 - 1.5
    ax = (-2.0:0.5:2.0, -2.0:0.5:2.0, -2.0:0.5:2.0)
    a = MDBM.solve!(MDBM.MDBMProblem(f, ax), 3; verbosity=0)
    b = MDBM.solve!(MDBM.MDBMProblem(f, ax), 3; verbosity=0)
    @test Set(a.ncubes) == Set(b.ncubes)
    @test a.fcache == b.fcache
end


@testset "tolerance not reached, steps left out, limits" begin
    circle() = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1, (-2:0.5:2, -2:0.5:2))
    @test_logs (:warn, r"tolerance is not reached: the 4 steps ran out") match_mode = :any redirect_stdout(() -> MDBM.solve!(circle(), 4; abstol=1e-6), devnull)
    m = @test_logs redirect_stdout(() -> MDBM.solve!(circle(); abstol=1e-5), devnull)
    @test all(<(1e-5), MDBM.getcubeerror(m))
    @test_throws ArgumentError MDBM.solve!(circle())
    @test length(MDBM.solve!(circle(); evaluationlimit=3000, verbosity=0).fcache) <= 3000
    # noise: the tolerance cannot be reached; the safeguard stops the run, with a warning also for verbosity = 0
    noisy = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1 + 0.01 * sin(1e7x) * cos(1e7y), (-2:0.5:2, -2:0.5:2))
    @test_logs (:warn, r"memory limit") MDBM.solve!(noisy; abstol=1e-8, memorylimit=2e7, verbosity=0)
    @test 0 < MDBM.memoryestimate(noisy) < 4e7 && all(noisy.fitted)
    # the prediction counts the temporary arrays, and it works when the steps are called one by one
    @test MDBM.memoryneed(1e6, 2.0) == (6e6, 4e6)
    @test MDBM.memoryneed(1e6, 0.5) == (3e6, 0.0)
    @test MDBM.freememory(Inf, 1e12) == Inf && MDBM.freememory(1e9, 1e6) == Inf
    stepwise = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1 + 0.01 * sin(1e7x) * cos(1e7y), (-2:0.5:2, -2:0.5:2))
    warned = false
    for _ in 1:40
        msgs = Test.collect_test_logs(() -> MDBM.solve!(stepwise, 1; abstol=1e-8, memorylimit=2e7, verbosity=0))[1]
        if any(l -> occursin("memory limit", string(l.message)), msgs)
            warned = true
            break
        end
    end
    # the peak of the process is below twice the stored bytes; the last step can grow more than the one before it
    @test warned && 2 * MDBM.memoryestimate(stepwise) < 2e7
end

@testset "isolated points: order 0 by default" begin
    f(x, y) = (x^2 + y^2 - 4.0, y - sin(2x))
    ax = (-3:0.5:3, -3:0.5:3)
    p = MDBM.solve!(MDBM.MDBMProblem(f, ax), 10; verbosity=0)
    q = MDBM.solve!(MDBM.MDBMProblem(f, ax), 10; interpolationorder=0, neighbourcheck=:every, verbosity=0)
    @test Set(p.ncubes) == Set(q.ncubes)
    MDBM.interpolate!(p; refit=true, interpolationorder=1)
    X = collect(zip(MDBM.getinterpolatedsolution(p)...))
    @test length(unique(x -> round.(x; digits=3), X)) == 2
    @test maximum(x -> maximum(abs, f(x...)), X) < 1e-5
    # one parameter: the linear fit accepts every sign change, order 1 stays; a pole is recognized
    r = MDBM.solve!(MDBM.MDBMProblem(tan, (0.5:0.5:7.0,)), 12; verbosity=0)
    @test sort(unique(round.(MDBM.getinterpolatedsolution(r)[1][.!MDBM.jumpcubes(r)]; digits=6))) ≈ [3.141593, 6.283185]
end

@testset "poles at a loose tolerance" begin
    m = MDBM.MDBMProblem((x, y) -> y - tan(x), (-5:0.5:5, -5:0.5:5))
    @test_logs (:warn, r"may lie on a pole") match_mode = :any redirect_stdout(() -> MDBM.solve!(m; abstol=1e-2), devnull)
    MDBM.dropcubes!(m, MDBM.jumpcubes(m; shallow=true))
    x, y = MDBM.getinterpolatedsolution(m)
    @test maximum(abs.(y .* cos.(x) .- sin.(x))) < 0.1           # about 1 on a pole; a good point: tolerance * sec(x), up to 0.05
end

@testset "initial grids with unequal cells, deep levels" begin
    n = map(([0.0, 0.1, 1.0], [0.0, 0.5, 1.0])) do t
        length(MDBM.solve!(MDBM.MDBMProblem((x, y) -> x - 0.05 + 0.1y, (t, [0.0, 1.0])); abstol=1e-4, verbosity=0).fcache)
    end
    @test n[1] <= n[2] + 4                                        # a linear function needs no refinement beyond the first estimate
    for k in (35, 39)
        m = MDBM.solve!(MDBM.MDBMProblem((x, y) -> (x - 0.3, y - 0.7), (0:1/16:1.0, 0:1/16:1.0)), k; verbosity=0)
        @test length(MDBM.reconstruct(m).points) >= 1
    end
end

@testset "side data of several levels, plots in one parameter" begin
    c(x, y) = 1 - x^2 - y^2
    m = MDBM.MDBMProblem(nothing, (-1:0.25:1, -1:0.25:1); constraint=c, sidedata=(x, y) -> x)
    for (level, p) in zip((0.0, 0.5), MDBM.solvelevels(m, [0.0, 0.5], 2; verbosity=0))
        (x, y), s = MDBM.getsidedata(p)
        @test all(c.(x, y) .>= level) && s == x
    end
    p = MDBM.solve!(MDBM.MDBMProblem(sin, (0.5:0.5:10.0,)), 5; verbosity=0)
    xs, ys = RecipesBase.apply_recipe(Dict{Symbol,Any}(), p)[1].args
    @test length(unique(round.(xs; digits=5))) == 3 && all(iszero, ys)          # a root is found from both n-cubes next to it
end

@testset "bookkeeping in blocks" begin
    n = 3 * MDBM.PARALLELCUBES
    @test reduce(vcat, MDBM.overblocks(collect, n)) == 1:n
    @test length(MDBM.blocks(10)) == 1 && length(MDBM.blocks(0)) == 1
    # positions of the corners: taken over from the siblings or not, found on one thread or on several
    m = MDBM.solve!(MDBM.MDBMProblem((x, y, z) -> x^2 + 4y^2 + 9z^2 - 1, (-1:0.5:1.5, -1:0.5:1.5, -1:0.5:1.5)); abstol=1e-3, verbosity=0)
    cubes, nodes = m.core.ncubes, [d.node for d in m.core.data]
    for order in (eachindex(cubes), sortperm(cubes; by=hash))
        t = MDBM.GridTable{MDBM.PointKey{3},Int}()
        pos = MDBM.cornerpositions(t, m.core.tree, cubes[order], nodes[order], 0)
        # the order of the points does not depend on the number of threads: that of their first occurrence
        @test length(cubes) > MDBM.PARALLELCUBES && t.keys == unique(MDBM.cornerkey(nc, b) for nc in cubes[order] for b in 0:7)
        @test all(t.keys[pos[j]] == MDBM.cornerkey(cubes[order[((j-1)>>3)+1]], (j - 1) & 7) for j in eachindex(pos))
    end
    # an error of the user's metric arrives as it is, also from a task
    m = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1, (-2:0.1:2, -2:0.1:2))
    @test_throws DomainError MDBM.solve!(m; abstol=1e-3, errormetric=(dx, x) -> throw(DomainError(0)), verbosity=0)
end

@testset "a stopped evaluation leaves no points without a value" begin
    # the wrong number of values is an error (an exception of the function itself is stored as NaN)
    calls = Ref(0)
    f(x, y) = (calls[] += 1) > 60 ? (1.0, 2.0) : x^2 + y^2 - 1
    p = MDBM.MDBMProblem(f, (-1.5:0.5:1.5, -1.5:0.5:1.5))
    @test_throws Exception MDBM.solve!(p, 4; verbosity=0)
    @test all(v -> all(isfinite, v), values(p.fcache)) && all(k -> haskey(p.fcache, k), keys(p.fcache))
    g(X) = length(X) > 60 ? zeros(3) : [x^2 + y^2 - 1 for (x, y) in X]
    p = MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1, (-1.5:0.5:1.5, -1.5:0.5:1.5); vectorized=g)
    @test_throws Exception MDBM.solve!(p, 6; verbosity=0)
    @test all(v -> all(isfinite, v), values(p.fcache))
    # the points of one call are sorted
    ok = Ref(true)
    h(X) = (ok[] &= issorted(X); [x^2 + y^2 - 1 for (x, y) in X])
    q = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1, (-1.5:0.5:1.5, -1.5:0.5:1.5); vectorized=h), 4; verbosity=0)
    @test ok[] && length(q.fcache) == length(MDBM.solve!(MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1, (-1.5:0.5:1.5, -1.5:0.5:1.5)), 4; verbosity=0).fcache)
end

@testset "constraint across a periodic seam, 3D region" begin
    ax = (MDBM.GridAxis(range(0, 2π; length=9), :φ; periodic=true), 0.0:0.5:3.0, 0.0:0.5:1.0)
    m = MDBM.solve!(MDBM.MDBMProblem(nothing, ax; constraint=(φ, r, z) -> 1.5 + 0.3 * cos(φ) + 0.2z - r), 2; verbosity=0)
    R = MDBM.reconstruct(m)
    onseam(i) = any(v -> abs(R.points[i][1] - v) < 1e-9, (0, 2π))
    @test !any(t -> all(onseam, t), MDBM.boundaryfacets(R))
end
