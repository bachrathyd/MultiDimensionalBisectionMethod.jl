import MultiDimensionalBisectionMethod as MDBM
using MultiDimensionalBisectionMethod: MDBMProblem, GridAxis, solve!, interpolate!, refine!, checkneighbour!,
    connect, triangulation, getinterpolatedsolution, getinterpolatedgradient, getevaluatedpoints,
    getevaluatedfunctionvalues, getcubeerror, getcubelevel, jumpcubes, dropcubes!, getsidedata, recreate, reconstruct, boundaryfacets, axesextend!
using Test, LinearAlgebra, StaticArrays
import Aqua

# speed.jl (last test) runs without the bounds checks and the coverage of Pkg.test; the package is
# compiled for that in the background, while the other tests run
plainjulia(args...) = `$(first(Base.julia_cmd())) --project=$(Base.active_project()) --startup-file=no --check-bounds=auto --code-coverage=none -t 1 $args`
const COMPILING = run(plainjulia("-e", "import MultiDimensionalBisectionMethod"); wait=false)

nsphere(x...) = norm(x) - 1.0
radius_err(m) = (s = getinterpolatedsolution(m); maximum(abs.(sqrt.(sum(c -> c .^ 2, s)) .- 1.0)))
ax2 = [-2.0:1.0:2.0, -2.0:1.0:2.0]
ax3 = [-2.0:1.0:2.0, -2.0:1.0:2.0, -2.0:1.0:2.0]

struct TestPose
    x::Float64
    th::Float64
end
Base.:+(a::TestPose, b::TestPose) = TestPose(a.x + b.x, a.th + b.th)
Base.:-(a::TestPose, b::TestPose) = TestPose(a.x - b.x, a.th - b.th)
Base.:*(s::Real, a::TestPose) = TestPose(s * a.x, s * a.th)

@testset "grid" begin
    ax = GridAxis([0.0, 1.0, 3.0], :a)
    @test MDBM.axisvalue(ax, Int64(0)) == 0.0
    @test MDBM.axisvalue(ax, MDBM.UNIT) == 1.0
    @test MDBM.axisvalue(ax, 2 * MDBM.UNIT) == 3.0
    @test MDBM.axisvalue(ax, MDBM.UNIT + MDBM.UNIT ÷ 2) == 2.0
    @test MDBM.axisvalue(ax, 2.5 * MDBM.UNIT) == 4.0          # linear extrapolation
    nc = MDBM.NCube{2}((MDBM.UNIT, Int64(0)), (Int8(1), Int8(1)))
    @test MDBM.cornerkey(nc, 3) == (MDBM.UNIT + MDBM.UNIT ÷ 2, MDBM.UNIT ÷ 2)
    @test MDBM.ancestor(nc, 1) == MDBM.NCube{2}((MDBM.UNIT, Int64(0)), (Int8(0), Int8(0)))
    @test MDBM.ancestor(nc, 2) === nothing
end

@testset "problem construction" begin
    m = MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (:x => -5:5, :y => -5:2:5))
    @test m isa MDBMProblem{2,1,0}
    @test m.axes[1].name == :x && eltype(m.axes[1].ticks) == Float64
    @test length(m.ncubes) == 10 * 5
    m2 = MDBMProblem((x, y, z) -> (x + y, z), ax3; constraint=(x, y, z) -> (x, y, z))
    @test m2 isa MDBMProblem{3,2,3}
    m3 = MDBMProblem(nothing, ax2; constraint=(x, y) -> 1 - x^2 - y^2)
    @test m3 isa MDBMProblem{2,0,1}
    @test_throws ArgumentError MDBMProblem(nothing, ax2)
    @test_throws ArgumentError GridAxis([1.0])
end

@testset "reference results of MDBM.jl v0.2.2" begin
    @testset "circle, order 1: second-order error" begin
        errs = map((4, 6, 8)) do it
            radius_err(solve!(MDBMProblem(nsphere, ax2), it; verbosity=0))
        end
        @test errs[1] < 6e-4 && errs[2] < 4e-5 && errs[3] < 2.5e-6
        @test 3.5 < log2(errs[1] / errs[2]) < 4.5
        m = solve!(MDBMProblem(nsphere, ax2), 6; verbosity=0)
        @test length(m.ncubes) == 700
        @test length(m.fcache) == 2581
        @test length(connect(m)) == 520
    end
    @testset "circle, order 0: first-order error" begin
        errs = map((4, 6, 8)) do it
            radius_err(solve!(MDBMProblem(nsphere, ax2), it; verbosity=0, interpolationorder=0))
        end
        @test 1.4 < log2(errs[1] / errs[2]) < 2.4
        @test errs[3] < 3e-3
        m = solve!(MDBMProblem(nsphere, ax2), 6; verbosity=0, interpolationorder=0)
        @test length(m.ncubes) == 516 && length(m.fcache) == 2113
    end
    @testset "sphere and curve of codimension 2 in 3D" begin
        m = solve!(MDBMProblem(nsphere, ax3), 3; verbosity=0)
        @test length(m.ncubes) == 1352 && length(m.fcache) == 3787
        @test radius_err(m) < 5e-3
        e = connect(m)
        @test length(e) == 2364
        @test !isempty(triangulation(e))
        m2 = solve!(MDBMProblem((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x), ax3), 5; verbosity=0)
        @test length(m2.ncubes) == 540
        @test radius_err(m2) < 3e-4
        x, y, z = getinterpolatedsolution(m2)
        @test maximum(abs.(z .- 0.3 .* x)) < 1e-10
    end
end

@testset "interpolation order 2 (halo stencil)" begin
    skew(x, y) = (x - 0.13)^2 / 1.3 + (y + 0.07)^2 + 0.2 * x * y + 0.15 * sin(3x) - 1.0
    dskew(x, y) = hypot(2 * (x - 0.13) / 1.3 + 0.2y + 0.45 * cos(3x), 2 * (y + 0.07) + 0.2x)
    err(m) = ((x, y) = getinterpolatedsolution(m); maximum(abs.(skew.(x, y)) ./ dskew.(x, y)))
    run(o, k) = solve!(MDBMProblem(skew, ax2), k; verbosity=0, interpolationorder=o)
    e1 = [err(run(1, k)) for k in (5, 6)]
    e2 = [err(run(2, k)) for k in (5, 6)]
    @test 1.8 < log2(e1[1] / e1[2]) < 2.2                 # order 1: second-order error
    @test 2.7 < log2(e2[1] / e2[2]) < 3.3                 # order 2: third-order error
    @test e2[2] < e1[2] / 20
    a, b = run(1, 6), run(2, 6)
    @test Set(a.ncubes) == Set(b.ncubes)                  # the selection of the n-cubes is that of order 1
    @test 1.1 < length(b.fcache) / length(a.fcache) < 1.5 # the halo costs additional evaluations
    # the quadratic fit reproduces a quadratic function exactly
    m = solve!(MDBMProblem((x, y) -> 0.3x^2 - 0.2x * y + 0.1y^2 + x - 0.8y - 0.4, ax2), 3; verbosity=0, interpolationorder=2)
    @test any(nc -> MDBM.quadraticmodel(m.core, nc)[1], m.ncubes)
    x, y = getinterpolatedsolution(m)
    f(x, y) = 0.3x^2 - 0.2x * y + 0.1y^2 + x - 0.8y - 0.4
    inner = [i for i in eachindex(x) if abs(x[i]) < 1.7 && abs(y[i]) < 1.7]         # whole stencil inside the range
    @test maximum(abs.(f.(x[inner], y[inner]))) < 1e-12
    # three parameters, two equations, a constraint; n-cubes at the edge of the range keep order 1
    g(x, y, z) = (norm((x, y, z)) - 1.0, z - 0.3x + 0.013)
    c(x, y, z) = y + 0.3
    m3 = solve!(MDBMProblem(g, ax3; constraint=c), 4; verbosity=0, interpolationorder=2)
    m1 = solve!(MDBMProblem(g, ax3; constraint=c), 4; verbosity=0, interpolationorder=1)
    r(m) = maximum(p -> abs(norm(p) - 1), zip(getinterpolatedsolution(m)...))
    @test r(m3) < r(m1) / 3
    @test minimum(getinterpolatedsolution(m3)[2]) > -0.3 - 1e-12
    edge = solve!(MDBMProblem((x, y) -> y - 0.3x - 1.9, ax2), 3; verbosity=0, interpolationorder=2)  # line near the upper edge
    @test !isempty(edge.ncubes) && maximum(abs.(getinterpolatedsolution(edge)[2] .- 0.3 .* getinterpolatedsolution(edge)[1] .- 1.9)) < 1e-12
end

@testset "gradient in physical units" begin
    m = solve!(MDBMProblem((x, y) -> 3x - 2y - 0.1, [0.0:0.5:1.0, 0.0:0.25:1.0]), 2; verbosity=0)
    @test all(g -> g ≈ SMatrix{2,1}(3.0, -2.0), getinterpolatedgradient(m))
    x, y = getinterpolatedsolution(m)
    @test maximum(abs.(3 .* x .- 2 .* y .- 0.1)) < 1e-12
end

@testset "gradient arrows" begin
    line = solve!(MDBMProblem((x, y) -> 3x - 2y - 0.1, [0.0:0.5:1.0, 0.0:0.25:1.0]), 2; verbosity=0)
    for mode in (:all, :scaled, :normal)
        p, v, labels = MDBM.gradientarrows(line, (1, 2), mode)
        @test length(p) == length(v[1]) == length(line.ncubes) && length(v) == length(labels) == 1
        @test all(g -> all(g .≈ (3.0, -2.0)), v[1])
    end
    # unit circle as projection of a curve in space: the normal is radial and never changes its side
    curve = solve!(MDBMProblem((x, y, z) -> (z - x * y, x^2 + y^2 - 1), ax3), 5; verbosity=0)
    p, v, _ = MDBM.gradientarrows(curve, (1, 2), :normal)
    radial = [(q[1] * g[1] + q[2] * g[2]) / hypot(q...) / hypot(g...) for (q, g) in zip(p, v[1])]
    @test all(>(0.999), radial) || all(<(-0.999), radial)
    @test length(MDBM.gradientarrows(curve, (1, 2, 3), :all)[2]) == 2
    # characteristic equation λ² + dλ + k = 0: the roots cross at d = 0 and are unstable for d < 0
    D(d, k, ω) = (s = im * ω; z = s^2 + d * s + k; (real(z), imag(z)))
    osc = solve!(MDBMProblem(D, (:d => -1.1:0.5:1.0, :k => 0.5:0.5:2.0, :ω => 0.3:0.5:1.8)), 4; verbosity=0)
    @test all(g -> g[1] < 0 && abs(g[2]) < 5e-2 * abs(g[1]), MDBM.gradientarrows(osc, (1, 2), :normal)[2][1])    # fitted gradients: first order in the size of the n-cubes
    # region: arrows only at the boundary, into the region
    disc = solve!(MDBMProblem(nothing, ax2; constraint=(x, y) -> 1 - x^2 - y^2), 4; verbosity=0)
    p, v, labels = MDBM.gradientarrows(disc, (1, 2), :all)
    @test labels == ["∇c1"] && 0 < count(!isnothing, v[1]) < length(p)
    @test all(i -> v[1][i] === nothing || sum(p[i] .* v[1][i]) < 0, eachindex(p))
    @test_throws ArgumentError MDBM.gradientarrows(line, (1, 2), :foo)
    @test_throws ArgumentError MDBM.gradientarrows(curve, (1, 2, 3), :normal)
    @test_throws ArgumentError MDBM.gradientarrows(disc, (1, 2), :normal)
    u = [(x, 0.0) for x in 0:0.1:1]
    @test MDBM.thinpoints(u, trues(11), 0.25) == [1, 4, 7, 10]
    @test MDBM.thinpoints(u, u .!= Ref((0.0, 0.0)), 0) == 2:11
end

@testset "constraints" begin
    circ(x, y) = x^2 + y^2 - 4.0
    axc = [-5.0:2.5:5.0, -5.0:2.0:5.0]
    @testset "solution only where c >= 0, end pinned to c = 0" begin
        m = solve!(MDBMProblem(circ, axc; constraint=(x, y) -> x - y), 6; verbosity=0)
        x, y = getinterpolatedsolution(m)
        @test minimum(x .- y) > -1e-3
        @test minimum(abs.(x .- y)) < 1e-6                 # an end point lies on the constraint boundary
        @test maximum(abs.(sqrt.(x .^ 2 .+ y .^ 2) .- 2.0)) < 1e-3
        # f is not evaluated in cubes where the constraint is negative in every corner
        @test length(m.fcache) < length(m.ccache)
    end
    @testset "two constraints in 2D: more constraints than free dimensions" begin
        m = solve!(MDBMProblem(circ, axc; constraint=(x, y) -> (x - y, x + y)), 6; verbosity=0)
        x, y = getinterpolatedsolution(m)
        @test !isempty(x)
        @test minimum(x .- y) > -1e-3 && minimum(x .+ y) > -1e-3
        @test minimum(abs.(x .- y)) < 1e-6 && minimum(abs.(x .+ y)) < 1e-6
    end
    @testset "sphere in 3D with two constraints: faces, edge and corner points" begin
        m = solve!(MDBMProblem((x, y, z) -> x^2 + y^2 + z^2 - 4.0, [-3.0:3.0, -3.0:3.0, -3.0:3.0]; constraint=(x, y, z) -> (x, y)), 4; verbosity=0)
        x, y, z = getinterpolatedsolution(m)
        @test minimum(x) > -1e-3 && minimum(y) > -1e-3
        @test maximum(abs.(sqrt.(x .^ 2 .+ y .^ 2 .+ z .^ 2) .- 2.0)) < 2e-2
        @test count(i -> abs(x[i]) < 1e-9 && y[i] > 0.1, eachindex(x)) > 5      # pinned to x = 0
        @test count(i -> abs(y[i]) < 1e-9 && x[i] > 0.1, eachindex(x)) > 5      # pinned to y = 0
        @test count(i -> abs(x[i]) < 1e-9 && abs(y[i]) < 1e-9, eachindex(x)) >= 2   # (0, 0, ±2)
    end
    @testset "region bounded by two constraints: no hole where the boundaries meet" begin
        c1(x, y) = 1.5^2 - (x^2 + y^2)
        c2(x, y) = 1.2 + 0.6 * cos(3 * atan(y, x)) - hypot(x, y)
        m = solve!(MDBMProblem(nothing, (:x => -2:0.1:2, :y => -2:0.1:2); constraint=(c1, c2)), 40; verbosity=0,
            refinementratio=0.5, abstol=1e-3, selection=:count)
        R = reconstruct(m)
        area = sum(R.simplices) do s
            (a, b, c) = (R.points[s[1]], R.points[s[2]], R.points[s[3]])
            abs((b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2])) / 2
        end
        # reference by a fine midpoint rule (cell 0.002)
        ref = count(((x, y),) -> c1(x, y) >= 0 && c2(x, y) >= 0, Iterators.product(-1.999:0.002:2, -1.999:0.002:2)) * 0.002^2
        @test abs(area - ref) < 2e-3 * ref
        V = length(unique(Iterators.flatten(R.simplices)))
        E = length(Set(minmax(s[a], s[b]) for s in R.simplices for (a, b) in ((1, 2), (1, 3), (2, 3))))
        @test V - E + length(R.simplices) == 1               # one piece without a hole
    end
    @testset "constraint-only problem" begin
        m = solve!(MDBMProblem(nothing, ax2; constraint=(x, y) -> 1 - x^2 - y^2), 5; verbosity=0,
            refinementratio=0.5, abstol=1e-3)
        x, y = getinterpolatedsolution(m)
        r = sqrt.(x .^ 2 .+ y .^ 2)
        @test maximum(r) < 1 + 1e-2                        # nothing outside the disc
        @test count(<(0.5), r) > 0                         # the interior is meshed
        @test count(ri -> abs(ri - 1) < 1e-2, r) > 20      # the boundary is resolved
        @test length(unique(getcubelevel(m))) > 1          # coarse inside, fine at the boundary
        @test isempty(m.fcache)
    end
end

@testset "constraints in n dimensions: lines, surfaces, volumes" begin
    function measure(P)
        d = length(P) - 1
        E = hcat((collect(P[k+1]) .- collect(P[1]) for k in 1:d)...)
        return sqrt(max(det(E' * E), 0.0)) / factorial(d)
    end
    total(R) = sum(s -> measure(map(i -> R.points[i], s)), R.simplices; init=0.0)
    axn(n) = [-2.0:1.0:2.0 for _ in 1:n]
    # returns: smallest constraint value at the n-cube points and at the points of the reconstruction,
    # largest |nearest constraint| on the boundary of the reconstruction, its measure
    function check(m, cons)
        R = reconstruct(m)
        pts = collect(zip(getinterpolatedsolution(m)...))
        used = unique(Iterators.flatten(R.simplices))
        bnd = unique(Iterators.flatten(boundaryfacets(R)))
        return (cubepoints=minimum(p -> minimum(cons(p...)), pts), recpoints=minimum(i -> minimum(cons(R.points[i]...)), used),
            boundary=isempty(bnd) ? 0.0 : maximum(i -> minimum(abs, cons(R.points[i]...)), bnd), measure=total(R), nboundary=length(bnd))
    end
    @testset "2 parameters: curve with 3 constraints (more than free dimensions)" begin
        c(x, y) = (x + 1, y + 1, 2.5 - x - y)
        r = check(solve!(MDBMProblem((x, y) -> hypot(x, y) - 2.0, [-3.0:1.0:3.0, -3.0:1.0:3.0]; constraint=c), 6; verbosity=0), c)
        @test r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12
        @test r.nboundary == 4                                              # two arcs
        @test isapprox(r.measure, 2 * (2π - 210π / 180 - 2 * acos(2.5 / (2 * sqrt(2)))); rtol=1e-3)
    end
    @testset "3 parameters" begin
        sph(x, y, z) = norm((x, y, z)) - 1.0
        c1(x, y, z) = z - 0.2
        r = check(solve!(MDBMProblem(sph, axn(3); constraint=c1), 4; verbosity=0), c1)                 # surface, one constraint
        @test r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12
        @test isapprox(r.measure, 2π * 0.8; rtol=5e-3)
        c3(x, y, z) = (x, y, z + 0.5)
        r = check(solve!(MDBMProblem(sph, axn(3); constraint=c3), 4; verbosity=0), c3)                 # surface, three constraints
        @test r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12
        @test isapprox(r.measure, 2π * 1.5 / 4; rtol=5e-3)
        cy(x, y, z) = y + 0.3
        r = check(solve!(MDBMProblem((x, y, z) -> (sph(x, y, z), z - 0.3x + 0.013), axn(3); constraint=cy), 6; verbosity=0), cy)   # curve
        @test r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12 && r.nboundary == 2
        rr = sqrt(1 - (0.013 / hypot(0.3, 1.0))^2)
        @test isapprox(r.measure, 2 * rr * acos(-0.3 / rr); rtol=1e-3)
        cb(x, y, z) = (1 - x^2 - y^2 - z^2, z)
        mb = solve!(MDBMProblem(nothing, axn(3); constraint=cb), 40; verbosity=0, refinementratio=0.5, abstol=2e-2, selection=:count)
        r = check(mb, cb)                                                                                # volume: half ball, tetrahedra
        @test reconstruct(mb) isa MDBM.Reconstruction{4}
        @test r.cubepoints > -1e-9 && r.recpoints > -1e-9
        @test isapprox(r.measure, 2π / 3; rtol=2e-2)
    end
    @testset "4 and 5 parameters" begin
        cz(x, y, z, w) = z - 0.1
        f2(x, y, z, w) = (norm((x, y, z, w)) - 1.0, w - 0.3x + 0.013)
        r = check(solve!(MDBMProblem(f2, axn(4); constraint=cz), 3; verbosity=0), cz)                   # surface from two equations
        @test r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12
        rr = sqrt(1 - (0.013 / hypot(0.3, 1.0))^2)
        @test isapprox(r.measure, 2π * rr * (rr - 0.1); rtol=1.5e-2)
        cc(x, y, z, w) = (y + 0.3, 0.6 - y)
        f3(x, y, z, w) = (norm((x, y, z, w)) - 1.0, w - 0.3x + 0.013, z + 0.2y - 0.021)
        r = check(solve!(MDBMProblem(f3, axn(4); constraint=cc), 4; verbosity=0), cc)                   # curve from three equations, two constraints
        @test r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12 && r.nboundary == 4
        cw(x, y, z, w) = w - 0.2
        mv = solve!(MDBMProblem((x, y, z, w) -> norm((x, y, z, w)) - 1.0, axn(4); constraint=cw), 2; verbosity=0)
        r = check(mv, cw)                                                                                # 3-dimensional solution set in 4D
        @test reconstruct(mv) isa MDBM.Reconstruction{4}
        @test r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12
        θ0 = acos(0.2)
        @test isapprox(r.measure, 4π * (θ0 / 2 - sin(2θ0) / 4); rtol=6e-2)                              # coarse: 2 steps
        c5(x, y, z, w, v) = (y + 0.3, v + 0.5)
        f5(x, y, z, w, v) = (norm((x, y, z, w, v)) - 1.0, w - 0.3x + 0.013, z + 0.2y - 0.021)
        m5 = solve!(MDBMProblem(f5, axn(5); constraint=c5), 2; verbosity=0)
        r = check(m5, c5)
        @test !isempty(m5.ncubes) && r.cubepoints > -1e-12 && r.recpoints > -1e-12 && r.boundary < 1e-12
    end
    @testset "a constraint that excludes the whole solution gives nothing" begin
        m = solve!(MDBMProblem((x, y, z) -> norm((x, y, z)) - 1.0, axn(3); constraint=(x, y, z) -> z - 1.5), 3; verbosity=0)
        @test isempty(m.ncubes) && isempty(reconstruct(m).simplices)
    end
    @testset "order 0 with a constraint: points are feasible" begin
        m = solve!(MDBMProblem((x, y) -> hypot(x, y) - 2.0, [-3.0:1.0:3.0, -3.0:1.0:3.0]; constraint=(x, y) -> x - y), 5; verbosity=0, interpolationorder=0)
        x, y = getinterpolatedsolution(m)
        @test !isempty(x) && minimum(x .- y) > -1e-12
    end
end

@testset "ordered constraint functions and side data" begin
    n1 = Threads.Atomic{Int}(0)
    n2 = Threads.Atomic{Int}(0)
    c1(x, y) = (Threads.atomic_add!(n1, 1); 1 - (x^2 + y^2) / 1.5^2)                          # cheap, first
    c2(x, y) = (Threads.atomic_add!(n2, 1); 1.2 + 0.6 * cos(3 * atan(y, x)) - hypot(x, y))    # expensive, last
    axs = [-2.0:0.1:2.0, -2.0:0.1:2.0]
    kw = (verbosity=0, refinementratio=0.5, abstol=1e-2, selection=:count)
    staged = solve!(MDBMProblem(nothing, axs; constraint=(c1, c2)), 40; kw...)
    @test staged isa MDBMProblem{2,0,2}
    @test n1[] == length(staged.ccache) + 1               # + one call in the constructor that counts the outputs
    @test n2[] < 0.8 * n1[]                               # c2 skipped where c1 < 0 in the whole cube
    joint = solve!(MDBMProblem(nothing, axs; constraint=(x, y) -> (c1(x, y), c2(x, y))), 40; kw...)
    @test Set(staged.ncubes) == Set(joint.ncubes)
    @test getinterpolatedsolution(staged) == getinterpolatedsolution(joint) ||
          Set(zip(getinterpolatedsolution(staged)...)) == Set(zip(getinterpolatedsolution(joint)...))
    @test_throws ArgumentError MDBMProblem(nothing, axs; constraint=(c1, c2), Nc=2)
    @test MDBMProblem(nothing, axs; constraint=(c1, c2), Nc=(1, 1)) isa MDBMProblem{2,0,2}

    ns = Threads.Atomic{Int}(0)
    side(x, y) = (Threads.atomic_add!(ns, 1); (amplitude=hypot(x, y), tag=1))
    m = solve!(MDBMProblem(nothing, axs; constraint=(c1, c2), sidedata=side), 40; kw...)
    (xs, ys), vals = getsidedata(m)
    @test length(vals) == ns[] > 0
    @test eltype(vals) == @NamedTuple{amplitude::Float64, tag::Int}
    @test all(i -> vals[i].amplitude == hypot(xs[i], ys[i]), eachindex(vals))
    @test all(i -> c1(xs[i], ys[i]) >= 0 && c2(xs[i], ys[i]) >= 0, eachindex(vals))   # feasible points only
    @test length(vals) < length(m.ccache)
    R = reconstruct(m)
    col = MDBM.interpolatesidedata(m, R; metric=v -> v.amplitude)
    used = unique(Iterators.flatten(R.simplices))
    @test length(col) == length(R.points) && !any(isnan, col[used])
    @test maximum(i -> abs(col[i] - hypot(R.points[i]...)), used) < 0.05    # amplitude = distance from the origin here
    @test ns[] == length(vals)                                               # nothing was evaluated for it
end

@testset "neighbour check" begin
    f(x, y) = (x - 0.3)^2 + (y - 0.2)^2 - 0.35^2            # circle through two initial cells, missed in one
    axn = [-1.0:1.0:1.0, -1.0:1.0:1.0]
    full = length(solve!(MDBMProblem(f, [-1.0:0.125:1.0, -1.0:0.125:1.0]), 3; verbosity=0, neighbourcheck=:never).ncubes)
    m0 = solve!(MDBMProblem(f, axn), 6; verbosity=0, neighbourcheck=:never)
    for mode in (:signchange, :facing, :all), when in (:end, :every)
        m = solve!(MDBMProblem(f, axn), 6; verbosity=0, neighbourcheck=when, neighbourmode=mode)
        @test length(m.ncubes) >= length(m0.ncubes)
        @test length(m.ncubes) == full                      # the whole circle, as from a fine initial grid
        @test length(unique(m.ncubes)) == length(m.ncubes)
    end
    @test length(solve!(MDBMProblem(f, axn), 6; verbosity=0, neighbourmode=:all).fcache) >=
          length(solve!(MDBMProblem(f, axn), 6; verbosity=0, neighbourmode=:signchange).fcache)
end

@testset "axis with vector-valued ticks" begin
    # solution along the edges of a triangle: the first parameter runs along the polygon
    tri = [[-1.0, 1.0], [-1.0, -1.0], [1.5, -0.5], [-1.0, 1.0]]
    m = solve!(MDBMProblem((v, r) -> norm(v) - r, (GridAxis(tri, :v), :r => 0.9:0.3:1.8)), 5; verbosity=0, ncubetolerance=0.0)   # points inside their cubes: no extrapolation across a vertex
    v, r = getinterpolatedsolution(m)
    @test !isempty(v) && eltype(v) == Vector{Float64}
    @test maximum(abs.(norm.(v) .- r)) < 1e-2
    # smooth: an error in v1.4.0. The corners of the axis must not spoil the correction of the points
    worst(R, exact) = maximum(p -> abs(exact(p[1]) - p[2]), R.points)
    R = reconstruct(m)
    @test worst(MDBM.smooth(R, m; subdivisions=1), norm) <= worst(R, norm)
    height(v) = sqrt(exp(v[1]) + v[2]^2)
    ticks = (-1.0, -0.7, 0.1, 0.35, 1.0)
    line = solve!(MDBMProblem((v, r) -> height(v)^2 - r^2, ([[a, 0.5a] for a in ticks], 0.1:0.3:2.2)), 4; verbosity=0)
    scalar = solve!(MDBMProblem((a, r) -> height((a, 0.5a))^2 - r^2, (collect(ticks), 0.1:0.3:2.2)), 4; verbosity=0)
    Rl = reconstruct(line)
    corrected = worst(MDBM.smooth(Rl, line; subdivisions=1), height)
    @test corrected < worst(Rl, height) / 20
    @test corrected < 1.5 * worst(MDBM.smooth(reconstruct(scalar), scalar; subdivisions=1), a -> height((a, 0.5a)))
end

@testset "periodic axis" begin
    f(φ, r) = r - 1.5 - 0.3 * cos(φ)
    axp = (GridAxis(range(0, 2π; length=9), :φ; periodic=true), GridAxis(0.0:0.5:3.0, :r))
    m = solve!(MDBMProblem(f, axp), 3; verbosity=0)
    e = connect(m)
    deg = zeros(Int, length(m.ncubes))
    for (a, b) in e
        deg[a] += 1
        deg[b] += 1
    end
    @test count(==(1), deg) == 0                            # closed through the periodic boundary
    Rp = reconstruct(m)
    @test isempty(boundaryfacets(Rp))                       # the reconstruction is closed through the seam
    @test count(i -> Rp.twin[i] != i, eachindex(Rp.twin)) >= 1
    @test maximum(s -> abs(Rp.points[s[1]][1] - Rp.points[s[2]][1]), Rp.simplices) < 1.0   # and no segment spans the φ range
    # continuation from a single cube: the neighbour check wraps around the periodic axis
    full = solve!(MDBMProblem(f, axp), 3; verbosity=0, neighbourcheck=:never)
    one = MDBMProblem(f, axp)
    interpolate!(one)
    for _ in 1:3
        refine!(one)
        interpolate!(one)
    end
    for v in (one.ncubes, one.data, one.fitted)
        deleteat!(v, 2:length(v))
    end
    # forget what has been examined, except the way to the kept n-cube
    foreach(n -> MDBM.setstate!(one.tree, n, 0x00), eachindex(one.tree.nodes))
    MDBM.setstate!(one.tree, one.data[1].node, MDBM.EXAMINED)
    checkneighbour!(one; neighbourmode=:facing)             # the kept cube may have no face with a sign change
    @test Set(one.ncubes) == Set(full.ncubes)
end

@testset "adaptive refinement" begin
    f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)       # locally sharp bump
    df(x, y) = hypot(0.9 * cos(3x) - 64 * (x - 0.31) * exp(-40 * (x - 0.31)^2), 1.0)
    axb = [-2.0:0.5:2.0, -2.0:0.5:2.0]
    maxdist(m) = ((x, y) = getinterpolatedsolution(m); maximum(abs.(f.(x, y)) ./ df.(x, y)))
    function leveljump(m)
        lv = getcubelevel(m)
        maximum(e -> abs(lv[e[1]] - lv[e[2]]), connect(m; mode=:touching))
    end
    @testset "model indicator meets the tolerance with fewer evaluations than uniform" begin
        uni = solve!(MDBMProblem(f, axb), 7; verbosity=0)
        ncubes = Int[]
        for sel in (:minmax, :meanmax, :count)
            m = solve!(MDBMProblem(f, axb), 80; verbosity=0, refinementratio=0.5, abstol=1e-4, selection=sel, directions=:all)
            @test maxdist(m) < 1.5e-4
            @test maxdist(m) < 1.01 * maxdist(uni)
            @test length(m.fcache) < 0.4 * length(uni.fcache)
            lv = getcubelevel(m)
            @test maximum(lv) - minimum(lv) >= 2
            @test length(unique(m.ncubes)) == length(m.ncubes)
            @test all(nc -> MDBM.leafat(m.core.tree, nc.corner)[2] == nc, m.ncubes)      # no cube lies inside another one
            @test leveljump(m) <= 1                                        # 2:1 grading
            deg = zeros(Int, length(m.ncubes))
            for (a, b) in connect(m; mode=:touching)
                deg[a] += 1
                deg[b] += 1
            end
            @test count(==(0), deg) == 0
            push!(ncubes, length(m.ncubes))
        end
        @test allequal(ncubes)                                             # the rule changes the path, not the result
    end
    @testset "safeguards" begin
        ad(; kw...) = solve!(MDBMProblem(f, axb), 80; verbosity=0, refinementratio=0.5, abstol=1e-4, selection=:count, directions=:all, kw...)
        # without any safeguard one accidental agreement with the parent stops the refinement too early
        @test maxdist(ad(inheritederror=0.0, maxleveldiff=0)) > 5e-4
        # either safeguard alone is enough here (the grading only when applied in every step)
        @test maxdist(ad(inheritederror=0.0, balancecheck=:every)) < 1.5e-4
        @test maxdist(ad(maxleveldiff=0)) < 1.5e-4
        par = solve!(MDBMProblem(f, axb), 80; verbosity=0, refinementratio=0.5, abstol=1e-4, selection=:count, errorindicator=:parent)
        @test maxdist(par) < 1.5e-4
        m = solve!(MDBMProblem(f, axb), 80; verbosity=0, refinementratio=0.5, abstol=1e-2, selection=:count, globalleveldiff=2)
        lv = getcubelevel(m)
        @test maximum(lv) - minimum(lv) <= 2
    end
    @testset "uniform curvature: adaptive equals uniform" begin
        a = solve!(MDBMProblem(nsphere, ax2), 80; verbosity=0, refinementratio=0.5, abstol=1e-4, directions=:all)
        u = solve!(MDBMProblem(nsphere, ax2), 6; verbosity=0)
        @test Set(a.ncubes) == Set(u.ncubes) && length(a.fcache) == length(u.fcache)
    end
    @testset "corner residual is blind to f = y - g(x)" begin
        # no mixed term x*y: the residual of the linear fit vanishes in every cube
        m = solve!(MDBMProblem(f, axb), 5; verbosity=0, refinementratio=0.5, abstol=1e-4, errorindicator=:residual)
        @test all(==(0), getcubelevel(m))
    end
end

@testset "level grading: balancecheck" begin
    # largest level difference between touching n-cubes
    function maxjump(m)
        core = m.core
        N = length(core.axes)
        cubes = Set(core.ncubes)
        offs = [Tuple(I) .- 2 for I in CartesianIndices(ntuple(_ -> 3, N)) if any(!=(2), Tuple(I))]
        worst = 0
        for nc in core.ncubes, off in offs
            nb = MDBM.shifted(core, nc, off)
            nb === nothing && continue
            k = 1
            while (a = MDBM.ancestor(nb, k)) !== nothing
                if a in cubes
                    worst = max(worst, maximum(nc.level) - maximum(a.level))
                    break
                end
                k += 1
            end
        end
        return worst
    end
    spiral(x, y) = (r = sqrt(x^2 + y^2); sin(20r) * x - cos(20r) * y)
    axs = [-1.02:0.05:1.03, -1.02:0.05:1.03]
    kw = (verbosity=0, refinementratio=0.5, abstol=2e-5, selection=:count, directions=:all)
    ev = solve!(MDBMProblem(spiral, axs), 60; balancecheck=:every, kw...)
    en = solve!(MDBMProblem(spiral, axs), 60; kw...)                    # default :end
    nv = solve!(MDBMProblem(spiral, axs), 60; balancecheck=:never, kw...)
    @test length(unique(getcubelevel(ev))) > 1
    @test maxjump(ev) <= 1
    @test maxjump(en) <= 1
    @test maxjump(nv) >= 2                                              # this mesh needs the grading
    @test Set(nv.ncubes) == Set(solve!(MDBMProblem(spiral, axs), 60; maxleveldiff=0, kw...).ncubes)
    # graded at the end: the reconstruction has the same free ends as when graded in every step
    @test length(boundaryfacets(reconstruct(en))) == length(boundaryfacets(reconstruct(ev)))
    # ... and the reconstruction does not need the grading
    @test length(boundaryfacets(reconstruct(nv))) == length(boundaryfacets(reconstruct(ev)))
    @test_throws ArgumentError solve!(MDBMProblem(spiral, axs), 1; verbosity=0, balancecheck=:sometimes)
    # balance! only starts from cubes that can be too fine; the result is that of a search from
    # every cube (reference: the same search with all cubes in the queue)
    function fullbalance!(sel, m, maxdiff)
        N = length(m.axes)
        index = Dict(nc => i for (i, nc) in enumerate(m.ncubes))
        offs = [Tuple(I) .- 2 for I in CartesianIndices(ntuple(_ -> 3, N)) if any(!=(2), Tuple(I))]
        queue = collect(eachindex(m.ncubes))
        while !isempty(queue)
            i = pop!(queue)
            li = maximum(m.ncubes[i].level) + sel[i]
            for off in offs
                nb = MDBM.shifted(m, m.ncubes[i], off)
                nb === nothing && continue
                k = 1
                while (a = MDBM.ancestor(nb, k)) !== nothing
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
    for (sel0, m) in ((i -> isodd(i), nv), (i -> i % 7 == 0, ev), (i -> false, nv))
        sel = [sel0(i) for i in eachindex(m.ncubes)]
        @test MDBM.balance!(copy(sel), m.core, 1) == fullbalance!(copy(sel), m.core, 1)
    end
    # a uniformly curved set: graded or not, the same n-cubes
    s1 = solve!(MDBMProblem(nsphere, ax3), 40; verbosity=0, abstol=1e-3, directions=:all, balancecheck=:every)
    s2 = solve!(MDBMProblem(nsphere, ax3), 40; verbosity=0, abstol=1e-3, directions=:all)
    @test Set(s1.ncubes) == Set(s2.ncubes)
end

@testset "directions: halving only the axes that need it" begin
    disjoint(m) = all(nc -> MDBM.leafat(m.core.tree, nc.corner)[2] == nc, m.ncubes) && allunique(m.ncubes)
    shapes(m) = length(unique(nc.level .- minimum(nc.level) for nc in m.ncubes))
    # free ends of a curve or a surface that are not on the edge of the box
    function openends(m)
        R = reconstruct(m)
        onedge(i, d) = any(t -> abs(R.points[i][d] - t) < 1e-9, (first(m.axes[d].ticks), last(m.axes[d].ticks)))
        return count(e -> !any(d -> all(i -> onedge(i, d), e), 1:length(m.axes)), boundaryfacets(R))
    end
    kw = (verbosity=0, refinementratio=0.5, selection=:count)
    @testset "y = sin(1/x)" begin
        g(x, y) = y - sin(1 / x)
        axs = (:x => 0.05:0.05:1, :y => -1.55:0.1:1.5)
        tol = (1e-5, 1e-3)
        # distance from the curve in units of the tolerances
        dist(m) = maximum(abs(g(x, y)) / hypot(tol[1] * cos(1 / x) / x^2, tol[2]) for (x, y) in zip(getinterpolatedsolution(m)...))
        auto = solve!(MDBMProblem(g, axs), 60; abstol=tol, kw...)
        all_ = solve!(MDBMProblem(g, axs), 60; abstol=tol, directions=:all, kw...)
        @test maximum(getcubeerror(auto)) < 1 && dist(auto) < 1.5
        @test length(auto.fcache) < 0.4 * length(all_.fcache)
        @test shapes(auto) > 1 && shapes(all_) == 1
        @test disjoint(auto) && disjoint(all_)
        @test openends(auto) == 0
        @test length(MDBM.polylines(reconstruct(auto))) == 1
        @test length(connect(auto; mode=:touching)) >= length(auto.ncubes) - 1
        # the result does not depend on the unit of a parameter
        big = solve!(MDBMProblem((x, y) -> g(x / 1000, y), ((0.05:0.05:1) .* 1000, -1.55:0.1:1.5)), 60; abstol=(1e-2, 1e-3), kw...)
        @test Set(big.ncubes) == Set(auto.ncubes)
        # with order 0 the point is the centre: its error, the size of the n-cube across the curve, meets the tolerance
        o0 = solve!(MDBMProblem(g, axs), 60; abstol=(1e-4, 1e-2), interpolationorder=0, kw...)
        @test dist(o0) < 15 && disjoint(o0)                                # 10 in units of the tolerances of `dist`
    end
    @testset "uneven initial grid" begin
        circ(x, y) = (x - 0.0123)^2 + (y - 0.0071)^2 - 1
        axs = (-1.5:0.01:1.5, -1.5:1.0:1.5)
        err(m) = maximum(abs(hypot(x - 0.0123, y - 0.0071) - 1) for (x, y) in zip(getinterpolatedsolution(m)...))
        auto = solve!(MDBMProblem(circ, axs), 60; abstol=1e-4, kw...)
        all_ = solve!(MDBMProblem(circ, axs), 60; abstol=1e-4, directions=:all, kw...)
        @test err(auto) < 1e-4 && err(all_) < 1e-4
        @test length(auto.fcache) < 0.2 * length(all_.fcache)
        @test isempty(boundaryfacets(reconstruct(auto)))
    end
    @testset "surfaces and space curves have no gaps" begin
        axs = [-1.5:0.25:1.5 for _ in 1:3]
        s = solve!(MDBMProblem((x, y, z) -> (x - 0.01)^2 + (y - 0.02)^2 + (z / 0.2)^2 - 1, axs), 60; abstol=3e-3, kw...)
        @test shapes(s) > 1 && disjoint(s)
        R = reconstruct(s)
        @test isempty(boundaryfacets(R))
        edges = unique(minmax(t[i], t[j]) for t in R.simplices for (i, j) in ((1, 2), (2, 3), (3, 1)))
        @test length(R.points) - length(edges) + length(R.simplices) == 2     # a sphere
        c = solve!(MDBMProblem((x, y, z) -> ((x - 0.01)^2 + (y - 0.02)^2 + z^2 - 1, z - 0.3 * sin(4x)), axs), 60; abstol=1e-4, kw...)
        @test any(nc -> !allequal(nc.level), c.ncubes) && disjoint(c) && isempty(boundaryfacets(reconstruct(c)))
        # a region and a constraint on a curve
        reg = solve!(MDBMProblem(nothing, (-1.5:0.05:1.5, -1.5:0.5:1.5); constraint=(x, y) -> 1 - x^2 - 4y^2), 60; abstol=1e-3, kw...)
        area(R) = sum(abs(det(hcat(collect(R.points[t[2]] .- R.points[t[1]]), collect(R.points[t[3]] .- R.points[t[1]])))) / 2 for t in R.simplices)
        @test disjoint(reg) && abs(area(reconstruct(reg)) - pi / 2) < 5e-3
        part = solve!(MDBMProblem((x, y) -> x^2 + 25y^2 - 1, (-1.55:0.25:1.5, -0.55:0.25:0.5); constraint=(x, y) -> x - y), 60; abstol=1e-4, kw...)
        @test disjoint(part) && length(boundaryfacets(reconstruct(part))) == 2
    end
    @testset "periodic axis" begin
        # r = 1 + 0.5 sin(8 phi), closed through the seam
        axs = (GridAxis(range(-pi, pi; length=13), :phi; periodic=true), GridAxis(0.0:0.5:2.0, :r))
        m = solve!(MDBMProblem((p, r) -> r - 1.03 - 0.5 * sin(8p + 0.3), axs), 60; abstol=1e-4, kw...)
        @test disjoint(m) && shapes(m) > 1
        @test isempty(boundaryfacets(reconstruct(m)))
    end
    @testset "a fixed list of axes" begin
        ell(x, y, z) = (x - 0.01)^2 + (y - 0.02)^2 + (z / 0.3)^2 - 1
        axs = (:x => -1.5:0.25:1.5, :y => -1.5:0.25:1.5, :z => -1.5:0.25:1.5)
        a = solve!(MDBMProblem(ell, axs), 60; abstol=2e-3, directions=[2, 3], kw...)
        b = solve!(MDBMProblem(ell, axs), 60; abstol=2e-3, directions=[:y, :z], kw...)
        @test Set(a.ncubes) == Set(b.ncubes)
        @test disjoint(a) && all(nc -> nc.level[1] == 0 && nc.level[2] == nc.level[3], a.ncubes)
        @test isempty(boundaryfacets(reconstruct(a)))
        u = solve!(MDBMProblem(ell, axs), 2; directions=:z, verbosity=0)
        @test all(nc -> nc.level == (0, 0, 2), u.ncubes)
        @test Set(solve!(MDBMProblem(ell, axs), 2; verbosity=0).ncubes) == Set(solve!(MDBMProblem(ell, axs), 2; directions=1:3, verbosity=0).ncubes)
        @test_throws ArgumentError solve!(MDBMProblem(ell, axs), 2; directions=[:x, :w], verbosity=0)
        @test_throws ArgumentError solve!(MDBMProblem(ell, axs), 2; directions=4, verbosity=0)
        @test_throws ArgumentError solve!(MDBMProblem(ell, axs), 2; directions=:auto, directionratio=2, verbosity=0)
        # an axis given twice is quartered
        m = MDBMProblem(ell, axs)
        interpolate!(m)
        refine!(m; directions=[1, 1, 2])
        @test all(nc -> nc.level == (2, 1, 0), m.ncubes) && disjoint(m)
    end
    @testset "steps written out, mixed settings, extended range" begin
        g(x, y) = y - sin(1 / x)
        m = MDBMProblem(g, (:x => 0.1:0.05:1, :y => -1.55:0.1:1.5))
        interpolate!(m; directional=true)
        while refine!(m; directions=:auto, abstol=1e-3) > 0
            interpolate!(m; directional=true)
            checkneighbour!(m; directional=true)
        end
        @test shapes(m) > 1 && disjoint(m) && openends(m) == 0
        solve!(m, 1; verbosity=0)                                         # uniform step on top
        @test disjoint(m) && openends(m) == 0
        axesextend!(m, :x; prepend=[0.07, 0.085], initialcubes=false)
        @test disjoint(m)
        solve!(m, 30; abstol=1e-3, kw...)
        @test disjoint(m) && openends(m) == 0
        @test minimum(first(getinterpolatedsolution(m))) < 0.072
    end
    @testset "jumps and poles" begin
        # a jump along a curve, a jump along an axis, a pole: refinement stops; smooth solutions are not flagged
        for (f, n) in (((x, y) -> (1 + 0.1x + 0.05y) * (y > 0.3 * sin(3x) + 0.0123 ? 1 : -1), 1), ((x, y) -> x > 0.0123 ? 1.0 : -1.0, 1), ((x, y) -> 1 / (y - 0.2 * x - 0.0123), 1))
            m = solve!(MDBMProblem(f, (-1:0.25:1, -1:0.25:1)), 60; abstol=1e-7, warnings=false, kw...)
            @test count(jumpcubes(m)) > 0.75 * length(m.ncubes) && length(m.ncubes) < 1000
            @test maximum(getcubelevel(m)) < 12
        end
        for f in ((x, y) -> y - 0.2 * sin(9x), (x, y) -> (x - 0.0123)^2 + 100 * (y - 0.0071)^2 - 0.5)
            m = solve!(MDBMProblem(f, (-1:0.25:1, -1:0.25:1)), 60; abstol=1e-6, warnings=false, kw...)
            @test count(jumpcubes(m)) == 0
        end
    end
end

@testset "false sign changes: jumpcheck" begin
    f(x, y) = tan(x) - y                                    # poles at x = π/2 and 3π/2
    g(x, y) = sin(x) - y * cos(x)                           # the same roots, no poles
    ax = (0:0.5:6, -3:0.5:3)
    u = solve!(MDBMProblem(f, ax), 7; verbosity=0)
    J = jumpcubes(u)
    @test length(J) == length(u.ncubes)
    @test count(J) > 0
    x, y = getinterpolatedsolution(u)
    @test all(abs.(g.(x[J], y[J])) .> 0.1)                  # every flagged n-cube lies on a pole
    @test count(abs.(g.(x[.!J], y[.!J])) .> 0.1) == 0       # and no pole is left after dropping
    n = length(u.ncubes)
    dropcubes!(u, J)
    @test length(u.ncubes) == n - count(J)
    @test length(getinterpolatedsolution(u)[1]) == n - count(J)
    @test_throws DimensionMismatch dropcubes!(u, [true])
    # the poles stop being refined: far fewer evaluations, the same roots
    kw = (verbosity=0, abstol=1e-5, evaluationlimit=4e5, directions=:all)
    a0 = solve!(MDBMProblem(f, ax), 60; jumpcheck=0, kw...)
    a4 = solve!(MDBMProblem(f, ax), 60; jumpcheck=4, kw...)
    @test length(a4.fcache) < 0.2 * length(a0.fcache)
    r0 = .!jumpcubes(a0)
    r4 = .!jumpcubes(a4)
    @test Set(a4.ncubes[r4]) == Set(a0.ncubes[r0])
    @test_throws ArgumentError solve!(MDBMProblem(f, ax), 1; verbosity=0, jumpcheck=-1)
    @test_throws ArgumentError solve!(MDBMProblem(f, ax), 1; verbosity=0, jumpcheck=:on)
    # default: on for order 1 (with a warning), off for order 0 (every sign change is kept)
    ad = solve!(MDBMProblem(f, ax), 60; kw...)
    @test ad.ncubes == a4.ncubes
    @test_logs (:warn, r"jump or a pole") match_mode=:any solve!(MDBMProblem(f, ax), 7; verbosity=1)
    @test_logs solve!(MDBMProblem(f, ax), 7; verbosity=0)
    o0 = solve!(MDBMProblem(f, ax), 7; verbosity=0, interpolationorder=0)
    o00 = solve!(MDBMProblem(f, ax), 7; verbosity=0, interpolationorder=0, jumpcheck=0)
    @test o0.ncubes == o00.ncubes
    @test count(jumpcubes(o0)) > count(jumpcubes(u))
    # a frozen pole does not start the neighbour check: no n-cubes without history on it
    pole(x, y) = (x + y + 1) / (x - y + 1)
    axp = (-2.03:0.25:1.97, -1.98:0.25:2.02)
    up = solve!(MDBMProblem(pole, axp), 8; verbosity=0, jumpcheck=4)
    xp, yp = getinterpolatedsolution(up)
    onpole = abs.(xp .- yp .+ 1) .< abs.(xp .+ yp .+ 1)
    @test 0 < count(onpole) < 100
    @test !any(onpole .& .!jumpcubes(up))
    @test_throws ArgumentError checkneighbour!(up; jumpcheck=-1)
    # continuous functions: nothing flagged, the option changes nothing
    cusp(x, y) = sqrt(abs(x - 0.0123)) + sqrt(abs(y - 0.0071)) - 1.0
    for h in (nsphere, cusp), kw in ((;), (abstol=1e-5, refinementratio=0.5, selection=:count))
        p0 = solve!(MDBMProblem(h, ax2), 9; verbosity=0, jumpcheck=0, kw...)
        p4 = solve!(MDBMProblem(h, ax2), 9; verbosity=0, jumpcheck=4, kw...)
        @test p4.ncubes == p0.ncubes
        @test !any(jumpcubes(p0))
    end
    @test !any(jumpcubes(solve!(MDBMProblem(nothing, ax2; constraint=nsphere), 4; verbosity=0)))
end

@testset "reconstruction inside the n-cubes" begin
    function euler(R)
        E = Set{NTuple{2,Int}}()
        for s in R.simplices, (a, b) in ((1, 2), (1, 3), (2, 3))
            push!(E, minmax(s[a], s[b]))
        end
        length(unique(Iterators.flatten(R.simplices))) - length(E) + length(R.simplices)
    end
    degrees(R) = (d = zeros(Int, length(R.points)); foreach(s -> foreach(i -> d[i] += 1, s), R.simplices); d)
    @testset "closed curve" begin
        m = solve!(MDBMProblem(nsphere, ax2), 6; verbosity=0)
        R = reconstruct(m)
        @test R isa MDBM.Reconstruction{2,NTuple{2,Float64}}
        @test isempty(boundaryfacets(R))
        @test all(==(2), degrees(R))                               # one closed polygon, no spur
        @test maximum(p -> abs(hypot(p...) - 1), R.points) < 4e-5
        @test length(unique(R.cube)) < length(m.ncubes)            # cubes kept only by the distance rule carry no segment
        @test sprint(show, R) == "Reconstruction: $(length(R.points)) points, $(length(R.simplices)) simplices of dimension 1"
    end
    @testset "closed surface, also with a grid node exactly on it" begin
        R = reconstruct(solve!(MDBMProblem(nsphere, ax3), 3; verbosity=0))     # (±1,0,0) … are grid nodes with f = 0
        # consistent orientation: every triangle normal points outwards (towards f > 0)
        @test all(R.simplices) do t
            a, b, c = collect.((R.points[t[1]], R.points[t[2]], R.points[t[3]]))
            dot(cross(b - a, c - a), (a + b + c) / 3) > 0
        end
        @test isempty(boundaryfacets(R))
        @test euler(R) == 2
        @test maximum(p -> abs(norm(p) - 1), R.points) < 5e-3
    end
    @testset "closed curve of codimension 2 in 3D" begin
        R = reconstruct(solve!(MDBMProblem((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x), ax3), 5; verbosity=0))
        @test isempty(boundaryfacets(R))
        @test all(==(2), degrees(R))                               # also at the grid nodes (0, ±1, 0) lying on the curve
        @test maximum(p -> abs(norm(p) - 1), R.points) < 1e-3
    end
    @testset "adaptive curve: coarse cubes end in the points of their finer neighbours" begin
        f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
        m = solve!(MDBMProblem(f, [-2.0:0.5:2.0, -2.0:0.5:2.0]), 80; verbosity=0, refinementratio=0.5, abstol=1e-4, selection=:count)
        R = reconstruct(m)
        ends = boundaryfacets(R)
        @test length(ends) == 2                                    # only where the curve leaves the domain
        @test sort([R.points[e[1]][1] for e in ends]) == [-2.0, 2.0]
        @test maximum(degrees(R)) == 2
    end
    @testset "adaptive surface is watertight with and without level balancing" begin
        needle(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0
        for bal in (1, 0)
            m = solve!(MDBMProblem(needle, [-2.0:0.5:2.0 for _ in 1:3]), 80; verbosity=0, refinementratio=0.5, abstol=1e-2,
                selection=:count, maxleveldiff=bal)
            @test length(unique(getcubelevel(m))) > 1
            R = reconstruct(m)
            @test isempty(boundaryfacets(R))
            @test euler(R) == 2
        end
    end
    @testset "branching and constraint-only region" begin
        R = reconstruct(solve!(MDBMProblem((x, y) -> x * y, [-1.05:0.5:1.0, -1.05:0.5:1.0]), 4; verbosity=0))
        @test length(boundaryfacets(R)) == 4                       # the four ends of the cross
        @test maximum(degrees(R)) == 4                             # the branch point
        md = solve!(MDBMProblem(nothing, ax2; constraint=(x, y) -> 1 - x^2 - y^2), 40; verbosity=0, refinementratio=0.5, abstol=1e-3)
        R = reconstruct(md)
        @test R isa MDBM.Reconstruction{3}
        @test euler(R) == 1                                        # a disc: no hole at the coarse-fine joins
        area = sum(R.simplices) do s
            (a, b, c) = (R.points[s[1]], R.points[s[2]], R.points[s[3]])
            abs((b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2])) / 2
        end
        @test abs(area - pi) < 2e-3 * pi                           # cut at the constraint boundary
        @test all(i -> abs(hypot(R.points[i]...) - 1) < 2e-3, unique(Iterators.flatten(boundaryfacets(R))))
        Ru = reconstruct(md; clip=false)
        @test euler(Ru) == 1 && count(==(-1), Ru.facedim) == 0
    end
    @testset "a curve ends on the constraint boundary" begin
        m = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 4.0, [-5.0:2.5:5.0, -5.0:2.0:5.0]; constraint=(x, y) -> x - y), 6; verbosity=0)
        R = reconstruct(m)
        ends = [R.points[e[1]] for e in boundaryfacets(R)]
        @test length(ends) == 2
        @test all(p -> abs(p[1] - p[2]) < 1e-9 && abs(hypot(p...) - 2) < 1e-3, ends)
        @test all(p -> p[1] - p[2] > -1e-12, R.points[unique(Iterators.flatten(R.simplices))])
        @test maximum(degrees(R)) == 2
        @test count(==(-1), R.facedim) == 2
    end
end

@testset "two equations: no gaps between n-cubes of different size" begin
    # facets with one simplex inside the range, facets with more than two
    function defects(R, axes)
        count_ = Dict{Vector{Int},Int}()
        for s in R.simplices, k in eachindex(s)
            facet = sort([R.twin[s[j]] for j in eachindex(s) if j != k])
            count_[facet] = get(count_, facet, 0) + 1
        end
        onborder(p, d) = minimum(abs, (p[d] - first(axes[d]), p[d] - last(axes[d]))) < 1e-9
        inside(facet) = !any(d -> all(i -> onborder(R.points[i], d), facet), eachindex(axes))
        return count(kv -> kv[2] == 1 && inside(kv[1]), count_), count(>(2), values(count_))
    end
    mesh(f, axes, tol) = defects(reconstruct(solve!(MDBMProblem(f, axes); abstol=tol, verbosity=0, warnings=false)), axes)
    # D-curves of x'' + 0.1 x' + δ x = b x(t - 2π): v1.4.0 had gaps on two of these grids
    dcurves(δ, b, ω) = (δ - ω^2 - b * cos(2π * ω), 0.1ω + b * sin(2π * ω))
    for (s, tol) in ((0.296, 1e-2), (0.222, 1e-3), (0.0, 1e-2))
        @test mesh(dcurves, ((-1.0+s):0.5:(5.0+s), (-1.5+s):0.5:(1.5+s), (0.0625+0.3s):0.125:(2.5625+0.3s)), tol) == (0, 0)
    end
    # surfaces with n-cubes of several sizes in four parameters
    bump(x, z, a, b, c) = a * exp(-c * ((x - b)^2 + (z - 0.2)^2))
    onebump(x, y, z, w) = (y - bump(x, z, 0.6, 0.1, 8) + 0.13, w - 0.3x * z + 0.07)
    twobumps(x, y, z, w) = (y - bump(x, z, 0.6, 0.1, 8) + 0.13, w - 0.5exp(-10((x + 0.3)^2 + z^2)) + 0.21)
    for f in (onebump, twobumps)
        @test mesh(f, ntuple(_ -> -1.5:0.5:1.5, 4), 1e-1) == (0, 0)
    end
end

@testset "plot data and Plots.jl recipes" begin
    using MultiDimensionalBisectionMethod: linecoordinates, cubeoutlines, EvaluatedPoints, CubeOutlines
    import RecipesBase
    RecipesBase.is_key_supported(::Symbol) = true          # normally provided by the plotting package
    m = solve!(MDBMProblem(nsphere, (:a => -2.0:1.0:2.0, :b => -2.0:1.0:2.0)), 3; verbosity=0)
    R = reconstruct(m)
    xs, ys = linecoordinates(R)
    @test length(xs) == length(ys) == 3 * length(R.simplices) && isnan(xs[3]) && count(isnan, ys) == length(R.simplices)
    xo, yo = cubeoutlines(m)
    @test length(xo) == 6 * length(m.ncubes)
    recipe(x) = RecipesBase.apply_recipe(Dict{Symbol,Any}(), x)
    r = RecipesBase.apply_recipe(Dict{Symbol,Any}(:connection => false), m)
    @test length(r) == 1 && r[1].plotattributes[:xguide] == "a" && r[1].args == getinterpolatedsolution(m)
    @test recipe(m)[1].args[1] isa MDBM.Reconstruction{2}          # by default a curve is drawn as its reconstruction
    @test MDBM.autoconnection(m) && !MDBM.autoconnection(MDBMProblem((x, y) -> (x, y), ax2))
    @test isequal(recipe(R)[1].args, (xs, ys))
    @test length(recipe(EvaluatedPoints(m))[1].args[1]) == length(m.fcache)
    @test isequal(recipe(CubeOutlines(m))[1].args, (xo, yo))
    s3 = reconstruct(solve!(MDBMProblem(nsphere, ax3), 2; verbosity=0))
    r3 = recipe(s3)[1]
    @test r3.plotattributes[:seriestype] == :mesh3d && length(r3.plotattributes[:connections][1]) == length(s3.simplices)
    disc = reconstruct(solve!(MDBMProblem(nothing, ax2; constraint=(x, y) -> 1 - x^2 - y^2), 3; verbosity=0))
    @test recipe(disc)[1].plotattributes[:seriestype] == :shape
    @test !isempty(methods(MDBM.mdbmplot)) || isempty(methods(MDBM.mdbmplot))     # defined; methods come with Makie
end

@testset "step prediction and budget" begin
    m = solve!(MDBMProblem(nsphere, ax3), 4; verbosity=0)
    @test [s.step for s in m.steps] == 0:4
    @test m.steps[end].new_f > 0 && sum(s -> s.new_f, m.steps) <= length(m.fcache)
    p = MDBM.predictstep(m)
    @test 1.9 < p.dimension < 2.2                     # a surface: box-counting dimension 2 (2.10 between steps 3 and 4)
    m5 = solve!(MDBMProblem(nsphere, ax3), 5; verbosity=0, neighbourcheck=:never)
    @test 0.9 < p.ncubes / length(m5.ncubes) < 1.1    # predicted number of n-cubes of step 5
    @test 0.8 < p.evaluations / m5.steps[end].new_f < 1.2
    c = solve!(MDBMProblem(nsphere, ax2), 6; verbosity=0)
    @test 0.95 < MDBM.predictstep(c).dimension < 1.05 # a curve
    lim = solve!(MDBMProblem(nsphere, ax3), 10; verbosity=0, evaluationlimit=5000)
    @test length(lim.steps) < 11 && length(lim.fcache) <= 5000 + 400      # stopped before the step that would exceed it
    @test length(solve!(MDBMProblem(nsphere, ax3), 10; verbosity=0, timelimit=0.0).steps) == 2   # no prediction before two steps exist
    # continuing a solved problem adds steps and does not re-evaluate the initial grid
    n = length(m.fcache)
    solve!(m, 1; verbosity=0)
    @test length(m.steps) == 6 && length(m.fcache) > n
end

@testset "extending the range of an axis" begin
    f(x, y) = x^2 + y^2 - 2.0^2
    small = solve!(MDBMProblem(f, (:x => -1.0:1.0:1.0, :y => -1.0:1.0:3.0)), 3; verbosity=0)
    x, _ = getinterpolatedsolution(small)
    @test maximum(x) < 1.2 && minimum(x) > -1.2       # only the part inside the range
    nold = length(small.fcache)
    axesextend!(small, :x; prepend=[-3.0, -2.0], append=[2.0, 3.0])
    @test small.axes[1].ticks == -3.0:1.0:3.0
    @test all(k -> small.fcache[k][1] == f(MDBM.coordinates(small.core, k)...), keys(small.fcache))   # values moved with their points
    solve!(small, 3; verbosity=0)
    full = solve!(MDBMProblem(f, (:x => -3.0:1.0:3.0, :y => -1.0:1.0:3.0)), 6; verbosity=0)
    x, y = getinterpolatedsolution(small)
    @test minimum(x) < -1.9 && maximum(x) > 1.9
    @test maximum(abs.(hypot.(x, y) .- 2)) < 2e-3
    @test isempty(setdiff(Set(nc for nc in small.ncubes if maximum(nc.level) == 6), Set(full.ncubes)))
    # continuation into the new range instead of refining its coarse cells
    g(x, y) = (x^2 + y^2)^2 - 4 * (x^2 - y^2)                  # lemniscate
    w = MDBMProblem(g, (:x => 0.5:0.5:1.5, :y => -0.5:0.5:0.5))
    interpolate!(w)
    for _ in 1:4
        refine!(w)
        interpolate!(w)
    end
    n0, e0 = length(w.ncubes), length(w.fcache)
    axesextend!(w, :x; prepend=-2.5:0.5:0.0, append=2.0:0.5:2.5, initialcubes=false)
    axesextend!(w, :y; prepend=-1.5:0.5:-1.0, append=1.0:0.5:1.5, initialcubes=false)
    @test length(w.ncubes) == n0
    @test checkneighbour!(w; neighbourmode=:facing) > 5 * n0
    xw, yw = getinterpolatedsolution(w)
    @test minimum(xw) < -1.9 && maximum(xw) > 1.9              # both loops, through the crossing at the origin
    @test length(w.fcache) - e0 < 0.25 * (10 * 16 + 1) * (6 * 16 + 1)   # far fewer points than the fine grid
    @test_throws ArgumentError axesextend!(small, :x; append=[0.5])
    @test_throws ArgumentError axesextend!(small, :z; append=[9.0])
end

@testset "predictive refinement" begin
    bearing(m) = (R = reconstruct(m); (Set(m.ncubes[i] for i in unique(R.cube)), R))
    for (f, axes, steps) in ((nsphere, ax3, 4), ((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x + 0.013), ax3, 5))
        a = solve!(MDBMProblem(f, axes), steps; verbosity=0)
        b = solve!(MDBMProblem(f, axes), steps; verbosity=0, predictive=true)
        (ba, Ra), (bb, Rb) = bearing(a), bearing(b)
        @test ba == bb                                          # the same n-cubes carry the solution
        @test length(Ra.simplices) == length(Rb.simplices) && isempty(boundaryfacets(Rb))
        @test length(b.fcache) < 0.85 * length(a.fcache)        # with fewer evaluations
    end
    f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
    df(x, y) = hypot(0.9 * cos(3x) - 64 * (x - 0.31) * exp(-40 * (x - 0.31)^2), 1.0)
    kw = (verbosity=0, refinementratio=0.5, abstol=1e-4, selection=:count, directions=:all)
    a = solve!(MDBMProblem(f, [-2.0:0.5:2.0, -2.0:0.5:2.0]), 80; kw...)
    b = solve!(MDBMProblem(f, [-2.0:0.5:2.0, -2.0:0.5:2.0]), 80; predictive=true, kw...)   # switches to neighbourcheck = :every
    x, y = getinterpolatedsolution(b)
    @test maximum(abs.(f.(x, y)) ./ df.(x, y)) < 1.5e-4
    @test length(b.fcache) < 0.9 * length(a.fcache)
    @test length(boundaryfacets(reconstruct(b))) == 2
end

@testset "constraints in the reconstruction: cut, snap, none" begin
    area(R) = sum(R.simplices) do s
        (a, b, c) = (R.points[s[1]], R.points[s[2]], R.points[s[3]])
        norm(cross([b[1] - a[1], b[2] - a[2], length(a) > 2 ? b[3] - a[3] : 0.0], [c[1] - a[1], c[2] - a[2], length(a) > 2 ? c[3] - a[3] : 0.0])) / 2
    end
    disc(x, y) = 1 - x^2 - y^2
    md = solve!(MDBMProblem(nothing, ax2; constraint=disc), 40; verbosity=0, refinementratio=0.5, abstol=1e-3)
    Rn, Rc, Rs = reconstruct(md; constraints=:none), reconstruct(md; constraints=:cut), reconstruct(md; constraints=:snap)
    @test length(Rs.points) <= length(Rn.points) && length(Rs.simplices) <= length(Rn.simplices)      # snapping creates no point
    @test length(Rc.points) > length(Rn.points)                                                        # cutting does
    @test abs(area(Rc) - pi) < 2e-3 * pi && abs(area(Rs) - pi) < 5e-3 * pi && area(Rn) > 1.02 * pi
    @test minimum(i -> disc(Rs.points[i]...), unique(Iterators.flatten(Rs.simplices))) > -2e-3       # every point moved into the disc
    @test_throws ArgumentError reconstruct(md; constraints=:other)
    @test length(reconstruct(md; clip=false).points) == length(Rn.points)
    # surface in 3D with a plane constraint: the snapped points stay on the sphere and reach the plane
    sph(x, y, z) = norm((x, y, z)) - 1.0
    cz(x, y, z) = z - 0.2
    ms = solve!(MDBMProblem(sph, ax3; constraint=cz), 4; verbosity=0)
    S = reconstruct(ms; constraints=:snap)
    used = unique(Iterators.flatten(S.simplices))
    @test minimum(i -> cz(S.points[i]...), used) > -1e-9
    @test maximum(i -> abs(sph(S.points[i]...)), used) < 5e-3
    @test isapprox(area(S), 2π * 0.8; rtol=1e-2)
    bnd = unique(Iterators.flatten(boundaryfacets(S)))
    @test maximum(i -> abs(cz(S.points[i]...)), bnd) < 1e-9
end

@testset "refinement driven by side data" begin
    # region: the unit square; side data with a sharp ridge along x + y = 0.3
    s(x, y) = 1 / (0.01 + (x + y - 0.3)^2)
    c(x, y) = (1 - abs(x), 1 - abs(y))
    kw = (verbosity=0, refinementratio=0.5, abstol=5e-2, selection=:count)
    plain = solve!(MDBMProblem(nothing, ax2; constraint=c, sidedata=s), 12; kw...)
    ridge = solve!(MDBMProblem(nothing, ax2; constraint=c, sidedata=s), 12; sidedatatol=5.0, kw...)
    @test length(ridge.ncubes) > 3 * length(plain.ncubes)
    lv = getcubelevel(ridge)
    x, y = getinterpolatedsolution(ridge)
    dist = [abs(x[i] + y[i] - 0.3) for i in eachindex(x)]
    @test maximum(lv[dist.<0.05]) == maximum(lv)                         # finest along the ridge
    @test maximum(lv[dist.>0.9]) <= maximum(lv) - 3                      # coarse far from it
    @test MDBM.defaultsidemetric((amplitude=2, tag=7)) == 2.0
    # the default leaves the mesh unchanged
    again = solve!(MDBMProblem(nothing, ax2; constraint=c, sidedata=s), 12; sidedatatol=0.0, kw...)
    @test Set(again.ncubes) == Set(plain.ncubes)
end

@testset "smooth (Bezier) version of a reconstruction" begin
    m = solve!(MDBMProblem(nsphere, ax2), 2; verbosity=0)
    R = reconstruct(m)
    Rs = MDBM.smooth(R, m; subdivisions=4, correct=false)
    @test length(Rs.simplices) == 4 * length(R.simplices)
    @test isempty(boundaryfacets(Rs))
    # the curve passes through the same points (their error is not changed) but turns more gently:
    # largest angle between consecutive segments
    function turning(R)
        inc = [Int[] for _ in R.points]
        for (j, sg) in enumerate(R.simplices), i in sg
            push!(inc[i], j)
        end
        maximum(eachindex(R.points)) do i
            length(inc[i]) == 2 || return 0.0
            d = map(inc[i]) do j
                a, b = R.simplices[j]
                o = a == i ? b : a
                collect(R.points[o]) .- collect(R.points[i])
            end
            pi - acos(clamp(dot(d[1], d[2]) / (norm(d[1]) * norm(d[2])), -1, 1))
        end
    end
    @test all(i -> Rs.points[i] == R.points[i], eachindex(R.points))
    @test turning(Rs) < turning(R) / 2
    m3 = solve!(MDBMProblem(nsphere, ax3), 2; verbosity=0)
    R3 = reconstruct(m3)
    S3 = MDBM.smooth(R3, m3; subdivisions=3, correct=false)
    @test length(S3.simplices) == 9 * length(R3.simplices) && isempty(boundaryfacets(S3))
    @test maximum(p -> abs(norm(p) - 1), S3.points) < 1.2 * maximum(p -> abs(norm(p) - 1), R3.points)   # no bulge beyond the error of the points
    # default: the vertices are first corrected with the second differences of the stored values
    # (no evaluation); the error of every point drops by more than an order of magnitude
    nf = length(m3.fcache)
    C3 = MDBM.smooth(R3, m3; subdivisions=3)
    @test length(m3.fcache) == nf
    @test length(C3.simplices) == 9 * length(R3.simplices) && isempty(boundaryfacets(C3))
    @test maximum(p -> abs(norm(p) - 1), C3.points) < maximum(p -> abs(norm(p) - 1), R3.points) / 10
    Cs = MDBM.smooth(R, m)
    @test isempty(boundaryfacets(Cs)) && maximum(p -> abs(norm(p) - 1), Cs.points) < maximum(p -> abs(norm(p) - 1), R.points) / 10
    # a curve from two equations in three parameters, and a constrained surface (cut points stay on the constraint)
    m2 = solve!(MDBMProblem((x, y, z) -> (x^2 + y^2 + z^2 - 1.0, z - 0.3 + 0.2x * y), ax3), 3; verbosity=0)
    R2 = reconstruct(m2)
    C2 = MDBM.smooth(R2, m2)
    res(p) = abs(p[1]^2 + p[2]^2 + p[3]^2 - 1.0) + abs(p[3] - 0.3 + 0.2 * p[1] * p[2])
    @test maximum(res, C2.points) < maximum(res, R2.points) / 20
    mc = solve!(MDBMProblem(nsphere, ax3; constraint=(x, y, z) -> z - 0.2), 2; verbosity=0)
    Rc = reconstruct(mc)
    Cc = MDBM.smooth(Rc, mc; subdivisions=2)
    cut = findall(==(-1), Rc.facedim)
    @test !isempty(cut) && all(i -> Cc.points[i] == Rc.points[i], cut)
    @test minimum(Cc.points[i][3] for sx in Cc.simplices for i in sx) > 0.2 - 0.02
    mr = solve!(MDBMProblem(nothing, ax2; constraint=(x, y) -> 1 - x^2 - y^2), 2; verbosity=0)
    Rr = reconstruct(mr)
    @test MDBM.smooth(Rr, mr) === Rr                                      # a region is returned unchanged
end

struct TickWithoutNorm
    x::Float64
end
Base.:+(a::TickWithoutNorm, b::TickWithoutNorm) = TickWithoutNorm(a.x + b.x)
Base.:-(a::TickWithoutNorm, b::TickWithoutNorm) = TickWithoutNorm(a.x - b.x)
Base.:*(c::Real, a::TickWithoutNorm) = TickWithoutNorm(c * a.x)
@testset "unequal ticks: smooth, points moved onto a constraint" begin
    ticks = [-1.5, -0.8, -0.6, 0.1, 0.7, 1.5]
    dist(p) = abs(norm(p) - 1)
    for ax in (ticks, reverse(ticks), Float32.(ticks))
        a = MDBM.GridAxis(ax)
        us = [0.0, 0.3, 1.0, 2.0, 2.7, 5.0] .* MDBM.UNIT                  # the ends, ticks, inside of cells
        t = MDBM.ticklengths(a)
        @test all(u -> isapprox(MDBM.gridcoordinate(t, MDBM.axislength(t, u)), u; atol=1e-9 * MDBM.UNIT), us)
        @test all(u -> abs(MDBM.axisvalue(a, u) - first(a.ticks) - MDBM.axislength(t, u)) < 1e-6, us)
        m = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 1, (ax, ticks)), 4; verbosity=0)
        R = reconstruct(m)
        # exact for a quadratic function; up to v1.4.1 the points at the ticks were 9e-5, the pieces 1e-3 away
        @test maximum(dist, MDBM.smooth(R, m; subdivisions=1).points) < 1e-6
        @test maximum(dist, MDBM.smooth(R, m).points) < 1e-5
        @test maximum(dist, MDBM.smooth(R, m; correct=false).points) < 1.01 * maximum(dist, R.points)
    end
    # ticks that are no real numbers: lengths along the polygon, or cells
    @test MDBM.ticklengths(MDBM.GridAxis([[0.0, 0.0], [3.0, 4.0], [3.0, 6.0]])) ≈ [0, 1, 1.4]
    @test MDBM.ticklengths(MDBM.GridAxis([0.0im, 2.0im, 1.0 + 2.0im])) ≈ [0, 1, 1.5]
    @test MDBM.ticklengths(MDBM.GridAxis([TickWithoutNorm(0.0), TickWithoutNorm(1.0), TickWithoutNorm(5.0)])) == [0, 1, 2]
    v = solve!(MDBMProblem((p, y) -> p[1]^2 + y^2 - 1, ([[a, 2a] for a in ticks], ticks)), 4; verbosity=0)
    @test maximum(p -> dist((p[1][1], p[2])), MDBM.smooth(reconstruct(v), v).points) < 1e-4
    u = solve!(MDBMProblem((p, y) -> p.x^2 + y^2 - 1, (TickWithoutNorm.(ticks), ticks)), 2; verbosity=0)
    @test maximum(p -> dist((p[1].x, p[2])), MDBM.smooth(reconstruct(u), u; subdivisions=1).points) < 2e-2
    c(x, y, z) = z - 0.2x - 0.13
    m = solve!(MDBMProblem((x, y, z) -> x^2 + y^2 + z^2 - 1, (ticks, ticks, ticks); constraint=c), 3; verbosity=0)
    R = reconstruct(m; constraints=:snap)
    used = unique(i for s in R.simplices for i in s)
    @test minimum(i -> c(R.points[i]...), used) > -1e-12                   # up to v1.4.1: -5e-3
    S = MDBM.smooth(R, m; subdivisions=2)
    @test maximum(dist, S.points) < 1e-3
end

@testset "functions written without care for types" begin
    ax = [-2.0:0.5:2.0, -2.0:0.5:2.0]
    ref = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 1.69, ax), 5; verbosity=0)
    par = Any[1.69, 2]
    for f in ((x, y) -> (r = x^2 + y^2; r > 3 ? 1 : r - 1.69),            # Int or Float64
        (x, y) -> round(Int, 1e6 * (x^2 + y^2 - 1.69)),                  # always Int
        (x, y) -> x^par[2] + y^par[2] - par[1],                          # not inferable
        (x, y) -> Float32(x^2 + y^2 - 1.69), (x, y) -> BigFloat(x)^2 + BigFloat(y)^2 - BigFloat("1.69"),
        (x, y) -> [x^2 + y^2 - 1.69], (x, y) -> complex(x^2 + y^2 - 1.69, 0.0))
        @test Set(solve!(MDBMProblem(f, ax), 5; verbosity=0).ncubes) == Set(ref.ncubes)
    end
    # a logical function: the boundary of the region where it is true, within one n-cube
    mb = @test_logs (:warn,) match_mode = :any solve!(MDBMProblem((x, y) -> x^2 + y^2 < 1.69, ax), 5; verbosity=0)
    @test 0 < length(mb.ncubes) < 2 * length(ref.ncubes)
    @test maximum(abs(hypot(p...) - 1.3) for p in zip(getinterpolatedsolution(mb)...)) < 0.5 / 2^5
    rb = solve!(MDBMProblem(nothing, ax; constraint=(x, y) -> x^2 + y^2 < 1.69), 4; verbosity=0)
    @test all(c -> hypot(c...) < 1.3 + 0.5 / 2^4 * sqrt(2), zip(getinterpolatedsolution(rb)...))
    # not defined on a part of the range: the rest is found
    mn = solve!(MDBMProblem((x, y) -> x < -0.3 ? NaN : x^2 + y^2 - 1.69, ax), 5; verbosity=0)
    @test 0 < length(mn.ncubes) < length(ref.ncubes) && all(x -> x > -0.3, getinterpolatedsolution(mn)[1])
    # clear messages for values that cannot be used
    message(f) =
        try
            solve!(MDBMProblem(f, ax), 2; verbosity=0)
            ""
        catch e
            sprint(showerror, e)
        end
    @test occursin("real and the imaginary part as two equations", message((x, y) -> complex(x^2 + y^2 - 1.69, x)))
    @test occursin("value of type String", message((x, y) -> string(x)))
    @test occursin("value of type Missing", message((x, y) -> missing))
    @test occursin("return NaN where the function is not defined", message((x, y) -> x > 0 ? nothing : x^2 + y^2 - 1.69))
    @test occursin("returned 1 value instead of 2", message((x, y) -> x > 0.9 ? (x,) : (x, y)))
end

@testset "stepwise use and contour levels" begin
    m = MDBMProblem(nsphere, ax2)
    interpolate!(m)
    for _ in 1:4
        refine!(m)
        interpolate!(m)
    end
    checkneighbour!(m)
    ref = solve!(MDBMProblem(nsphere, ax2), 4; verbosity=0)
    @test Set(m.ncubes) == Set(ref.ncubes)
    @test refine!(m; directions=[1]) == length(ref.ncubes)       # anisotropic split
    interpolate!(m)
    @test all(nc -> nc.level == (Int8(5), Int8(4)), m.ncubes)
    n0 = length(ref.fcache)
    m2 = solve!(recreate(ref; contour_level_f=0.5), 4; verbosity=0)   # circle of radius 1.5
    x, y = getinterpolatedsolution(m2)
    @test maximum(abs.(sqrt.(x .^ 2 .+ y .^ 2) .- 1.5)) < 1e-3
    @test m2.fcache === ref.fcache && length(ref.fcache) > n0
end

@testset "vectorized evaluation: one call per stage" begin
    f(x, y) = x^2 + y^2 - 4.0^2
    calls = Ref(0)
    npts = Ref(0)
    fv(pts) = (calls[] += 1; npts[] += length(pts); [f(p...) for p in pts])
    a = solve!(MDBMProblem(f, [-5.0:5.0, -5.0:5.0]), 3; verbosity=0)
    b = solve!(MDBMProblem(f, [-5.0:5.0, -5.0:5.0]; vectorized=fv, Nf=1), 3; verbosity=0)
    @test getinterpolatedsolution(a) == getinterpolatedsolution(b)
    @test npts[] == length(b.fcache) == length(a.fcache)
    @test calls[] == count(s -> s.new_f > 0, b.log)
end

@testset "Batched: function, constraints and side data, one call per stage each" begin
    f(x, y, z) = (x^2 + y^2 + z^2 - 1, z - 0.3x)
    c1(x, y, z) = x + 0.4
    c2(x, y, z) = (y + 0.9, 0.9 - y)
    s(x, y, z) = (w=x * y,)
    ax = ntuple(_ -> -1.5:0.5:1.5, 3)
    calls = zeros(Int, 4)
    npts = zeros(Int, 4)
    tasks = Set{Task}()
    ok = Ref(true)
    batch(i, g) = MDBM.Batched(function (X)
        calls[i] += 1
        npts[i] += length(X)
        push!(tasks, current_task())
        ok[] &= issorted(X) && allunique(X)
        return [g(x...) for x in X]
    end)
    for kw in ((;), (; abstol=1e-3), (; interpolationorder=2), (; interpolationorder=0, neighbourcheck=:every))
        steps = haskey(kw, :abstol) ? () : (3,)
        a = solve!(MDBMProblem(f, ax; constraint=(c1, c2), sidedata=s), steps...; verbosity=0, kw...)
        for i in 1:4                                      # any of the four functions batched, then all of them
            fill!(calls, 0)
            fill!(npts, 0)
            on(j, g) = i == 4 || i == j ? batch(j, g) : g
            b = solve!(MDBMProblem(on(1, f), ax; constraint=(on(2, c1), i == 4 ? batch(4, c2) : c2), sidedata=on(3, s)), steps...; verbosity=0, kw...)
            @test b.ncubes == a.ncubes && getinterpolatedsolution(a) == getinterpolatedsolution(b)
            @test getsidedata(a) == getsidedata(b)
            i in (1, 4) && @test npts[1] == length(b.fcache) + 1 && calls[1] <= length(b.log) + 1 + 2 * (get(kw, :interpolationorder, 1) == 2) * length(b.log)
            i in (3, 4) && @test npts[3] == length(getsidedata(b)[2])
        end
    end
    @test ok[] && tasks == Set([current_task()])
    # an error in a batched function stops the solution and leaves no points without a value
    late(X) = length(X) > 60 ? error("no licence") : [x - y for (x, y) in X]
    p = MDBMProblem((x, y) -> x^2 + y^2 - 1, (-1.5:0.5:1.5, -1.5:0.5:1.5); constraint=MDBM.Batched(late))
    @test_throws "no licence" solve!(p, 6; verbosity=0)
    @test all(v -> all(isfinite, v), values(p.ccache))
    p = MDBMProblem(MDBM.Batched(X -> length(X) == 1 ? [1.0] : zeros(3)), (-1.5:0.5:1.5, -1.5:0.5:1.5))
    @test_throws DimensionMismatch solve!(p, 1; verbosity=0)
end

@testset "type stability of the hot path" begin
    m = MDBMProblem((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x), ax3; constraint=(x, y, z) -> x + 2)
    solve!(m, 2; verbosity=0)
    opt = MDBM.FitOptions()
    seed = @inferred MDBM.seedof(m.core.tree, m.ncubes[1], m.data[1].node)
    @test (@inferred Nothing MDBM.fitcube(m.core, m.ncubes[1], seed, opt)) isa MDBM.CubeData
    @test (@inferred MDBM.facesignchange(m.core, m.ncubes[1], 1, true)) isa Bool
    @test (@inferred getinterpolatedsolution(m, 1)) isa NTuple{3,Float64}
    # Julia 1.10 leaves a few hundred bytes per call (inference of the larger functions); 1.11 on: none
    @test (@allocated MDBM.fitcube(m.core, m.ncubes[1], seed, opt)) <= (VERSION >= v"1.11" ? 0 : 2000)
end

@testset "bookkeeping: jump test and choice of the axes" begin
    peak(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
    m = solve!(MDBMProblem(peak, (-2:0.5:2, -2:0.5:2)); abstol=1e-5, verbosity=0)
    @test (length(m.ncubes), length(m.fcache)) == (2014, 3415)
    i = argmax([maximum(nc.level) for nc in m.ncubes])
    nc, d = m.ncubes[i], m.data[i]
    MDBM.flatrange(m.core, d.rng, d.node, nc, 4)
    @test (@inferred MDBM.flatrange(m.core, d.rng, d.node, nc, 4)) isa Bool
    G, one2 = SMatrix{3,2}(1.0, 0.2, 0.1, -0.3, 1.0, 0.4), SVector(1.0, 1.0)
    @test (@inferred MDBM.modeldistance(G, one2, SVector(true, true))) isa Float64
    @test MDBM.modeldistance(G, one2, SVector(true, false)) ≈ 1 / norm(G[:, 1])
    # the largest displacement over the sign patterns, against the direct solution
    @test MDBM.modeldistance(G, one2, SVector(true, true)) ≈ maximum(s -> norm(G * ((G' * G) \ s)), (SVector(1.0, 1.0), SVector(1.0, -1.0)))
    # the jump test must not dominate: it once took 80 % of the time and two thirds of the memory
    bytes(k) = @allocated solve!(MDBMProblem(peak, (-2:0.5:2, -2:0.5:2)); abstol=1e-5, verbosity=0, jumpcheck=k)
    bytes(0), bytes(4)
    VERSION >= v"1.11" && @test bytes(4) < 1.5 * bytes(0)
end

@testset "tree of the n-cubes" begin
    function check(core::MDBM.MDBMCore{N}) where {N}
        local a, b, n, p, k, nc
        t = core.tree
        # the leaves fill the grid without overlap, and the search finds each of them from anywhere
        leaves = Tuple{Int,MDBM.NCube{N}}[]
        for I in CartesianIndices(t.cells)
            root = MDBM.rootat(t, Int64.(Tuple(I) .- 1) .<< MDBM.MAXLEVEL)
            MDBM.leavesin!(leaves, t, root..., root[2].corner, root[2].corner .+ MDBM.UNIT)
        end
        @test sum(l -> prod(d -> 1.0 / (1 << l[2].level[d]), 1:N), leaves) ≈ prod(t.cells)
        @test allunique(first.(leaves)) && all(l -> MDBM.leafat(t, l[2].corner) == l, leaves)
        for _ in 1:200
            (n, a), (k, b) = rand(leaves), rand(leaves)
            @test MDBM.locate(t, b, n, a) == (k, b) == MDBM.locate(t, b)
        end
        # the direct way to the n-cube next to one leads to the same place as the general search
        for (n, a) in leaves, d in 1:N, upper in (false, true)
            b = MDBM.shifted(core, a, ntuple(j -> j == d ? (upper ? 1 : -1) : 0, N))
            b === nothing || (MDBM.locateface(t, b, n, a, d, upper) == MDBM.locate(t, b)) || (@test false)
        end
        # an n-cube, its node and the records of the splits belong together
        @test all(i -> MDBM.leafat(t, core.ncubes[i].corner) == (core.data[i].node, core.ncubes[i]), eachindex(core.ncubes))
        @test all(d -> MDBM.examined(t, d.node), core.data)
        cubes = Set(MDBM.examinedcubes(t))
        @test issubset(core.ncubes, cubes)
        for i in 1:min(50, length(core.ncubes))
            nc, n = core.ncubes[i], Int(core.data[i].node)
            while (p = Int(t.nodes[n].parent)) != 0
                a = MDBM.parentof(nc, MDBM.origin(t, n))
                @test MDBM.contains(a, nc) && MDBM.childcube(a, t.nodes[p].axes, n - t.nodes[p].child) == nc
                @test MDBM.ancestornode(t, core.data[i].node, core.ncubes[i], a) == p
                nc, n = a, p
            end
            @test n == MDBM.rootat(t, nc.corner)[1]
        end
    end
    curve(x, y, z) = (x^2 + 4y^2 + 9z^2 - 1, z - 0.3x)
    ax = (-1:0.5:1.5, -1:0.5:1.5, -1:0.5:1.5)
    p = solve!(MDBMProblem(curve, ax), 12; abstol=1e-3, verbosity=0)
    check(p.core)
    check(solve!(MDBMProblem(curve, ax), 3; verbosity=0, directions=[:x1, :x1, 3]).core)
    q = MDBMProblem(curve, (0.5:0.5:1.5, -1:0.5:1.5, -1:0.5:1.5))             # extended on both sides afterwards
    solve!(q, 12; abstol=1e-3, verbosity=0)
    axesextend!(q, 1; prepend=-1:0.5:0, append=2.0:0.5:2.5)
    check(solve!(q, 12; abstol=1e-3, verbosity=0).core)
    xq, xp = getinterpolatedsolution(q)[1], getinterpolatedsolution(p)[1]
    @test isapprox(collect(extrema(xq)), collect(extrema(xp)); atol=2e-3)
    # written out in steps: the same as `solve!`
    a, b = MDBMProblem(curve, ax), MDBMProblem(curve, ax)
    solve!(a, 3; verbosity=0, directions=:all, neighbourcheck=:never)
    interpolate!(b)
    for _ in 1:3
        n = length(b.ncubes)
        @test refine!(b) == n && length(b.ncubes) == 8n && !any(b.fitted) && length(b.data) == 8n
        interpolate!(b)
    end
    @test a.ncubes == b.ncubes && getinterpolatedsolution(a) == getinterpolatedsolution(b) && getcubeerror(a) == getcubeerror(b)
    interpolate!(b; refit=true)
    @test Set(a.ncubes) == Set(b.ncubes) && getcubeerror(a) == getcubeerror(b)
end

@testset "steps of the solution without the types of the functions" begin
    # the driver is compiled once per size of the problem, not for every new function
    p, q = MDBMProblem((x, y) -> x^2 + y^2 - 1, (-1.5:0.5:1.5, -1.5:0.5:1.5)), MDBMProblem((x, y) -> x - y^3, (-1.5:0.5:1.5, -1.5:0.5:1.5))
    @test typeof(p) != typeof(q) && typeof(MDBM.erased(p)) == typeof(MDBM.erased(q)) && MDBM.erased(p).core === p.core
    @test solve!(p, 2; verbosity=0) === p && checkneighbour!(p) == 0 && interpolate!(p) === p
    # the parts for several threads give the same result, also on one thread
    runs = map((0, 3)) do workers
        MDBM.WORKERS[] = workers
        m = MDBMProblem((x, y, z) -> x^2 + y^2 + z^2 - 1, (-1.5:0.5:1.5, -1.5:0.5:1.5, -1.5:0.5:1.5); constraint=(x, y, z) -> x + y,
            sidedata=(x, y, z) -> x)
        solve!(m; abstol=1e-2, verbosity=0)
        MDBM.WORKERS[] = 0
        m
    end
    @test runs[1].ncubes == runs[2].ncubes && runs[1].fcache.keys == runs[2].fcache.keys && runs[1].sidecache == runs[2].sidecache
    @test isequal([d.p for d in runs[1].data], [d.p for d in runs[2].data])
    # keywords
    @test_throws TypeError solve!(p, 1; selection=3, verbosity=0)
    @test_throws TypeError solve!(p, 1; verbosity=0.5)
    @test_throws TypeError solve!(p, 1; abstol="small", verbosity=0)
    @test_throws ArgumentError solve!(p, 1; tolerance=1e-3)
    @test_throws ArgumentError solve!(p; verbosity=0)
    @test MDBM.withkeywords(MDBM.SolveOptions(), MDBM.keywords((; abstol=1f-3, timelimit=3))).timelimit === 3.0
end

@testset "one to eight parameters, any number of equations" begin
    eqs(N, Nf) = (x...) -> ntuple(j -> j == 1 ? sum(abs2, x) - 1 : x[j-1] - 0.3 * sin(2x[mod1(j, N)]) - 0.05j, Nf)
    ticks(d, h) = -1.5+0.01d:h:1.6
    function solved(N, Nf, workers; kwargs...)
        MDBM.WORKERS[] = workers
        p = MDBMProblem(eqs(N, Nf), ntuple(d -> ticks(d, N <= 3 ? 0.5 : 1.0), N); kwargs...)
        solve!(p, N <= 2 ? 5 : N == 3 ? 3 : N <= 5 ? 1 : 0; verbosity=0, warnings=false)
        MDBM.WORKERS[] = 0
        return p
    end
    for (N, Nf) in ((1, 1), (2, 1), (2, 2), (3, 1), (3, 2), (3, 3), (4, 1), (4, 2), (4, 3), (4, 4), (5, 1), (5, 3), (6, 2), (6, 5))
        p, q = solved(N, Nf, 0), solved(N, Nf, 3)
        @test !isempty(p.ncubes) && p.ncubes == q.ncubes && p.fcache.keys == q.fcache.keys && p.fcache.vals == q.fcache.vals
        @test isequal([d.p for d in p.data], [d.p for d in q.data])
        c = solved(N, Nf, 3; constraint=(x...) -> x[1] + 0.3x[end] + 0.05)
        @test all(x -> x[1] + 0.3x[end] + 0.05 > -1e-9, zip(getinterpolatedsolution(c)...))
        # (as many equations as parameters: the point is the centre of the n-cube by default)
        N <= 3 && (N == 1 || Nf < N) && @test maximum(x -> maximum(abs, eqs(N, Nf)(x...)), zip(getinterpolatedsolution(p)...)) < 0.01
        N - Nf <= 2 && N > Nf && N <= 5 && @test length(reconstruct(p).points) > 0
    end
    # a closed curve in six parameters: its error is about a quarter after one more halving
    e = map((1, 2)) do steps
        R = reconstruct(solve!(MDBMProblem(eqs(6, 5), ntuple(d -> ticks(d, 1.0), 6)), steps; verbosity=0, warnings=false))
        @test length(R.points) == length(R.simplices) > 20 && isempty(boundaryfacets(R))
        maximum(x -> maximum(abs, eqs(6, 5)(x...)), R.points)
    end
    @test e[2] < 0.3 * e[1]
    # a curve in eight parameters; a hypersurface in six: no memory is reserved for all simplices that are possible
    p = MDBMProblem((x...) -> ntuple(j -> x[j] - 0.05j * x[8] - 0.5, 7), ntuple(d -> -1.0:1.0:1.0, 8))
    solve!(p, 0; verbosity=0, warnings=false)
    R = reconstruct(p)
    @test length(R.points) == 5 && length(R.simplices) == 4 && all(x -> all(j -> abs(x[j] - 0.05j * x[8] - 0.5) < 1e-9, 1:7), R.points)
    p = MDBMProblem((x...) -> sum(x) - 0.1, ntuple(d -> 0.0:1.0:1.0, 6))
    solve!(p, 0; verbosity=0, warnings=false)
    reconstruct(p)                                   # (the first call also allocates for the compiler)
    @test length(p.ncubes) == 1 && (@allocated reconstruct(p)) < 5_000_000
end

@testset "type of the problem unknown to the compiler" begin
    # inside a function of the user: the compiler must not infer the package for abstract types (seconds at the first call)
    P = MDBMProblem{2,1,0}
    @test only(Base.return_types(p -> solve!(p, 2; verbosity=0), (P,))) <: MDBMProblem
    @test only(Base.return_types(p -> reconstruct(p), (P,))) == MDBM.Reconstruction
    @test only(Base.return_types(p -> getinterpolatedsolution(p), (P,))) == Any
    p = MDBMProblem((x, y) -> x^2 + y^2 - 1, (-1.5:0.5:1.5, -1.5:0.5:1.5))
    @test isconcretetype(only(Base.return_types(p -> solve!(p, 2; verbosity=0), (typeof(p),))))
    @test isconcretetype(only(Base.return_types(p -> reconstruct(p), (typeof(p),))))
    @test isconcretetype(only(Base.return_types(p -> getinterpolatedsolution(p), (typeof(p),))))
end

@testset "tolerance of another number type" begin
    f(x, y) = x^2 + y^2 - 1
    n = length(solve!(MDBMProblem(f, (-1.5:0.5:1.5, -1.5:0.5:1.5)); abstol=2.0^-10, verbosity=0).ncubes)
    for tol in (2.0f0^-10, big(2.0)^-10, 1 // 2^10)
        @test length(solve!(MDBMProblem(f, (-1.5:0.5:1.5, -1.5:0.5:1.5)); abstol=tol, verbosity=0).ncubes) == n
    end
    # BigFloat: also with a tolerance (failed up to v1.3.2)
    m = solve!(MDBMProblem(f, (big(-1.5):big(0.5):big(1.5), big(-1.5):big(0.5):big(1.5))); abstol=1e-2, verbosity=0)
    @test m.ncubes == solve!(MDBMProblem(f, (-1.5:0.5:1.5, -1.5:0.5:1.5)); abstol=1e-2, verbosity=0).ncubes
    box = (-1.5f0:0.5f0:1.5f0, -1.5f0:0.5f0:1.5f0)
    @test length(solve!(MDBMProblem(f, box); abstol=2.0f0^-10, verbosity=0).ncubes) == n
end

@testset "errors of the user's function" begin
    # the values before and after the failing points are stored, the first failure in the order of the points is reported
    f(x, y) = x > 0.9 ? throw(DomainError(x)) : x^2 + y^2 - 1
    p = solve!(MDBMProblem(f, (-1.5:0.5:1.5, -1.5:0.5:1.5)), 2; verbosity=0)
    @test p.failures[] == count(k -> MDBM.coordinates(p.core, k)[1] > 0.9, collect(keys(p.fcache))) == count(v -> isnan(v[1]), values(p.fcache))
    @test p.firstfailure[1][3] isa DomainError && !isempty(p.ncubes)
end

@testset "acceptance test by the max-norm" begin
    for N in 1:6, normp in (1.0, 2.0, 20.0, Inf), tol in (NaN, 0.0, 0.5)
        opt = MDBM.FitOptions(; normp=normp, ncubetolerance=tol)
        test, r = MDBM.AcceptanceTest(opt, Val(N)), 1 + MDBM.acceptancetolerance(opt, Val(N))
        @test all(1:500) do _
            ξ = SVector{N}(r .* (1 .+ rand((1e-12, 0.1, 1.0)) .* randn(N)) .* rand((0.0, 0.5, 0.99, 1.0), N))
            test(ξ) == (norm(ξ, normp) < r)
        end
        @test !test(SVector{N}(fill(NaN, N)))
    end
end

@testset "points added to the table on several threads" begin
    K = NTuple{2,Int64}
    for r in (30, 300, 3000), before in (0, 10, 5000), _ in 1:5
        point() = (Int64(rand(0:r)) << 30, Int64(rand(0:r)) << 30)
        a, b = MDBM.GridTable{K,Float64}(), MDBM.GridTable{K,Float64}()
        for k in (point() for _ in 1:before)
            a[k] = b[k] = 1.0
        end
        for _ in 1:3                                                      # the lists have common points
            lists = [filter(k -> !haskey(a, k), unique([point() for _ in 1:rand(0:3000)])) for _ in 1:5]
            @test MDBM.positions!(a, lists, 2.0) == [Int32[MDBM.position!(b, k, 2.0) for k in l] for l in lists]
            @test a.keys == b.keys && a.vals == b.vals && all(k -> MDBM.findslot(a, k)[2] == MDBM.findslot(b, k)[2], b.keys)
            @test count(!=(0), a.slots) == length(a) && 2 * length(a) <= length(a.slots)
        end
    end
end

@testset "hash table of the grid points" begin
    for N in 1:4
        t, d = MDBM.GridTable{NTuple{N,Int64},Int}(), Dict{NTuple{N,Int64},Int}()
        for i in 1:5000                                                   # many repeated keys, different levels
            k = ntuple(_ -> Int64(rand(0:12)) << rand((20, 38, 40)), N)
            t[k] = i; d[k] = i
        end
        @test length(t) == length(d) && t == d && d == t
        @test all(k -> t[k] == d[k], keys(d)) && sort(collect(keys(t))) == sort(collect(keys(d)))
        @test all(i -> t.keys[i] in keys(d), 1:length(t)) && allunique(t.keys)
        k = ntuple(_ -> Int64(7), N)
        @test !haskey(t, k) && get(t, k, -1) == -1 && !(k in keys(t))
        @test_throws KeyError t[k]
        @test isempty(empty!(t)) && !haskey(t, first(keys(d)))
    end
    m = solve!(MDBMProblem(nsphere, ax2), 3; verbosity=0)
    x = (MDBM.UNIT, Int64(0))
    @test m.fcache[x] == m.fcache[Int128.(x)] && m.fcache isa AbstractDict
    # few collisions: the points are searched at about 1.5 places on average
    probes(t, k) = mod(MDBM.findslot(t, k)[1] - 1 - (MDBM.gridhash(k) % Int), length(t.slots)) + 1
    m = solve!(MDBMProblem(nsphere, ax3), 4; verbosity=0)
    @test sum(k -> probes(m.fcache, k), m.fcache.keys) / length(m.fcache) < 2.5
end

@testset "evaluated points and show" begin
    m = solve!(MDBMProblem(nsphere, ax2), 2; verbosity=0)
    x, y = getevaluatedpoints(m)
    v = getevaluatedfunctionvalues(m)
    @test length(x) == length(v) == length(m.fcache)
    @test all(i -> v[i][1] ≈ nsphere(x[i], y[i]), eachindex(v))
    @test occursin("bracketing n-cubes", sprint(show, m))
    @test length(getcubeerror(m)) == length(m.ncubes)
end

@testset "number types of the user" begin
    circle(x, y) = x^2 + y^2 - 2
    ref = MDBM.solve!(MDBM.MDBMProblem(circle, (-2:1.0:2, -2:1.0:2)), 4; verbosity=0)
    @test eltype(valtype(ref.fcache)) === Float64

    # Float32 ticks: the function sees Float32 at every point, values and points stay Float32
    seen = Set{Any}()
    lk = ReentrantLock()
    rec(x, y) = (lock(() -> push!(seen, (typeof(x), typeof(y))), lk); x^2 + y^2 - 2)
    p32 = MDBM.solve!(MDBM.MDBMProblem(rec, (-2.0f0:1.0f0:2.0f0, -2.0f0:1.0f0:2.0f0)), 4; verbosity=0)
    @test seen == Set([(Float32, Float32)])
    @test eltype(valtype(p32.fcache)) === Float32
    @test eltype(MDBM.getinterpolatedsolution(p32)[1]) === Float32
    @test Set(p32.ncubes) == Set(ref.ncubes)
    R32 = MDBM.reconstruct(p32)
    @test eltype(R32.points) === NTuple{2,Float32}
    @test isempty(MDBM.boundaryfacets(R32))
    @test maximum(abs(circle(q...)) for q in MDBM.smooth(R32, p32).points) < 1e-5
    # the stored type can be forced
    p64 = MDBM.solve!(MDBM.MDBMProblem(circle, (-2.0f0:1.0f0:2.0f0, -2.0f0:1.0f0:2.0f0); valuetype=Float64), 4; verbosity=0)
    @test eltype(valtype(p64.fcache)) === Float64
    @test eltype(MDBM.getinterpolatedsolution(p64)[1]) === Float32          # the parameters keep the type of the ticks
    # integers and mixed types are stored as Float64
    @test eltype(valtype(MDBM.MDBMProblem((x, y) -> 1, (-2:1.0:2, -2:1.0:2)).fcache)) === Float64
    @test eltype(valtype(MDBM.MDBMProblem((x, y) -> (1.0f0, 1.0), (-2:1.0:2, -2:1.0:2)).fcache)) === Float64
    # BigFloat
    pbig = MDBM.solve!(MDBM.MDBMProblem(circle, (big.(-2:1.0:2), big.(-2:1.0:2))), 3; verbosity=0)
    @test eltype(valtype(pbig.fcache)) === BigFloat
    @test eltype(MDBM.getinterpolatedsolution(pbig)[1]) === BigFloat
    @test_throws ArgumentError MDBM.MDBMProblem(circle, (-2:1.0:2, -2:1.0:2); valuetype=Float16)
    @test_throws ArgumentError MDBM.MDBMProblem(circle, (-2:1.0:2, -2:1.0:2); valuetype=Int)

    # a parameter of a user type: only +, - and the product with a real number are needed
    pose = MDBM.GridAxis([TestPose(-1, 1), TestPose(-1, -1), TestPose(1.5, -0.5)], :pose)
    pp = MDBM.solve!(MDBM.MDBMProblem((q, r) -> hypot(q.x, q.th) - r, (pose, :r => 0.9:0.3:1.8)), 4; ncubetolerance=0.0, verbosity=0)
    qs, rs = MDBM.getinterpolatedsolution(pp)
    @test eltype(qs) === TestPose
    @test maximum(abs(hypot(q.x, q.th) - r) for (q, r) in zip(qs, rs)) < 1e-2
    @test length(MDBM.reconstruct(pp).simplices) > 0

    # the name of the problem type in v0.2 still works
    @test MDBM.MDBM_Problem === MDBM.MDBMProblem
end

@testset "package quality (Aqua)" begin
    Aqua.test_all(MDBM)
end

@testset "fixes after the first review round" begin
    circ(x, y) = sqrt(x^2 + y^2) - 1.5
    perr(p) = (s = MDBM.getinterpolatedsolution(p); maximum(abs(circ(a, b)) for (a, b) in zip(s...)))
    # non-equidistant ticks: second order without outliers (points outside their n-cube across a tick)
    ticks = [-2, -1.2, -0.1, 0.7, 2]
    e = [perr(MDBM.solve!(MDBM.MDBMProblem(circ, (ticks, ticks)), k; verbosity=0)) for k in 3:7]
    @test all(3.3 .< e[1:end-1] ./ e[2:end] .< 4.7)
    e2 = [perr(MDBM.solve!(MDBM.MDBMProblem(circ, (ticks, ticks)), k; interpolationorder=2, verbosity=0)) for k in 3:6]
    @test all(e2 .<= 1.001 .* e[1:4])                     # order 2 is never worse than order 1
    @test_throws ArgumentError MDBM.GridAxis([0, 2, 1, 3])
    @test_throws ArgumentError MDBM.GridAxis([0, 1, 1, 3])

    # one tolerance per parameter: the mesh does not depend on the unit of a parameter
    peak(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
    kw = (refinementratio=0.5, selection=:count, verbosity=0)
    ref = MDBM.solve!(MDBM.MDBMProblem(peak, (-2:0.5:2, -2:0.5:2)), 80; abstol=1e-4, kw...)
    for s in (1000.0, 0.001)
        q = MDBM.solve!(MDBM.MDBMProblem((x, y) -> peak(x / s, y), ((-2:0.5:2) .* s, -2:0.5:2)), 80; abstol=(1e-4 * s, 1e-4), kw...)
        @test length(q.fcache) == length(ref.fcache)
        @test Set(q.ncubes) == Set(ref.ncubes)
    end
    @test_throws ArgumentError MDBM.solve!(MDBM.MDBMProblem(peak, (-2:0.5:2, -2:0.5:2)), 2; abstol=(1e-3,), verbosity=0)

    # two equations with nearly parallel gradients: the tolerance is still met
    for deg in (90, 10, 3)
        a = deg2rad(deg)
        f2(x, y, z) = (s = y - 0.2; t = x - 0.3 - 0.2 * cos(3z); (s, cos(a) * s + sin(a) * t))
        p = MDBM.solve!(MDBM.MDBMProblem(f2, (-1:0.5:1, -1:0.5:1, -1:0.5:1)), 40; abstol=1e-3, neighbourcheck=:every, kw...)
        x, y, z = MDBM.getinterpolatedsolution(p)
        @test maximum(hypot(yy - 0.2, xx - 0.3 - 0.2 * cos(3zz)) for (xx, yy, zz) in zip(x, y, z)) < 2e-3
    end

    # five parameters: every cell cut by a hyperplane is kept with the default acceptance tolerance
    g = [0.62, 0.31, -0.45, 0.2, 0.52]
    hyper(x...) = sum(g .* x) - 0.137
    p5 = MDBM.MDBMProblem(hyper, ntuple(_ -> -1:1.0:1, 5))
    MDBM.interpolate!(p5)
    kept = Set(nc.corner for nc in p5.ncubes)
    lost = 0
    for I in Iterators.product(ntuple(_ -> 0:1, 5)...)
        vals = [hyper((-1.0 .+ collect(I) .+ collect(b))...) for b in Iterators.product(ntuple(_ -> 0:1, 5)...)]
        (minimum(vals) < 0 < maximum(vals) && !(Tuple(Int64.(I) .* MDBM.UNIT) in kept)) && (lost += 1)
    end
    @test lost == 0

    # an adaptive run refines the n-cubes found by the final neighbour check as well
    pa = MDBM.solve!(MDBM.MDBMProblem(peak, (-2:0.5:2, -2:0.5:2)), 80; abstol=1e-3, kw...)
    @test all(isfinite, MDBM.getcubeerror(pa))

    # clear messages
    c2(x, y) = x^2 + y^2 - 1.0
    ax = (-2:1.0:2, -2:1.0:2)
    @test_throws ArgumentError MDBM.solve!(MDBM.MDBMProblem(c2, ax), 2; abstoll=1e-3)
    @test_throws ArgumentError MDBM.solve!(MDBM.MDBMProblem(c2, ax), 2; interpolationorder=3)
    @test_throws ArgumentError MDBM.solve!(MDBM.MDBMProblem(c2, ax), 2; errorindicator=:nonsense)
    @test_throws ArgumentError MDBM.MDBMProblem(x -> x[1]^2 + x[2]^2 - 1.0, ax)                 # f of one vector
    @test_throws ArgumentError MDBM.MDBMProblem((x, y) -> (x, y, x + y), ax)                   # more equations than parameters
    @test_throws ArgumentError MDBM.getinterpolatedsolution(MDBM.MDBMProblem(c2, ax))           # not solved yet
    @test_throws ArgumentError MDBM.reconstruct(MDBM.MDBMProblem(c2, ax))
    @test nameof(parentmodule(MDBM.solve!)) === :CommonSolve
    circ(x, y) = x^2 + y^2 - 4.0
    pa = MDBM.solve!(MDBM.MDBMProblem(circ, (-3:1.0:3, -3:1.0:3); constraint=(x, y) -> x), 3; verbosity=0)
    pb = MDBM.solve!(MDBM.MDBMProblem(circ, (-3:1.0:3, -3:1.0:3); constraints=(x, y) -> x), 3; verbosity=0)
    @test length(pa.ncubes) == length(pb.ncubes) > 0
    @test_throws ArgumentError MDBM.MDBMProblem(circ, (-3:1.0:3, -3:1.0:3); constraint=(x, y) -> x, constraints=(x, y) -> y)

    # reconstruction: values at grid nodes that are zero up to round-off do not create branchings
    dcurve(d, b, w) = (d - w^2 - b * cos(2pi * w), 0.1 * w + b * sin(2pi * w))     # ~1e-17 at nodes where cos(2πw) = 0 and d = w²
    pw = MDBM.solve!(MDBM.MDBMProblem(dcurve, (-1:0.5:5, -1.5:0.5:1.5, 0.0625:0.125:2.5625)), 3; verbosity=0)
    Rw = MDBM.reconstruct(pw)
    deg = zeros(Int, length(Rw.points))
    for s in Rw.simplices, i in s
        deg[i] += 1
    end
    @test maximum(deg; init=0) <= 2
    # the D-curves pass through edges of the grid: coincident points must be merged
    pe = MDBM.solve!(MDBM.MDBMProblem(dcurve, (-1:0.5:5, -1.5:0.5:1.5, 0.0625:0.125:2.5625)), 40; abstol=3e-4, refinementratio=0.5, selection=:count, verbosity=0)
    Re = MDBM.reconstruct(pe)
    dege = zeros(Int, length(Re.points))
    for s in Re.simplices, i in s
        dege[i] += 1
    end
    @test maximum(dege) <= 2
    @test all(s -> sum(abs2, Re.points[s[1]] .- Re.points[s[2]]) > 0, Re.simplices)
    @test length(MDBM.polylines(Re)) == 6
    # every stored point is used
    pc = MDBM.solve!(MDBM.MDBMProblem(c2, ax; constraint=(x, y) -> x - y), 4; verbosity=0)
    Rc = MDBM.reconstruct(pc)
    @test sort!(unique!(collect(Iterators.flatten(Rc.simplices)))) == 1:length(Rc.points)

    # ordered branches
    pcirc = MDBM.solve!(MDBM.MDBMProblem(c2, ax), 4; verbosity=0)
    lines = MDBM.polylines(MDBM.reconstruct(pcirc))
    @test length(lines) == 1 && lines[1][1] == lines[1][end]
    lc = MDBM.polylines(Rc)
    @test length(lc) == 1 && lc[1][1] != lc[1][end] && length(lc[1]) == length(Rc.points)
    cross = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x * y, (-1.05:0.5:1.0, -1.05:0.5:1.0)), 3; verbosity=0)
    @test sum(length, MDBM.polylines(MDBM.reconstruct(cross))) >= length(MDBM.reconstruct(cross).simplices)

    # side data next to the boundary of a region: a linear quantity is reproduced
    disc = MDBM.MDBMProblem(nothing, (-1.5:0.25:1.5, -1.5:0.25:1.5); constraint=(x, y) -> 1 - x^2 - y^2, sidedata=(x, y) -> x + y)
    MDBM.solve!(disc, 3; verbosity=0)
    Rd = MDBM.reconstruct(disc)
    sd = MDBM.interpolatesidedata(disc, Rd)
    @test !any(isnan, sd)
    @test maximum(abs(sd[i] - sum(Rd.points[i])) for i in eachindex(sd)) < 1e-6
end

@testset "error metric" begin
    f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
    grid = (:x => -2:0.5:2, :y => -2:0.5:2)
    kw = (; refinementratio=0.5, selection=:count, verbosity=0)
    run(; k...) = MDBM.solve!(MDBM.MDBMProblem(f, grid), 50; kw..., k...)
    base = run(abstol=1e-3)
    # the identity matrix and the Euclidean norm as a function give the plain result
    for em in (Matrix(1.0I, 2, 2), (dx, x) -> norm(dx))
        p = run(abstol=1e-3, errormetric=em)
        @test p.ncubes == base.ncubes
        @test getcubeerror(p) ≈ getcubeerror(base)
    end
    # a diagonal matrix is the same as one tolerance per parameter
    pt = run(abstol=(1e-3, 1e-2))
    pd = run(abstol=1.0, errormetric=Diagonal([1 / 1e-3^2, 1 / 1e-2^2]))
    @test pd.ncubes == pt.ncubes
    # every n-cube ends below the tolerance in the requested metric
    pm = run(abstol=1e-3, errormetric=[1.0 0.5; 0.5 2.0])
    @test maximum(getcubeerror(pm)) < 1e-3
    rel = (dx, x) -> norm(dx) / (0.1 + hypot(x...))
    pr = run(abstol=1e-2, errormetric=rel)
    @test maximum(getcubeerror(pr)) < 1e-2
    @test length(pr.ncubes) < length(base.ncubes)
    @test_throws ArgumentError run(abstol=1e-3, errormetric=[1.0 2.0; 0.0 1.0])     # not symmetric
    @test_throws ArgumentError run(abstol=1e-3, errormetric=[1.0 0.0; 0.0 -1.0])    # not positive definite
    @test_throws ArgumentError run(abstol=1e-3, errormetric=Matrix(1.0I, 3, 3))     # wrong size
    @test_throws ArgumentError run(abstol=1e-3, errormetric=[1.0, 2.0])
    @test_throws ArgumentError run(abstol=(1e-3, 1e-3), errormetric=rel)
    # axis of vectors: the error is measured in cells of the initial grid and decreases with refinement
    pv = MDBM.MDBMProblem((p, y) -> y - p[1]^2, (GridAxis([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]], :p), -1:0.5:5))
    MDBM.solve!(pv, 30; abstol=1e-3, kw...)
    @test maximum(getcubeerror(pv)) < 1e-3
end

@testset "several levels" begin
    prob = MDBMProblem((x, y) -> x^2 + 2y^2, (:x => -2:0.5:2, :y => -2:0.5:2))
    levels = [0.25, 1.0, 2.25]
    rings = MDBM.solvelevels(prob, levels, 5; verbosity=0)
    @test length(rings) == 3
    for (l, p) in zip(levels, rings)
        x, y = getinterpolatedsolution(p)
        @test maximum(abs.(x .^ 2 .+ 2 .* y .^ 2 .- l)) < 1e-3
        @test p.fcache === prob.fcache
    end
    @test isempty(prob.steps)                       # the template itself is not solved
    single = sum(l -> length(solve!(MDBMProblem((x, y) -> x^2 + 2y^2, (:x => -2:0.5:2, :y => -2:0.5:2); contour_level_f=l), 5; verbosity=0).fcache), levels)
    @test length(prob.fcache) < single
    # two equations: one tuple per level
    two = MDBMProblem((x, y, z) -> (x^2 + y^2 + z^2, z), (-2:0.5:2, -2:0.5:2, -2:0.5:2))
    @test length(MDBM.solvelevels(two, [(1.0, 0.0), (1.0, 0.5)], 3; verbosity=0)) == 2
    # constraint-only problem: the levels are those of the constraint
    reg = MDBMProblem(nothing, (-2:0.5:2, -2:0.5:2); constraint=(x, y) -> 1 - x^2 - y^2)
    rr = MDBM.solvelevels(reg, [0.0, 0.5], 3; verbosity=0)
    @test length(rr[2].ncubes) < length(rr[1].ncubes)
    @test_throws ArgumentError MDBM.solvelevels(prob, Float64[], 3)
end

@testset "printing, efficiency, error histogram, errors in f" begin
    p = MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (:x => -3:1.0:3, :y => -3:1.0:3))
    solve!(p, 4; verbosity=0)
    s = sprint(show, p)
    @test occursin("finest step 0.0625 (level 4)", s)
    @test occursin("equivalent brute-force grid: 9409 points", s)       # (6·16 + 1)²
    @test !occursin(", c ", s)
    @test MDBM.bruteforcepoints(p.core) == 97.0^2
    q = MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3:1.0:3, -3:1.0:3); constraint=(x, y) -> x)
    solve!(q, 3; verbosity=0)
    @test occursin("evaluations: f $(length(q.fcache)), c $(length(q.ccache))", sprint(show, q))
    a = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3:1.0:3, -3:1.0:3)), 30; abstol=1e-3, refinementratio=0.5, verbosity=0)
    h = sprint(io -> MDBM.errorhistogram(io, a; abstol=1e-3))
    @test occursin("▲ abstol", h) && occursin("below abstol", h)
    @test occursin("no estimate", sprint(io -> MDBM.errorhistogram(io, MDBMProblem((x, y) -> x - y, (-1:1.0:1, -1:1.0:1)) |> m -> solve!(m, 0; verbosity=0))))
    out = mktemp() do path, io
        redirect_stdout(io) do
            solve!(MDBMProblem((x, y) -> x^2 + y^2 - 1.0, (-2:1.0:2, -2:1.0:2)), 2; verbosity=2)
        end
        flush(io)
        read(path, String)
    end
    @test occursin("equivalent brute-force grid", out) && occursin("error indicator, log scale", out)

    f(x, y) = abs(x)^0.1 + abs(sin(y))^0.1 + sin(1.0 / x) - 1.2
    e = MDBMProblem(f, (:x => -5:2.5:5, :y => -3:1.5:3))
    @test_logs (:warn, r"threw an error at 5 point") match_mode = :any solve!(e, 3; verbosity=1)
    @test e.core.failures[] == 5
    @test count(v -> isnan(v[1]), values(e.fcache)) == 5
    @test_logs solve!(MDBMProblem(f, (:x => -5:2.5:5, :y => -3:1.5:3)), 2; verbosity=0)
    c = MDBMProblem((x, y) -> x - y, (-1:0.5:1, -1:0.5:1); constraint=(x, y) -> x == 0 ? error("boom") : y)
    @test_logs (:warn, r"constraint threw") match_mode = :any solve!(c, 2; verbosity=1)
    @test_throws InterruptException solve!(MDBMProblem((x, y) -> throw(InterruptException()), (-1:1.0:1, -1:1.0:1)), 1; verbosity=0)
end

@testset "axes as a vector of ranges (v0.2 style)" begin
    a = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 9, [-10:10, -4:4]), 3; verbosity=0)
    b = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 9, (:x1 => -10.0:10.0, :x2 => -4.0:4.0)), 3; verbosity=0)
    @test [ax.name for ax in a.axes] == [:x1, :x2]
    @test eltype(a.axes[1].ticks) == Float64
    @test a.ncubes == b.ncubes
    c = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 9, [-10.0:10.0, -4.0:4.0]), 3; verbosity=0)
    @test c.ncubes == b.ncubes
end

@testset "live histogram" begin
    p = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3:1.0:3, -3:1.0:3)), 2; verbosity=0)
    io = IOBuffer()
    h = MDBM.LiveHistogram(io, true, 1e-3)
    @test h.lo == 1e-5
    @test MDBM.LiveHistogram(io, true, 0.0).lo == Inf        # uniform: the range of the data
    MDBM.draw!(h, p.core)
    first = String(take!(io))
    @test h.lines == count('\n', first) == 5
    @test !occursin("\e[", first)
    hi = h.hi
    solve!(p, 1; verbosity=0)
    MDBM.draw!(h, p.core)
    @test startswith(String(take!(io)), "\e[5A\r\e[J")
    @test h.hi == hi                                     # the range does not shrink
    MDBM.erase!(h)
    MDBM.erase!(h)
    @test String(take!(io)) == "\e[5A\r\e[J"
    off = MDBM.LiveHistogram(io, false, 1e-3)
    MDBM.draw!(off, p.core)
    @test isempty(take!(io))
    @test !MDBM.canredraw(io)
end

@testset "warnings = false" begin
    pole() = MDBMProblem((x, y) -> x * y / (x^2 + y^2 - 1), (-2.03:0.5:2, -2.07:0.5:2))
    bad() = MDBMProblem((x, y) -> x == 0 ? error("boom") : x + y - 0.3, (-1:0.5:1, -1:0.5:1))
    for make in (pole, bad)
        a, b = make(), make()
        @test_logs (:warn,) match_mode = :any solve!(a, 6; verbosity=1)
        @test_logs solve!(b, 6; verbosity=1, warnings=false)
        @test a.ncubes == b.ncubes
    end
end

@testset "colour by a quantity of the n-cubes" begin
    m = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 1, (:x => -1.3:0.5:1.7, :y => -1.3:0.25:1.45)), 0; verbosity=0)
    @test all(isnan, MDBM.cubequantity(m, :error).values)                 # initial grid: no estimate
    @test all(≈(log10(0.5 * 0.25)), MDBM.cubequantity(m, :cubesize).values)
    @test all(≈(log10(0.5)), MDBM.cubequantity(m, :x).values) && all(≈(log10(0.25)), MDBM.cubequantity(m, :y).values)
    solve!(m, 3; verbosity=0)
    @test length(MDBM.cubequantity(m, :error).values) == length(m.ncubes)
    @test any(isfinite, MDBM.cubequantity(m, :error).values)
    @test all(≈(log10(0.5 * 0.25 / 64)), MDBM.cubequantity(m, :cubesize).values)
    @test MDBM.cubequantity(m, :red) === nothing && MDBM.cubequantity(m, nothing) === nothing
end
include("interop.jl")
include("case_studies.jl")
include("review.jl")

@testset "run time and memory of the bookkeeping" begin
    wait(COMPILING)
    ok = success(pipeline(plainjulia(joinpath(@__DIR__, "speed.jl")); stdout, stderr))
    @test ok || !isempty(VERSION.prerelease)             # only shown for a Julia that is not released yet
end
