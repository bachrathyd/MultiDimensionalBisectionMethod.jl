using Test, LinearAlgebra, Random, StaticArrays
import MultiDimensionalBisectionMethod as MDBM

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

