# Randomized tests: largest error over the tolerance for random smooth curves and surfaces, and open ends of the
# reconstruction for two random equations in three parameters. Deterministic (seeded).
# Run:  julia --project=. -t auto paper/benchmarks/random.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf, Random, Statistics
include("problems.jl")

function fourier(rng, n; K=8)                              # eight random waves
    A = [1.5 .* randn(rng, n) for _ in 1:K]
    φ = 2π * rand(rng, K)
    a = randn(rng, K) ./ sqrt(K)
    return (x...) -> sum(a[k] * sin(dot(A[k], x) + φ[k]) for k in 1:K)
end
function gradient(f, p::NTuple{N}; h=1e-6) where {N}
    return ntuple(j -> (f((p .+ h .* ntuple(==(j), N))...) - f((p .- h .* ntuple(==(j), N))...)) / 2h, N)
end
firstorder(f) = (x...) -> abs(f(x...)) / norm(gradient(f, Tuple(Float64.(x))))

for (n, runs, tol, ticks) in ((2, 60, 1e-4, -2:0.1:2), (3, 20, 1e-2, -2:0.2:2)), mode in (:auto, :all)
    q, r = Float64[], Float64[]
    for seed in 1:runs
        f = fourier(MersenneTwister(seed), n)
        m = MDBM.solve!(MDBM.MDBMProblem(f, ntuple(_ -> ticks, n)), 200; adaptive(tol; directions=mode)...)
        isempty(m.ncubes) && continue
        push!(q, maximum(distances(cubepoints(m), firstorder(f))) / tol)
        push!(r, maximum(distances(MDBM.reconstruct(m).points, firstorder(f))) / tol)
    end
    @printf("error/tolerance, n = %d, tolerance %g, %s, %d runs: points of the n-cubes median %.2f max %.2f | reconstruction median %.2f max %.2f, above the tolerance %d\n",
        n, tol, mode, length(q), median(q), maximum(q), median(r), maximum(r), count(>(1), r))
end

function openends(R, ticks)
    degree = zeros(Int, length(R.points))
    for s in R.simplices, i in s
        degree[i] += 1
    end
    return count(i -> degree[i] == 1 && all(x -> first(ticks) + 1e-6 < x < last(ticks) - 1e-6, R.points[i]), eachindex(degree))
end
for mode in (:auto, :all, :uniform)
    ticks = -1:0.2:1
    broken = 0
    total = 0
    for seed in 1:100
        rng = MersenneTwister(seed)
        f1, f2 = fourier(rng, 3), fourier(rng, 3)
        m = MDBM.MDBMProblem((x...) -> (f1(x...), f2(x...)), (ticks, ticks, ticks))
        mode === :uniform ? MDBM.solve!(m, 3; verbosity=0, jumpcheck=0, warnings=false) : MDBM.solve!(m, 200; adaptive(1e-3; directions=mode)...)
        isempty(m.ncubes) && continue
        total += 1
        broken += openends(MDBM.reconstruct(m), ticks) > 0
    end
    println("open ends inside the box, two equations in three parameters, ", mode, ": ", broken, " of ", total, " random pairs")
end
