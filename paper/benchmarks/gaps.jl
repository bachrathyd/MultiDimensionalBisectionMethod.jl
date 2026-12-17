# Open ends of the reconstruction inside the box, two random equations in three parameters (the pairs of random.jl):
# where do they lie, and do they disappear with another step or another mesh? Also one random equation (surfaces, curves).
# Run:  julia --project=. -t auto paper/benchmarks/gaps.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf, Random, Statistics
include("problems.jl")
function fourier(rng, n; K=8)
    A = [1.5 .* randn(rng, n) for _ in 1:K]
    φ = 2π * rand(rng, K)
    a = randn(rng, K) ./ sqrt(K)
    return (x...) -> sum(a[k] * sin(dot(A[k], x) + φ[k]) for k in 1:K)
end
gradient(f, p; h=1e-6) = [(f((p .+ h .* (1:length(p) .== j))...) - f((p .- h .* (1:length(p) .== j))...)) / 2h for j in eachindex(p)]
inside(p) = all(x -> -1 + 1e-6 < x < 1 - 1e-6, p)
function openpoints(R)
    degree = zeros(Int, length(R.points))
    for s in R.simplices, i in s
        degree[i] += 1
    end
    return [collect(R.points[i]) for i in eachindex(degree) if degree[i] == 1 && inside(R.points[i])]
end
meshes = (("mesh 0.2", -1:0.2:1), ("mesh 2/11", range(-1, 1; length=12)), ("mesh 0.1", -1:0.1:1))
for (name, ticks) in meshes
    bad = Int[]
    angle = Float64[]
    still = 0
    for seed in 1:100
        rng = MersenneTwister(seed)
        f1, f2 = fourier(rng, 3), fourier(rng, 3)
        m = MDBM.solve!(MDBM.MDBMProblem((x...) -> (f1(x...), f2(x...)), (ticks, ticks, ticks)), 200; adaptive(1e-3)...)
        isempty(m.ncubes) && continue
        P = openpoints(MDBM.reconstruct(m))
        isempty(P) && continue
        push!(bad, seed)
        for p in P                                          # angle between the curve and the grid plane of the face with the open end
            t = normalize(cross(gradient(f1, p), gradient(f2, p)))
            on = [d for d in 1:3 if abs(rem(p[d] + 1, step(ticks) / 2^12, RoundNearest)) < 1e-12]
            push!(angle, isempty(on) ? NaN : minimum(d -> asind(abs(t[d])), on))
        end
        MDBM.solve!(m, 1; verbosity=0, jumpcheck=0, warnings=false)      # one more uniform step
        isempty(openpoints(MDBM.reconstruct(m))) || (still += 1)
    end
    println(name, ": open ends in the pairs ", bad, "; after one more uniform step in ", still, "; angle between curve and face [deg] ", round.(sort(angle); digits=1))
end

# One equation: open ends of curves, holes of surfaces, for the default acceptance tolerance and for larger ones
for (n, runs, tol, ticks, modes) in ((2, 60, 1e-4, -2:0.1:2, (nothing,)), (3, 100, 1e-2, -2:0.2:2, (nothing, 0.75, 1.0)))
    lim(p) = all(x -> first(ticks) + 1e-6 < x < last(ticks) - 1e-6, p)
    for eps in modes
        nopen, problems, nev, longest = 0, 0, 0, 0.0
        for seed in 1:runs
            kw = eps === nothing ? (;) : (; ncubetolerance=eps)
            m = MDBM.solve!(MDBM.MDBMProblem(fourier(MersenneTwister(seed), n), ntuple(_ -> ticks, n)), 200; adaptive(tol)..., kw...)
            nev += length(m.fcache)
            isempty(m.ncubes) && continue
            R = MDBM.reconstruct(m)
            B = [R.points[collect(b)] for b in MDBM.boundaryfacets(R)]
            B = [b for b in B if lim(sum(collect.(b)) ./ length(b))]
            nopen += length(B)
            problems += !isempty(B)
            n == 3 && !isempty(B) && (longest = max(longest, maximum(b -> norm(b[1] .- b[2]), B)))
        end
        println("one equation, n = $n, tolerance $tol, acceptance tolerance ", something(eps, "default"), ": ", nopen, " open ", n == 2 ? "ends" : "edges",
            " inside the box in ", problems, " of ", runs, " problems, longest ", round(longest; digits=4), ", evaluations ", nev)
    end
end
