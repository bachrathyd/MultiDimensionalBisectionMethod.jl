# Scaling with the number of threads, for functions of different cost, against the evaluation on the
# brute-force grid with the same threads (results.md R28).
# Run once per thread count:  for t in 1 2 4 6 12; do julia --project=. -t $t paper/benchmarks/threads.jl; done
# Every run appends its rows to results/threads.csv (delete the file before a new series).
import MultiDimensionalBisectionMethod as MDBM
using Printf

@noinline function burn(x, k)                      # artificial cost: k sine evaluations
    s = 0.0
    for i in 1:k
        s += sin(x + i)
    end
    return s
end
sphere(k) = (x, y, z) -> sqrt(x^2 + y^2 + z^2) - 1.0 + 1e-300 * burn(x, k)
peak(k) = (x, y) -> y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2) + 1e-300 * burn(x, k)

function best(f, budget)                           # smallest of up to 5 runs within about `budget` seconds
    tmin = Inf
    total = 0.0
    for _ in 1:5
        GC.gc()
        t = time_ns()
        f()
        dt = (time_ns() - t) / 1e9
        tmin = min(tmin, dt)
        total += dt
        total > budget && break
    end
    return tmin
end

function gridvalues(f, ranges::NTuple{N,Any}) where {N}
    A = Array{Float64}(undef, map(length, ranges))
    CI = CartesianIndices(A)
    Threads.@threads for i in eachindex(A)
        I = CI[i]
        @inbounds A[i] = f(ntuple(d -> ranges[d][I[d]], Val(N))...)
    end
    return A
end

const CSV = joinpath(@__DIR__, "results", "threads.csv")
isfile(CSV) || write(CSV, "threads,case,k,cost_us,evaluations,t_mdbm_s,grid_points,t_grid_s,stages\n")

# cost of one sine evaluation, single-threaded
burn(0.3, 1000)
const NS_PER_K = best(() -> sum(burn(0.3 + 1e-3i, 1000) for i in 1:10^4), 1.0) / 10^7 * 1e9      # same arguments as in the runs

function case(name, make, lo, hi, h0, steps, k; gridlimit=60.0, kw...)
    n = length(lo)
    f = make(k)
    axes = ntuple(j -> lo[j]:h0:hi[j], n)
    MDBM.solve!(MDBM.MDBMProblem(f, axes), 2; verbosity=0, jumpcheck=0, kw...)
    m = Ref{Any}()
    tm = best(() -> (m[] = MDBM.solve!(MDBM.MDBMProblem(f, axes), steps; verbosity=0, jumpcheck=0, kw...)), 3.0)
    lv = maximum(maximum, MDBM.getcubelevel(m[]))
    ranges = ntuple(j -> lo[j]:h0/2^lv:hi[j], n)
    nfull = prod(length, ranges)
    cost = k == 0 ? NaN : k * NS_PER_K / 1e3                                     # microseconds per call
    tb = NaN
    if k == 0 || nfull * cost * 1e-6 / Threads.nthreads() < gridlimit
        gridvalues(f, ntuple(j -> lo[j]:h0:hi[j], n))
        tb = best(() -> gridvalues(f, ranges), 3.0)
    end
    stage = Dict{Symbol,Float64}()
    for l in m[].log
        stage[l.kind] = get(stage, l.kind, 0.0) + l.seconds
    end
    st = join(["$(kk)=$(round(v; sigdigits=3))" for (kk, v) in sort!(collect(stage); by=first)], ";")
    row = @sprintf("%d,%s,%d,%.3f,%d,%.5f,%d,%.5f,%s", Threads.nthreads(), name, k, cost, length(m[].fcache), tm, nfull, tb, st)
    println(row)
    open(io -> println(io, row), CSV, "a")
end

for k in (0, 100, 1000, 10000, 100000)
    case("sphere 3D 4 steps", sphere, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0), 1.0, 4, k)
    case("peak curve 2D adaptive 1e-4", peak, (-2.0, -2.0), (2.0, 2.0), 0.5, 40, k; refinementratio=0.5, abstol=1e-4)
end
case("sphere 3D 6 steps", sphere, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0), 1.0, 6, 0)
case("sphere 3D 6 steps", sphere, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0), 1.0, 6, 100; gridlimit=40.0)
