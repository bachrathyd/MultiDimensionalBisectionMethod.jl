# MDBM against the brute-force method: the function is evaluated on a uniform grid and, in two parameters, a contour
# routine (marching squares, Contour.jl) draws the zero level.
#   part 1  run time and number of evaluations at the same finest step
#   part 2  number of evaluations at equal error: largest distance of the vertices from the exact curve
#   part 3  the stability chart of the delayed Mathieu equation at equal (two-sided) distance from a fine reference
# Run on an idle computer: julia --project=paper/figures -t 1 paper/benchmarks/bruteforce.jl 1 ; -t auto for parts 2 and 3
import MultiDimensionalBisectionMethod as MDBM
using Printf
import CairoMakie
const Contour = CairoMakie.Makie.Contours
include("problems.jl")
include("engineering.jl")
const PARTS = isempty(ARGS) ? (1, 2, 3) : parse.(Int, ARGS)

best(f; n=5) = minimum(begin GC.gc(); @elapsed(f()) end for _ in 1:n)
gridvalues(f, x, y) = [f(a, b)[1] for a in x, b in y]
gridvalues(f, x, y, z) = [f(a, b, c)[1] for a in x, b in y, c in z]
contourpoints(x, y, A) = [NTuple{2,Float64}(v) for l in Contour.lines(Contour.contour(collect(x), collect(y), A, 0.0)) for v in l.vertices]
refined(r, k) = first(r):step(r)/2^k:last(r)

function equalstep(name, steps, par)
    c = problem(name)
    run() = (m = MDBM.MDBMProblem(c.f, c.axes); steps > 0 ? MDBM.solve!(m, steps; verbosity=0, jumpcheck=0, warnings=false) : MDBM.solve!(m, 200; adaptive(par)...))
    run()
    m = run()
    tm = best(run; n=7)
    lv = maximum(maximum, MDBM.getcubelevel(m))
    ranges = map(r -> refined(r, lv), c.axes)
    nfull, nm = prod(length, ranges), length(m.fcache)
    gridvalues(c.f, c.axes...)
    A = gridvalues(c.f, ranges...)
    tb = best(() -> gridvalues(c.f, ranges...); n=3)
    tc = length(ranges) == 2 ? best(() -> Contour.contour(collect(ranges[1]), collect(ranges[2]), A, 0.0); n=3) : NaN
    over = (tm - nm * tb / nfull) / nm
    @sprintf("%-10s %-9s step %.2e | MDBM %7d evaluations %.4f s | brute force %10d (%.3f %%) %.4f s, contour %.4f s | function %.1f ns, overhead %.2f us, equal run time at %.1f ns per call",
        name, steps > 0 ? "$steps steps" : @sprintf("%.0e", par), step(ranges[1]), nm, tm, nfull, 100nm / nfull, tb, tc, 1e9tb / nfull, 1e6over, 1e9nm * over / (nfull - nm))
end

function equalerror(name, tols; maxlevel)
    c = problem(name)
    grid = map(0:maxlevel) do k
        x, y = map(r -> refined(r, k), c.axes)
        (length(x) * length(y), maximum(distances(contourpoints(x, y, gridvalues(c.f, x, y)), c.d)))
    end
    rows = [@sprintf("%-10s grid %10d evaluations, largest error of the contour %.2e", name, g...) for g in grid]
    for tol in tols
        m = MDBM.solve!(MDBM.MDBMProblem(c.f, c.axes), 200; adaptive(tol)...)
        e = maximum(distances(MDBM.reconstruct(m).points, c.d))
        n = length(m.fcache)
        # the coarsest grid from which on every finer one is at least as good (a coarse grid can be exact by coincidence)
        k = something(findlast(>(e), last.(grid)), 0) + 1
        # between two grids: log-log interpolation; beyond the finest one: error proportional to step²
        beyond = k > length(grid)
        need = beyond ? grid[end][1] * grid[end][2] / e : k == 1 ? Float64(grid[1][1]) :
               exp(log(grid[k-1][1]) + (log(grid[k][1]) - log(grid[k-1][1])) * (log(grid[k-1][2]) - log(e)) / (log(grid[k-1][2]) - log(grid[k][2])))
        push!(rows, @sprintf("%-10s MDBM tolerance %.0e: %d evaluations, error of the reconstruction %.2e | brute force at equal error %.3g evaluations%s, ratio %.0f",
            name, tol, n, e, need, beyond ? " (extrapolated)" : "", need / n))
    end
    return rows
end

# two-sided distance between two sets of segments, sampled at vertices and midpoints
function segdist(p, S)
    d = Inf
    for (a, b) in S
        ab = b .- a
        L = sum(abs2, ab)
        t = L == 0 ? 0.0 : clamp(sum((p .- a) .* ab) / L, 0, 1)
        d = min(d, hypot((p .- a .- t .* ab)...))
    end
    return d
end
samples(S) = vcat([a for (a, b) in S], [(a .+ b) ./ 2 for (a, b) in S])
function onesided(S, Q)
    P = samples(S)
    e = zeros(length(P))
    Threads.@threads for i in eachindex(P)
        e[i] = segdist(P[i], Q)
    end
    return maximum(e)
end
function mathieu()
    BLAS.set_num_threads(1)
    f(δ, b) = margin(δ, b)
    segments(R) = [(Tuple(R.points[s[1]]), Tuple(R.points[s[2]])) for s in R.simplices]
    function boundary(tol, h)
        m = MDBM.solve!(MDBM.MDBMProblem(f, (-1.0:h:5.0, -1.5:h:1.5)); abstol=tol, refinementratio=0.5, selection=:count, verbosity=0, jumpcheck=0)
        return segments(MDBM.reconstruct(m)), length(m.fcache)
    end
    ref, nref = boundary(1e-4, 0.0625)
    rows = ["Mathieu: reference boundary, mesh 0.0625, tolerance 1e-4, $nref evaluations"]
    for h in (0.25, 0.125), tol in (2e-2, 1e-2, 5e-3, 2e-3)      # with the mesh 0.25 a narrow strip at δ = -0.38 is missed
        S, n = boundary(tol, h)
        push!(rows, @sprintf("Mathieu MDBM mesh %g tolerance %g: %d evaluations, distance to / from the reference %.2e / %.2e", h, tol, n, onesided(S, ref), onesided(ref, S)))
    end
    for k in 0:4
        x, y = refined(-1.0:0.125:5.0, k), refined(-1.5:0.125:1.5, k)
        A = zeros(length(x), length(y))
        Threads.@threads for I in CartesianIndices(A)
            A[I] = f(x[I[1]], y[I[2]])
        end
        S = NTuple{2,NTuple{2,Float64}}[]
        for l in Contour.lines(Contour.contour(collect(x), collect(y), A, 0.0)), i in 1:length(l.vertices)-1
            push!(S, (Tuple(l.vertices[i]), Tuple(l.vertices[i+1])))
        end
        push!(rows, @sprintf("Mathieu brute force step %.4f: %d evaluations, distance to / from the reference %.2e / %.2e", step(x), length(A), onesided(S, ref), onesided(ref, S)))
    end
    return rows
end

function report(part, rows)
    write(joinpath(@__DIR__, "results", "bruteforce_$part.txt"), join(rows, "\n") * "\n")
    foreach(println, rows)
end
1 in PARTS && report(1, [equalstep(a...) for a in (("circle", 6, 0), ("circle", 9, 0), ("peak", 0, 1e-4), ("peak", 0, 1e-5), ("ellipse30", 0, 1e-4), ("sphere", 4, 0), ("sphere", 6, 0), ("ring", 6, 0))])
2 in PARTS && report(2, vcat(equalerror("peak", (1e-3, 1e-4, 1e-5); maxlevel=9), equalerror("circle", (1e-3, 1e-4); maxlevel=9), equalerror("ellipse30", (1e-3, 1e-4, 1e-5); maxlevel=9), equalerror("chirp", (1e-3, 1e-4, 1e-5); maxlevel=7)))
3 in PARTS && report(3, mathieu())
