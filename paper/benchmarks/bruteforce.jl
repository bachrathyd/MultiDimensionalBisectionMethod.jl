# MDBM against the brute-force evaluation on the full grid of the same resolution (what a contour plot needs).
# Run: julia --project=paper/figures -t 1 paper/benchmarks/bruteforce.jl
# Single thread for both. The brute-force time is the evaluation on the full grid (and, in 2D, the marching-squares
# contour of Contour.jl); no isosurface extraction is timed in 3D, which favours the brute force.
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf
import CairoMakie
const Contour = CairoMakie.Makie.Contours

circle(x, y) = sqrt(x^2 + y^2) - 1.0
peak(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1.0
curve3(x, y, z) = (sqrt(x^2 + y^2 + z^2) - 1.0, z - 0.3x)

best(f; n=5) = minimum(begin GC.gc(); t = time_ns(); f(); (time_ns() - t) / 1e9 end for _ in 1:n)

function fullgrid(f, ranges)
    if length(ranges) == 2
        x, y = ranges
        return [f(a, b)[1] for a in x, b in y]
    else
        x, y, z = ranges
        return [f(a, b, c)[1] for a in x, b in y, c in z]
    end
end

rows = String[]
function case(name, f, lo, hi, h0, steps; kw...)
    n = length(lo)
    axes = ntuple(j -> lo[j]:h0:hi[j], n)
    MDBM.solve!(MDBM.MDBM_Problem(f, axes), 2; verbosity=0, kw...)
    m = Ref{Any}()
    tm = best(() -> (m[] = MDBM.solve!(MDBM.MDBM_Problem(f, axes), steps; verbosity=0, kw...)))
    lv = maximum(maximum, MDBM.getcubelevel(m[]))
    h = h0 / 2^lv
    ranges = ntuple(j -> lo[j]:h:hi[j], n)
    nfull = prod(length, ranges)
    nm = length(m[].fcache)
    if nfull <= 300_000_000
        fullgrid(f, ntuple(j -> lo[j]:h0:hi[j], n))
        A = Ref{Any}()
        tb = best(() -> (A[] = fullgrid(f, ranges)); n=3)
        tc = n == 2 ? best(() -> Contour.contour(collect(ranges[1]), collect(ranges[2]), A[], 0.0); n=3) : NaN
    else
        tb = NaN; tc = NaN
    end
    tf = tb / nfull                                    # cost of one evaluation of this function
    over = (tm - nm * tf) / nm                          # MDBM overhead per evaluation
    breakeven = nm * over / (nfull - nm)                # function cost above which MDBM is faster than the grid evaluation
    s = @sprintf("%-28s h=%.2e  MDBM: %9d evals %8.4f s | full grid: %11d evals (%.2f %%) %8.4f s, contour %7.4f s | f: %5.1f ns, overhead %5.2f us/eval, break-even %6.1f ns",
        name, h, nm, tm, nfull, 100nm / nfull, tb, tc, 1e9tf, 1e6over, 1e9breakeven)
    println(s); push!(rows, s)
end

case("circle 2D, uniform", circle, (-2.0, -2.0), (2.0, 2.0), 1.0, 6)
case("circle 2D, uniform", circle, (-2.0, -2.0), (2.0, 2.0), 1.0, 9)
case("peak curve 2D, adaptive 1e-4", peak, (-2.0, -2.0), (2.0, 2.0), 0.5, 40; refinementratio=0.5, abstol=1e-4)
case("peak curve 2D, adaptive 1e-5", peak, (-2.0, -2.0), (2.0, 2.0), 0.5, 40; refinementratio=0.5, abstol=1e-5)
case("sphere 3D, uniform", sphere, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0), 1.0, 4)
case("sphere 3D, uniform", sphere, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0), 1.0, 6)
case("curve 3D (2 eq.), uniform", curve3, (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0), 1.0, 6)

open(joinpath(@__DIR__, "results", "bruteforce.txt"), "w") do io
    foreach(r -> println(io, r), rows)
end
