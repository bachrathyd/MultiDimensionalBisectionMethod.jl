# Numbers of the appendix: shimmy of a towed wheel and coupler curves of a four-bar linkage.
# Run:  julia --project=. -t auto paper/benchmarks/mechanisms_run.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
include("engineering.jl")
set = (refinementratio=0.5, selection=:count, verbosity=0, jumpcheck=0)
worst(f, R, tol) = maximum(p -> scaleddistance(f, Tuple(p), tol), R.points)
function openpoints(R)
    degree = zeros(Int, length(R.points))
    for s in R.simplices, i in s
        degree[i] += 1
    end
    return [R.points[i] for i in eachindex(degree) if degree[i] == 1]
end

# version 1.4.1 or newer: up to 1.4.0 there are open ends at three crossings (z = 0); the wider acceptance test closes the last one
for (z, eps) in ((0.0, 0.5), (0.0, 1.0), (0.02, 0.5))
    f(V, L, ω) = shimmy(V, L, ω, z)
    m = MDBM.solve!(MDBM.MDBMProblem(f, SHIMMYBOX); abstol=SHIMMYTOL, ncubetolerance=eps, set...)
    R = MDBM.reconstruct(m)
    lev = maximum.(MDBM.getcubelevel(m))
    println("shimmy curves, ζ = $z, acceptance tolerance $eps: n-cubes ", length(m.ncubes), ", evaluations ", length(m.fcache), ", branches ", length(MDBM.polylines(R)), ", error/tolerance ", worst(f, R, SHIMMYTOL),
        ", open ends inside the box ", count(p -> all(d -> first(last(SHIMMYBOX[d])) + 1e-6 < p[d] < last(last(SHIMMYBOX[d])) - 1e-6, 1:3), openpoints(R)))
    if z == 0
        line = [p for p in R.points if p[1] > 0.45]
        println("    points with V > 0.45: ", length(line), ", largest |L - 1 - Σ| ", maximum(p -> abs(p[2] - 2.8), line), ", largest |ω - 1/V| ", maximum(p -> abs(p[3] - 1 / p[1]), line))
    end
end
f4(V, L, ω, z) = shimmy(V, L, ω, z)
for tol in (2 .* SHIMMYTOL4, SHIMMYTOL4)
    m = MDBM.MDBMProblem(f4, SHIMMYBOX4)
    t = @elapsed MDBM.solve!(m; abstol=tol, set...)
    R = MDBM.reconstruct(m)
    println("shimmy surface, tolerance ", tol, ": n-cubes ", length(m.ncubes), ", evaluations ", length(m.fcache), @sprintf(", %.2f s", t), ", triangles ", length(R.simplices), ", error/tolerance ", worst(f4, R, tol),
        ", brute-force grid of the finest step ", prod(length(last(SHIMMYBOX4[d])) * 2.0^maximum(l -> l[d], [nc.level for nc in m.ncubes]) for d in 1:4))
end

for r2 in (3.5, 2.3), con in (false, true)
    f(x, y, θ) = closure(x, y, θ, r2)
    box = (:x => -2.5:1.0:5.5, :y => -4.5:1.0:4.5, MDBM.GridAxis(range(-π, π; length=9), :θ; periodic=true))
    m = MDBM.solve!(MDBM.MDBMProblem(f, box; (con ? (constraint=transmission,) : (;))...); abstol=1e-3, set...)
    R = MDBM.reconstruct(m)
    println("linkage, rocker $r2 m", con ? ", transmission angle ≥ 45°" : "", ": n-cubes ", length(m.ncubes), ", evaluations ", length(m.fcache), ", closed circuits/branches ", length(MDBM.polylines(R)),
        ", error/tolerance ", worst(f, R, (1e-3, 1e-3, 1e-3)))
end
