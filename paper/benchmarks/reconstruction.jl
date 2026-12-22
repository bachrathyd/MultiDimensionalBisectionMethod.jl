# In-cube reconstruction: counts, gaps (boundary facets), Euler number, time vs neighbour-graph connection.
# Run: julia --project=. -t 1 paper/benchmarks/reconstruction.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf
nsphere(x...) = norm(x) - 1.0
function stats(name, m; closed=true)
    R = MDBM.reconstruct(m)
    t = minimum(_ -> (GC.gc(); @elapsed MDBM.reconstruct(m)), 1:7)      # smallest of several runs
    MDBM.triangulation(MDBM.connect(m))
    tc = minimum(_ -> (GC.gc(); @elapsed MDBM.triangulation(MDBM.connect(m))), 1:7)
    bf = MDBM.boundaryfacets(R)
    used = unique(reduce(vcat, [collect(s) for s in R.simplices]; init=Int[]))
    D1 = length(first(R.simplices))
    chi = ""
    if D1 == 3
        E = Set{NTuple{2,Int}}()
        for s in R.simplices, (a, b) in ((1, 2), (1, 3), (2, 3))
            push!(E, minmax(s[a], s[b]))
        end
        chi = "  Euler=" * string(length(used) - length(E) + length(R.simplices))
    end
    @printf("%-28s cubes=%6d points=%6d(used %6d) simplices=%7d boundary=%5d%s  t_rec=%.4fs t_connect+tri=%.4fs\n",
        name, length(m.ncubes), length(R.points), length(used), length(R.simplices), length(bf), chi, t, tc)
    return R
end
ax2 = [-2.0:1.0:2.0, -2.0:1.0:2.0]; ax3 = [-2.0:1.0:2.0 for _ in 1:3]
R = stats("circle uniform 6", MDBM.solve!(MDBM.MDBMProblem(nsphere, ax2), 6; verbosity=0, jumpcheck=0))
println("   max |r-1| over points: ", maximum(p -> abs(hypot(p...) - 1), R.points))
stats("sphere uniform 3", MDBM.solve!(MDBM.MDBMProblem(nsphere, ax3), 3; verbosity=0, jumpcheck=0))
stats("sphere uniform 5", MDBM.solve!(MDBM.MDBMProblem(nsphere, ax3), 5; verbosity=0, jumpcheck=0))
stats("curve 3D codim2", MDBM.solve!(MDBM.MDBMProblem((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x), ax3), 5; verbosity=0, jumpcheck=0))
bump(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
mb = MDBM.solve!(MDBM.MDBMProblem(bump, [-2.0:0.5:2.0, -2.0:0.5:2.0]), 80; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=1e-4, selection=:count)
R = stats("bump adaptive 1e-4", mb)
println("   max |f| over points: ", maximum(p -> abs(bump(p...)), R.points), "   boundary: ", [R.points[b[1]] for b in MDBM.boundaryfacets(R)][1:min(end, 6)])
needle(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0
axn = [-2.0:0.5:2.0 for _ in 1:3]
stats("needle uniform 4", MDBM.solve!(MDBM.MDBMProblem(needle, axn), 4; verbosity=0, jumpcheck=0))
for bal in (1, 0)
    mn = MDBM.solve!(MDBM.MDBMProblem(needle, axn), 80; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=3e-3, selection=:count, maxleveldiff=bal)
    stats("needle adaptive bal=$bal", mn)
end
stats("branch x*y", MDBM.solve!(MDBM.MDBMProblem((x, y) -> x * y, [-1.05:0.5:1.0, -1.05:0.5:1.0]), 4; verbosity=0, jumpcheck=0))
md = MDBM.solve!(MDBM.MDBMProblem(nothing, ax2; constraint=(x, y) -> 1 - x^2 - y^2), 40; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=1e-3)
R = stats("disc constraint-only", md)
area = sum(s -> abs(det([R.points[s[2]][1]-R.points[s[1]][1] R.points[s[3]][1]-R.points[s[1]][1]; R.points[s[2]][2]-R.points[s[1]][2] R.points[s[3]][2]-R.points[s[1]][2]])) / 2, R.simplices)
println("   area = ", area, "  (pi = ", pi, ")")
