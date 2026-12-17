# Rows of the table of reconstructions: n-cubes, simplices, open ends, degree or Euler number.
# Run:  julia --project=. paper/benchmarks/recon_table.jl
import MultiDimensionalBisectionMethod as MDBM
include("problems.jl")
function row(label, f, axes, steps; kw...)
    m = MDBM.solve!(MDBM.MDBMProblem(f, axes), steps; verbosity=0, jumpcheck=0, kw...)
    R = MDBM.reconstruct(m)
    q = length(first(R.simplices))
    edges = Set(minmax(s[i], s[j]) for s in R.simplices for i in 1:q for j in i+1:q)
    degree = zeros(Int, length(R.points))
    foreach(s -> foreach(i -> degree[i] += 1, s), R.simplices)
    check = q == 2 ? "degree $(maximum(degree))" : "Euler $(count(>(0), degree) - length(edges) + length(R.simplices))"
    println(label, " & ", length(m.ncubes), " & ", length(R.simplices), " & ", length(MDBM.boundaryfacets(R)), " & ", check, " \\\\")
end
for (label, name, steps) in (("circle, 6 uniform steps", "circle", 6), ("sphere, 5 uniform steps", "sphere", 5), ("ring, 5 uniform steps", "ring", 5))
    P = problem(name)
    row(label, P.f, P.axes, steps; jumpcheck=0)
end
for (label, name, tol) in (("peak, 10^-4", "peak", 1e-4), ("needle, 3e-3", "needle", 3e-3), ("D-curves, 1e-3", "dcurves", 1e-3))
    P = problem(name)
    row(label, P.f, P.axes, 200; adaptive(tol)...)
end
row("cross, xy = 0, 4 uniform steps", (x, y) -> x * y, (-1.05:0.5:1.0, -1.05:0.5:1.0), 4)   # the cross lies inside the n-cubes
