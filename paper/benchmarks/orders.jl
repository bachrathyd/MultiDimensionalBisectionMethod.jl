# Order of the evaluations of the uniform refinement: slope log2(N_r / N_(r-1)) against n - m. The unit sphere cut by planes.
# Run:  julia --project=. -t auto paper/benchmarks/orders.jl
import MultiDimensionalBisectionMethod as MDBM
r2(x...) = sqrt(sum(abs2, x)) - 1
cases = (
 ("circle n2 m1", (x, y) -> r2(x, y), 2, 9), ("root n2 m2", (x, y) -> (r2(x, y), y - 0.3x), 2, 12),
 ("sphere n3 m1", r2, 3, 6), ("ring n3 m2", (x, y, z) -> (r2(x, y, z), z - 0.3x), 3, 9), ("root n3 m3", (x, y, z) -> (r2(x, y, z), z - 0.3x, y - 0.2x), 3, 12),
 ("n4 m1", r2, 4, 3), ("n4 m2", (x, y, z, w) -> (r2(x, y, z, w), z - 0.3x), 4, 5), ("n4 m3", (x, y, z, w) -> (r2(x, y, z, w), z - 0.3x, w - 0.2y), 4, 8))
rows = fill("", length(cases))
Threads.@threads :dynamic for i in eachindex(cases)
    name, f, n, steps = cases[i]
    m = MDBM.MDBMProblem(f, ntuple(_ -> -2.0:1.0:2.0, n))
    N = Int[]
    for r in 0:steps
        MDBM.solve!(m, r == 0 ? 0 : 1; verbosity=0, jumpcheck=0, warnings=false); push!(N, length(m.fcache))
    end
    rows[i] = string(rpad(name, 14), " N = ", N, "  slopes ", round.(log2.(N[2:end] ./ N[1:end-1]); digits=2), "  increments ", diff(N))
end
foreach(println, rows)
