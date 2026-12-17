# Predictive refinement: evaluate only the children that the parent's linear model predicts to
# bracket the solution. Evaluations saved and n-cubes lost, against the standard refinement.
# Run: julia --project=. -t 1 paper/benchmarks/predictive.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf
nsphere(x...) = norm(x) - 1.0
bump(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
needle(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0
curve3(x, y, z) = (norm((x, y, z)) - 1.0, z - 0.3x + 0.013)
surf4(x, y, z, w) = norm((x, y, z, w)) - 1.0
curve4(x, y, z, w) = (norm((x, y, z, w)) - 1.0, w - 0.3x + 0.013, z + 0.2y - 0.021)
tentacle(x, y) = (abs(x)^(1 / 3) + abs(y)^(1 / 3))^3 - 1.0
ax(n, s=1.0) = [-2.0:s:2.0 for _ in 1:n]
cases = [("circle 2D, 8 steps", nsphere, ax(2), 8, (;)),
    ("peak curve, adaptive 1e-4", bump, ax(2, 0.5), 80, (refinementratio=0.5, abstol=1e-4, selection=:count)),
    ("tentacle |x|^(1/3)+|y|^(1/3)=1, 7 steps", tentacle, [-1.1:1.1:1.1, -1.1:1.1:1.1], 7, (;)),
    ("sphere 3D, 5 steps", nsphere, ax(3), 5, (;)),
    ("needle 3D, adaptive 3e-3", needle, ax(3, 0.5), 80, (refinementratio=0.5, abstol=3e-3, selection=:count)),
    ("curve in 3D (2 eq.), 6 steps", curve3, ax(3), 6, (;)),
    ("surface in 4D (1 eq.), 3 steps", surf4, ax(4), 3, (;)),
    ("curve in 4D (3 eq.), 5 steps", curve4, ax(4), 5, (;))]
open(joinpath(@__DIR__, "results", "predictive.csv"), "w") do io
    println(io, "case,variant,neighbourcheck,ncubes,evaluations,saving_percent,cubes_missing,cubes_extra")
    for (name, f, axes, steps, kw) in cases
        ref = MDBM.solve!(MDBM.MDBMProblem(f, axes), steps; verbosity=0, jumpcheck=0, kw...)
        refset = Set(ref.ncubes)
        pieces(m) = (R = MDBM.reconstruct(m); Set(Set(round.(collect(R.points[i]); digits=9) .+ 0.0 for i in s) for s in R.simplices))
        refpieces = pieces(ref)
        println(io, @sprintf("%s,standard,end,%d,%d,0.0,0,0", name, length(ref.ncubes), length(ref.fcache)))
        @printf("%-42s standard            cubes=%6d evals=%7d\n", name, length(ref.ncubes), length(ref.fcache))
        for tol in (1.0, 0.5, 0.25), nb in (:end, :every)
            m = MDBM.solve!(MDBM.MDBMProblem(f, axes), steps; verbosity=0, jumpcheck=0, predictive=true, predictivetolerance=tol, neighbourcheck=nb, kw...)
            s = Set(m.ncubes)
            miss = length(setdiff(refset, s)); extra = length(setdiff(s, refset))
            sav = 100 * (1 - length(m.fcache) / length(ref.fcache))
            println(io, @sprintf("%s,predictive tol=%.2f,%s,%d,%d,%.1f,%d,%d", name, tol, nb, length(m.ncubes), length(m.fcache), sav, miss, extra))
            @printf("%-42s tol=%.2f nb=%-6s cubes=%6d evals=%7d saving=%5.1f%% missing=%d extra=%d, pieces of the reconstruction missing=%d extra=%d\n", name, tol, nb, length(m.ncubes), length(m.fcache), sav, miss, extra, length(setdiff(refpieces, pieces(m))), length(setdiff(pieces(m), refpieces)))
        end
    end
end
