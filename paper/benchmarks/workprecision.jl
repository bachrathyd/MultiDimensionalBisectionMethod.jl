# Work-precision data: uniform refinement, adaptive refinement along the axes chosen for each n-cube (:auto, the
# method of the paper) and along every axis (:all). Errors of the points of the n-cubes and of the reconstruction.
# Counts are deterministic. Run:  julia --project=. -t auto paper/benchmarks/workprecision.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
include("problems.jl")

open(joinpath(@__DIR__, "results", "workprecision.csv"), "w") do io
    println(io, "case,mode,parameter,ncubes,evaluations,maxerror,p99error,points_above_tol,maxerror_reconstruction,maxindicator,openends")
    for c in PROBLEMS, mode in (:uniform, :all, :auto), par in (mode === :uniform ? c.steps : c.tols)
        m = MDBM.MDBMProblem(c.f, c.axes)
        mode === :uniform ? MDBM.solve!(m, par; verbosity=0, jumpcheck=0, warnings=false) : MDBM.solve!(m, 200; adaptive(par; directions=mode)...)
        e = sort!(distances(cubepoints(m), c.d))
        R = MDBM.reconstruct(m)
        η = filter(isfinite, MDBM.getcubeerror(m))
        inner(i) = all(j -> first(c.axes[j]) + 1e-9 < R.points[i][j] < last(c.axes[j]) - 1e-9, eachindex(c.axes))
        open = count(b -> all(inner, b), MDBM.boundaryfacets(R))
        row = @sprintf("%s,%s,%.4g,%d,%d,%.3e,%.3e,%d,%.3e,%.3e,%d", c.name, mode, par, length(m.ncubes), length(m.fcache), e[end], e[ceil(Int, 0.99end)],
            mode === :uniform ? 0 : count(>(par), e), maximum(distances(R.points, c.d)), isempty(η) ? NaN : maximum(η), open)
        println(io, row)
        println(row)
        flush(io)
    end
end
