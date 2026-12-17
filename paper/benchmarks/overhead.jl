# Run time of the bookkeeping per function evaluation, for functions that cost a few nanoseconds.
# Run on an idle computer:  julia --project=. -t 1 paper/benchmarks/overhead.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
include("problems.jl")

open(joinpath(@__DIR__, "results", "overhead.csv"), "w") do io
    println(io, "case,mode,parameter,ncubes,evaluations,seconds,us_per_evaluation")
    for (name, tol, steps) in (("peak", 1e-5, 8), ("chirp", 1e-5, 8), ("ellipse30", 1e-5, 8), ("dcurves", 1e-4, 4), ("needle", 1e-3, 4), ("sphere", 1e-3, 5)), mode in (:auto, :all, :uniform)
        c = problem(name)
        run() = (m = MDBM.MDBMProblem(c.f, c.axes); mode === :uniform ? MDBM.solve!(m, steps; verbosity=0, jumpcheck=0, warnings=false) : MDBM.solve!(m, 200; adaptive(tol; directions=mode)...))
        run()
        t = minimum(1:7) do _
            GC.gc()
            @elapsed run()
        end
        m = run()
        n = length(m.fcache)
        row = @sprintf("%s,%s,%g,%d,%d,%.5f,%.2f", name, mode, mode === :uniform ? steps : tol, length(m.ncubes), n, t, 1e6t / n)
        println(io, row)
        println(row)
    end
end
