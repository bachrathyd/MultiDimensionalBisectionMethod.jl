# Run time of the adaptive refinement with the chosen axes and of uniform refinement at (nearly) equal error of the
# reconstruction (errors: results/directional.csv), for the D-curves of the delayed oscillator, whose function costs a few nanoseconds.
# Run on an idle computer:  julia --project=. -t 1 paper/benchmarks/equalerror.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
include("problems.jl")

open(joinpath(@__DIR__, "results", "equalerror.csv"), "w") do io
    println(io, "case,mode,parameter,ncubes,evaluations,seconds,us_per_evaluation")
    c = problem("dcurves")
    for (mode, par) in ((:auto, 10.0^-3.5), (:uniform, 5), (:auto, 1e-4), (:uniform, 6))
        run() = (m = MDBM.MDBMProblem(c.f, c.axes); mode === :uniform ? MDBM.solve!(m, par; verbosity=0, jumpcheck=0, warnings=false) : MDBM.solve!(m, 200; adaptive(par; directions=mode)...))
        run()
        t = minimum(1:15) do _
            GC.gc()
            @elapsed run()
        end
        m = run()
        row = @sprintf("dcurves,%s,%g,%d,%d,%.5f,%.2f", mode, par, length(m.ncubes), length(m.fcache), t, 1e6t / length(m.fcache))
        println(io, row)
        println(row)
    end
end
