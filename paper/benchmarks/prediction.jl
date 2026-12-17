# Prediction of the next refinement step: running box-counting dimension (predictstep) against
# the topological rule 2^(N - Nf). Uniform refinement, no neighbour check.
# Run: julia --project=. -t 1 paper/benchmarks/prediction.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf
nsphere(x...) = norm(x) - 1.0
function mandelbrot(x, y)
    c = complex(x, y); z = zero(c)
    for _ in 1:400
        z = z * z + c
        abs2(z) > 16 && break
    end
    return abs(z) - 2
end
cases = [("circle", nsphere, [-2.0:1.0:2.0, -2.0:1.0:2.0], 11, (;)),
    ("sphere", nsphere, [-2.0:1.0:2.0 for _ in 1:3], 6, (;)),
    ("mandelbrot", mandelbrot, [-2.0:0.5:1.0, -1.5:0.5:1.5], 9, (interpolationorder=0,))]
open(joinpath(@__DIR__, "results", "prediction.csv"), "w") do io
    println(io, "case,step,ncubes,new_evaluations,seconds,dimension,pred_ncubes,pred_evaluations,pred_seconds,topo_ncubes,topo_evaluations,topo_seconds")
    for (name, f, axes, nstep, kw) in cases
        MDBM.solve!(MDBM.MDBMProblem(f, axes), 2; verbosity=0, jumpcheck=0, kw...)              # compile
        m = MDBM.MDBMProblem(f, axes)
        MDBM.solve!(m, 1; verbosity=0, jumpcheck=0, neighbourcheck=:never, kw...)
        N = length(axes)
        for k in 2:nstep
            p = MDBM.predictstep(m)
            last = m.steps[end]
            topo = 2.0^(N - 1)
            MDBM.solve!(m, 1; verbosity=0, jumpcheck=0, neighbourcheck=:never, kw...)
            s = m.steps[end]
            line = @sprintf("%s,%d,%d,%d,%.5f,%.3f,%d,%d,%.5f,%d,%d,%.5f", name, k, s.ncubes, s.new_f, s.seconds,
                p === nothing ? NaN : p.dimension, p === nothing ? 0 : p.ncubes, p === nothing ? 0 : p.evaluations, p === nothing ? NaN : p.seconds,
                round(Int, last.ncubes * topo), round(Int, last.new_f * topo), last.seconds * topo)
            println(io, line); println(line)
        end
    end
end
