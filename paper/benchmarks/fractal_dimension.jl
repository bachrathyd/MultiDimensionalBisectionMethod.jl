# Box-counting dimension of fractal boundaries from the number of bracketing n-cubes, and the
# accuracy of the step prediction (evaluations and time) on long runs.
#   Julia set of z -> z^2 - 1 ("basilica"): dimension 1.2683 (value used in Bachrathy & Stépán 2012, after Saupe 1987)
#   boundary of the Mandelbrot set: Hausdorff dimension 2 (Shishikura 1998)
# Order 0 (sign changes only), uniform refinement. The neighbour check runs after every step:
# without it the parts lost at a coarse level never come back and the count grows too slowly
# (variant "…_nocheck", for comparison).
# Run: julia --project=. -t 8 paper/benchmarks/fractal_dimension.jl [seconds per case]
import MultiDimensionalBisectionMethod as MDBM
using Printf
const MAXIT = 1000
function julia_basilica(x, y)
    z = complex(x, y)
    for _ in 1:MAXIT
        z = z * z - 1
        abs2(z) > 16 && break
    end
    return abs(z) - 2
end
function mandelbrot(x, y)
    c = complex(x, y); z = zero(c)
    for _ in 1:MAXIT
        z = z * z + c
        abs2(z) > 16 && break
    end
    return abs(z) - 2
end
budget = isempty(ARGS) ? 240.0 : parse(Float64, ARGS[1])
cases = [("julia_c=-1", julia_basilica, [-2.0:0.5:2.0, -2.0:0.5:2.0], 1.2683, :every),
    ("julia_c=-1_nocheck", julia_basilica, [-2.0:0.5:2.0, -2.0:0.5:2.0], 1.2683, :never),
    ("mandelbrot", mandelbrot, [-2.5:0.5:1.5, -2.0:0.5:2.0], 2.0, :every)]
open(joinpath(@__DIR__, "results", "fractal_dimension.csv"), "w") do io
    println(io, "case;step;h;ncubes;new_evaluations;seconds;D_local;D_fit_last6;pred_evaluations;pred_seconds;reference_dimension")
    for (name, f, axes, Dref, nb) in cases
        GC.gc()
        MDBM.solve!(MDBM.MDBMProblem(f, axes), 2; verbosity=0, interpolationorder=0, neighbourcheck=nb)   # compile
        m = MDBM.MDBMProblem(f, axes)
        MDBM.solve!(m, 1; verbosity=0, interpolationorder=0, neighbourcheck=nb)
        t0 = time(); k = 1
        logN = Float64[log2(length(m.ncubes))]
        while true
            p = MDBM.predictstep(m)
            (p !== nothing && time() - t0 + p.seconds > budget) && break
            (p !== nothing && p.ncubes > 5_500_000) && break                # memory: peak of about 1.7 kB per n-cube, temporary arrays included
            (k >= 30 || Sys.free_memory() < 2^30) && break
            MDBM.solve!(m, 1; verbosity=0, interpolationorder=0, neighbourcheck=nb)
            k += 1
            s = m.steps[end]
            push!(logN, log2(s.ncubes))
            Dloc = logN[end] - logN[end-1]
            n = min(6, length(logN) - 1)                                   # least-squares slope over the last n intervals
            xs = collect(0:n); ys = logN[end-n:end]
            Dfit = sum((xs .- sum(xs) / (n + 1)) .* (ys .- sum(ys) / (n + 1))) / sum((xs .- sum(xs) / (n + 1)) .^ 2)
            line = @sprintf("%s;%d;%.3e;%d;%d;%.3f;%.4f;%.4f;%d;%.3f;%.4f", name, k, 0.5 / 2.0^k, s.ncubes, s.new_f, s.seconds, Dloc, Dfit,
                p === nothing ? 0 : p.evaluations, p === nothing ? NaN : p.seconds, Dref)
            println(io, line); println(line); flush(io); flush(stdout)
        end
    end
end
