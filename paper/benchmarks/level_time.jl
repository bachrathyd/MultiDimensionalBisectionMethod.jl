# Run time of MDBM (solution and reconstruction) and of LEVEL on the runs of level_compare.jl.
# First level_time.m in MATLAB, then on an idle computer, one thread:
#     julia --project=. -t 1 paper/benchmarks/level_time.jl <output file of level_time.m>
import MultiDimensionalBisectionMethod as MDBM
using Printf, DelimitedFiles
include("problems.jl")
test1(x, y) = (sin(π * x) - 1) / 2 + (x + 1) / √2 - y
dtest1(x, y) = abs(test1(x, y)) / hypot(π / 2 * cos(π * x) + 1 / √2, 1)
peaks3(x, y) = 3 * (1 - x)^2 * exp(-x^2 - (y + 1)^2) - 10 * (x / 5 - x^3 - y^5) * exp(-x^2 - y^2) - exp(-(x + 1)^2 - y^2) / 3 - 3
dpeaks3(x, y; h=1e-5) = abs(peaks3(x, y)) / hypot(peaks3(x + h, y) - peaks3(x - h, y), peaks3(x, y + h) - peaks3(x, y - h)) * 2h
circ(x, y) = hypot(x - cx, y - cy) - 1
cases = (("test1", test1, dtest1, range(0, 2; length=11)), ("test2", peaks3, dpeaks3, range(-3, 3; length=11)),
    ("circle", circ, (x, y) -> abs(circ(x, y)), range(-2, 2; length=11)), ("peak", bump, dbump, range(-2, 2; length=11)),
    ("peak30", turned(bump, 30), turned(dbump, 30), range(-2, 2; length=11)))
largest(R, d) = maximum(s -> maximum(t -> d(((1 - t) .* R.points[s[1]] .+ t .* R.points[s[2]])...), 0:0.25:1), R.simplices)
solved(f, t, tol) = MDBM.solve!(MDBM.MDBMProblem(f, (t, t)), 200; verbosity=0, warnings=false, jumpcheck=0, refinementratio=0.5, selection=:count, abstol=tol, directions=:auto)
function seconds(f, t, tol)
    run() = MDBM.reconstruct(solved(f, t, tol))
    run()
    k = clamp(ceil(Int, 0.3 / @elapsed(run())), 5, 200)
    GC.gc()
    return minimum(_ -> @elapsed(run()), 1:k)
end
errors = readdlm(joinpath(@__DIR__, "results", "level.csv"), ','; skipstart=1)
M = readdlm(ARGS[1], ','; skipstart=1)
println("case,tolerance,level_evaluations,level_seconds,level_seconds_with_drawing,mdbm_evaluations,mdbm_seconds,mdbm_evaluations_at_level_error,mdbm_seconds_at_level_error")
for (name, f, d, t) in cases
    sweep = [(m = solved(f, t, a); (length(m.fcache), largest(MDBM.reconstruct(m), d), a)) for a in 10.0 .^ (0:-0.125:-8.5)]
    for i in axes(M, 1)
        M[i, 1] == "LEVEL" && M[i, 2] == name || continue
        row = only(r for r in eachrow(errors) if r[1] == name && r[2] == M[i, 3])
        n, _, tol = argmin(first, [q for q in sweep if q[2] <= row[5] * 1.005])        # the error is printed with three digits
        n == row[12] || @warn "not the run of level.csv" name M[i, 3] n row[12]
        @printf("%s,%g,%d,%.6f,%.6f,%d,%.6f,%d,%.6f\n", name, M[i, 3], M[i, 4], M[i, 5], M[i, 6], length(solved(f, t, M[i, 3]).fcache), seconds(f, t, M[i, 3]), n, seconds(f, t, tol))
    end
end
for q in ("LEVEL", "MDBM MATLAB")          # bookkeeping per evaluation of the largest runs: time without that of the function
    r = [1e6 * (M[i, 5] / M[i, 4]) - M[i, 7] / 1e3 for i in axes(M, 1) if M[i, 1] == q && M[i, 4] > 9000]
    println("# ", q, ": bookkeeping ", join(round.(extrema(r); digits=1), " to "), " us per evaluation in the runs with more than 9000")
end
