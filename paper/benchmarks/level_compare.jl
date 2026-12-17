# MDBM against the MATLAB code LEVEL of Breda, Maset and Vermiglio (2009), https://cdlab.uniud.it/software :
# the same function, box, first grid (10 x 10 squares) and tolerance; error = largest distance of the drawn segments from the curve.
# First, in MATLAB:  run_level('<folder of level.m>', '<output folder>')     (run_level.m next to this file)
# Then:              julia --project=. paper/benchmarks/level_compare.jl <output folder>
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
largest(S, d) = maximum(s -> maximum(t -> d(((1 - t) .* s[1] .+ t .* s[2])...), 0:0.25:1), S)
len(S) = sum(s -> hypot((s[1] .- s[2])...), S)
segs(m) = (R = MDBM.reconstruct(m); [(R.points[a], R.points[b]) for (a, b) in R.simplices])
function mdbm(f, d, t, tol, mode)
    m = MDBM.solve!(MDBM.MDBMProblem(f, (t, t)), 200; verbosity=0, warnings=false, jumpcheck=0, refinementratio=0.5, selection=:count, abstol=tol, directions=mode)
    S = segs(m)
    return length(m.fcache), largest(S, d), len(S)
end
dir = ARGS[1]
summary = readdlm(joinpath(dir, "summary.csv"), ','; skipstart=1)
println("case,tolerance,level_calls,level_distinct_points,level_error,level_length,auto_evaluations,auto_error,auto_length,all_evaluations,all_error,auto_evaluations_at_level_error,all_evaluations_at_level_error")
for (name, f, d, t) in cases
    sweep = Dict(mode => [mdbm(f, d, t, a, mode) for a in 10.0 .^ (0:-0.125:-8.5)] for mode in (:auto, :all))
    # fewest evaluations of a run whose error is not larger than that of LEVEL (no interpolation)
    atequal(mode, e) = minimum((q[1] for q in sweep[mode] if q[2] <= e); init=typemax(Int))
    for i in axes(summary, 1)
        summary[i, 1] == name || continue
        tol = Float64(summary[i, 2])
        Q = readdlm(joinpath(dir, @sprintf("%s_%s.csv", name, tol == 1e-5 ? "1e-05" : string(tol == 1e-4 ? "0.0001" : tol))), ',')
        SL = [((Q[k, 1], Q[k, 2]), (Q[k, 3], Q[k, 4])) for k in axes(Q, 1)]
        e = largest(SL, d)
        a, b = mdbm(f, d, t, tol, :auto), mdbm(f, d, t, tol, :all)
        @printf("%s,%g,%d,%d,%.2e,%.5f,%d,%.2e,%.5f,%d,%.2e,%d,%d\n", name, tol, summary[i, 4], summary[i, 5], e, len(SL), a..., b[1], b[2], atequal(:auto, e), atequal(:all, e))
    end
end
