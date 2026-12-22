# Language against method: LEVEL in MATLAB and translated to Julia (level_port.jl); the three generations of MDBM (MATLAB,
# MDBM.jl v0.2.2, the present package) with the same uniform steps and the connection of the points. One thread, idle computer.
# Run in an environment with both packages (see legacy.jl):
#   julia --project=<env> -t 1 paper/benchmarks/level_language.jl > paper/benchmarks/results/level_language.csv
import MultiDimensionalBisectionMethod as New
import MDBM as Legacy
using Printf, DelimitedFiles
include("level_port.jl")
include("problems.jl")
test1(x, y) = (sin(π * x) - 1) / 2 + (x + 1) / √2 - y
peaks3(x, y) = 3 * (1 - x)^2 * exp(-x^2 - (y + 1)^2) - 10 * (x / 5 - x^3 - y^5) * exp(-x^2 - y^2) - exp(-(x + 1)^2 - y^2) / 3 - 3
circ(x, y) = hypot(x - cx, y - cy) - 1
peak30(x, y) = bump(cosd(30) * x + sind(30) * y, -sind(30) * x + cosd(30) * y)
cases = (("test1", test1, 0.0, 2.0), ("test2", peaks3, -3.0, 3.0), ("circle", circ, -2.0, 2.0), ("peak", bump, -2.0, 2.0), ("peak30", peak30, -2.0, 2.0))
function best(run)
    run()
    k = clamp(ceil(Int, 0.25 / @elapsed(run())), 4, 200)
    GC.gc()
    return minimum(_ -> @elapsed(run()), 1:k)
end
legacy(f, t, k) = (p = Legacy.solve!(Legacy.MDBM_Problem(f, [t, t]), k; verbosity=0); Legacy.connect(p); p)
new(f, t, k) = (p = New.solve!(New.MDBMProblem(f, (t, t)), k; verbosity=0, warnings=false, jumpcheck=0); New.reconstruct(p); p)
M = readdlm(joinpath(@__DIR__, "results", "level_time_matlab.csv"), ','; skipstart=1)
JL = readdlm(joinpath(@__DIR__, "results", "level_time.csv"), ','; comments=true, skipstart=1)
println("case,tolerance_or_steps,program,evaluations,seconds,us_per_evaluation")
rows = Tuple{String,String,Float64,Int,Float64}[]
function add(name, s, program, n, t)
    push!(rows, (program, name, s, n, t))
    @printf("%s,%g,%s,%d,%.6f,%.3f\n", name, s, program, n, t, 1e6t / n)
end
for (name, f, a, b) in cases
    for i in axes(M, 1)
        M[i, 1] == "LEVEL" && M[i, 2] == name || continue
        tol = M[i, 3]
        n = LevelPort.level(f, (a, b, a, b), tol)[2]
        n == M[i, 4] || @warn "not the evaluations of the MATLAB code" name tol n M[i, 4]
        add(name, tol, "LEVEL MATLAB", M[i, 4], M[i, 5])
        add(name, tol, "LEVEL Julia", n, best(() -> LevelPort.level(f, (a, b, a, b), tol)))
        q = only(r for r in eachrow(JL) if r[1] == name && r[2] == tol)
        add(name, tol, "MDBM at equal error", q[8], q[9])
    end
    t = range(a, b; length=11)
    for k in (3, 5, 7)
        q = only(r for r in eachrow(M) if r[1] == "MDBM MATLAB" && r[2] == name && r[3] == k)
        add(name, k, "MDBM MATLAB", q[4], q[5])
        add(name, k, "MDBM.jl v0.2.2", length(legacy(f, t, k).fc.fvalarg), best(() -> legacy(f, t, k)))
        add(name, k, "v1.3.3", length(new(f, t, k).fcache), best(() -> new(f, t, k)))
    end
end
med(v) = (s = sort(v); (s[(end+1)÷2] + s[end÷2+1]) / 2)
show3(v) = @sprintf("%.3g to %.3g, median %.3g", extrema(v)..., med(v))
per(p) = [1e6 * r[5] / r[4] for r in rows if r[1] == p]
sec(p) = [r[5] for r in rows if r[1] == p]
for p in ("LEVEL MATLAB", "LEVEL Julia", "MDBM at equal error", "MDBM MATLAB", "MDBM.jl v0.2.2", "v1.3.3")
    println("# us per evaluation, ", p, ": ", show3(per(p)))
end
for (p, q) in (("LEVEL MATLAB", "LEVEL Julia"), ("LEVEL Julia", "MDBM at equal error"), ("LEVEL MATLAB", "MDBM at equal error"),
    ("MDBM MATLAB", "MDBM.jl v0.2.2"), ("MDBM.jl v0.2.2", "v1.3.3"), ("MDBM MATLAB", "v1.3.3"))
    println("# time of ", p, " / time of ", q, ": ", show3(sec(p) ./ sec(q)))
end
for s in (1.0, 1e-3)          # the slope test of LEVEL depends on the unit of the function
    println("# evaluations of LEVEL for ", s, " times the function of the circle, tolerance 1e-4: ", LevelPort.level((x, y) -> s * circ(x, y), (-2, 2, -2, 2), 1e-4)[2])
end
