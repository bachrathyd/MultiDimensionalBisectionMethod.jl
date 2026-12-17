# Run time, memory and accuracy of the number types, sphere with 5 uniform steps. Fresh session per type:
#   for t in Float64 Float32 BigFloat; do julia --project=. -t 1 paper/benchmarks/numbertypes.jl $t; done
import MultiDimensionalBisectionMethod as MDBM
using Printf
T = getfield(Base, Symbol(ARGS[1]))
f(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1
ax() = ntuple(_ -> T(-2):T(1):T(2), 3)
run(n) = MDBM.solve!(MDBM.MDBMProblem(f, ax(); valuetype=T), n; verbosity=0, warnings=false, jumpcheck=0)
first = @elapsed run(2)
m = run(5)
t = minimum(@elapsed(run(5)) for _ in 1:5)
b = @allocated run(5)
P = MDBM.getinterpolatedsolution(m)
e = maximum(i -> abs(sqrt(sum(c -> Float64(c[i])^2, P)) - 1), eachindex(P[1]))
@printf("%s: first call %.2f s, %d evaluations, %.2f us per evaluation, stored problem %.1f MB, allocated %.1f MB, largest point error %.2e\n", T, first, length(m.fcache), 1e6t / length(m.fcache), Base.summarysize(m) / 1e6, b / 1e6, e)
