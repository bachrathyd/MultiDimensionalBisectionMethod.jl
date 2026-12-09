# Batched evaluation: all new points of a stage in one call (GPU kernel, cluster job, BLAS).
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = x^2 + y^2 - 2.0^2

calls = Ref(0)
function f_batch(points)                 # points: Vector of tuples (x, y), sorted, without duplicates
    calls[] += 1
    return [f(p...) for p in points]     # replace by one call of your batched code
end

# `f` is still given: it fixes the number of equations. Give Nf to avoid even that one call.
problem = MDBM.MDBM_Problem(f, (:x => -3:3, :y => -3:3); vectorized=f_batch, Nf=1)
MDBM.solve!(problem, 6; verbosity=0)
println(length(problem.fcache), " evaluations in ", calls[], " calls")

# Without `vectorized` the points of a stage are evaluated by a threaded loop (start Julia with
# several threads); f must then be thread-safe: no shared work arrays inside f.
