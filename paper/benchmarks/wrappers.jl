# Overhead of the Python and MATLAB interfaces: the same problem in Julia (this file), wrappers.py and wrappers.m; results/wrappers.csv.
# Functions of a few operations, box [-1.5, 1.5]^3, first grid 6 x 6 x 6 cells; smallest time of several runs, one thread.
# julia --project=<environment with the package> -t 1 wrappers.jl      columns: task, n-cubes, evaluations, stages, ms
import MultiDimensionalBisectionMethod as MDBM
const AX = -1.5:0.5:1.5
f(x, y, z) = (x^2 + y^2 + z^2 - 1, z - 0.3x)
g(x, y, z) = x^2 + y^2 + z^2 - 1
best(h, n=7) = (h(); minimum(_ -> (@elapsed h()), 1:n))
row(name, h, q) = println(join((name, length(q.ncubes), length(q.fcache), length(q.log), round(1e3best(h); digits=2)), ","))
make(F) = MDBM.MDBMProblem(F, (AX, AX, AX))
for (name, F, kw) in (("curve uniform 3", f, (; n=3)), ("curve uniform 6", f, (; n=6)), ("curve uniform 9", f, (; n=9)), ("curve abstol 1e-3", f, (; abstol=1e-3)),
        ("curve abstol 1e-5", f, (; abstol=1e-5)), ("surface uniform 4", g, (; n=4)))
    s!(p) = haskey(kw, :n) ? MDBM.solve!(p, kw.n; verbosity=0, jumpcheck=0) : MDBM.solve!(p; kw..., verbosity=0)
    q = s!(make(F))
    row("solve " * name, () -> s!(make(F)), q)
    row("reconstruct " * name, () -> MDBM.reconstruct(q), q)
end
