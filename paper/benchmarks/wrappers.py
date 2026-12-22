# See wrappers.jl. Columns: task, n-cubes, evaluations, calls of the function, ms
import sys, time
t0 = time.perf_counter()
import numpy as np, mdbm
AX = np.linspace(-1.5, 1.5, 7)
f = lambda x, y, z: (x**2 + y**2 + z**2 - 1, z - 0.3*x)
g = lambda x, y, z: x**2 + y**2 + z**2 - 1
P = lambda F, v: mdbm.MDBMProblem(F, {"x": AX, "y": AX, "z": AX}, vectorized=v)
t1 = time.perf_counter()
mdbm.solve(P(f, True), 1, verbosity=0)
t2 = time.perf_counter()
print(f"import {t1-t0:.2f} s; Julia start and first solve {t2-t1:.2f} s", file=sys.stderr)
def best(h, n=5):
    h(); m = 1e9
    for _ in range(n):
        t = time.perf_counter(); h(); m = min(m, time.perf_counter() - t)
    return 1e3*m
for v in (True, False):
    for name, F, n, kw in (("curve uniform 3", f, 3, {"jumpcheck": 0}), ("curve uniform 6", f, 6, {"jumpcheck": 0}), ("curve uniform 9", f, 9, {"jumpcheck": 0}), ("curve abstol 1e-3", f, None, {"abstol": 1e-3}),
                           ("curve abstol 1e-5", f, None, {"abstol": 1e-5}), ("surface uniform 4", g, 4, {"jumpcheck": 0})):
        calls = [0]
        def G(*x, F=F):
            calls[0] += 1; return F(*x)
        q = mdbm.solve(P(G, v), n, verbosity=0, **kw)
        c = calls[0]
        print("solve " + name + (" vectorized" if v else " pointwise"), q.ncubes, q.evaluations, c, round(best(lambda: mdbm.solve(P(F, v), n, verbosity=0, **kw)), 2), sep=",")
        if v: print("reconstruct " + name, q.ncubes, q.evaluations, "", round(best(lambda: mdbm.reconstruct(q)), 2), sep=",")
