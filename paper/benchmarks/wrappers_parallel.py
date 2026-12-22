# See wrappers.jl: a function of 2 ms in one and in six processes
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np, mdbm
def f(x, y, z):                                      # about 2 ms of work
    t = time.perf_counter()
    while time.perf_counter() - t < 2e-3: pass
    return x**2 + y**2 + z**2 - 1, z - 0.3*x
if __name__ == "__main__":
    ax = np.linspace(-1.5, 1.5, 7)
    mdbm.solve(mdbm.MDBMProblem(lambda x, y, z: (x, y - z), [ax]*3), 1, verbosity=0)
    t = time.perf_counter(); p = mdbm.solve(mdbm.MDBMProblem(f, [ax]*3), 3, verbosity=0); t1 = time.perf_counter() - t
    with ProcessPoolExecutor(6) as pool:
        list(pool.map(f, *[[0.0]*60]*3))
        t = time.perf_counter()
        q = mdbm.solve(mdbm.MDBMProblem(f, [ax]*3, map=lambda g, *x: pool.map(g, *x, chunksize=20)), 3, verbosity=0); t2 = time.perf_counter() - t
    print(p.evaluations, f"evaluations, one process {t1:.2f} s, 6 processes {t2:.2f} s, equal: {np.array_equal(mdbm.getinterpolatedsolution(p), mdbm.getinterpolatedsolution(q))}")
