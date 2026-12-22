"""3 parameters, 2 equations, with an error tolerance: a circle with a sharp peak in z.

Only the cubes whose estimated error is above the tolerance are halved, each along the axes that need it.
"""
import numpy as np
import mdbm


def f(x, y, z):                                      # vectorized: x, y, z are arrays with all new points of a step
    return x**2 + y**2 - 1, z - np.exp(-((x - 0.6)**2 + (y - 0.8)**2) / 0.02)


ticks = np.linspace(-1.5, 1.5, 7)
problem = mdbm.MDBMProblem(f, {"x": ticks, "y": ticks, "z": ticks}, vectorized=True)
mdbm.solve(problem, abstol=1e-3)                     # until the estimated error is below 1e-3 everywhere

lower, upper = mdbm.getcubes(problem)
edge = upper - lower                                 # one row per parameter; z is hardly halved: f is linear in z
print(f"{problem.ncubes} cubes, edges along x from {edge[0].min():.4f} to {edge[0].max():.4f}, along z from {edge[2].min():.4f}, "
      f"{problem.evaluations} evaluations, largest estimated error {mdbm.getcubeerror(problem).max():.1e}")

if __name__ == "__main__":
    import matplotlib.pyplot as plt
    curve = mdbm.reconstruct(problem)
    ax = mdbm.mdbmplot(curve)
    ax.plot(*mdbm.getinterpolatedsolution(problem), "k.", markersize=3)      # dense only at the peak
    plt.show()
