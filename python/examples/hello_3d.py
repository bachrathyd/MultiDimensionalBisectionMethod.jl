"""Hello world: 3 parameters, 2 equations. The solution is a curve: a sphere cut by the saddle z = x*y."""
import numpy as np
import mdbm


def f(x, y, z):
    return x**2 + y**2 + z**2 - 1, z - x * y        # both must be zero


ticks = np.linspace(-1.5, 1.5, 7)                    # coarse initial grid
problem = mdbm.MDBMProblem(f, {"x": ticks, "y": ticks, "z": ticks})
mdbm.solve(problem, 4)                               # halve every bracketing cube four times

x, y, z = mdbm.getinterpolatedsolution(problem)      # one point per cube
print(f"{x.size} points, largest residual {abs(np.array(f(x, y, z))).max():.1e}")

curve = mdbm.reconstruct(problem)                    # the points joined to segments
print(f"{len(mdbm.polylines(curve))} closed curve, {curve.simplices.shape[0]} segments")

if __name__ == "__main__":
    import matplotlib.pyplot as plt
    mdbm.mdbmplot(curve)
    plt.show()
