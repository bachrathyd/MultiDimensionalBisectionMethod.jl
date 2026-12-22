# mdbm: the Multi-Dimensional Bisection Method for Python

Python interface of the Julia package
[MultiDimensionalBisectionMethod.jl](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl). It finds the whole solution
set of `f(x) = 0` with `c(x) >= 0` in a box of the parameters: points, curves, surfaces and regions.

```
pip install "mdbm[plot] @ git+https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl#subdirectory=python"
```

Python 3.10 or newer is needed. Julia is not needed in advance: [juliacall](https://juliapy.github.io/PythonCall.jl/stable/juliacall/)
finds or downloads it at the first use, which takes a few minutes once.

```python
import numpy as np, mdbm

ticks = np.linspace(-1.5, 1.5, 7)
problem = mdbm.MDBMProblem(lambda x, y, z: (x**2 + y**2 + z**2 - 1, z - x*y), {"x": ticks, "y": ticks, "z": ticks})
mdbm.solve(problem, 4)                                # or mdbm.solve(problem, abstol=1e-3)
x, y, z = mdbm.getinterpolatedsolution(problem)
mdbm.mdbmplot(mdbm.reconstruct(problem))
```

The functions and keywords have the names of the Julia package, without `!`. Differences, speed and the evaluation in several
processes: [Python and MATLAB](https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl/dev/languages/) in the documentation.
Examples: [examples](examples). Tests: `python -m pytest tests`.
