# Python and MATLAB

The package can be used from Python and from MATLAB. Both interfaces are thin: the method runs in Julia, your functions stay
in your language, and all new points of a refinement step are handed over in one call. The functions and keywords have the names of this
package without `!` (`solve!` is `solve`), so the other pages of this documentation apply as well.

| | Python | MATLAB | MATLAB without Julia |
|---|---|---|---|
| problem | `mdbm.MDBMProblem` | `mdbm.MDBMProblem` | `mdbm.NativeProblem` |
| needs | Python ≥ 3.10; Julia is found or downloaded | MATLAB ≥ R2021b on Windows or Linux, Julia ≥ 1.10 | MATLAB ≥ R2021b |
| parameters | any number | any number | one to four |
| refinement | uniform or to a tolerance, along selected axes | the same | uniform |
| side data, regions without an equation, periodic parameters, test for poles, `smooth` | yes | yes | no |

The interfaces were tested on Windows and Linux, with Python 3.10 to 3.13, MATLAB R2021b and the newest release of December 2026. An old MATLAB may not
start its MEX host on a much newer Linux: R2021b works on Ubuntu 22.04, but failed on the newer Ubuntu of the GitHub test machines.

## Python

### Installation

```
pip install "mdbm[plot] @ git+https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl#subdirectory=python"
```

That is all: at the first use [juliacall](https://juliapy.github.io/PythonCall.jl/stable/juliacall/) looks for Julia, downloads it if
there is none, and installs this package in an environment of its own. This takes about three minutes, once. `[plot]` adds
Matplotlib, which only `mdbmplot` needs.

### Three parameters, two equations

```python
import numpy as np
import mdbm

def f(x, y, z):
    return x**2 + y**2 + z**2 - 1, z - x * y          # both must be zero

ticks = np.linspace(-1.5, 1.5, 7)                      # coarse initial grid
problem = mdbm.MDBMProblem(f, {"x": ticks, "y": ticks, "z": ticks})
mdbm.solve(problem, 4)                                 # halve every bracketing cube four times

x, y, z = mdbm.getinterpolatedsolution(problem)        # 756 points, residual below 1e-3
curve = mdbm.reconstruct(problem)                      # joined to segments: curve.points, curve.simplices
mdbm.mdbmplot(curve)
```

With an error tolerance only the cubes above it are halved, each along the axes that need it. Here a circle has a sharp peak in
`z`; the edges along `x` end between 0.004 (at the peak) and 0.06:

```python
def f(x, y, z):                                        # x, y, z: arrays with all new points of a step
    return x**2 + y**2 - 1, z - np.exp(-((x - 0.6)**2 + (y - 0.8)**2) / 0.02)

problem = mdbm.MDBMProblem(f, {"x": ticks, "y": ticks, "z": ticks}, vectorized=True)
mdbm.solve(problem, abstol=1e-3)
```

Both are complete scripts in
[python/examples](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/tree/main/python/examples).

### What is different

- The axes are a dictionary `{name: ticks}`, a list of ticks, or a list of `mdbm.GridAxis(ticks, name, periodic=True)`.
- `f` is called with one number per parameter. With `vectorized=True` it is called with one array per parameter and returns one
  array per equation; this applies to the constraints and the side-data function as well. `f=None` solves for the region
  `constraint >= 0`.
- Symbols are strings: `directions=["x", "z"]`, `neighbourcheck="every"`.
- Results are NumPy arrays with one row per parameter. Indices (`curve.simplices`) start from 0.
- An exception in your function ends `solve` with that exception, and the problem has to be created again. Return `nan`
  where the function is not defined.
- Your functions are always called from the thread that called `solve`. For several processes give the `map` of a pool; as always with
  `multiprocessing`, `f` must be defined at the top level of a module. A larger `chunksize` suits faster functions:

```python
from concurrent.futures import ProcessPoolExecutor
from functools import partial

if __name__ == "__main__":
    with ProcessPoolExecutor() as pool:
        problem = mdbm.MDBMProblem(f, axes, map=partial(pool.map, chunksize=20))
        mdbm.solve(problem, 4)
```

## MATLAB

### Installation

1. Install Julia from [julialang.org/install](https://julialang.org/install) and restart MATLAB.
2. Copy the folder [matlab](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/tree/main/matlab) of the repository and add
   it to the path: `addpath('...\matlab')`.
3. Run `mdbm.setup` once. It installs this package and the bridge [MATFrost.jl](https://github.com/ASML-Labs/MATFrost.jl) in a Julia
   environment of their own (`mdbm.folder`), which takes two to three minutes. `mdbm.test` checks the result.

No toolbox and no C++ compiler is needed. For `mdbm.NativeProblem` step 2 is enough.

### Three parameters, two equations

```matlab
f = @(x, y, z) [x^2 + y^2 + z^2 - 1; z - x*y];             % both must be zero

ticks = -1.5:0.5:1.5;                                      % coarse initial grid
problem = mdbm.MDBMProblem(f, struct(x=ticks, y=ticks, z=ticks));
solve(problem, 4);                                         % halve every bracketing cube four times

[x, y, z] = getinterpolatedsolution(problem);              % 756 points, residual below 1e-3
curve = reconstruct(problem);                              % joined to segments: curve.points, curve.simplices
mdbmplot(curve)
```

`mdbm.NativeProblem` in place of `mdbm.MDBMProblem` gives the same points without Julia. With an error tolerance:

```matlab
f = @(x, y, z) [x.^2 + y.^2 - 1; z - exp(-((x - 0.6).^2 + (y - 0.8).^2)/0.02)];    % row vectors: all new points of a step
problem = mdbm.MDBMProblem(f, struct(x=ticks, y=ticks, z=ticks), vectorized=true);
solve(problem, abstol=1e-3);
```

Both are complete scripts in
[matlab/examples](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/tree/main/matlab/examples).

### What is different

- The axes are a struct `struct(name=ticks, ...)` or a cell array of ticks; `periodic="phi"` names the periodic parameters.
- `f` returns one row per equation. With `vectorized=true` it gets row vectors and returns one column per point. `f = []` solves
  for the region `constraint >= 0`; several constraint functions are given as a cell array.
- Symbols are strings: `directions=["x" "z"]`, `neighbourcheck="every"`.
- Results have one row per parameter and one column per point, `R.simplices` one row per simplex, as `patch` needs it.
- An error in your function ends `solve` with that error, and the problem has to be created again. Return `NaN` where the function
  is not defined.
- `useparallel=true` evaluates the points of a step in a `parfor` loop (Parallel Computing Toolbox).
- Julia runs in a process of its own, started at the first use and ended with MATLAB or by `mdbm.server("stop")`.
- The earlier MATLAB version ([File Exchange 69414](https://www.mathworks.com/matlabcentral/fileexchange/69414)) can stay on the
  path; its function `mdbm(...)` and the names `mdbm.…` do not disturb each other.

### The version without Julia

`mdbm.NativeProblem` is a reduced version written in MATLAB, for computers on which Julia cannot be installed. It halves uniformly
and takes equations and constraints in one to four parameters. Its n-cubes, points and meshes were compared with those of this package on
17 problems; they agree within `1e-10`. The test for jumps and poles is missing: check the residual if your function has any.

## What it costs

Time of `solve` in ms for a curve given by two equations in three parameters (sphere and plane, initial grid 7 × 7 × 7), functions of a few
operations, one thread, Intel i5-10400:

| refinement | evaluations | Julia | Python, vectorized | Python, point by point | MATLAB | MATLAB without Julia |
|---|---|---|---|---|---|---|
| 3 uniform steps | 3,183 | 1.1 | 2.6 | 4.1 | 19 | 6.6 |
| 6 uniform steps | 24,981 | 7.0 | 14 | 29 | 37 | 25 |
| 9 uniform steps | 198,607 | 78 | 116 | 255 | 278 | 196 |
| `abstol = 1e-3` | 6,233 | 2.1 | 4.6 | 8.3 | 22 | – |
| `abstol = 1e-5` | 49,507 | 16 | 34 | 63 | 57 | – |

- **Per evaluation** the interfaces add 0.2–0.5 µs (Python, vectorized), 0.9–1 µs (Python, point by point) or 0.5–0.9 µs plus some 15 ms per
  `solve` (MATLAB, about 1.6 ms for every exchange with the Julia process). For a function that takes 1 ms this is below 1 %.
- **Once per session** Julia has to start: 7 s in Python, 6 s in MATLAB.
- **Once per computer** the installation takes two to three minutes, most of it for compiling this package.
- **Several processes**: with a function of 2 ms and 3,183 evaluations, six processes were 5.1 (Python) and 4.7 times (MATLAB) faster than
  one. Starting the pool of MATLAB took 23 s.
- The threads of Julia only speed up the bookkeeping, not your functions. One thread is the default; for large
  problems set `PYTHON_JULIACALL_THREADS` and `PYTHON_JULIACALL_HANDLE_SIGNALS=yes` (Python) or `JULIA_NUM_THREADS` (MATLAB) before the first use.

The first `solve` of a session takes 10–20 s longer with a number of parameters, equations and constraints that is not prepared in the package (one parameter,
five or more, or several constraints), because Julia compiles for it.

## Other languages

The two interfaces use the module `MultiDimensionalBisectionMethod.Interop`, in which every argument and result is a number, a string or an
array. It has a form that calls a function, and one that returns the points and waits for the values, for languages that cannot be called from
Julia. See the comments in
[src/interop.jl](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/blob/main/src/interop.jl). It is not part of the public API and may change.
