# mdbm: the Multi-Dimensional Bisection Method for MATLAB

MATLAB interface of the Julia package
[MultiDimensionalBisectionMethod.jl](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl). It finds the whole solution
set of `f(x) = 0` with `c(x) >= 0` in a box of the parameters: points, curves, surfaces and regions.

| | `mdbm.MDBMProblem` | `mdbm.NativeProblem` |
|---|---|---|
| runs in | Julia, called from MATLAB | MATLAB alone |
| MATLAB | R2021b or newer, Windows or Linux | R2021b or newer |
| Julia | 1.10 or newer, installed by the user | not needed |
| parameters | any number | one to four |
| refinement | uniform or to a tolerance, along selected axes | uniform |
| side data, regions, periodic parameters, test for poles, curved pieces | yes | no |

1. Add this folder (the one that contains `+mdbm`) to the path: `addpath('...\matlab')`.
2. For `mdbm.MDBMProblem`: install [Julia](https://julialang.org/install), restart MATLAB, and run `mdbm.setup` once (a few minutes).
   A C++ compiler and toolboxes are not needed.
3. `mdbm.test`

```matlab
ticks = -1.5:0.5:1.5;
problem = mdbm.MDBMProblem(@(x, y, z) [x^2 + y^2 + z^2 - 1; z - x*y], struct(x=ticks, y=ticks, z=ticks));
solve(problem, 4);                                    % or solve(problem, abstol=1e-3)
[x, y, z] = getinterpolatedsolution(problem);
mdbmplot(reconstruct(problem))
```

The functions and keywords have the names of the Julia package, without `!`; `help mdbm.MDBMProblem` lists them. Differences and
speed: [Python and MATLAB](https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl/dev/languages/) in the documentation.
Examples: [examples](examples). Tests: `runtests("tests")`.

The earlier version, written in MATLAB ([File Exchange 69414](https://www.mathworks.com/matlabcentral/fileexchange/69414)), can stay
on the path: its function `mdbm(...)` and the names `mdbm.…` of this version do not disturb each other.
