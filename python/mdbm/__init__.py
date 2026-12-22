"""Multi-Dimensional Bisection Method (MDBM) for Python.

Finds the solution set of ``f(x) = 0``, ``c(x) >= 0`` (points, curves, surfaces, regions) in a box
of the parameter space. The work is done by the Julia package MultiDimensionalBisectionMethod.jl; the names of
the functions and keywords are the same (without ``!``), see its documentation:
https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl

>>> import numpy as np, mdbm
>>> ax = np.linspace(-1.5, 1.5, 7)
>>> p = mdbm.MDBMProblem(lambda x, y, z: (x**2 + y**2 + z**2 - 1, z - 0.3*x), {"x": ax, "y": ax, "z": ax})
>>> mdbm.solve(p, 4)
>>> x, y, z = mdbm.getinterpolatedsolution(p)
"""
from collections.abc import Mapping
from numbers import Number

import numpy as np

__all__ = [
    "MDBMProblem", "GridAxis", "Reconstruction", "solve", "checkneighbour", "recreate", "solvelevels", "axesextend",
    "getinterpolatedsolution", "getinterpolatedgradient", "getcubeerror", "getcubelevel", "getcubes",
    "getevaluatedpoints", "getevaluatedfunctionvalues", "getevaluatedconstraintvalues", "getsidedata",
    "jumpcubes", "dropcubes", "reconstruct", "polylines", "boundaryfacets", "interpolatesidedata", "mdbmplot",
]

_glue = None


def _julia():
    """The Julia side; Julia starts at the first use."""
    global _glue
    if _glue is None:
        from juliacall import Main as jl
        _glue = jl.seval("""
            module MDBMPython
            import MultiDimensionalBisectionMethod as MDBM
            using PythonCall
            const I = MDBM.Interop
            floats(x) = pyconvert(Vector{Float64}, x)
            axis(name, ticks, periodic) = I.Axis(pyconvert(String, name), floats(ticks), pyconvert(Bool, periodic))
            option(name, text, numbers) = I.Option(pyconvert(String, name), pyconvert(String, text), floats(numbers))
            problem(f, axes, hasf, nc, side, lf, lc) = I.problem((which, P) -> pyconvert(Matrix{Float64}, f(which, P)),
                I.Axis[axis(a...) for a in axes], pyconvert(Bool, hasf), pyconvert(Int, nc), pyconvert(Bool, side), floats(lf), floats(lc))
            options(list) = I.Option[option(o...) for o in list]
            solve(p, steps, list) = (I.solve(p, pyconvert(Int, steps), options(list)); nothing)
            checkneighbour(p, list) = I.checkneighbour(p, options(list))
            axesextend(p, name, pre, app, cubes) = (I.axesextend(p, pyconvert(String, name), floats(pre), floats(app), pyconvert(Bool, cubes)); nothing)
            recreate(p, lf, lc) = I.recreate(p, floats(lf), floats(lc))
            result(p, what) = I.result(p, pyconvert(String, what))
            dropcubes(p, drop) = (I.dropcubes(p, floats(drop)); nothing)
            mesh(p, constraints, n) = I.mesh(p, pyconvert(String, constraints), pyconvert(Int, n))
            end
        """)
    return _glue


class GridAxis:
    """One parameter: ``GridAxis(ticks, name, periodic=False)``. The ticks are the initial grid (strictly monotone)."""

    def __init__(self, ticks, name="x", periodic=False):
        self.ticks, self.name, self.periodic = np.asarray(ticks, dtype=float).ravel(), str(name), bool(periodic)


def _axes(axes):
    if isinstance(axes, Mapping):
        axes = list(axes.items())
    out = []
    for i, a in enumerate(axes, 1):
        if isinstance(a, GridAxis):
            out.append(a)
        elif isinstance(a, tuple) and len(a) == 2 and isinstance(a[0], str):
            out.append(a[1] if isinstance(a[1], GridAxis) else GridAxis(a[1], a[0]))
        else:
            out.append(GridAxis(a, f"x{i}"))
    return out


def _numbers(v):
    return np.zeros(0) if v is None else np.asarray(v, dtype=float).ravel()


def _options(kwargs):
    out = []
    for name, v in kwargs.items():
        if isinstance(v, str):
            out.append((name, v, np.zeros(0)))
        elif np.size(v) and isinstance(np.ravel(np.asarray(v, dtype=object))[0], str):
            out.append((name, ",".join(v), np.zeros(0)))
        elif callable(v):
            raise TypeError(f"{name}: a function cannot be given from Python")
        else:
            out.append((name, "", _numbers(v)))
    return out


class MDBMProblem:
    """``MDBMProblem(f, axes, constraint=None, sidedata=None, vectorized=False, map=map, contour_level_f=None, contour_level_c=None)``

    The problem ``f(x1, ..., xN) = 0`` with ``constraint(x1, ..., xN) >= 0`` in the box spanned by ``axes``.

    f : function of N numbers that returns a number or a tuple (one entry per equation), or ``None`` (a region
        given by the constraints alone). Return ``nan`` where it is not defined.
    axes : dictionary ``{"name": ticks}``, or a list of ticks or of ``GridAxis`` objects.
    constraint : a function, or a list of functions (the cheap ones first).
    sidedata : function evaluated and stored at the feasible corner points.
    vectorized : ``True``: the functions take N arrays and return arrays of the same length. All new
        points of a step are given in one call. Much faster for functions written with NumPy.
    map : replaces the built-in ``map`` for functions that are not vectorized, e.g. ``ProcessPoolExecutor().map``
        to evaluate an expensive function on several cores.
    contour_level_f, contour_level_c : solve ``f = level`` and ``constraint >= level``.
    """

    def __init__(self, f, axes, constraint=None, sidedata=None, vectorized=False, map=map, contour_level_f=None, contour_level_c=None):
        self.axes = _axes(axes)
        self.names = [a.name for a in self.axes]
        constraints = [] if constraint is None else list(constraint) if isinstance(constraint, (list, tuple)) else [constraint]
        functions = {-1: sidedata, 0: f, **{k: c for k, c in enumerate(constraints, 1)}}
        self._broken = False

        def evaluate(which, points):
            X = np.array(points, order="C")
            n = X.shape[1]
            g = functions[int(which)]
            if vectorized:
                y = g(*X)
                y = y if isinstance(y, (tuple, list)) or np.ndim(y) == 2 else (y,)
                return np.array([np.broadcast_to(np.asarray(v, dtype=float), n) for v in y], dtype=float)
            y = np.array(list(map(g, *X.tolist())), dtype=float)
            return y.reshape(n, -1).T.copy()

        self._evaluate = evaluate
        self.jl = _julia().problem(evaluate, [(a.name, a.ticks, a.periodic) for a in self.axes], f is not None, len(constraints),
                                   sidedata is not None, _numbers(contour_level_f), _numbers(contour_level_c))

    def _run(self, call, *args):
        if self._broken:
            raise RuntimeError("an earlier call of this problem was stopped by an error and its result is not complete: create the problem again")
        try:
            return call(self.jl, *args)
        except BaseException as e:
            self._broken = "ArgumentError" not in str(e)
            raise

    @property
    def ncubes(self):
        """Number of bracketing n-cubes."""
        return len(self.jl.ncubes)

    @property
    def evaluations(self):
        """Number of points at which the function was evaluated."""
        return int(_julia().MDBM.length(self.jl.fcache))

    def __repr__(self):
        return str(self.jl)


def solve(problem, steps=None, **kwargs):
    """Refine the n-cubes ``steps`` times, or until the tolerance ``abstol`` is reached. A second call continues.

    Keywords as those of ``solve!`` in Julia, words as strings: ``abstol``, ``refinementratio``, ``selection="count"``,
    ``directions``, ``interpolationorder``, ``neighbourcheck="every"``, ``timelimit``, ``evaluationlimit``, ``verbosity``, ...
    """
    problem._run(_julia().solve, -1 if steps is None else int(steps), _options(kwargs))
    return problem


def checkneighbour(problem, **kwargs):
    """The neighbour check alone; returns the number of n-cubes that were added."""
    return int(problem._run(_julia().checkneighbour, _options(kwargs)))


def recreate(problem, contour_level_f=None, contour_level_c=None):
    """New problem on the initial grid for other contour levels; it shares the stored values."""
    new = object.__new__(MDBMProblem)
    new.__dict__.update(problem.__dict__)
    new.jl = _julia().recreate(problem.jl, _numbers(contour_level_f), _numbers(contour_level_c))
    return new


def solvelevels(problem, levels, steps=None, **kwargs):
    """Solve ``f = level`` for every level on the same stored values; returns a list of problems."""
    return [solve(recreate(problem, contour_level_f=level), steps, **kwargs) for level in levels]


def axesextend(problem, axis, prepend=(), append=(), initialcubes=True):
    """Add ticks before or after the range of the axis with this name. Everything computed is kept."""
    problem._run(_julia().axesextend, str(axis), _numbers(prepend), _numbers(append), bool(initialcubes))
    return problem


def _result(problem, what):
    return np.array(_julia().result(problem.jl, what))


def getinterpolatedsolution(problem):
    """The solution points, one per n-cube: array of N rows, ``x, y, z = getinterpolatedsolution(p)``."""
    return _result(problem, "points")


def getinterpolatedgradient(problem):
    """Fitted gradients: array ``g[cube, equation, parameter]``."""
    G = _result(problem, "gradients")
    return G.T.reshape(G.shape[1], -1, len(problem.axes))


def getcubeerror(problem):
    """Error indicator of every n-cube, the quantity compared with ``abstol``."""
    return _result(problem, "errors")[0]


def getcubelevel(problem):
    """Number of halvings of every n-cube (the largest over the parameters)."""
    return _result(problem, "levels")[0].astype(int)


def getcubes(problem):
    """Lower and upper corners of the n-cubes: two arrays of N rows."""
    C, n = _result(problem, "cubes"), len(problem.axes)
    return C[:n], C[n:]


def getevaluatedpoints(problem):
    """The points at which the function was evaluated: array of N rows."""
    return _result(problem, "evaluatedpoints")


def getevaluatedfunctionvalues(problem):
    """The function values at ``getevaluatedpoints``: one row per equation."""
    return _result(problem, "functionvalues")


def getevaluatedconstraintvalues(problem):
    """The stored constraint values: one row per constraint (see the Julia documentation for the order)."""
    return _result(problem, "constraintvalues")


def getsidedata(problem):
    """The points with side data (N rows) and the values (one row per component)."""
    return _result(problem, "sidepoints"), _result(problem, "sidevalues")


def jumpcubes(problem):
    """Flags of the n-cubes that lie on a jump or a pole of the function."""
    return _result(problem, "jumpcubes").ravel().astype(bool)


def dropcubes(problem, drop):
    """Remove the flagged n-cubes from the result."""
    _julia().dropcubes(problem.jl, np.asarray(drop, dtype=float))
    return problem


class Reconstruction:
    """Mesh of the solution set: ``points`` (N rows), ``simplices`` (one row of indices per segment, triangle, ...; from 0),
    ``cube`` (n-cube of every simplex), ``names`` of the parameters."""

    def __init__(self, problem, R):
        d = _julia().I.meshdata(R)
        self.jl, self.names = R, problem.names
        self.points = np.array(d.points)
        self.simplices = np.array(d.simplices).T.astype(int) - 1
        self.cube = np.array(d.cube).astype(int) - 1

    def __repr__(self):
        return str(self.jl)


def reconstruct(problem, constraints="cut", smooth=0):
    """The solution set as segments (curve), triangles (surface) or tetrahedra. ``smooth=4``: corrected points and curved
    pieces, four per edge (``smooth`` in Julia); ``smooth=1``: corrected points only."""
    return Reconstruction(problem, _julia().mesh(problem.jl, constraints, int(smooth)))


def polylines(R):
    """The branches of a curve: list of index arrays, ``x, y = R.points[:, line]``."""
    b = np.array(_julia().I.branches(R.jl)).astype(int)
    return [line - 1 for line in np.split(b, np.flatnonzero(b == 0) + 1)[:-1] for line in (line[:-1],)]


def boundaryfacets(R):
    """The facets that belong to one simplex only (ends of a curve, border of a surface): one row of indices each."""
    return np.array(_julia().I.boundary(R.jl)).T.astype(int) - 1


def interpolatesidedata(problem, R, component=0):
    """One component of the side data at the points of the mesh, e.g. as colour."""
    return np.array(_julia().I.sidedata(problem.jl, R.jl, component + 1))


def mdbmplot(R, ax=None, color=None, dims=None, **kwargs):
    """Draw a reconstruction with Matplotlib in two or three parameters (``dims``, from 0). ``color``: a colour, or one value per point."""
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    dims = list(range(min(len(R.names), 3))) if dims is None else list(dims)
    P, S, three = R.points[dims], R.simplices, len(dims) == 3
    if ax is None:
        ax = plt.figure().add_subplot(projection="3d" if three else None)
    values = None if color is None or isinstance(color, str) or np.size(color) != P.shape[1] else np.asarray(color, dtype=float)
    c = color if isinstance(color, str) else "C0"
    if S.shape[1] == 2:
        from mpl_toolkits.mplot3d.art3d import Line3DCollection
        lines = (Line3DCollection if three else LineCollection)(P.T[S], **({"colors": c} if values is None else {}), **kwargs)
        if values is not None:
            lines.set_array(values[S].mean(axis=1))
        ax.add_collection(lines)
    elif S.shape[1] == 3:
        if three:
            t = ax.plot_trisurf(P[0], P[1], P[2], triangles=S, **({"color": c} if values is None else {}), **kwargs)
            if values is not None:
                t.set_array(values[S].mean(axis=1))
        elif values is None:
            ax.fill(*(P[k][S].T for k in range(2)), color=c, **kwargs)
        else:
            ax.tripcolor(P[0], P[1], S, values, shading="gouraud", **kwargs)
    else:
        raise ValueError("only curves and surfaces can be drawn")
    if P.shape[1]:
        for k, d in enumerate(dims):
            getattr(ax, f"set_{'xyz'[k]}lim")(np.nanmin(P[k]), np.nanmax(P[k]))
    for k, d in enumerate(dims):
        getattr(ax, f"set_{'xyz'[k]}label")(R.names[d])
    return ax
