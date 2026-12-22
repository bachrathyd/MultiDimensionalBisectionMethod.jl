"""The Python interface gives the same results as the Julia package: every problem is solved in both."""
import math

import numpy as np
import pytest

import mdbm
from mdbm import _julia

AX = np.linspace(-1.5, 1.5, 7)
BOX = {"x": AX, "y": AX, "z": AX}


def f(x, y, z):
    return x**2 + y**2 + z**2 - 1, z - 0.3 * x


def julia(code):
    from juliacall import Main as jl
    _julia()
    jl.seval("import MultiDimensionalBisectionMethod as MDBM")
    return jl.seval(code)


def rows(t):
    return np.array([np.array(v) for v in t])


@pytest.fixture(scope="module")
def reference():
    julia("""begin
        ax3 = (:x => -1.5:0.5:1.5, :y => -1.5:0.5:1.5, :z => -1.5:0.5:1.5)
        f3(x, y, z) = (x^2 + y^2 + z^2 - 1, z - 0.3x)
        refproblem(; kw...) = MDBM.MDBMProblem(f3, ax3; kw...)
    end""")


@pytest.mark.parametrize("vectorized", [False, True])
@pytest.mark.parametrize("steps, kwargs, jl", [
    (3, {}, "MDBM.solve!(refproblem(), 3; verbosity=0)"),
    (None, {"abstol": 1e-3}, "MDBM.solve!(refproblem(); abstol=1e-3, verbosity=0)"),
    (None, {"abstol": (1e-2, 1e-3, 1e-2), "selection": "count", "refinementratio": 0.5},
     "MDBM.solve!(refproblem(); abstol=(1e-2, 1e-3, 1e-2), selection=:count, refinementratio=0.5, verbosity=0)"),
    (2, {"directions": ["x", "z"], "neighbourcheck": "every"}, "MDBM.solve!(refproblem(), 2; directions=[:x, :z], neighbourcheck=:every, verbosity=0)"),
])
def test_curve(reference, vectorized, steps, kwargs, jl):
    p = mdbm.solve(mdbm.MDBMProblem(f, BOX, vectorized=vectorized), steps, verbosity=0, **kwargs)
    q = julia(jl)
    P = mdbm.getinterpolatedsolution(p)
    assert np.allclose(P, rows(_julia().MDBM.getinterpolatedsolution(q)), rtol=0, atol=1e-13)
    assert p.ncubes == P.shape[1] and p.evaluations == len(q.fcache)
    assert np.allclose(mdbm.getcubeerror(p), np.array(_julia().MDBM.getcubeerror(q)), atol=1e-13)
    R = mdbm.reconstruct(p)
    assert R.simplices.shape[1] == 2 and R.simplices.min() == 0 and R.simplices.max() == R.points.shape[1] - 1
    lines = mdbm.polylines(R)
    assert len(lines) == 1 and lines[0][0] == lines[0][-1] and mdbm.boundaryfacets(R).shape[0] == 0


def test_constraints_sidedata():
    calls = []

    def c1(x, y, z):
        return x + 0.4

    def c2(x, y, z):
        return y + 0.9, 0.9 - y

    def s(x, y, z):
        calls.append((x, y, z))
        return x * y, z

    p = mdbm.solve(mdbm.MDBMProblem(f, BOX, constraint=[c1, c2], sidedata=s), 3, verbosity=0)
    x, y, z = mdbm.getinterpolatedsolution(p)
    assert x.min() > -0.4 - 1e-9 and abs(y).max() < 0.9 + 1e-9
    assert mdbm.getevaluatedfunctionvalues(p).shape == (2, p.evaluations) and mdbm.getevaluatedpoints(p).shape == (3, p.evaluations)
    assert mdbm.getevaluatedconstraintvalues(p).shape[0] == 3
    X, V = mdbm.getsidedata(p)
    assert np.array_equal(V[0], X[0] * X[1]) and np.array_equal(V[1], X[2]) and len(calls) == V.shape[1]
    R = mdbm.reconstruct(p)
    assert np.allclose(mdbm.interpolatesidedata(p, R, component=1), R.points[2], atol=1e-9)
    G = mdbm.getinterpolatedgradient(p)
    assert G.shape == (p.ncubes, 5, 3) and np.allclose(G[:, 1], [-0.3, 0, 1], atol=1e-9)


def test_region_levels_axes():
    ax = np.arange(-3.0, 3.5)
    region = mdbm.solve(mdbm.MDBMProblem(None, [ax, ax], constraint=lambda x, y: 4 - x**2 - y**2, vectorized=True), 4, verbosity=0)
    R = mdbm.reconstruct(region)
    a, b, c = (R.points[:, R.simplices[:, k]] for k in range(3))
    area = 0.5 * abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).sum()
    assert abs(area - 4 * math.pi) < 0.02 and R.names == ["x1", "x2"]
    p = mdbm.MDBMProblem(lambda x, y: x**2 + y**2, {"x": ax, "y": ax})
    for level, q in zip((1.0, 4.0), mdbm.solvelevels(p, (1.0, 4.0), 4, verbosity=0)):
        assert np.allclose(np.hypot(*mdbm.getinterpolatedsolution(q)), math.sqrt(level), atol=1e-2)
    half = mdbm.solve(mdbm.MDBMProblem(lambda x, y: x**2 + y**2 - 4, {"x": np.arange(0.0, 3.5), "y": ax}), 3, verbosity=0)
    n = half.ncubes
    mdbm.solve(mdbm.axesextend(half, "x", prepend=[-3, -2, -1]), 3, verbosity=0)
    assert half.ncubes > 1.5 * n
    phi = mdbm.GridAxis(np.linspace(0, 2 * math.pi, 9), "phi", periodic=True)
    w = mdbm.solve(mdbm.MDBMProblem(lambda a, r: r - 1.5 - 0.3 * math.cos(a), [phi, np.arange(0, 3.5, 0.5)]), 3, verbosity=0)
    assert mdbm.boundaryfacets(mdbm.reconstruct(w)).shape[0] == 0
    assert mdbm.checkneighbour(w) == 0
    lower, upper = mdbm.getcubes(w)
    assert (upper > lower).all() and mdbm.getcubelevel(w).max() == 3


def test_jumps_and_smooth():
    p = mdbm.solve(mdbm.MDBMProblem(lambda x, y: math.tan(x) - y, [np.arange(0, 6.5, 0.5), np.arange(-3, 3.5, 0.5)]), 7, verbosity=0)
    jump = mdbm.jumpcubes(p)
    assert 0 < jump.sum() < p.ncubes
    x, y = mdbm.getinterpolatedsolution(mdbm.dropcubes(p, jump))
    assert abs(np.tan(x) - y).max() < 0.1
    s = mdbm.solve(mdbm.MDBMProblem(lambda x, y, z: np.sqrt(x**2 + y**2 + z**2) - 1.2, BOX, vectorized=True), 1, verbosity=0)

    def worst(R):
        return abs(np.sqrt((R.points**2).sum(axis=0)) - 1.2).max()
    assert worst(mdbm.reconstruct(s, smooth=1)) < 0.2 * worst(mdbm.reconstruct(s))


def test_errors():
    def bad(x, y):
        if x > 0.1 and x != 0.5:
            raise ValueError("no licence")
        return x + y
    p = mdbm.MDBMProblem(bad, [np.arange(-1, 1.5, 0.5)] * 2)
    with pytest.raises(Exception, match="no licence"):
        mdbm.solve(p, 3, verbosity=0)
    with pytest.raises(RuntimeError, match="create the problem again"):
        mdbm.solve(p, 3, verbosity=0)
    p = mdbm.MDBMProblem(lambda x, y: x + y, [np.arange(-1, 1.5, 0.5)] * 2)
    with pytest.raises(Exception, match="unknown keyword"):
        mdbm.solve(p, 3, abstoll=1)
    assert mdbm.solve(p, 2, verbosity=0).ncubes > 0                    # a wrong keyword does no harm
    q = mdbm.solve(mdbm.MDBMProblem(lambda x, y: math.nan if x < 0 else y - x, [np.arange(-1, 1.5, 0.5)] * 2), 3, verbosity=0)
    assert mdbm.getinterpolatedsolution(q)[0].min() > -1e-9


def test_several_processes():
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as pool:
        p = mdbm.solve(mdbm.MDBMProblem(f, BOX, map=pool.map), 2, verbosity=0)
    assert np.array_equal(mdbm.getinterpolatedsolution(p), mdbm.getinterpolatedsolution(mdbm.solve(mdbm.MDBMProblem(f, BOX), 2, verbosity=0)))


def test_plots():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    curve = mdbm.solve(mdbm.MDBMProblem(f, BOX), 2, verbosity=0)
    surface = mdbm.solve(mdbm.MDBMProblem(lambda x, y, z: x**2 + y**2 + z**2 - 1, BOX, vectorized=True), 1, verbosity=0)
    region = mdbm.solve(mdbm.MDBMProblem(None, [AX, AX], constraint=lambda x, y: 1 - x**2 - y**2, sidedata=lambda x, y: x), 2, verbosity=0)
    for p, kw in ((curve, {}), (curve, {"dims": (0, 2)}), (surface, {}), (region, {})):
        R = mdbm.reconstruct(p)
        mdbm.mdbmplot(R, **kw)
        ax = mdbm.mdbmplot(R, color=R.points[0], **kw)
        ax.figure.canvas.draw()
        assert ax.get_xlabel() == R.names[0]
    matplotlib.pyplot.close("all")
