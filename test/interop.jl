# The interface for other languages (src/interop.jl): the same results as the package itself.
import MultiDimensionalBisectionMethod as MDBM
using Test
const IO_ = MDBM.Interop

@testset "Interop: functions called back, and the points asked for one step at a time" begin
    f(x, y, z) = (x^2 + y^2 + z^2 - 1, z - 0.3x)
    c1(x, y, z) = x + 0.4
    c2(x, y, z) = (y + 0.9, 0.9 - y)
    s(x, y, z) = (x * y, z)
    box = ntuple(_ -> collect(-1.5:0.5:1.5), 3)
    axes_ = [IO_.Axis(n, t, false) for (n, t) in zip(("x", "y", "z"), box)]
    components(v) = v isa Tuple ? v : (v,)
    evaluate(which, P) = (g = (s, f, c1, c2)[Int(which)+2]; Float64[components(g(p...))[i] for i in eachindex(components(g(P[:, 1]...))), p in eachcol(P)])
    number(k, v...) = IO_.Option(k, "", collect(Float64, v))
    quiet = number("verbosity", 0)
    finish(q) = (while !q.done; q = IO_.answer(q.id, evaluate(Int(q.which), q.points)); end; q.id)
    for (steps, options, kw) in ((3, [quiet], (;)), (-1, [quiet, number("abstol", 1e-3)], (; abstol=1e-3)),
        (4, [quiet, number("abstol", 1e-2, 1e-3, 1e-2), IO_.Option("selection", "count", Float64[]), number("refinementratio", 0.5)], (; abstol=(1e-2, 1e-3, 1e-2), selection=:count, refinementratio=0.5, warnings=false)),
        (2, [quiet, IO_.Option("directions", "x, z", Float64[])], (; directions=[:x, :z])),
        (3, [quiet, number("interpolationorder", 2), number("jumpcheck", 0), IO_.Option("neighbourcheck", "every", Float64[])], (; interpolationorder=2, jumpcheck=0, neighbourcheck=:every)))
        a = MDBM.MDBMProblem(f, map(Pair, (:x, :y, :z), box); constraint=(c1, c2), sidedata=s)
        steps < 0 ? MDBM.solve!(a; verbosity=0, kw...) : MDBM.solve!(a, steps; verbosity=0, kw...)
        b = IO_.solve(IO_.problem(evaluate, axes_, true, 2, true, Float64[], Float64[]), steps, options)
        id = finish(IO_.open(axes_, true, 2.0, true, Float64[], Float64[]))
        finish(IO_.start(id, Float64(steps), options))
        c = IO_.problemof(id)
        @test a.ncubes == b.ncubes == c.ncubes
        R = MDBM.reconstruct(a)
        for (p, mesh) in ((b, IO_.meshdata(IO_.mesh(b, "cut", 0))), (c, IO_.sessionmesh(id, "cut", 0.0)))
            @test IO_.result(p, "points") == reduce(vcat, transpose.(MDBM.getinterpolatedsolution(a)))
            @test vec(IO_.result(p, "errors")) == MDBM.getcubeerror(a) && vec(IO_.result(p, "levels")) == MDBM.getcubelevel(a)
            @test eachcol(IO_.result(p, "functionvalues")) == MDBM.getevaluatedfunctionvalues(a)
            @test isequal(collect(eachcol(IO_.result(p, "constraintvalues"))), MDBM.getevaluatedconstraintvalues(a))
            @test Tuple.(eachcol(IO_.result(p, "sidevalues"))) == MDBM.getsidedata(a)[2]
            @test size(IO_.result(p, "gradients")) == (3 * 5, length(a.ncubes)) && size(IO_.result(p, "cubes"), 1) == 6
            @test Tuple.(eachcol(mesh.points)) == Tuple.(R.points) && Tuple.(eachcol(mesh.simplices)) == R.simplices
        end
        @test IO_.sessionbranches(id, 1.0) == [i for l in MDBM.polylines(R) for i in (l..., 0)]
        @test Tuple.(eachcol(IO_.sessionboundary(id, 1.0))) == MDBM.boundaryfacets(R)
        @test isequal(IO_.sessionsidedata(id, 1.0, 2.0), MDBM.interpolatesidedata(a, R; metric=v -> v[2]))
        @test IO_.sessionsummary(id).fevaluations == length(a.fcache)
        @test_throws ArgumentError IO_.sessionresult(id, "point")
        IO_.close(id)
        @test_throws ArgumentError IO_.sessionresult(id, "points")
    end
end

@testset "Interop: errors, abort, levels, other axes" begin
    axes_ = [IO_.Axis("x", collect(-3:1.0:3), false), IO_.Axis("y", collect(-3:1.0:3), false)]
    circle(which, P) = P[1:1, :] .^ 2 .+ P[2:2, :] .^ 2 .- 4
    finish(q) = (while !q.done; q = IO_.answer(q.id, circle(0, q.points)); end; q.id)
    id = finish(IO_.open(axes_, true, 0.0, false, Float64[], Float64[]))
    quiet = [IO_.Option("verbosity", "", [0.0])]
    @test_throws ArgumentError IO_.start(id, 3.0, [IO_.Option("abstoll", "", [0.1])])     # the problem can still be used
    @test_throws ArgumentError IO_.start(id, -1.0, quiet)
    q = IO_.start(id, 3.0, quiet)
    @test !q.done && size(q.points) == (2, 49)
    @test_throws ArgumentError IO_.start(id, 3.0, quiet)
    IO_.abort(id)
    @test_throws "create the problem again" IO_.start(id, 3.0, quiet)
    IO_.close(id)
    id = finish(IO_.open(axes_, true, 0.0, false, Float64[], Float64[]))
    IO_.start(id, 3.0, quiet)
    @test_throws DimensionMismatch IO_.answer(id, zeros(1, 3))
    @test_throws "create the problem again" IO_.start(id, 3.0, quiet)
    IO_.close(id)
    id = finish(IO_.start(finish(IO_.open(axes_, true, 0.0, false, Float64[], Float64[])), 3.0, quiet))
    ref = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 4, (-3:1.0:3, -3:1.0:3)), 3; verbosity=0)
    @test IO_.problemof(id).ncubes == ref.ncubes
    other = IO_.sessionrecreate(id, [-3.0], Float64[])                                     # another level on the same values
    finish(IO_.start(other, 4.0, quiet))
    @test all(x -> abs(hypot(x...) - 1) < 1e-2, eachcol(IO_.sessionresult(other, "points"))) && IO_.problemof(id).ncubes == ref.ncubes
    IO_.close(other)
    IO_.close(id)
    @test isempty(IO_.SESSIONS)
    # contour levels, more ticks, removal of n-cubes, region, periodic axis
    p = IO_.solve(IO_.problem(circle, axes_, true, 0, false, [-3.0], Float64[]), 4, quiet)
    @test all(x -> abs(hypot(x...) - 1) < 1e-2, eachcol(IO_.result(p, "points")))
    r = IO_.solve(IO_.recreate(p, [0.0], Float64[]), 4, quiet)
    @test all(x -> abs(hypot(x...) - 2) < 1e-2, eachcol(IO_.result(r, "points")))
    n = length(r.ncubes)
    IO_.dropcubes(r, [1.0; zeros(n - 1)])
    @test length(r.ncubes) == n - 1
    IO_.axesextend(p, "x", Float64[], [4.0, 5.0], true)
    @test length(IO_.solve(p, 1, quiet).axes[1].ticks) == 9
    g = IO_.solve(IO_.problem((k, P) -> -circle(k, P), axes_, false, 1, false, Float64[], Float64[]), 3, quiet)
    @test size(IO_.meshdata(IO_.mesh(g, "cut", 0)).simplices, 1) == 3 && size(IO_.result(g, "functionvalues")) == size(zeros(0, length(g.fcache)))
    w = IO_.solve(IO_.problem((k, P) -> P[2:2, :] .- 1.5 .- 0.3 .* cos.(P[1:1, :]), [IO_.Axis("phi", collect(range(0, 2pi; length=9)), true), IO_.Axis("r", collect(0:0.5:3), false)], true, 0, false, Float64[], Float64[]), 3, quiet)
    @test size(IO_.boundary(IO_.mesh(w, "cut", 0)), 2) == 0
    # nothing on this grid
    e = IO_.solve(IO_.problem((k, P) -> ones(1, size(P, 2)), axes_, true, 0, false, Float64[], Float64[]), 2, quiet)
    @test size(IO_.result(e, "points")) == (2, 0) && isempty(IO_.meshdata(IO_.mesh(e, "cut", 0)).simplices)
end
