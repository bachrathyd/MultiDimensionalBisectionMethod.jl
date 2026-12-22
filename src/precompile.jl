using PrecompileTools: @setup_workload, @compile_workload

# The numerical core does not depend on the user's functions (see `erased`), so running the typical
# problem sizes here removes most of the compilation from the first call of a session. Without messages:
# `redirect_stdout` in the workload would double the time to load the package.
@setup_workload begin
    ax(n) = ntuple(_ -> -2.0:1.0:2.0, n)
    r(x...) = sqrt(sum(abs2, x)) - 1.0
    @compile_workload begin
        for (n, f, c) in ((2, r, nothing), (2, r, (x, y) -> x - y), (2, (x, y) -> (r(x, y), x - y), nothing),
            (2, nothing, (x, y) -> -r(x, y)),
            (3, r, nothing), (3, r, (x, y, z) -> x - y), (3, (x, y, z) -> (r(x, y, z), z - 0.3x), nothing),
            (3, (x, y, z) -> (r(x, y, z), z - 0.3x), (x, y, z) -> x + 0.5),
            (3, (x, y, z) -> (r(x, y, z), z - 0.3x, y - 0.1), nothing),
            (4, r, nothing), (4, (x, y, z, w) -> (r(x, y, z, w), w - 0.3x), nothing),
            (4, (x, y, z, w) -> (r(x, y, z, w), w - 0.3x, z - 0.1), nothing))
            for workers in (0, 2)                       # also the parts for several threads
                WORKERS[] = workers
                solve!(MDBMProblem(f, ax(n); constraint=c), 1; verbosity=0)
                solve!(MDBMProblem(f, ax(n); constraint=c); abstol=0.5, verbosity=0)
            end
            WORKERS[] = 0
            m = MDBMProblem(f, ax(n); constraint=c)
            solve!(m, 2; verbosity=0, refinementratio=0.5, abstol=1e-9)
            solve!(m, 1; verbosity=0, interpolationorder=0, neighbourcheck=:every, neighbourmode=:all)
            checkneighbour!(m; neighbourmode=:facing)
            triangulation(connect(m))
            connect(m; mode=:touching)
            boundaryfacets(reconstruct(m))
            getinterpolatedsolution(m); getinterpolatedgradient(m); getevaluatedpoints(m)
            getcubeerror(m); getcubelevel(m)
            sprint(show, m)
        end
        # the interface for other languages
        for (n, nf, nc) in ((2, 1, 0), (2, 1, 1), (2, 0, 1), (3, 1, 0), (3, 1, 1), (3, 2, 0), (3, 2, 1))
            values(which, P) = which == 0 ? [i == 1 ? r(P[:, j]...) : P[1, j] - P[2, j] for i in 1:nf, j in axes(P, 2)] :
                               which > 0 ? [nf == 0 ? -r(P[:, j]...) : P[1, j] for i in 1:1, j in axes(P, 2)] : P[1:1, :]
            q = Interop.open([Interop.Axis("x$d", collect(ax(n)[d]), false) for d in 1:n], nf > 0, Float64(nc), true, Float64[], Float64[])
            finish(q) = (while !q.done; q = Interop.answer(q.id, values(q.which, q.points)); end)
            finish(q)
            finish(Interop.start(q.id, 1.0, [Interop.Option("verbosity", "", [0.0])]))
            finish(Interop.start(q.id, -1.0, [Interop.Option("verbosity", "", [0.0]), Interop.Option("abstol", "", [0.5])]))
            foreach(w -> Interop.sessionresult(q.id, w), ("points", "errors", "levels", "cubes", "evaluatedpoints", "sidepoints", "sidevalues"))
            Interop.sessionsummary(q.id)
            R = Interop.sessionmesh(q.id, "cut", 0.0)
            nf > 0 && Interop.sessionmesh(q.id, "cut", 2.0)
            n - nf == 1 && Interop.sessionbranches(q.id, 1.0)
            Interop.sessionsidedata(q.id, 1.0, 1.0)
            Interop.close(q.id)
        end
        Interop.LASTID[] = 0
    end
end
