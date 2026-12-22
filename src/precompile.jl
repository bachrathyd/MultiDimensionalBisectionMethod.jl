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
    end
end
