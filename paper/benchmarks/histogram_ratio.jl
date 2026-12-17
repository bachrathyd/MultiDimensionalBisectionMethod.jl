# Does the refinement ratio change the distribution of the error (Fig. of the histograms)? rho = 0.5 against 1.
# Run:  julia --project=. -t auto paper/benchmarks/histogram_ratio.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
include("problems.jl")
segerr(m, d) = (R = MDBM.reconstruct(m); [maximum(t -> d(((1 - t) .* R.points[a] .+ t .* R.points[b])...), 0:0.25:1) for (a, b) in R.simplices])
for (name, tol) in (("peak", 1e-4), ("ellipse30", 1e-4), ("dcurves", 1e-3)), mode in (:all, :auto), rho in (0.5, 1.0)
    P = problem(name)
    m = MDBM.solve!(MDBM.MDBMProblem(P.f, P.axes), 200; adaptive(tol; directions=mode)..., refinementratio=rho)
    e = segerr(m, P.d) ./ tol
    @printf("%-10s %-5s rho=%.1f: %6d evaluations, median %.3f, largest %.2f, within a factor 10 of the tolerance %.0f %%\n",
        name, mode, rho, length(m.fcache), sort(e)[(end+1)÷2], maximum(e), 100 * count(>(0.1), e) / length(e))
end
