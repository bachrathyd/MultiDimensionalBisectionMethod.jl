# Reference: pseudo-arclength continuation (BifurcationKit.jl) of the stability lobes of turning, the same equations as
# in engineering.jl. This is not a comparison at equal conditions: continuation needs a starting point on every
# lobe, which the user has to supply (here from the closed-form solution); MDBM gets the box only.
# Run:  julia --project=<environment with BifurcationKit and the package> paper/benchmarks/continuation.jl
import MultiDimensionalBisectionMethod as MDBM
import BifurcationKit as BK
using Printf
include("engineering.jl")

# scaled unknowns: every parameter divided by its tolerance, as in the bisection
const calls = Ref(0)
G(u, n) = (calls[] += 1; collect(turning(n * TURNTOL[1], u[1] * TURNTOL[2], u[2] * TURNTOL[3])))
function J(u, n)                                             # central differences: four calls
    a = 1e-4
    hcat((G(u .+ [a, 0], n) .- G(u .- [a, 0], n)) ./ 2a, (G(u .+ [0, a], n) .- G(u .- [0, a], n)) ./ 2a)
end

lo = first.(last.(TURNBOX)) ./ TURNTOL
hi = last.(last.(TURNBOX)) ./ TURNTOL

"Starting point on lobe j: its lowest point, moved into the box if necessary."
function start(j)
    best = nothing
    for f in 150.5:0.05:262.5                                # the closed form is used here; a user has to find these points
        ω = f / TURN.fn
        ŵ = ((1 - ω^2)^2 + (2TURN.ζ * ω)^2) / (2(ω^2 - 1))
        phase = mod(-angle(1 + complex(1 - ω^2, 2TURN.ζ * ω) / ŵ), 2π)
        p = (120π * f / (phase + 2π * j), ŵ * W0, f)
        q = p ./ TURNTOL
        all(lo .< q .< hi) && (best === nothing || p[2] < best[2]) && (best = p)
    end
    return best
end

function lobe(j; dsmax)
    s = start(j)
    s === nothing && return NTuple{3,Float64}[]
    u0 = [s[2] / TURNTOL[2], s[3] / TURNTOL[3]]
    prob = BK.BifurcationProblem(G, u0, s[1] / TURNTOL[1], identity; J=J, record_from_solution=(x, p; k...) -> (w=x[1], f=x[2]))
    opts = BK.ContinuationPar(p_min=lo[1], p_max=hi[1], ds=dsmax / 4, dsmax=dsmax, dsmin=1e-6, max_steps=20000, detect_bifurcation=0, detect_fold=false, nev=0,
        newton_options=BK.NewtonPar(tol=1e-9, max_iterations=10))
    inside(u) = lo[2] <= u[1] <= hi[2] && lo[3] <= u[2] <= hi[3]
    br = BK.continuation(prob, BK.PALC(), opts; bothside=Val(true), normC=x -> maximum(abs, x), finalise_solution=(z, tau, step, contResult; k...) -> inside(z.u))
    return [(q.param, q.w, q.f) for q in br.branch]
end

# largest distance of the midpoints of the segments from the exact lobe, in units of the tolerance
mids(P) = isempty(P) ? 0.0 : maximum(i -> turningdistance(((P[i] .+ P[i+1]) ./ 2 .* TURNTOL)...), 1:length(P)-1)

m = MDBM.solve!(MDBM.MDBMProblem(turning, TURNBOX); abstol=TURNTOL, refinementratio=0.5, selection=:count, verbosity=0, jumpcheck=0)
R = MDBM.reconstruct(m)
errorof(s) = turningdistance(((R.points[s[1]] .+ R.points[s[2]]) ./ 2)...)
println("MDBM: ", length(m.fcache), " evaluations, no starting point; largest error of the segments (at their midpoints) / tolerance ", maximum(errorof, R.simplices))
js = sort(unique(exactlobe(p[1], p[3])[2] for p in R.points))
println("lobes in the box found by MDBM: ", js)
for dsmax in (160.0, 80.0, 40.0, 20.0, 10.0)
    calls[] = 0
    branches = [lobe(j; dsmax) for j in js]
    println(@sprintf("continuation, largest step %g: %d calls for %d lobes (%d starting points), %d points, largest error of the segments / tolerance %.2f",
        dsmax, calls[], count(!isempty, branches), length(js), sum(length, branches), maximum(mids, branches)))
end
calls[] = 0
one = lobe(js[1]; dsmax=40.0)
println("from one starting point: ", calls[], " calls, lobes reached: ", unique(exactlobe(q[1] * TURNTOL[1], q[3] * TURNTOL[3])[2] for q in one))
