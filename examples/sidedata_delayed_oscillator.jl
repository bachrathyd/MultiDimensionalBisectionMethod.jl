# Stored side data and ordered constraints
#
# Delayed oscillator with harmonic forcing (damped Hsu–Bhatt equation):
#
#     x''(t) + 2ζ x'(t) + δ x(t) = b x(t - 2π) + cos(Ω t)
#
# Wanted: the stable region in the (δ, b) plane inside a gain limit |b| <= b_max, and, only in
# that region, the amplitude of the forced periodic response.
#
#   c1 = b_max - |b|          cheap   -> evaluated first
#   c2 = 1 - ρ(δ, b)          costly  -> ρ: spectral radius of the semi-discretized monodromy matrix;
#                                        evaluated only in n-cubes that are not entirely outside c1
#   s  = amplitude            evaluated only at grid points where c1 >= 0 and c2 >= 0
#
# There is no equation f: this is a constraint-only problem; the adaptive refinement resolves
# the boundary of the region and leaves its interior coarse.

import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra

const ζ = 0.05          # damping ratio [-] (dimensionless form: time in units of 1/ω_n)
const Ω = 1.3           # forcing frequency [-]
const τ = 2π            # delay [-]
const b_max = 1.2       # gain limit [-]

"""
Spectral radius of the transition matrix over one step of the zeroth-order semi-discretization
(Insperger & Stépán): the delayed term is constant over a step, x(t - τ) ≈ x(t_{i-r}) for
t ∈ [t_i, t_{i+1}), with the step Δt = τ / (r + 1/2), so that the delay is exact at mid-step.
With this choice the approximation is of second order in Δt.
"""
function spectral_radius(δ, b; r=24)
    Δt = τ / (r + 0.5)
    A = [0.0 1.0; -δ -2ζ]
    E = exp([A I; zeros(2, 4)] * Δt)          # [exp(AΔt)  ∫exp(As)ds; 0  I]
    P = E[1:2, 1:2]
    R = E[1:2, 3:4] * [0.0, b]                # effect of the delayed displacement x(t - τ)
    Φ = zeros(r + 2, r + 2)                   # state: x_i, v_i, x_{i-1}, …, x_{i-r}
    Φ[1:2, 1:2] = P
    Φ[1:2, end] = R
    Φ[3, 1] = 1.0
    for k in 4:r+2
        Φ[k, k-1] = 1.0
    end
    return maximum(abs, eigvals(Φ))
end

"Amplitude of the stationary response to cos(Ωt): 1/|D(iΩ)| with D(λ) = λ² + 2ζλ + δ - b e^{-λτ}."
amplitude(δ, b) = 1 / abs(-Ω^2 + 2ζ * im * Ω + δ - b * exp(-im * Ω * τ))

gain_limit(δ, b) = b_max - abs(b)
stability(δ, b) = 1 - spectral_radius(δ, b)

function solve_delayed_oscillator(; step=0.25, tolerance=2e-3)
    axes = (:δ => -1.0:step:5.0, :b => -1.5:step:1.5)
    problem = MDBM.MDBMProblem(nothing, axes;
        constraint=(gain_limit, stability),            # cheap first, costly last
        sidedata=(δ, b) -> (amplitude=amplitude(δ, b),))
    MDBM.solve!(problem, 40; refinementratio=0.5, abstol=tolerance, selection=:count, verbosity=0)
    return problem
end

if abspath(PROGRAM_FILE) == @__FILE__
    problem = solve_delayed_oscillator()
    (δs, bs), values = MDBM.getsidedata(problem)
    println(problem)
    println("side data stored at ", length(values), " feasible grid points; largest amplitude ",
        round(maximum(v -> v.amplitude, values); digits=2))
    # Plot (needs a Makie backend):
    #   using GLMakie
    #   fig, ax, _ = scatter(δs, bs; color=log10.(getfield.(values, :amplitude)), markersize=5,
    #                        axis=(xlabel="δ [-]", ylabel="b [-]"))
    #   MDBM.mdbmplot!(ax, MDBM.reconstruct(problem); color=(:gray, 0.2))
end
