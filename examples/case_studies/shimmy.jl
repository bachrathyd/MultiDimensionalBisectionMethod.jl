# # Shimmy of a towed wheel: curves, surfaces and double Hopf points
#
# A towed wheel with an elastic tyre can vibrate laterally (shimmy). Each point of the tyre in contact
# with the road remembers when it touched down, which gives a delay. For the stretched-string tyre
# model Takács, Orosz and Stépán derived the characteristic function ``D(\lambda; V, L, \Sigma, \zeta)``
# [1, Eq. (31)] with the dimensionless towing speed ``V``, caster length ``L``, relaxation length
# ``\Sigma`` and damping ratio ``\zeta``. Time is measured in units of the passage through the contact
# patch.

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

function D(V, L, ω, Σ, ζ)
    λ = im * ω
    K = L - 1 - Σ
    braces = 2 / λ^2 * ((L - 1) * λ + 2 - ((L + 1) * λ + 2) * exp(-λ)) * K +
             4ζ * V * L * (1 + Σ) * (2 + Σ * λ) +
             K^2 * (2Σ * ζ * V * λ + Σ + 4ζ * V) +
             K * (L + 1 + Σ) * (2Σ * ζ * V * λ + Σ - 4ζ * V) * exp(-λ)
    value = Σ * V^2 * λ^3 + 2V * (V + Σ * ζ) * λ^2 + (Σ + 4ζ * V) * λ + 2 -
            braces / (L^2 + 1 / 3 + Σ * (L^2 + 1 + Σ))
    return (real(value), imag(value))
end
const Σ = 1.8                                  # measured value of [1], Table 1
nothing #hide

# The factor ``L-1-\Sigma`` is multiplied into the braces: the published form has it in a
# denominator, and a pole on the line ``L=1+\Sigma`` would be found as a sign change.
#
# ## Stability boundaries in the plane of speed and caster length
#
# Two equations (real and imaginary part) in three parameters, without damping:

grid3 = (:V => 0.04:0.04:0.6, :L => 0.03:0.5:7.03, :ω => 0.5:1.0:25.5)
undamped = MDBM.MDBMProblem((V, L, ω) -> D(V, L, ω, Σ, 0.0), grid3)
MDBM.solve!(undamped, 40; abstol = (1e-3, 1e-2, 1e-2), refinementratio = 0.5, selection = :count, verbosity = 0)

# ## With the damping ratio as a fourth parameter
#
# The same function with ``\zeta`` free: the curves become a surface in four parameters. It shows at
# which damping the unstable "lenses" vanish.

grid4 = (:V => 0.1:0.05:0.6, :L => 0.03:1.0:7.03, :ω => 0.5:1.0:12.5, :ζ => 0.0:0.0125:0.05)
damped = MDBM.MDBMProblem((V, L, ω, ζ) -> D(V, L, ω, Σ, ζ), grid4)
MDBM.solve!(damped, 3; verbosity = 0)
(curve = length(undamped.fcache), surface = length(damped.fcache))      # function evaluations

#-

fig = let fig = Figure(size = (1050, 420))
    ax = Axis(fig[1, 1]; xlabel = "towing speed V [–]", ylabel = "caster length L [–]", title = "ζ = 0")
    R = MDBM.reconstruct(undamped)
    ω = [(R.points[i][3] + R.points[j][3]) / 2 for (i, j) in R.simplices]
    plt = MDBM.mdbmplot!(ax, R; dims = (1, 2), color = ω, linewidth = 2)
    Colorbar(fig[1, 2], plt; label = "ω [–]")
    ax3 = Axis3(fig[1, 3]; xlabel = "V [–]", ylabel = "L [–]", zlabel = "ζ [–]", zlabeloffset = 60, azimuth = 1.3π)
    S = MDBM.reconstruct(damped)
    MDBM.mdbmplot!(ax3, S; dims = (1, 2, 4), color = getindex.(S.points, 3))
    colgap!(fig.layout, 2, 50)
    fig
end

# ## Double Hopf points
#
# Where two boundary curves cross, two frequencies are critical at the same speed and caster length
# and the vibration is quasi-periodic. This is one more problem for the same solver: four equations
# in the four unknowns ``(V, L, \omega_1, \omega_2)``. The constraint ``\omega_2-\omega_1\ge1`` excludes
# the trivial solutions ``\omega_1=\omega_2``.

double = MDBM.MDBMProblem((V, L, ω₁, ω₂) -> (D(V, L, ω₁, Σ, 0.02)..., D(V, L, ω₂, Σ, 0.02)...),
                          (:V => 0.1:0.05:0.5, :L => 0.03:0.5:3.03, :ω₁ => 0.5:1.0:7.5, :ω₂ => 0.5:1.0:7.5);
                          constraint = (V, L, ω₁, ω₂) -> ω₂ - ω₁ - 1)
MDBM.solve!(double, 8; verbosity = 0)
MDBM.interpolate!(double; refit = true, interpolationorder = 1)      # from the centres of the n-cubes to the fitted points
points = unique(p -> round.(p; digits = 2), collect(zip(MDBM.getinterpolatedsolution(double)...)))

# ## Check
#
# 1. Without damping ``L=1+\Sigma`` is an exact solution: there ``D=(\Sigma\lambda+2)(V^2\lambda^2+1)``,
#    so ``\omega=1/V``.
# 2. Reference [1] gives ``\omega_1=1.63`` and ``\omega_2=6.20`` for the double Hopf point at ``\zeta=0.02``
#    next to its measurement points; the solver gives 1.622 and 6.225. The remaining 0.5 % is more
#    than the numerical error (the points do not move when the n-cubes are halved further).

V, L, ω = MDBM.getinterpolatedsolution(undamped)
fast = findall(>(0.45), V)                                  # the other curves end at V ≈ 0.43
error_line = maximum(i -> max(abs(L[i] - 1 - Σ), abs(ω[i] - 1 / V[i])), fast)
published = argmin(p -> hypot(p[3] - 1.63, p[4] - 6.20), points)
(; error_line, points_on_line = length(fast), ω₁ = published[3], ω₂ = published[4])

# **Reference.** [1] D. Takács, G. Orosz, G. Stépán: Delay effects in shimmy dynamics of wheels with
# stretched string-like tyres, *Eur. J. Mech. A/Solids* 28 (2009) 516–525.
