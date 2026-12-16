# # Stirred tank reactor: ignition, extinction and oscillations
#
# An exothermic first-order reaction in a cooled, continuously stirred tank. With the conversion ``x_1`` and the
# dimensionless temperature ``x_2``
#
# ```math
# \dot x_1 = -x_1 + \mathrm{Da}\,(1-x_1)\,\mathrm{e}^{x_2/(1+x_2/\gamma)},\qquad
# \dot x_2 = -(1+\beta)x_2 + B\,\mathrm{Da}\,(1-x_1)\,\mathrm{e}^{x_2/(1+x_2/\gamma)} ,
# ```
#
# where ``\mathrm{Da}`` is the Damköhler number (residence time), ``B`` the heat of reaction, ``\beta`` the cooling
# and ``\gamma`` the activation energy. In equilibrium ``x_2=Bx_1/(1+\beta)``, so one state variable is left.
# The operation changes qualitatively where the Jacobian ``\mathbf J`` at the equilibrium has
#
# - ``\det\mathbf J=0`` (fold): ignition or extinction, the state jumps;
# - ``\operatorname{tr}\mathbf J=0`` with ``\det\mathbf J>0`` (Hopf): self-excited oscillation.
#
# Each is a second equation next to the equilibrium: curves in the space ``(\mathrm{Da}, B, x_1)``.

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

const γ, β = 20.0, 3.0

function reactor(Da, B, x₁)                               # equilibrium, trace, determinant
    x₂ = B * x₁ / (1 + β)
    E = exp(x₂ / (1 + x₂ / γ))
    Eₓ = E / (1 + x₂ / γ)^2
    J₁₁, J₁₂ = -1 - Da * E, Da * (1 - x₁) * Eₓ
    J₂₁, J₂₂ = -B * Da * E, -(1 + β) + B * Da * (1 - x₁) * Eₓ
    return -x₁ + Da * (1 - x₁) * E, J₁₁ + J₂₂, J₁₁ * J₂₂ - J₁₂ * J₂₁
end

box = (:Da => 0.01:0.05:0.41, :B => 8.0:2.0:24.0, :x₁ => 0.05:0.1:0.95)
settings = (abstol = (1e-4, 1e-2, 1e-3), refinementratio = 0.5, selection = :count, verbosity = 0)

fold = MDBM.MDBMProblem((p...) -> (s = reactor(p...); (s[1], s[3])), box)
MDBM.solve!(fold; settings...)

hopf = MDBM.MDBMProblem((p...) -> (s = reactor(p...); (s[1], s[2])), box; constraint = (p...) -> reactor(p...)[3])
MDBM.solve!(hopf; settings...)
(fold = length(fold.fcache), hopf = length(hopf.fcache))             # function evaluations

# The three parameters have different scales, so the tolerance is given for each of them. The constraint
# ``\det\mathbf J>0`` removes the part of the curve ``\operatorname{tr}\mathbf J=0`` on which the equilibrium is a saddle (no
# oscillation); the curve ends at the Bogdanov–Takens points, on the fold curve.

fig = let fig = Figure(size = (900, 400))
    ax = Axis(fig[1, 1]; xlabel = "Damköhler number Da [–]", ylabel = "heat of reaction B [–]")
    ax2 = Axis(fig[1, 2]; xlabel = "Damköhler number Da [–]", ylabel = "conversion x₁ [–]")
    for (p, c, name) in ((fold, :black, "fold: ignition, extinction"), (hopf, :crimson, "Hopf: oscillation")), (a, d) in ((ax, (1, 2)), (ax2, (1, 3)))
        MDBM.mdbmplot!(a, MDBM.reconstruct(p); dims = d, color = c, linewidth = 2, label = name)
    end
    axislegend(ax; position = :rt)
    fig
end

# ## Check
#
# Both curves have a closed form with ``x_2`` as parameter: with ``\phi=(1+x_2/\gamma)^{-2}``,
# ``x_1=1-1/(x_2\phi)`` on the fold curve and ``x_1=1-1/((1+\beta)(x_2\phi-1))`` on the Hopf curve; then
# ``B=(1+\beta)x_2/x_1`` and ``\mathrm{Da}`` follows from the equilibrium.

function exactpoint(x₂, conversion)
    x₁ = conversion(x₂ / (1 + x₂ / γ)^2)
    return x₁ / (1 - x₁) * exp(-x₂ / (1 + x₂ / γ)), (1 + β) * x₂ / x₁, x₁
end
## largest deviation at equal temperature, relative to the tolerances
deviation(p, conversion) = maximum(zip(MDBM.getinterpolatedsolution(p)...)) do X
    maximum(abs.(X .- exactpoint(X[2] * X[3] / (1 + β), conversion)) ./ settings.abstol)
end
error_fold = deviation(fold, xϕ -> 1 - 1 / xϕ)
error_hopf = deviation(hopf, xϕ -> 1 - 1 / ((1 + β) * (xϕ - 1)))
(; error_fold, error_hopf)

# The values are multiples of the tolerance. The deviation at equal ``x_2`` is an upper bound of the distance from the curve.
