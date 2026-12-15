# # Stability lobes of turning with the direction of the crossing roots
#
# Regenerative chatter in turning: the tool cuts the surface that it left one revolution earlier.
# In dimensionless form (time in units of the natural period divided by ``2\pi``)
#
# ```math
# \ddot x + \left(2\zeta + c_\mathrm{p}\tau\right)\dot x + x = w\,\bigl(x(t-\tau) - x(t)\bigr),
# \qquad \tau = 2\pi/\Omega ,
# ```
#
# with the spindle speed ``\Omega``, the chip width ``w``, the damping ratio ``\zeta`` and the
# process damping coefficient ``c_\mathrm{p}``. On the stability boundary a pair of characteristic
# roots ``\pm\mathrm{i}\omega`` lies on the imaginary axis: two real equations in the three unknowns
# ``(\Omega, w, \omega)``.

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

const ζ = 0.03

function characteristic(Ω, w, ω; cp = 0.0)
    τ = 2π / Ω
    λ = im * ω
    D = λ^2 + (2ζ + cp * τ) * λ + 1 + w * (1 - exp(-λ * τ))
    return (real(D), imag(D))
end

box = (:Ω => 0.2:0.1:2.0, :w => 0.0:0.1:1.0, :ω => 0.95:0.1:1.75)
function lobes(cp)
    p = MDBM.MDBMProblem((Ω, w, ω) -> characteristic(Ω, w, ω; cp), box)
    return MDBM.solve!(p, 40; abstol = 1e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
end
problem = lobes(0.0)

# ## Which side is stable?
#
# The curves say where a root crosses the imaginary axis, not in which direction. The fitted
# gradients, which the method stores for every n-cube, answer this without another evaluation.
# From ``D(\lambda, w)=0``
#
# ```math
# \frac{\mathrm{d}\lambda}{\mathrm{d}w} = -\frac{\partial D/\partial w}{\partial D/\partial\lambda},
# \qquad \frac{\partial D}{\partial\lambda} = -\mathrm{i}\,\frac{\partial D}{\partial\omega}
# \;\;\text{on the imaginary axis.}
# ```

rootvelocity = map(MDBM.getinterpolatedgradient(problem)) do g     # columns: ∇Re D, ∇Im D
    D_w, D_ω = complex(g[2, 1], g[2, 2]), complex(g[3, 1], g[3, 2])
    real(-im * D_w / D_ω)                                          # Re dλ/dw
end
extrema(rootvelocity)

# The real part grows with the chip width at every point of every lobe. The number of unstable root
# pairs at ``(\Omega, w)`` is therefore the number of lobes below that point, and the region below
# all the lobes is stable.

fig = let fig = Figure(size = (900, 400))
    ax = Axis(fig[1, 1]; xlabel = "spindle speed Ω [–]", ylabel = "chip width w [–]")
    R = MDBM.reconstruct(problem)
    ω = [(R.points[i][3] + R.points[j][3]) / 2 for (i, j) in R.simplices]
    plt = MDBM.mdbmplot!(ax, R; dims = (1, 2), color = ω, linewidth = 2)
    MDBM.mdbmplot!(ax, MDBM.reconstruct(lobes(0.003)); dims = (1, 2), color = (:black, 0.5), linewidth = 1)
    text!(ax, 0.75, 0.02; text = "stable")
    Colorbar(fig[1, 2], plt; label = "chatter frequency ω [–]")
    fig
end

# Thin black lines: with process damping ``c_\mathrm{p}=0.003``, which lifts the lobes at low speed.
#
# ## Check
#
# Without process damping the lobes have a closed form with the chatter frequency as parameter:
# ``w=\frac{(1-\omega^2)^2+4\zeta^2\omega^2}{2(\omega^2-1)}``, and ``\omega\tau`` follows from the phase of
# ``1+(1-\omega^2+2\mathrm{i}\zeta\omega)/w``. The lowest point of every lobe is ``w=2\zeta(1+\zeta)``.

function exactlobe(Ω, ω)                              # the point of the nearest lobe with frequency ω
    w = ((1 - ω^2)^2 + 4ζ^2 * ω^2) / (2(ω^2 - 1))
    phase = -angle(1 + (1 - ω^2 + 2im * ζ * ω) / w)
    k = round((2π * ω / Ω - phase) / 2π)
    return 2π * ω / (phase + 2π * k), w
end
Ω, w, ω = MDBM.getinterpolatedsolution(problem)
error_lobes = maximum(eachindex(Ω)) do i
    Ωe, we = exactlobe(Ω[i], ω[i])
    ## first-order distance: w is steep where ω is close to 1, so the deviation is divided by the slope
    dω = 1e-6
    Ω₂, w₂ = exactlobe(Ω[i], ω[i] + dω)
    t = ((Ω₂ - Ωe) / dω, (w₂ - we) / dω, 1.0)
    d = (Ω[i] - Ωe, w[i] - we, 0.0)
    s = sum(d .* t) / sum(t .* t)
    hypot((d .- s .* t)...)
end
lowest_w = minimum(w)
(; error_lobes, lowest_w, exact = 2ζ * (1 + ζ), evaluations = length(problem.fcache))
