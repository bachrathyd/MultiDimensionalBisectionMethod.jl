# # Two delays: crossing curves from a small periodic kernel
#
# A controller that uses a delayed velocity and a delayed acceleration signal gives the neutral
# equation
#
# ```math
# \ddot x + \zeta\,\dot x + a\,x + b\,\dot x(t-\tau_1) + c\,\ddot x(t-\tau_2) = 0 .
# ```
#
# Its stability chart in the plane of the two delays consists of infinitely many curves. All of them
# are copies of a few *kernel* curves: the characteristic function depends on the delays only through
# the phases ``\Phi_j=\omega\tau_j``, so it is periodic in them. One small problem with two cyclic
# parameters therefore replaces a large one. The idea is known from the cluster treatment of
# characteristic roots [1] and from the crossing curves of [2].

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

const a, ζ, b, c = 1.0, 0.2, 0.4, 0.3
function D(Φ₁, Φ₂, ω)
    λ = im * ω
    value = λ^2 + ζ * λ + a + b * λ * cis(-Φ₁) + c * λ^2 * cis(-Φ₂)
    return (real(value), imag(value))
end

kernel = MDBM.MDBMProblem(D, (MDBM.GridAxis(range(0, 2π; length = 9), :Φ₁; periodic = true),
                              MDBM.GridAxis(range(0, 2π; length = 9), :Φ₂; periodic = true),
                              :ω => 0.05:0.25:2.05))
MDBM.solve!(kernel, 40; abstol = 1e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
curve = MDBM.reconstruct(kernel)
length(MDBM.boundaryfacets(curve))                       # number of open ends

# The kernel is closed on the torus of the two phases: the reconstruction has no open end, although
# the curve crosses the seams of the periodic parameters.
#
# ## The chart in the plane of the delays
#
# Every point of the kernel gives the delays ``\tau_j=(\Phi_j+2\pi k_j)/\omega``, ``k_j=0,1,2,\dots``

function copies(τmax)
    segments = NTuple{2,Float64}[]
    for (i, j) in curve.simplices, k₁ in 0:6, k₂ in 0:6
        ends = map((i, j)) do n
            Φ₁, Φ₂, ω = curve.points[n]
            ((Φ₁ + 2π * k₁) / ω, (Φ₂ + 2π * k₂) / ω)
        end
        all(p -> all(<=(τmax), p), ends) && append!(segments, ends)
    end
    return segments
end

# The direct computation in ``(\tau_1, \tau_2, \omega)`` is the comparison:

direct = MDBM.MDBMProblem((τ₁, τ₂, ω) -> D(ω * τ₁, ω * τ₂, ω), (:τ₁ => 0.0:1.0:15.0, :τ₂ => 0.0:1.0:15.0, :ω => 0.05:0.125:2.05))
MDBM.solve!(direct, 40; abstol = (1e-2, 1e-2, 1e-3), refinementratio = 0.5, selection = :count, verbosity = 0)
(kernel = length(kernel.fcache), direct = length(direct.fcache))        # function evaluations

#-

fig = let fig = Figure(size = (950, 420))
    ax = Axis3(fig[1, 1]; xlabel = "Φ₁ [rad]", ylabel = "Φ₂ [rad]", zlabel = "ω [–]", title = "kernel")
    MDBM.mdbmplot!(ax, curve; color = :crimson, linewidth = 3)
    ax2 = Axis(fig[1, 2]; xlabel = "τ₁ [–]", ylabel = "τ₂ [–]", aspect = DataAspect(), title = "chart")
    linesegments!(ax2, copies(15.0); color = :crimson, linewidth = 3, label = "copies of the kernel")
    MDBM.mdbmplot!(ax2, MDBM.reconstruct(direct); dims = (1, 2), color = :black, linewidth = 1, label = "direct")
    Legend(fig[1, 3], ax2)
    fig
end

# The direct computation misses a few short arcs at the edge of the box (red without black): they
# cross less than one cell of its initial grid. The kernel has no such edge.
#
# ## Check
#
# For a given frequency the three terms ``a-\omega^2+\mathrm{i}\zeta\omega``, ``\mathrm{i}b\omega`` and
# ``-c\omega^2`` must form a triangle in the complex plane, which gives the phases in closed form.

function exactphases(ω)
    A = a - ω^2 + im * ζ * ω
    q, s = b * ω, c * ω^2
    cosine = (s^2 - abs2(A) - q^2) / (2abs(A) * q)           # angle between A and the first delayed term
    abs(cosine) <= 1 || return NTuple{2,Float64}[]
    return map((1, -1)) do sign
        first = q * cis(angle(A) + sign * acos(cosine))
        second = -(A + first)
        (mod2pi(-angle(first / (im * b * ω))), mod2pi(-angle(second / (-c * ω^2))))
    end
end
circular(x) = abs(rem2pi(x, RoundNearest))
function kerneldistance(Φ₁, Φ₂, ω)                           # over a fine set of exact points around ω
    minimum(range(ω - 5e-3, ω + 5e-3; length = 2001)) do z
        minimum(p -> hypot(circular(Φ₁ - p[1]), circular(Φ₂ - p[2]), ω - z), exactphases(z); init = Inf)
    end
end
error_kernel = maximum(p -> kerneldistance(p...), zip(MDBM.getinterpolatedsolution(kernel)...))
error_direct = maximum(zip(MDBM.getinterpolatedsolution(direct)...)) do (τ₁, τ₂, ω)
    kerneldistance(mod2pi(ω * τ₁), mod2pi(ω * τ₂), ω)        # in the phases: the delays are not small
end
(; error_kernel, error_direct)

# **References.** [1] R. Sipahi, N. Olgac: Complete stability robustness of third-order LTI multiple
# time-delay systems, *Automatica* 41 (2005) 1413–1422. [2] K. Gu, S.-I. Niculescu, J. Chen: On
# stability crossing curves for general systems with two delays, *J. Math. Anal. Appl.* 311 (2005)
# 231–253.
