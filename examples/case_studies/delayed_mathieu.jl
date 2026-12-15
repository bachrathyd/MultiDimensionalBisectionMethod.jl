# # Delayed Mathieu equation: stability chart of a time-periodic system
#
# Milling, human balancing with sampled feedback and parametrically excited machines lead to delay
# equations with periodic coefficients. The simplest one is the delayed Mathieu equation
#
# ```math
# \ddot x + \kappa\,\dot x + (\delta + \varepsilon\cos t)\,x = b\,x(t-2\pi) .
# ```
#
# No characteristic function in closed form exists. The stability follows from the spectral radius
# ``\rho`` of the monodromy matrix over the principal period ``2\pi``: a black-box function that
# builds a matrix and solves an eigenvalue problem at every point of the parameter plane.

import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra
using CairoMakie

# ## The monodromy matrix by semi-discretization
#
# The period is divided into ``r`` steps. In a step the stiffness is constant (its value at
# mid-step) and the delayed displacement is the mean of its values at the two ends of the delayed
# step. Both are second order in the step length. The state consists of ``x, \dot x`` and the past
# ``r`` displacements.

function multipliers(δ, ε, b, κ; r = 40)
    h = 2π / r
    n = r + 2
    X = zeros(2r + 1, n)                       # row r+1+i: x(t_i) as a function of the initial state
    X[r+1, 1] = 1
    for j in 1:r
        X[r+1-j, 2+j] = 1                      # the past, x(−jh)
    end
    v = zeros(1, n)
    v[2] = 1
    Φ = zeros(n, n)
    for i in 0:r-1
        A = [0.0 1.0; -(δ + ε * cos((i + 0.5) * h)) -κ]
        E = exp([A I; zeros(2, 4)] * h)        # [exp(Ah)  ∫exp(As)ds; 0  I]
        xnow = X[r+1+i, :]
        delayed = b .* (X[i+1, :] .+ X[i+2, :]) ./ 2
        X[r+2+i, :] .= E[1, 1] .* xnow .+ E[1, 2] .* vec(v) .+ E[1, 4] .* delayed
        v .= (E[2, 1] .* xnow .+ E[2, 2] .* vec(v) .+ E[2, 4] .* delayed)'
    end
    Φ[1, :] .= X[2r+1, :]
    Φ[2, :] .= vec(v)
    for j in 1:r
        Φ[2+j, :] .= X[2r+1-j, :]
    end
    return eigvals!(Φ)
end
margin(δ, ε, b, κ; kw...) = 1 - maximum(abs, multipliers(δ, ε, b, κ; kw...))      # ≥ 0: stable
nothing #hide

# ## Chart in the plane of stiffness and gain
#
# The stable region is wanted, so there is no equation, only the constraint ``1-\rho\ge0``. The
# initial grid must have at least one point in every separate part of the region. There is a small
# one around ``\delta=0.8``: with the step 0.5 in ``\delta`` it was missed, with 0.25 it is found. The
# check below shows how to notice this, because Hill's method gives the intervals at ``b=0``.
const κ, ε = 0.1, 1.0
chart = MDBM.MDBMProblem(nothing, (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5); constraint = (δ, b) -> margin(δ, ε, b, κ))
MDBM.solve!(chart, 40; abstol = 5e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
chart

# The second chart has no delayed term: the classical Strutt–Ince diagram with damping.

strutt = MDBM.MDBMProblem(nothing, (:δ => -1.0:0.5:5.0, :ε => 0.0:0.5:4.0); constraint = (δ, e) -> margin(δ, e, 0.0, κ))
MDBM.solve!(strutt, 40; abstol = 1e-2, refinementratio = 0.5, selection = :count, verbosity = 0)

fig = let fig = Figure(size = (900, 380))
    for (k, (p, title)) in enumerate(((chart, "ε = 1"), (strutt, "b = 0")))
        ax = Axis(fig[1, k]; xlabel = "δ [–]", ylabel = k == 1 ? "b [–]" : "ε [–]", title)
        MDBM.mdbmplot!(ax, MDBM.reconstruct(p); color = (:steelblue, 0.6))
        lines!(ax, MDBM.cubeoutlines(p)...; color = (:black, 0.4), linewidth = 0.4)
    end
    fig
end

# ## Check against Hill's method
#
# The delay equals the period. If a multiplier is ``+1``, the critical solution satisfies
# ``x(t-2\pi)=x(t)``, if it is ``-1``, ``x(t-2\pi)=-x(t)``: the delayed term becomes ``\pm b\,x(t)`` and
# the boundary is that of a Mathieu equation *without* delay and with the stiffness ``\delta\mp b``.
# These critical values are the eigenvalues of a truncated Fourier (Hill) matrix, a computation that
# shares nothing with the semi-discretization. The boundaries are straight lines with the slope
# ``\pm1`` in the plane ``(\delta, b)`` [Insperger and Stépán 2002].

function criticalstiffness(s; K = 20)                    # s = 0: multiplier +1,  s = 1/2: multiplier −1
    k = (-K:K) .+ s
    H = diagm(0 => complex.(k .^ 2, -κ .* k), 1 => fill(-ε / 2 + 0im, 2K), -1 => fill(-ε / 2 + 0im, 2K))
    λ = eigvals(H)
    return sort(real.(λ[abs.(imag.(λ)).<1e-8]))
end
plus, minus = criticalstiffness(0), criticalstiffness(1 / 2)

function boundaryerrors(r)
    p = MDBM.MDBMProblem((δ, b) -> margin(δ, ε, b, κ; r), (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5))
    MDBM.solve!(p, 40; abstol = 5e-4, refinementratio = 0.5, selection = :count, verbosity = 0)
    errors = Float64[]
    for (δ, b) in zip(MDBM.getinterpolatedsolution(p)...)
        μ = multipliers(δ, ε, b, κ; r)
        μ = μ[argmax(abs.(μ))]
        abs(imag(μ)) < 1e-8 || continue                  # a complex pair: a different kind of boundary
        push!(errors, real(μ) > 0 ? minimum(abs, plus .- (δ - b)) / √2 : minimum(abs, minus .- (δ + b)) / √2)
    end
    sort!(errors)
    return (largest = errors[end], p99 = errors[ceil(Int, 0.99end)], points = length(errors))
end
error_r20, error_r40 = boundaryerrors(20), boundaryerrors(40)

# The 99th percentile is the error of the semi-discretization, not of the bisection (tolerance
# ``5\cdot10^{-4}``): it falls by a factor of about four when ``r`` is doubled. The largest error
# belongs to a single point at a corner of the region, where two boundaries meet. A finer tolerance of the
# bisection would not give a better chart.
#
# Are all the parts there? At ``b=0`` the two sets of critical values must agree with the edges of the
# chart. Sorted, they bound the instability tongues, and every second interval is stable:

edges = [sort([plus; minus]); 5.0]                        # 5.0: end of the chart
stable = [(edges[i], edges[i+1]) for i in 1:length(edges)-1 if margin((edges[i] + edges[i+1]) / 2, ε, 0.0, κ) > 0]
found = map(stable) do (from, to)                         # is the interval covered by the chart?
    any(zip(MDBM.getinterpolatedsolution(chart)...)) do (δ, b)
        from <= δ <= to && abs(b) < 0.1
    end
end
collect(zip(stable, found))

# The very narrow first interval (width 0.03) is *not* in the chart: no point of the initial grid lies
# in it. It needs a finer grid, or an extra tick of the ``\delta`` axis at that place; the ticks need
# not be uniform.
#
# ## What it cost

finest = maximum(MDBM.getcubelevel(chart))
(eigenvalue_problems = length(chart.ccache), full_grid = (24 * 2^finest + 1) * (12 * 2^finest + 1))

# **Reference.** T. Insperger, G. Stépán: Stability chart for the delayed Mathieu equation,
# *Proc. R. Soc. Lond. A* 458 (2002) 1989–1998.
