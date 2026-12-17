# Stability chart of a delayed oscillator

This example puts the pieces together on an engineering problem: a stability chart computed
from an expensive black-box function, cheap constraints first, adaptive refinement, and a
quantity of interest stored only where it is needed.

```@setup dl
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## The model

A damped oscillator with delayed feedback and harmonic forcing (dimensionless form, time in
units of the natural period divided by 2π):

```math
\ddot x(t) + 2\zeta\,\dot x(t) + \delta\, x(t) = b\, x(t - \tau) + \cos(\Omega t),
\qquad \tau = 2\pi .
```

Wanted, in the plane of the stiffness parameter `δ` and the feedback gain `b`:

1. the region where the equilibrium is stable, inside a gain limit `|b| ≤ b_max`;
2. the amplitude of the forced response, in that region only.

Parameters: damping ratio `ζ = 0.05`, forcing frequency `Ω = 1.3`, `b_max = 1.2`.

## The functions

Stability is decided by the spectral radius `ρ` of the transition matrix of the
semi-discretized system over one delay (stable if `ρ < 1`). Each evaluation builds a matrix and
computes its eigenvalues — the kind of function for which the number of evaluations matters.

```@example dl
using LinearAlgebra

const ζ, Ω, τ, b_max = 0.05, 1.3, 2π, 1.2

function spectral_radius(δ, b; r = 24)        # zeroth-order semi-discretization, r steps per delay
    Δt = τ / (r + 0.5)                        # the delayed term is exact at mid-step: second order in Δt
    A = [0.0 1.0; -δ -2ζ]
    E = exp([A I; zeros(2, 4)] * Δt)          # [exp(AΔt)  ∫exp(As)ds; 0  I]
    P = E[1:2, 1:2]
    R = E[1:2, 3:4] * [0.0, b]                # effect of the delayed displacement
    Φ = zeros(r + 2, r + 2)                   # state: x, v, and r − 1 past displacements … x(t − τ)
    Φ[1:2, 1:2] = P
    Φ[1:2, end] = R
    Φ[3, 1] = 1.0
    for k in 4:r+2
        Φ[k, k-1] = 1.0
    end
    return maximum(abs, eigvals(Φ))
end

gain_limit(δ, b) = b_max - abs(b)                       # cheap
stability(δ, b)  = 1 - spectral_radius(δ, b)            # expensive
amplitude(δ, b)  = 1 / abs(-Ω^2 + 2ζ * im * Ω + δ - b * exp(-im * Ω * τ))
nothing # hide
```

Both conditions are written as `c ≥ 0`. `1 − ρ` is a continuous measure of the stability
margin, which lets the method interpolate the boundary; a yes/no answer would only allow
bisection.

## The problem

There is no equation: the result is a region. The constraints are given in the order of
their cost, so the eigenvalue problem is solved only inside the gain limit; the amplitude is
side data, computed only at stable points.

```@example dl
problem = MDBM.MDBMProblem(nothing, (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5);
                           constraint = (gain_limit, stability),
                           sidedata = (δ, b) -> amplitude(δ, b))

MDBM.solve!(problem, 40; abstol = 2e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
problem
```

The tolerance `2·10⁻³` applies to the position of the boundary in the `(δ, b)` plane. The
adaptive refinement resolves the boundary and its corners and leaves the interior coarse.

## The result

```@example dl
region = MDBM.reconstruct(problem)
amp = MDBM.interpolatesidedata(problem, region)

fig = Figure(size = (820, 420))
ax = Axis(fig[1, 1]; xlabel = "δ [–]", ylabel = "b [–]")
plt = MDBM.mdbmplot!(ax, region; color = log10.(amp), colormap = :viridis)
xs, ys = MDBM.cubeoutlines(problem)
lines!(ax, xs, ys; color = (:white, 0.35), linewidth = 0.3)
Colorbar(fig[1, 2], plt; label = "log₁₀ of the response amplitude [–]")
fig
```

The bright band is the resonance of the forced response; the n-cubes (thin lines) are small
along the stability boundary and large inside.

## Refining where the amplitude changes

The resonance peak is resolved only as finely as the large interior n-cubes allow. With
`sidedatatol` an n-cube is also split where the side data varies by more than the given amount
over its corners. The amplitude spans several decades, so its logarithm is compared
(`sidedatametric = log10`): `sidedatatol = 0.1` splits an n-cube over which the amplitude
changes by more than 26 %.

```@example dl
peak = MDBM.MDBMProblem(nothing, (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5);
                          constraint = (gain_limit, stability),
                          sidedata = (δ, b) -> amplitude(δ, b))
MDBM.solve!(peak, 40; abstol = 2e-3, refinementratio = 0.5, selection = :count,
            sidedatatol = 0.1, sidedatametric = log10, verbosity = 0)

region2 = MDBM.reconstruct(peak)
fig = Figure(size = (820, 420))
ax = Axis(fig[1, 1]; xlabel = "δ [–]", ylabel = "b [–]")
plt = MDBM.mdbmplot!(ax, region2; color = log10.(MDBM.interpolatesidedata(peak, region2)), colormap = :viridis)
xs, ys = MDBM.cubeoutlines(peak)
lines!(ax, xs, ys; color = (:white, 0.35), linewidth = 0.3)
Colorbar(fig[1, 2], plt; label = "log₁₀ of the response amplitude [–]")
fig
```

The n-cubes now concentrate around the resonance peak, and its largest value comes out about ten
times higher than on the coarse mesh. The stability boundary is the same, and the
amplitude is evaluated about 2.4 times as often:

```@example dl
(without = length(problem.sidecache), with_sidedatatol = length(peak.sidecache))
```

## What it cost

```@example dl
points_c1 = count(v -> !isnan(v[1]), values(problem.ccache))
points_c2 = count(v -> !isnan(v[2]), values(problem.ccache))
(gain_limit = points_c1, eigenvalue_problems = points_c2, amplitudes = length(problem.sidecache))
```

A brute-force grid with the cell size of the smallest n-cubes would need

```@example dl
finest = maximum(MDBM.getcubelevel(problem))
(24 * 2^finest + 1) * (12 * 2^finest + 1)
```

eigenvalue problems.

## Is the discretization fine enough?

The chart is a property of the *discretized* system. The number of intervals `r` is a
numerical parameter, and its effect should be checked like any other: compute the boundary
for two values and compare.

```@example dl
function boundary(r)
    p = MDBM.MDBMProblem((δ, b) -> 1 - spectral_radius(δ, b; r = r), (:δ => -1.0:0.25:5.0, :b => -1.2:0.3:1.2))
    MDBM.solve!(p, 40; abstol = 2e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
    MDBM.reconstruct(p)
end

fig = Figure(size = (820, 380))
ax = Axis(fig[1, 1]; xlabel = "δ [–]", ylabel = "b [–]")
for (r, col) in ((12, :orange), (24, :crimson), (48, :black))
    MDBM.mdbmplot!(ax, boundary(r); color = col, label = "r = $r")
end
axislegend(ax; position = :rb, merge = true)
fig
```

Where two curves cannot be told apart, the discretization error is below the plotting
accuracy; where they differ, it is larger than the tolerance of the bisection, and a finer mesh
in the parameter plane would not make the chart more accurate. The error of this
semi-discretization falls by a factor of four when `r` is doubled; it should be brought to the
level of the tolerance asked from the bisection, not far below and not far above.
