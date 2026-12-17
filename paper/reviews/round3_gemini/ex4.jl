import MultiDimensionalBisectionMethod as MDBM

const ν = 0.33
const κ = sqrt(2 * (1 - ν) / (1 - 2ν))

C_entire(u) = u >= 0 ? cos(sqrt(u)) : cosh(sqrt(-u))
function S_entire(u)
abs(u) < 1e-12 && return 1.0 - u / 6
return u > 0 ? (r = sqrt(u); sin(r) / r) : (r = sqrt(-u); sinh(r) / r)
end

function lamb_symmetric(ξ, Ω)
α2 = (Ω / κ)^2 - ξ^2
β2 = Ω^2 - ξ^2
return (β2 - ξ^2)^2 * C_entire(α2) * S_entire(β2) + 4 * ξ^2 * α2 * S_entire(α2) * C_entire(β2)
end

prob = MDBM.MDBMProblem(lamb_symmetric, (:ξ => 0.0:0.25:8.0, :Ω => 0.05:0.25:8.0))
MDBM.solve!(prob, 50; abstol=1e-3, refinementratio=0.5, selection=:count, verbosity=0)

ξ, Ω = MDBM.getinterpolatedsolution(prob)
G = MDBM.getinterpolatedgradient(prob)
cg = [-g[1, 1] / g[2, 1] for g in G] # group velocity dΩ/dξ

# Check 1: cutoff frequencies near ξ = 0
cutoffs_exact = sort([π, 2π, κ * π / 2])
cutoffs_found = [Ω[i] for i in eachindex(ξ) if ξ[i] < 0.01]
cutoff_err = maximum(c -> minimum(abs, cutoffs_found .- c), cutoffs_exact)

# Check 2: Rayleigh wave speed asymptote of S0 at ξ ≈ 8
s0_hi = [Ω[i] / ξ[i] for i in eachindex(ξ) if ξ[i] > 7.5 && Ω[i] < 8.0 && Ω[i] / ξ[i] < 1.0]
cR_approx = sum(s0_hi) / length(s0_hi)
rayleigh_res = (2 - cR_approx^2)^2 - 4 * sqrt(1 - cR_approx^2) * sqrt(1 - cR_approx^2 / κ^2)

# Check 3: backward-wave region (c_g < 0) on S1
backward = [i for i in eachindex(cg) if cg[i] < -0.02 && 0.1 < ξ[i] < 1.5 && 2.5 < Ω[i] < 3.5]
println("Cutoff err = ", round(cutoff_err; sigdigits=3),
", Rayleigh residual = ", round(abs(rayleigh_res); sigdigits=3),
", backward-wave points on S1 = ", length(backward))

