# Engineering examples of the paper. Included by engineering_run.jl, continuation.jl and the figure script.
using LinearAlgebra

# --- 1. Turning: stability lobes as two equations in three parameters -------------------------------------------
# m x'' + c x' + k x = K w (x(t-τ) - x(t)), τ = 60/n; n: spindle speed [rpm], w: depth of cut [mm], f: frequency [Hz]
const TURN = (fn=150.0, ζ=0.03, k=20.0e6, K=2.0e9)          # natural frequency [Hz], damping ratio [-], stiffness [N/m], cutting coefficient [N/m²]
const W0 = 1e3 * TURN.k / TURN.K                             # [mm]: depth of cut whose cutting stiffness equals k
function turning(n, w, f)
    ω = f / TURN.fn
    D = complex(1 - ω^2, 2TURN.ζ * ω) + w / W0 * (1 - cispi(-120f / n))          # divided by k
    return (real(D), imag(D))
end
const TURNBOX = (:n => 1800.0:900.0:18000.0, :w => 0.0:1.0:10.0, :f => 142.5:15.0:262.5)
const TURNTOL = (10.0, 0.01, 0.15)                           # rpm, mm, Hz

"Exact lobe through the neighbourhood of (n, ·, f): the point with the frequency f."
function exactlobe(n, f)
    ω = f / TURN.fn
    ŵ = ((1 - ω^2)^2 + (2TURN.ζ * ω)^2) / (2(ω^2 - 1))
    phase = mod(-angle(1 + complex(1 - ω^2, 2TURN.ζ * ω) / ŵ), 2π)
    j = round((120π * f / n - phase) / 2π)
    return (120π * f / (phase + 2π * j), ŵ * W0, f), Int(j)
end
"First-order distance from the nearest exact lobe; every parameter is divided by its tolerance."
function turningdistance(n, w, f)
    p, _ = exactlobe(n, f)
    q, _ = exactlobe(p[1], f + 1e-5)
    t = ((q .- p) ./ 1e-5) ./ TURNTOL
    d = ((n, w, f) .- p) ./ TURNTOL
    return norm(d .- (sum(d .* t) / sum(t .* t)) .* t)
end

# --- 2. Delayed Mathieu equation: stable region from the spectral radius of the monodromy matrix -----------------
# x'' + κ x' + (δ + ε cos t) x = b x(t - 2π); semi-discretization with r steps per period, second order in the step
const κ, ε = 0.1, 1.0
function multipliers(δ, b; r=80)
    h = 2π / r
    n = r + 2
    X = zeros(2r + 1, n)                                     # row r+1+i: x(t_i) as a function of the initial state
    X[r+1, 1] = 1
    for j in 1:r
        X[r+1-j, 2+j] = 1
    end
    v = zeros(n)
    v[2] = 1
    for i in 0:r-1
        A = [0.0 1.0; -(δ + ε * cos((i + 0.5) * h)) -κ]
        E = exp([A I; zeros(2, 4)] * h)                      # [exp(Ah)  ∫exp(As)ds; 0  I]
        x = X[r+1+i, :]
        delayed = b .* (X[i+1, :] .+ X[i+2, :]) ./ 2
        X[r+2+i, :] .= E[1, 1] .* x .+ E[1, 2] .* v .+ E[1, 4] .* delayed
        v .= E[2, 1] .* x .+ E[2, 2] .* v .+ E[2, 4] .* delayed
    end
    Φ = zeros(n, n)
    Φ[1, :] .= X[2r+1, :]
    Φ[2, :] .= v
    for j in 1:r
        Φ[2+j, :] .= X[2r+1-j, :]
    end
    return eigvals!(Φ)
end
margin(δ, b; r=80) = 1 - maximum(abs, multipliers(δ, b; r))
const MATHIEUBOX = (:δ => -1.0:0.125:5.0, :b => -1.5:0.125:1.5)        # with 0.25 a narrow strip at δ = -0.38 is missed

"Critical stiffness without delay (Hill's method); s = 0: multiplier +1, s = 1/2: multiplier -1."
function criticalstiffness(s; K=20)
    k = (-K:K) .+ s
    λ = eigvals(diagm(0 => complex.(k .^ 2, -κ .* k), 1 => fill(-ε / 2 + 0im, 2K), -1 => fill(-ε / 2 + 0im, 2K)))
    return sort(real.(λ[abs.(imag.(λ)).<1e-8]))
end

# --- 3. Shimmy of a towed wheel (Takács, Orosz, Stépán 2009, Eq. (31)): surface in four parameters ----------------
# V: towing speed, L: caster length, ω: frequency, z: damping ratio, all dimensionless; Σ: relaxation length
function shimmy(V, L, ω, z; Σ=1.8)
    λ = im * ω
    K = L - 1 - Σ                                            # multiplied into the braces: no pole on the line L = 1 + Σ
    braces = 2 / λ^2 * ((L - 1) * λ + 2 - ((L + 1) * λ + 2) * exp(-λ)) * K + 4z * V * L * (1 + Σ) * (2 + Σ * λ) +
             K^2 * (2Σ * z * V * λ + Σ + 4z * V) + K * (L + 1 + Σ) * (2Σ * z * V * λ + Σ - 4z * V) * exp(-λ)
    value = Σ * V^2 * λ^3 + 2V * (V + Σ * z) * λ^2 + (Σ + 4z * V) * λ + 2 - braces / (L^2 + 1 / 3 + Σ * (L^2 + 1 + Σ))
    return (real(value), imag(value))
end
const SHIMMYBOX = (:V => 0.04:0.04:0.6, :L => 0.03:0.5:7.03, :ω => 0.5:1.0:25.5)
const SHIMMYTOL = (1e-3, 1e-2, 1e-2)
const SHIMMYBOX4 = (:V => 0.1:0.05:0.6, :L => 0.03:1.0:7.03, :ω => 0.5:1.0:12.5, :ζ => 0.0:0.0125:0.05)
const SHIMMYTOL4 = (5e-3, 5e-2, 5e-2, 5e-4)

"First-order distance from the solution of `f(x...) = 0`, every parameter divided by its tolerance (central differences)."
function scaleddistance(f, x, tol)
    n = length(x)
    J = reduce(hcat, [(collect(f((x .+ 1e-6 .* tol .* ntuple(==(j), n))...)) .- collect(f((x .- 1e-6 .* tol .* ntuple(==(j), n))...))) ./ 2e-6 for j in 1:n])
    return norm(J' * ((J * J') \ collect(f(x...))))
end

# --- 4. Coupler curve of a four-bar linkage: two equations in (x, y, θ), θ cyclic [m, m, rad] -----------------------
const LINK = (g=4.0, r1=2.0, c=4.5, P=(2.0, 1.5))          # ground, crank, coupler; coupler point in the frame of the coupler [m]
function linkjoints(x, y, θ)
    s, k = sincos(θ)
    C = (x - LINK.P[1] * k + LINK.P[2] * s, y - LINK.P[1] * s - LINK.P[2] * k)
    return (C, (C[1] + LINK.c * k, C[2] + LINK.c * s))
end
function closure(x, y, θ, r2)
    C, E = linkjoints(x, y, θ)
    return (hypot(C...) - LINK.r1, hypot(E[1] - LINK.g, E[2]) - r2)
end
"Angle between coupler and rocker at least 45°."
function transmission(x, y, θ)
    C, E = linkjoints(x, y, θ)
    u, v = (C[1] - E[1], C[2] - E[2]), (LINK.g - E[1], -E[2])
    return cosd(45) - abs(u[1] * v[1] + u[2] * v[2]) / (hypot(u...) * hypot(v...))
end
