# Test problems of the paper: function, distance of a point from the exact solution set, initial mesh.
# Included by workprecision.jl, random.jl, overhead.jl, bruteforce.jl and the figure scripts.
using LinearAlgebra

const ζ, τ = 0.05, 2pi

# --- the six test problems of the paper (definitions of review1.jl) ---
bump(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
dbump(x, y) = abs(bump(x, y)) / hypot(0.9 * cos(3x) - 64 * (x - 0.31) * exp(-40 * (x - 0.31)^2), 1.0)
circle(x, y) = hypot(x, y) - 1.0
sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1.0
needle(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0
dneedle(x, y, z) = abs(needle(x, y, z)) * sqrt(x^2 + (4y)^2 + (4z)^2) / norm((x, 16y, 16z))
ring(x, y, z) = (sqrt(x^2 + y^2 + z^2) - 1.0, z - 0.3x)
function dring(x, y, z)
    nrm = hypot(0.3, 1.0)
    dp = (z - 0.3x) / nrm
    return hypot(dp, norm((x + 0.3dp / nrm, y, z - dp / nrm)) - 1.0)
end
Dfun(δ, b, ω) = (δ - ω^2 - b * cos(τ * ω), 2ζ * ω + b * sin(τ * ω))
function dD(δ, b, ω)
    J = [1.0 -cos(τ * ω) (-2ω + b * τ * sin(τ * ω)); 0.0 sin(τ * ω) (2ζ + b * τ * cos(τ * ω))]
    return norm(J' * ((J * J') \ collect(Dfun(δ, b, ω))))
end

# --- three problems with strongly direction-dependent resolution; distances exact up to rounding ---
const cx, cy = 0.0123, 0.0071
bis(g, a, b) = (for _ in 1:80; m = (a + b) / 2; (m == a || m == b) && break; g(m) > 0 ? (b = m) : (a = m); end; (a + b) / 2)
ellipse(x, y) = (x - cx)^2 + ((y - cy) / 0.04)^2 - 1
function dellipse(x, y; b=0.04)
    px, py = abs(x - cx), abs(y - cy)
    h(t) = (px / (1 + t))^2 + (b * py / (b^2 + t))^2 - 1
    if py == 0
        xs = px / (1 - b^2)
        return xs < 1 ? hypot(px - xs, b * sqrt(1 - xs^2)) : abs(px - 1)
    end
    t = bis(t -> -h(t), -b^2 + b * py * (1 - 1e-12), -b^2 + hypot(px, b * py) + 1)
    return abs(t) * hypot(px / (1 + t), py / (b^2 + t))
end
astroid(x, y) = sqrt(abs(x - cx)) + sqrt(abs(y - cy)) - 1
function dastroid(x, y)
    px, py = abs(x - cx), abs(y - cy)
    s = bis(s -> s^3 - px * s - (1 - s)^3 + py * (1 - s), 0.0, 1.0)
    return hypot(s^2 - px, (1 - s)^2 - py)
end
chirp(x, y) = y - sin(1 / x)
function dchirp(x, y)
    q(t) = hypot(t - x, sin(1 / t) - y)
    r = abs(y - sin(1 / x))
    s = -cos(1 / x) / x^2
    if r < 0.02 * x^4 * (1 + s^2)              # far below the radius of curvature: Newton
        t = x + (y - sin(1 / x)) * s / (1 + s^2)
        for _ in 1:3
            st = -cos(1 / t) / t^2
            t -= ((t - x) + (sin(1 / t) - y) * st) / (1 + st^2)
        end
        return min(q(t), r)
    end
    us = range(1 / min(x + r, 1.3), 1 / max(x - r, 0.04); length=400)      # samples, then golden section
    k = argmin([q(1 / u) for u in us])
    a, b = us[max(k - 1, 1)], us[min(k + 1, end)]
    for _ in 1:90
        c, d = b - 0.6180339887 * (b - a), a + 0.6180339887 * (b - a)
        q(1 / c) < q(1 / d) ? (b = d) : (a = c)
    end
    return q(2 / (a + b))
end

# --- the same problems turned against the axes; the (first-order) distance is invariant under the rotation ---
turned(f, deg) = (x, y) -> (c = cosd(deg); s = sind(deg); f(c * x + s * y, c * y - s * x))
diagonal(f) = (x, y, z) -> f((x + y + z) / √3, (x - y) / √2, (x + y - 2z) / √6)                # first local axis along (1,1,1)

const G2 = (-1.5:0.25:1.5, -1.5:0.25:1.5)
const P2 = (-2.0:0.5:2.0, -2.0:0.5:2.0)
const P3 = ntuple(_ -> -2.0:0.5:2.0, 3)
const T = 10.0 .^ (-1:-0.5:-6)
const T3 = 10.0 .^ (-1:-0.25:-3.5)
const PROBLEMS = (
    (name="peak", f=bump, d=dbump, axes=P2, steps=0:10, tols=T),
    (name="needle", f=needle, d=dneedle, axes=P3, steps=0:6, tols=T3),
    (name="circle", f=circle, d=(x, y) -> abs(circle(x, y)), axes=(-2.0:1.0:2.0, -2.0:1.0:2.0), steps=0:10, tols=T),
    (name="sphere", f=sphere, d=(x, y, z) -> abs(sphere(x, y, z)), axes=ntuple(_ -> -2.0:1.0:2.0, 3), steps=0:6, tols=T3),
    (name="ring", f=ring, d=dring, axes=ntuple(_ -> -2.0:1.0:2.0, 3), steps=0:9, tols=10.0 .^ (-1:-0.5:-5)),
    (name="dcurves", f=Dfun, d=dD, axes=(-1.0:0.5:5.0, -1.5:0.5:1.5, 0.0625:0.125:2.5625), steps=0:6, tols=10.0 .^ (-1:-0.5:-5)),
    (name="ellipse", f=ellipse, d=dellipse, axes=G2, steps=0:12, tols=T),
    (name="cusps", f=astroid, d=dastroid, axes=G2, steps=0:12, tols=T),
    (name="chirp", f=chirp, d=dchirp, axes=(0.05:0.05:1, -1.55:0.1:1.55), steps=0:11, tols=T),
    (name="ellipse10", f=turned(ellipse, 10), d=turned(dellipse, 10), axes=G2, steps=0:12, tols=T),
    (name="ellipse30", f=turned(ellipse, 30), d=turned(dellipse, 30), axes=G2, steps=0:12, tols=T),
    (name="ellipse45", f=turned(ellipse, 45), d=turned(dellipse, 45), axes=G2, steps=0:12, tols=T),
    (name="peak30", f=turned(bump, 30), d=turned(dbump, 30), axes=P2, steps=0:10, tols=T),
    (name="needle111", f=diagonal(needle), d=diagonal(dneedle), axes=P3, steps=0:6, tols=T3),
)
problem(name) = PROBLEMS[findfirst(q -> q.name == name, PROBLEMS)]

# settings of all adaptive runs of the paper; none of the test functions has a jump
adaptive(tol; directions=:auto) = (abstol=tol, directions, refinementratio=0.5, selection=:count, jumpcheck=0, verbosity=0, warnings=false)

function distances(points, d)
    e = zeros(length(points))
    Threads.@threads for i in eachindex(e)
        e[i] = d(points[i]...)
    end
    return e
end
cubepoints(m) = collect(zip(MDBM.getinterpolatedsolution(m)...))
