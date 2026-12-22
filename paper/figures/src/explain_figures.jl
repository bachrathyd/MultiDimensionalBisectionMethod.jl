# Explanatory figures of the manuscript (how the method works). Everything that can be computed
# with the package is computed with it; the sketches of single n-cubes use the formulas of the fit.
# Run:  julia --project=paper/figures -t 4 paper/figures/src/explain_figures.jl [name ...]
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie, LinearAlgebra, Printf

const OUT = joinpath(@__DIR__, "..", "out")
set_theme!(Theme(fontsize=22, Axis=(xgridvisible=false, ygridvisible=false), Axis3=(xgridvisible=false, ygridvisible=false, zgridvisible=false, xspinesvisible=false, yspinesvisible=false, zspinesvisible=false)))
function savefig(name, fig)
    save(joinpath(OUT, name * ".png"), fig; px_per_unit=2)
    save(joinpath(OUT, name * ".pdf"), fig)
    println("saved ", name)
end
include(joinpath(@__DIR__, "..", "..", "..", "examples", "sidedata_delayed_oscillator.jl"))   # delayed-oscillator functions
const POS, NEG = :firebrick, :royalblue
bare!(ax) = (hidedecorations!(ax); hidespines!(ax))
square!(ax; x0=-1.0, y0=-1.0, s=2.0, kw...) = lines!(ax, [x0, x0 + s, x0 + s, x0, x0], [y0, y0, y0 + s, y0 + s, y0]; color=:black, kw...)

"Linear fit on the corners of [-1,1]^n: mean value and gradient (the closed-form pseudoinverse)."
function cornerfit(f, n)
    corners = [ntuple(d -> ((b >> (d - 1)) & 1) == 1 ? 1.0 : -1.0, n) for b in 0:2^n-1]
    v = [f(c...) for c in corners]
    fbar = sum(v) / 2^n
    g = [sum(c[d] * vi for (c, vi) in zip(corners, v)) / 2^n for d in 1:n]
    return fbar, g, corners, v
end
"Zero line of fbar + g·ξ in the plane, clipped to |ξ| <= lim."
function fitline(fbar, g; lim=1.6)
    p0 = -fbar * g / dot(g, g)
    t = [-g[2], g[1]] / norm(g)
    return [Point2f(p0 .+ s .* t) for s in (-lim, lim)], Point2f(p0)
end
"Zero contour of f on a grid as line segments (for drawing the exact curve)."
function zerocurve!(ax, f; xr=range(-1.6, 1.6; length=241), yr=xr, kw...)
    z = [f(x, y) for x in xr, y in yr]
    contour!(ax, xr, yr, z; levels=[0.0], kw...)
end

# ---------------------------------------------------------------------------------------------
function fig_bisection()
    fig = Figure(size=(1100, 400))
    # (a) one root, interval halving
    f(x) = 0.08 * (x - 0.3)^3 + 0.6 * (x - 0.3) + 0.15
    ax = Axis(fig[1, 1]; title="(a) bisection
", xlabel="x [–]", ylabel="f(x) [–]")
    xs = range(-2, 2; length=200)
    lines!(ax, xs, f.(xs); color=:black)
    hlines!(ax, [0]; color=:gray)
    a, b = -2.0, 2.0
    for k in 0:3
        y = -2.75 - 0.45k
        lines!(ax, [a, b], [y, y]; color=:black, linewidth=3)
        scatter!(ax, [a, b], [y, y]; color=[f(a) > 0 ? POS : NEG, f(b) > 0 ? POS : NEG], markersize=11)
        c = (a + b) / 2
        f(c) * f(a) > 0 ? (a = c) : (b = c)
    end
    text!(ax, -1.95, -3.0; text="bracketing\ninterval,\nhalved", align=(:left, :top), fontsize=18)
    ylims!(ax, -4.7, 2.2)
    # (b) several roots on an initial mesh
    xd, dd = 0.75, 0.1                              # two close roots between two ticks: no sign change at the ticks
    g(x) = (1.15sin(2.2x + 0.35) + 0.25x) * ((x - xd)^2 - dd^2) / ((x - xd)^2 + 0.05)
    ax = Axis(fig[1, 2]; title="(b) several roots:
initial mesh", xlabel="x [–]", ylabel="f(x) [–]")
    lines!(ax, xs, g.(xs); color=:black)
    hlines!(ax, [0]; color=:gray)
    ticks = range(-2, 2; length=9)
    for (l, r) in zip(ticks[1:end-1], ticks[2:end])
        g(l) * g(r) <= 0 && poly!(ax, Rect(l, -1.7, r - l, 3.4); color=(:orange, 0.25))
    end
    scatter!(ax, ticks, zeros(9); color=[g(t) > 0 ? POS : NEG for t in ticks], markersize=11)
    scatter!(ax, [xd - dd, xd + dd], [0.0, 0.0]; color=:white, strokecolor=:black, strokewidth=2, markersize=13)
    text!(ax, xd, -0.25; text="two roots:\nmissed", align=(:center, :top), fontsize=18)
    text!(ax, -1.95, 1.75; text="shaded: sign change", fontsize=18)
    ylims!(ax, -1.9, 2.2)
    # (c) one equation in two parameters: computed with the package
    h(x, y) = (x - 0.15)^2 / 1.6 + (y + 0.1)^2 - 1.1
    ax = Axis(fig[1, 3]; title="(c) curve in the plane:
bracketing squares", xlabel="x [–]", ylabel="y [–]", aspect=DataAspect())
    m = MDBM.MDBMProblem(h, (:x => -2.0:1.0:2.0, :y => -2.0:1.0:2.0))
    MDBM.solve!(m, 1; verbosity=0, jumpcheck=0, interpolationorder=0, neighbourcheck=:never)
    xo, yo = MDBM.cubeoutlines(m)
    for nc in m.ncubes
        x0, y0 = MDBM.coordinates(m.core, nc.corner)
        poly!(ax, Rect(x0, y0, 0.5, 0.5); color=(:orange, 0.3))
    end
    lines!(ax, xo, yo; color=:black, linewidth=0.7)
    for t in -2:1:2
        lines!(ax, [t, t], [-2, 2]; color=(:gray, 0.5), linewidth=0.5)
        lines!(ax, [-2, 2], [t, t]; color=(:gray, 0.5), linewidth=0.5)
    end
    zerocurve!(ax, h; xr=range(-2, 2; length=301), color=:black, linewidth=1.5)
    xe, ye = MDBM.getevaluatedpoints(m)
    scatter!(ax, xe, ye; color=[h(x, y) > 0 ? POS : NEG for (x, y) in zip(xe, ye)], markersize=7)
    limits!(ax, -2.1, 2.1, -2.1, 2.1)
    savefig("fig_bisection", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_fit()
    fig = Figure(size=(1100, 420))
    # (a) one equation in a square
    f1(x, y) = y - 0.45 * x^2 - 0.55 * x + 0.05
    fb, g, corners, v = cornerfit(f1, 2)
    ax = Axis(fig[1, 1]; title="(a) one equation: fitted line,\nclosest point, gradient", aspect=DataAspect())
    bare!(ax); square!(ax)
    zerocurve!(ax, f1; color=(:black, 0.45), linewidth=1.5)
    seg, p = fitline(fb, g)
    lines!(ax, seg; color=:crimson, linewidth=2.5)
    scatter!(ax, [Point2f(c) for c in corners]; color=[x > 0 ? POS : NEG for x in v], markersize=15)
    for (c, x) in zip(corners, v)                       # the fitted line leaves the square at the upper right corner: that label stands to the left of it
        right = c[1] > 0 && c[2] < 0
        text!(ax, c[1] + (c == (1.0, 1.0) ? 0.0 : 0.07sign(c[1])), c[2] + 0.09sign(c[2]); text=@sprintf("%+.2f", x), align=(right ? :left : :right, c[2] > 0 ? :bottom : :top), fontsize=19)
    end
    scatter!(ax, [Point2f(0, 0)]; color=:black, marker=:cross, markersize=14)
    lines!(ax, [Point2f(0, 0), p]; color=:black, linestyle=:dash)
    scatter!(ax, [p]; color=:crimson, markersize=16)
    arrows2d!(ax, [p], [Vec2f(0.55 .* g ./ norm(g))]; color=:forestgreen, shaftwidth=3, tipwidth=12, tiplength=14)
    text!(ax, p[1] + 0.62 * g[1] / norm(g), p[2] + 0.62 * g[2] / norm(g); text="gradient", color=:forestgreen, fontsize=19, align=(:left, :top), offset=(16, 6))
    limits!(ax, -1.75, 1.75, -1.75, 1.75)
    # (b) two equations in a square
    f2(x, y) = x + 0.3 * y^2 + 0.35 * y - 0.25
    fb2, g2, _, _ = cornerfit(f2, 2)
    ax = Axis(fig[1, 2]; title="(b) two equations:\ncommon point of the two fitted lines", aspect=DataAspect())
    bare!(ax); square!(ax)
    zerocurve!(ax, f1; color=(:crimson, 0.4), linewidth=1.5)
    zerocurve!(ax, f2; color=(:royalblue, 0.4), linewidth=1.5)
    lines!(ax, fitline(fb, g)[1]; color=:crimson, linewidth=2.5)
    lines!(ax, fitline(fb2, g2)[1]; color=:royalblue, linewidth=2.5)
    G = hcat(g, g2)
    ξ = -G * ((G' * G) \ [fb, fb2])
    scatter!(ax, [Point2f(0, 0)]; color=:black, marker=:cross, markersize=14)
    scatter!(ax, [Point2f(ξ)]; color=:black, markersize=17)
    arrows2d!(ax, [Point2f(ξ), Point2f(ξ)], [Vec2f(0.5 .* g ./ norm(g)), Vec2f(0.5 .* g2 ./ norm(g2))]; color=[:crimson, :royalblue], shaftwidth=3, tipwidth=12, tiplength=14)
    limits!(ax, -1.75, 1.75, -1.75, 1.75)
    # (c) two equations in a cube: line, closest point to the centre
    # two nearly vertical planes at 120° to each other: their common line is almost vertical
    h1(x, y, z) = x + 0.12z - 0.3 + 0.1 * x * y
    h2(x, y, z) = -0.5x + 0.866y - 0.1z - 0.3 - 0.08 * z^2
    a1, n1, _, _ = cornerfit(h1, 3)
    a2, n2, _, _ = cornerfit(h2, 3)
    ax3 = Axis3(fig[1, 3]; title="(c) two equations in a cube:\nline, closest point to the centre", aspect=:data, azimuth=-0.75, elevation=0.3)
    hidedecorations!(ax3)
    for (i, j) in ((1, 2), (1, 3), (2, 4), (3, 4), (5, 6), (5, 7), (6, 8), (7, 8), (1, 5), (2, 6), (3, 7), (4, 8))
        c = [(((b >> 0) & 1) * 2 - 1, ((b >> 1) & 1) * 2 - 1, ((b >> 2) & 1) * 2 - 1) for b in 0:7]
        lines!(ax3, [Point3f(c[i]), Point3f(c[j])]; color=:black, linewidth=1)
    end
    function plane!(a, n, col)                      # fitted plane a + n·ξ = 0, drawn over two parameters
        k = argmax(abs.(n)); o = setdiff(1:3, k)
        pts = Point3f[]
        for s in (-1.0, 1.0), t in (-1.0, 1.0)
            q = zeros(3); q[o[1]] = s; q[o[2]] = t; q[k] = -(a + n[o[1]] * s + n[o[2]] * t) / n[k]
            push!(pts, Point3f(q))
        end
        mesh!(ax3, pts, [1 2 3; 2 4 3]; color=(col, 0.3), transparency=true, shading=NoShading)
    end
    plane!(a1, n1, :crimson); plane!(a2, n2, :royalblue)
    G3 = hcat(n1, n2)
    ξ3 = -G3 * ((G3' * G3) \ [a1, a2])
    dir = normalize(cross(n1, n2))
    lines!(ax3, [Point3f(ξ3 .- 1.6 .* dir), Point3f(ξ3 .+ 1.6 .* dir)]; color=:black, linewidth=3)
    scatter!(ax3, [Point3f(0, 0, 0)]; color=:black, marker=:cross, markersize=14)
    lines!(ax3, [Point3f(0, 0, 0), Point3f(ξ3)]; color=:black, linestyle=:dash)
    scatter!(ax3, [Point3f(ξ3)]; color=:black, markersize=17)
    lines!(ax3, [Point3f(ξ3), Point3f(ξ3 .+ 0.6 .* normalize(n1))]; color=:crimson, linewidth=3)
    lines!(ax3, [Point3f(ξ3), Point3f(ξ3 .+ 0.6 .* normalize(n2))]; color=:royalblue, linewidth=3)
    savefig("fig_fit", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_acceptance()
    fig = Figure(size=(1100, 480))
    cases = (("(a) through the middle:\npoint inside", (0.25, [0.6, 1.0])), ("(b) cuts a corner: closest point\noutside the n-cube, kept", (-1.3, [0.6, 0.8])),
        ("(c) misses the n-cube:\nrejected", (-2.3, [0.6, 0.8])))
    θ = range(0, 2π; length=400)
    pnorm(p, r) = [Point2f(r * sign(cos(t)) * abs(cos(t))^(2 / p), r * sign(sin(t)) * abs(sin(t))^(2 / p)) for t in θ]
    for (k, (title, (fb, g))) in enumerate(cases)
        ax = Axis(fig[1, k]; title=title, aspect=DataAspect()); bare!(ax)
        poly!(ax, Rect(-1, -1, 2, 2); color=(:gray, 0.12), strokecolor=:black, strokewidth=1.5)
        lines!(ax, pnorm(2, 1.5); color=:forestgreen, linestyle=:dash, label="‖ξ‖₂ = 1.5")
        lines!(ax, pnorm(20, 1.5); color=:darkorange, label="‖ξ‖₂₀ = 1.5 (default)")
        lines!(ax, pnorm(2, sqrt(2)); color=(:forestgreen, 0.5), linestyle=:dot, label="‖ξ‖₂ = √2 (corners)")
        seg, p = fitline(fb, g; lim=3.0)
        lines!(ax, seg; color=:crimson, linewidth=2.5)
        scatter!(ax, [Point2f(0, 0)]; color=:black, marker=:cross, markersize=14)
        lines!(ax, [Point2f(0, 0), p]; color=:black, linestyle=:dash)
        scatter!(ax, [p]; color=:crimson, markersize=16)
        text!(ax, -1.95, -2.05; text=@sprintf("‖ξ*‖₂ = %.2f,  ‖ξ*‖∞ = %.2f", norm(p), maximum(abs, p)), fontsize=19)
        limits!(ax, -2.1, 2.1, -2.2, 2.1)
        k == 3 && Legend(fig[2, 1:3], ax; orientation=:horizontal, framevisible=false, labelsize=19, patchsize=(34, 12), tellwidth=false)   # below the panels: inside panel (c) it covered the norms
    end
    rowgap!(fig.layout, 1, 4)
    savefig("fig_acceptance", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_neighbourhoods()
    fig = Figure(size=(1100, 400))
    f(x, y) = y - 0.5x - 0.2 - 0.15 * x^2
    for (k, (title, cells)) in enumerate((("(a) all touching\n(3ⁿ − 1)", [(i, j) for i in -1:1, j in -1:1 if (i, j) != (0, 0)]),
        ("(b) facing\n(2n)", [(-1, 0), (1, 0), (0, -1), (0, 1)]), ("(c) across faces\nwith a sign change", nothing)))
        ax = Axis(fig[1, k]; title=title, aspect=DataAspect()); bare!(ax)
        if cells === nothing
            cells = Tuple{Int,Int}[]
            sgn(x, y) = f(x, y) > 0
            sgn(-1, -1) != sgn(-1, 1) && push!(cells, (-1, 0))
            sgn(1, -1) != sgn(1, 1) && push!(cells, (1, 0))
            sgn(-1, -1) != sgn(1, -1) && push!(cells, (0, -1))
            sgn(-1, 1) != sgn(1, 1) && push!(cells, (0, 1))
        end
        for (i, j) in cells
            poly!(ax, Rect(-1 + 2i, -1 + 2j, 2, 2); color=(:orange, 0.35))
        end
        poly!(ax, Rect(-1, -1, 2, 2); color=(:gray, 0.25))
        for t in (-3, -1, 1, 3)
            lines!(ax, [t, t], [-3, 3]; color=:black, linewidth=0.8)
            lines!(ax, [-3, 3], [t, t]; color=:black, linewidth=0.8)
        end
        zerocurve!(ax, f; xr=range(-3, 3; length=301), color=:black, linewidth=2)
        scatter!(ax, [Point2f(x, y) for x in (-1, 1), y in (-1, 1)][:]; color=[f(x, y) > 0 ? POS : NEG for x in (-1, 1), y in (-1, 1)][:], markersize=14)
        limits!(ax, -3.1, 3.1, -3.1, 3.1)
    end
    # (d) two equations in 3D: the line leaves through the faces on which both equations change sign
    ax3 = Axis3(fig[1, 4]; title="(d) curve in 3D\n(two equations)", aspect=:data, azimuth=1.0, elevation=0.3)
    hidedecorations!(ax3)
    cube(c; kw...) = begin
        v = [Point3f(c .+ (((b >> 0) & 1) * 2 - 1, ((b >> 1) & 1) * 2 - 1, ((b >> 2) & 1) * 2 - 1)) for b in 0:7]
        for (i, j) in ((1, 2), (1, 3), (2, 4), (3, 4), (5, 6), (5, 7), (6, 8), (7, 8), (1, 5), (2, 6), (3, 7), (4, 8))
            lines!(ax3, [v[i], v[j]]; kw...)
        end
    end
    cube((0, 0, 0); color=:black, linewidth=1.5)
    p0, d = [0.1, -0.2, 0.15], normalize([1.0, 0.25, 0.2])
    for s in (-1, 1)                                   # the two faces x = ±1 are crossed
        cube((2s, 0, 0); color=(:darkorange, 0.9), linewidth=1)
        t = (s - p0[1]) / d[1]
        scatter!(ax3, [Point3f(p0 .+ t .* d)]; color=:crimson, markersize=14)
        mesh!(ax3, [Point3f(s, -1, -1), Point3f(s, 1, -1), Point3f(s, -1, 1), Point3f(s, 1, 1)], [1 2 3; 2 4 3]; color=(:orange, 0.35), transparency=true, shading=NoShading)
    end
    lines!(ax3, [Point3f(p0 .- 3.2 .* d), Point3f(p0 .+ 3.2 .* d)]; color=:black, linewidth=3)
    savefig("fig_neighbourhoods", fig)
end

# ---------------------------------------------------------------------------------------------
# disc with a thin arm: the coarse mesh finds the disc, the arm only through the neighbour check
arm(x, y) = min(hypot(x + 0.9, y + 0.2) - 0.75, ((x - 0.3) / 1.5)^2 + ((y - 0.1 - 0.3 * (x - 0.3)) / 0.07)^2 - 1)
function fig_neighbourschedule()
    fig = Figure(size=(1100, 400))
    for (k, (nb, title)) in enumerate(((:never, "(a) no neighbour check"), (:end, "(b) check after the last step"), (:every, "(c) check after every step")))
        m = MDBM.solve!(MDBM.MDBMProblem(arm, (:x => -2.0:1.0:2.0, :y => -2.0:1.0:2.0)), 6; verbosity=0, neighbourcheck=nb, jumpcheck=0)   # the arm is so steep that the test takes its root for a jump
        ax = Axis(fig[1, k]; title="$title\n$(length(m.fcache)) evaluations", aspect=DataAspect(), xlabel="x [–]", ylabel=k == 1 ? "y [–]" : "")
        xe, ye = MDBM.getevaluatedpoints(m)
        scatter!(ax, xe, ye; color=(:black, 0.55), markersize=2.5)
        MDBM.mdbmplot!(ax, MDBM.reconstruct(m); color=:crimson, linewidth=1.6)
        limits!(ax, -2.1, 2.1, -1.3, 1.3)
    end
    savefig("fig_neighbourschedule", fig)
end

# ---------------------------------------------------------------------------------------------
# what the error indicators measure, on one parent n-cube and its children
function fig_indicator_sketch()
    f(x, y) = y - 0.55 * x^2 - 0.25 * x + 0.3
    fig = Figure(size=(1100, 430))
    fb, g, corners, v = cornerfit(f, 2)
    # (a) corner residual
    ax = Axis(fig[1, 1]; title="(a) corner residual:\nfit against the corner values", aspect=DataAspect()); bare!(ax)
    square!(ax); zerocurve!(ax, f; color=(:black, 0.45), linewidth=1.5)
    lines!(ax, fitline(fb, g)[1]; color=:crimson, linewidth=2.5)
    for (c, x) in zip(corners, v)
        fit = fb + dot(g, collect(c))
        scatter!(ax, [Point2f(c)]; color=x > 0 ? POS : NEG, markersize=15)
        text!(ax, c[1] + 0.08sign(c[1]), c[2] + 0.08sign(c[2]); text=@sprintf("f = %+.2f\nfit %+.2f", x, fit), align=(c[1] > 0 ? :left : :right, c[2] > 0 ? :bottom : :top), fontsize=18)
    end
    limits!(ax, -2.2, 2.2, -1.9, 1.9)
    # children: fits in the two halves that the curve crosses most clearly (all four are drawn)
    child(cx, cy) = begin
        fc(x, y) = f(cx + x / 2, cy + y / 2)
        fbc, gc, _, _ = cornerfit(fc, 2)
        seg, p = fitline(fbc, gc; lim=1.25)
        ([Point2f(cx + q[1] / 2, cy + q[2] / 2) for q in seg], Point2f(cx + p[1] / 2, cy + p[2] / 2), fbc, gc)
    end
    pseg, pp = fitline(fb, g)
    for (k, title) in enumerate(("(b) parent–child point:\nparent's point to child's line", "(c) parent–child model:\nlargest gap inside the child"))
        ax = Axis(fig[1, k+1]; title=title, aspect=DataAspect()); bare!(ax)
        square!(ax); lines!(ax, [0, 0], [-1, 1]; color=:black, linewidth=0.7); lines!(ax, [-1, 1], [0, 0]; color=:black, linewidth=0.7)
        zerocurve!(ax, f; color=(:black, 0.45), linewidth=1.5)
        lines!(ax, pseg; color=:crimson, linewidth=2, linestyle=:dash)
        for (cx, cy) in ((-0.5, -0.5), (0.5, -0.5), (-0.5, 0.5), (0.5, 0.5))
            seg, p, fbc, gc = child(cx, cy)
            norm(collect(p) .- [cx, cy], Inf) < 0.75 || continue          # children that are kept
            lines!(ax, seg; color=:royalblue, linewidth=2.5)
            if k == 1
                # foot of the parent's point on the child's line
                ξp = 2 .* (collect(pp) .- [cx, cy])
                foot = ξp .- (fbc + dot(gc, ξp)) .* gc ./ dot(gc, gc)
                q = Point2f(cx + foot[1] / 2, cy + foot[2] / 2)
                lines!(ax, [pp, q]; color=:forestgreen, linewidth=3)
            else
                # gap between parent's and child's line along the child's edges: shade between the two lines in the child
                xs = range(cx - 0.5, cx + 0.5; length=30)
                ypar = [-(fb + g[1] * x) / g[2] for x in xs]
                ych = [cy + (-(fbc + gc[1] * 2 * (x - cx)) / gc[2]) / 2 for x in xs]
                band!(ax, xs, ypar, ych; color=(:forestgreen, 0.45))
            end
        end
        scatter!(ax, [pp]; color=:crimson, markersize=15)
        limits!(ax, -1.5, 1.5, -1.3, 1.3)
    end
    savefig("fig_indicator_sketch", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_balancing()
    # The curve with a peak: without any safeguard the indicator leaves coarse n-cubes next to fine ones on the
    # flank of the peak. (On a curve whose curvature changes gradually, e.g. |x|^6 + |y|^6 = 1, the three meshes
    # are practically the same: 1376 / 1376 / 1384 n-cubes at a tolerance of 1e-5.)
    f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
    df(x, y) = hypot(0.9 * cos(3x) - 64 * (x - 0.31) * exp(-40 * (x - 0.31)^2), 1.0)
    fig = Figure(size=(1100, 430))
    for (k, (md, title)) in enumerate(((0, "(a) no grading
"), (2, "(b) at most 2 levels
between neighbours"), (1, "(c) at most 1 level
(2:1 grading)")))
        m = MDBM.solve!(MDBM.MDBMProblem(f, (:x => -2.0:0.5:2.0, :y => -2.0:0.5:2.0)), 80; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=1e-4, selection=:count,
            maxleveldiff=md, inheritederror=0.0, directions=:all)
        x, y = MDBM.getinterpolatedsolution(m)
        err = maximum(abs.(f.(x, y)) ./ df.(x, y))
        lv = MDBM.getcubelevel(m)
        ax = Axis(fig[1, k]; title=@sprintf("%s
%d evaluations
error %.1e", title, length(m.fcache), err), aspect=DataAspect(), xlabel="x [–]", ylabel=k == 1 ? "y [–]" : "")
        xo, yo = MDBM.cubeoutlines(m)
        lines!(ax, xo, yo; color=:black, linewidth=0.6)
        MDBM.mdbmplot!(ax, MDBM.reconstruct(m); color=:crimson, linewidth=1.5)
        limits!(ax, 0.4, 0.95, 0.12, 0.67)
        println("balancing maxleveldiff=$md: cubes=", length(m.ncubes), " evals=", length(m.fcache), " err=", err, " levels ", extrema(lv))
    end
    savefig("fig_balancing", fig)
end

# ---------------------------------------------------------------------------------------------
# reconstruction inside one n-cube: points on the faces of every dimension and the simplices between them
function onecube(f, n; order=1)
    m = MDBM.MDBMProblem(f, ntuple(_ -> [-1.0, 1.0], n))
    MDBM.interpolate!(m; interpolationorder=order)
    return m, MDBM.reconstruct(m)
end
function wirecube!(ax3; kw...)
    v = [Point3f(((b >> 0) & 1) * 2 - 1, ((b >> 1) & 1) * 2 - 1, ((b >> 2) & 1) * 2 - 1) for b in 0:7]
    for (i, j) in ((1, 2), (1, 3), (2, 4), (3, 4), (5, 6), (5, 7), (6, 8), (7, 8), (1, 5), (2, 6), (3, 7), (4, 8))
        lines!(ax3, [v[i], v[j]]; kw...)
    end
end
const LEVELCOLOR = Dict(0 => :black, 1 => :dodgerblue, 2 => :forestgreen, 3 => :crimson)
function fig_chains()
    fig = Figure(size=(1500, 450))
    for (k, t) in enumerate(("(a) curve in a square", "(b) ambiguous square:\nfour edges with a sign change", "(c) surface in a cube", "(d) curve in a cube\n(two equations)"))
        Label(fig[1, k], t; font=:bold, tellwidth=false, valign=:bottom)
    end
    # (a) line through a square
    f(x, y) = y - 0.4x - 0.25 - 0.1 * x * y
    m, R = onecube(f, 2)
    ax = Axis(fig[2, 1]; aspect=DataAspect()); bare!(ax); square!(ax)
    scatter!(ax, [Point2f(x, y) for x in (-1, 1), y in (-1, 1)][:]; color=[f(x, y) > 0 ? POS : NEG for x in (-1, 1), y in (-1, 1)][:], markersize=13)
    MDBM.mdbmplot!(ax, R; color=:black, linewidth=2.5)
    for k in (1, 2)
        scatter!(ax, Point2f[Point2f(R.points[i]) for i in eachindex(R.points) if R.facedim[i] == k]; color=LEVELCOLOR[k == 2 ? 3 : 1], markersize=17)
    end
    scatter!(ax, [Point2f(0, 0)]; color=:black, marker=:cross, markersize=12)
    limits!(ax, -1.4, 1.4, -1.4, 1.4)
    # (b) ambiguous case: the two diagonals have opposite signs
    fs(x, y) = x * y + 0.12
    m, R = onecube(fs, 2; order=0)                     # the linear fit has no gradient here: the n-cube is kept by order 0 only
    ax = Axis(fig[2, 2]; aspect=DataAspect()); bare!(ax); square!(ax)
    zerocurve!(ax, fs; xr=range(-1, 1; length=201), color=(:black, 0.4), linewidth=1.5)
    scatter!(ax, [Point2f(x, y) for x in (-1, 1), y in (-1, 1)][:]; color=[fs(x, y) > 0 ? POS : NEG for x in (-1, 1), y in (-1, 1)][:], markersize=13)
    MDBM.mdbmplot!(ax, R; color=:black, linewidth=2.5)
    for k in (1, 2)
        scatter!(ax, Point2f[Point2f(R.points[i]) for i in eachindex(R.points) if R.facedim[i] == k]; color=LEVELCOLOR[k == 2 ? 3 : 1], markersize=17)
    end
    limits!(ax, -1.4, 1.4, -1.4, 1.4)
    # (c) surface through a cube
    g(x, y, z) = 0.9z + x + 0.8y - 0.35 + 0.1 * x * y
    m, R = onecube(g, 3)
    ax3 = Axis3(fig[2, 3]; aspect=:data, azimuth=0.35, elevation=0.3, protrusions=0); hidedecorations!(ax3)
    wirecube!(ax3; color=:black, linewidth=1)
    MDBM.mdbmplot!(ax3, R; color=(:gray, 0.35), wireframe=true, transparency=true, shading=NoShading)
    s = R.simplices[1]
    mesh!(ax3, [Point3f(R.points[i]) for i in s], [1 2 3]; color=(:orange, 0.9), shading=NoShading)
    for k in (1, 2, 3)
        scatter!(ax3, Point3f[Point3f(R.points[i]) for i in eachindex(R.points) if R.facedim[i] == k]; color=LEVELCOLOR[k], markersize=16 + 2k)
    end
    Legend(fig[3, 1:4], [MarkerElement(marker=:circle, color=LEVELCOLOR[k], markersize=16 + 2k) for k in (1, 2, 3)],
        ["point on an edge", "point on a face of the cube", "point of the n-cube"]; orientation=:horizontal, framevisible=false, tellwidth=false)
    # (d) two equations in a cube: curve
    h1(x, y, z) = z - 0.35x - 0.2y - 0.15 + 0.1 * x * y
    h2(x, y, z) = y + 0.5x - 0.3z + 0.2 - 0.1 * z^2
    m, R = onecube((x, y, z) -> (h1(x, y, z), h2(x, y, z)), 3)
    ax3 = Axis3(fig[2, 4]; aspect=:data, azimuth=1.2, elevation=0.4, protrusions=0); hidedecorations!(ax3)
    wirecube!(ax3; color=:black, linewidth=1)
    MDBM.mdbmplot!(ax3, R; color=:black, linewidth=3)
    for k in (2, 3)
        scatter!(ax3, Point3f[Point3f(R.points[i]) for i in eachindex(R.points) if R.facedim[i] == k]; color=LEVELCOLOR[k], markersize=16 + 2k)
    end
    rowgap!(fig.layout, 4)
    savefig("fig_chains", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_bezier()
    sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1.0
    m = MDBM.solve!(MDBM.MDBMProblem(sphere, ntuple(_ -> -2.0:1.0:2.0, 3)), 2; verbosity=0, jumpcheck=0)
    R = MDBM.reconstruct(m)
    S0 = MDBM.smooth(R, m; subdivisions=5, correct=false)
    S = MDBM.smooth(R, m; subdivisions=5)
    err(X) = maximum(p -> abs(norm(p) - 1), X.points)
    @printf("fig_bezier: %d triangles, largest distance from the sphere: flat %.2e, patches on the reconstructed points %.2e, on the corrected points %.2e\n",
        length(R.simplices), err(R), err(S0), err(S))
    fig = Figure(size=(1500, 460))
    for (k, (X, title)) in enumerate(((R, "(a) flat triangles: $(length(R.simplices))"), (S0, "(b) cubic patches through\nthe reconstructed points"),
        (S, "(c) cubic patches through\nthe corrected points")))
        Label(fig[1, k], title; font=:bold, tellwidth=false)
        ax3 = Axis3(fig[2, k]; aspect=:data, azimuth=0.9, elevation=0.35, protrusions=0); hidedecorations!(ax3)
        MDBM.mdbmplot!(ax3, X; color=:lightsteelblue, wireframe=(k == 1))
    end
    # (d) one large triangle of a coarse solution: vertices, gradients, control points, the patch over the flat triangle
    mc = MDBM.solve!(MDBM.MDBMProblem(sphere, ntuple(_ -> range(-1.6, 1.6; length=5), 3)), 0; verbosity=0, jumpcheck=0)
    Rc = MDBM.reconstruct(mc)
    grid = MDBM.correctedgrid(Rc, mc.core)
    A = MDBM.pointmodels(grid, Rc, mc.core)[2]
    pt(i) = Point3f(ntuple(d -> MDBM.axisvalue(mc.core.axes[d], grid[i][d]), 3))
    area(t) = norm(cross(pt(t[2]) - pt(t[1]), pt(t[3]) - pt(t[1])))
    cand = [j for (j, t) in enumerate(Rc.simplices) if all(i -> all(>(-1e-6), pt(i)), t)]
    j = cand[argmax([area(Rc.simplices[q]) for q in cand])]
    s = Rc.simplices[j]
    one = MDBM.Reconstruction{3,eltype(Rc.points),eltype(Rc.grid)}(Rc.points, Rc.facedim, [s], [Rc.cube[j]], Rc.names, Rc.twin, grid)
    So = MDBM.smoothpatches(one, mc.core, A, 8)
    P = [pt(i) for i in s]
    nrm = [Point3f(normalize(Vector(A[i][:, 1]))) for i in s]
    c = sum(P) / 3
    Label(fig[1, 4], "(d) one triangle
and its cubic patch"; font=:bold, tellwidth=false)
    ax3 = Axis3(fig[2, 4]; aspect=:data, azimuth=atan(c[2], c[1]) + 1.25, elevation=0.12, protrusions=0); hidedecorations!(ax3)
    mesh!(ax3, P, [1 2 3]; color=(:gray, 0.25), shading=NoShading)
    lines!(ax3, [P[1], P[2], P[3], P[1]]; color=:black, linewidth=2.5)
    used = sort!(unique!([i for t in So.simplices for i in t]))
    renum = Dict(i => k for (k, i) in enumerate(used))
    mesh!(ax3, [Point3f(So.points[i]) for i in used], reduce(vcat, [[renum[t[1]] renum[t[2]] renum[t[3]]] for t in So.simplices]); color=(:darkorange, 0.45), shading=NoShading)
    seg = [Point3f(So.points[t[k]]) for t in So.simplices for k in (1, 2, 2, 3, 3, 1)]
    linesegments!(ax3, seg; color=(:darkorange, 0.9), linewidth=0.6)
    for (a, b) in ((1, 2), (2, 3), (3, 1))                              # the edges: cubic curves with their control polygons
        ca = P[a] + ((P[b] - P[a]) - dot(P[b] - P[a], nrm[a]) * nrm[a]) / 3
        cb = P[b] + ((P[a] - P[b]) - dot(P[a] - P[b], nrm[b]) * nrm[b]) / 3
        ts = range(0, 1; length=40)
        lines!(ax3, [(1 - t)^3 * P[a] + 3 * (1 - t)^2 * t * ca + 3 * (1 - t) * t^2 * cb + t^3 * P[b] for t in ts]; color=:orangered, linewidth=3.5)
        lines!(ax3, [P[a], ca, cb, P[b]]; color=:gray30, linewidth=1, linestyle=:dash)
        scatter!(ax3, [ca, cb]; color=:white, strokecolor=:black, strokewidth=1.5, markersize=10)
    end
    for (p, n) in zip(P, nrm)
        lines!(ax3, [p, p + 0.3f0 * n]; color=:forestgreen, linewidth=4)
        scatter!(ax3, [p + 0.3f0 * n]; color=:forestgreen, markersize=9, marker=:circle)
    end
    scatter!(ax3, P; color=:crimson, markersize=15)
    savefig("fig_bezier", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_region_cut_snap()
    disc(x, y) = 1 - x^2 - y^2
    m = MDBM.solve!(MDBM.MDBMProblem(nothing, (:x => -2.0:1.0:2.0, :y => -2.0:1.0:2.0); constraint=disc), 40; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=2e-2)
    area(R) = sum(s -> abs((R.points[s[2]][1] - R.points[s[1]][1]) * (R.points[s[3]][2] - R.points[s[1]][2]) -
                           (R.points[s[3]][1] - R.points[s[1]][1]) * (R.points[s[2]][2] - R.points[s[1]][2])) / 2, R.simplices)
    fig = Figure(size=(1100, 430))
    for (k, (mode, title)) in enumerate(((:none, "(a) all triangles"), (:snap, "(b) points moved to c = 0"), (:cut, "(c) cut at c = 0")))
        R = MDBM.reconstruct(m; constraints=mode)
        ax = Axis(fig[1, k]; title=@sprintf("%s\n%d triangles, area %.3f", title, length(R.simplices), area(R)),
            aspect=DataAspect(), xlabel="x [–]", ylabel=k == 1 ? "y [–]" : "")
        MDBM.mdbmplot!(ax, R; color=(:steelblue, 0.55), wireframe=true)
        lines!(ax, cos.(0:0.01:2π), sin.(0:0.01:2π); color=:crimson, linewidth=1.2)
        limits!(ax, -1.3, 1.3, -1.3, 1.3)
    end
    savefig("fig_region_cut_snap", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_sidedata2()
    amp, gain, stab = amplitude, gain_limit, stability
    axes = (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5)
    side = (δ, b) -> log10(amp(δ, b))
    kw = (refinementratio=0.5, abstol=2e-3, selection=:count, verbosity=0, jumpcheck=0)
    fig = Figure(size=(1100, 760))
    for (k, (tol, title)) in enumerate(((0.0, "(a) refined at the boundary only"), (0.25, "(b) refined also by the side data")))
        m = MDBM.MDBMProblem(nothing, axes; constraint=(gain, stab), sidedata=side)
        MDBM.solve!(m, 40; sidedatatol=tol, kw...)
        R = MDBM.reconstruct(m)
        (xs, ys), vals = MDBM.getsidedata(m)
        col = Float32.(MDBM.interpolatesidedata(m, R))                    # from the stored values only
        nstored = count(!isnan, col)
        ax = Axis(fig[k, 1]; xlabel=k == 2 ? "δ [–]" : "", ylabel="b [–]", title="$title: $(length(m.ncubes)) n-cubes")
        plt = MDBM.mdbmplot!(ax, R; color=col, colormap=:viridis, colorrange=(-0.6, 1.9), shading=NoShading)
        xo, yo = MDBM.cubeoutlines(m)
        lines!(ax, xo, yo; color=(:white, 0.9), linewidth=0.6)                # the n-cubes
        bf = MDBM.boundaryfacets(R)
        linesegments!(ax, [Point2f(R.points[i]) for e in bf for i in e]; color=:black, linewidth=1.2)
        Colorbar(fig[k, 2], plt; label="log₁₀ of the amplitude [–]")
        println("sidedata panel $k: cubes=", length(m.ncubes), " stability evals=", count(v -> !isnan(v[2]), values(m.ccache)), " side values=", length(vals),
            " reconstruction points with stored value: ", nstored, " of ", length(R.points))
    end
    savefig("fig_sidedata", fig)
end

# ---------------------------------------------------------------------------------------------
# a curve that ends on a constraint boundary: the points of the n-cubes are pinned to it
function fig_pinning()
    f(x, y) = x^2 + y^2 - 4.0
    c(x, y) = x - y
    m = MDBM.solve!(MDBM.MDBMProblem(f, (:x => -5.0:2.5:5.0, :y => -5.0:2.0:5.0); constraint=c), 4; verbosity=0, jumpcheck=0)
    R = MDBM.reconstruct(m)
    Ru = MDBM.reconstruct(m; constraints=:none)
    xo, yo = MDBM.cubeoutlines(m)
    fig = Figure(size=(1100, 560))
    for (k, lim) in enumerate(((-2.6, 2.6, -2.6, 2.6), (1.0, 1.8, 1.0, 1.8)))
        ax = Axis(fig[1, k]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(),
            title=k == 1 ? "(a) circle cut by the constraint" : "(b) zoom at the upper end")
        lines!(ax, xo, yo; color=(:gray, 0.7), linewidth=0.5)
        lines!(ax, [-3, 3], [-3, 3]; color=:forestgreen, linestyle=:dash, label="x − y = 0")
        MDBM.mdbmplot!(ax, Ru; color=(:orange, 0.9), linewidth=4, label="segments of the n-cubes, not cut")
        MDBM.mdbmplot!(ax, R; color=:black, linewidth=1.8, label="cut at the constraint")
        xs, ys = MDBM.getinterpolatedsolution(m)
        scatter!(ax, xs, ys; color=:crimson, markersize=9, label="points of the n-cubes")
        limits!(ax, lim...)
        k == 1 && Legend(fig[2, 1:2], ax; orientation=:horizontal, framevisible=false, labelsize=19, tellwidth=false)
    end
    println("pinning: smallest constraint value at the n-cube points ", minimum(c.(MDBM.getinterpolatedsolution(m)...)))
    savefig("fig_pinning", fig)
end

# ---------------------------------------------------------------------------------------------
# appendix example: D-curves of the delayed oscillator as two equations in three parameters,
# compared with the stable region computed from the semi-discretized monodromy matrix
function fig_dcurves()
    reD(δ, b, ω) = δ - ω^2 - b * cos(τ * ω)
    imD(δ, b, ω) = 2ζ * ω + b * sin(τ * ω)
    D(δ, b, ω) = (reD(δ, b, ω), imD(δ, b, ω))
    # ω = 0 is inside the box, at 0.4 of a cell: never a grid plane, at any level. There the second
    # equation holds identically and the first gives the fold line δ = b (real root λ = 0).
    w0 = -0.05
    axes = (:δ => -1.0:0.5:5.0, :b => -1.5:0.5:1.5, :ω => w0:0.125:2.575)
    m = MDBM.solve!(MDBM.MDBMProblem(D, axes), 40; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=1e-3, selection=:count)
    R = MDBM.reconstruct(m)
    P = [Point3f(p) for p in R.points]
    resid = maximum(p -> hypot(D(p...)...), R.points)
    deg = zeros(Int, length(R.points))
    for sm in R.simplices, i in sm
        deg[i] += 1
    end
    # first-order distance of a point from the solution set, with the exact Jacobian
    function fodist(p)
        δ, b, ω = p
        J = [1 -cos(τ * ω) (-2ω + b * τ * sin(τ * ω)); 0 sin(τ * ω) (2ζ + b * τ * cos(τ * ω))]
        norm(J' * ((J * J') \ collect(D(p...))))
    end
    x = MDBM.getinterpolatedsolution(m)
    ecube = [fodist((x[1][i], x[2][i], x[3][i])) for i in eachindex(x[1])]
    bt = -ζ / π                                     # crossing of the fold line and the Hopf curve: double root λ = 0
    nearbt = [hypot(x[1][i] - bt, x[2][i] - bt, x[3][i]) < 0.1 for i in eachindex(x[1])]
    # segments: fold (ω = 0), mirror image (ω < 0) and Hopf (ω > 0)
    kind(sm) = all(i -> abs(R.points[i][3]) < 1e-3, sm) ? :fold : any(i -> R.points[i][3] < -1e-6, sm) ? :mirror : :hopf
    kinds = map(kind, R.simplices)
    pl = MDBM.polylines(R)
    fold0 = unique([i for (sm, k) in zip(R.simplices, kinds) if k === :fold for i in sm])
    println("dcurves: n-cubes=", length(m.ncubes), " levels=", extrema(c -> maximum(c.level), m.ncubes), " evaluations=", length(m.fcache),
        " points=", length(R.points), " segments=", length(R.simplices), " (fold ", count(==(:fold), kinds), ", ω<0 ", count(==(:mirror), kinds),
        ") polylines=", length(pl), " point degrees ", [(k, count(==(k), deg)) for k in 1:maximum(deg)], " largest |D| at the points=", resid)
    println("dcurves: error of the n-cube points max ", maximum(ecube), " (", count(>(1e-3), ecube), " above 1e-3; away from the crossing ",
        maximum(ecube[.!nearbt]), "), of the reconstructed points ", maximum(fodist, R.points),
        "; fold points: max |δ - b| ", maximum(i -> abs(R.points[i][1] - R.points[i][2]), fold0), ", max |ω| ", maximum(i -> abs(R.points[i][3]), fold0))
    segs = [(collect(R.points[sm[1]])[1:2], collect(R.points[sm[2]])[1:2]) for (sm, k) in zip(R.simplices, kinds) if k !== :mirror]
    foldsegs = [(collect(R.points[sm[1]])[1:2], collect(R.points[sm[2]])[1:2]) for (sm, k) in zip(R.simplices, kinds) if k === :fold]
    function dseg(q, a, b)
        t = dot(b - a, b - a) == 0 ? 0.0 : clamp(dot(q - a, b - a) / dot(b - a, b - a), 0, 1)
        norm(q - (a + t * (b - a)))
    end
    Rs = nothing
    for r in (24, 48, 96, 192)
        ms = MDBM.solve!(MDBM.MDBMProblem(nothing, (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5); constraint=(gain_limit, (δ, b) -> 1 - spectral_radius(δ, b; r=r))), 40;
            verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=2e-3, selection=:count)
        Rr = MDBM.reconstruct(ms)
        r == 24 && (Rs = Rr)
        # distance of the boundary points of the stable region from the computed curves (Hopf and fold)
        bpts = unique([collect(Rr.points[i]) for e in MDBM.boundaryfacets(Rr) for i in e])
        inner = [q for q in bpts if abs(q[2]) < b_max - 1e-6 && -1 + 1e-6 < q[1] < 5 - 1e-6]
        d = [minimum(sg -> dseg(q, sg[1], sg[2]), segs) for q in inner]
        # the points whose nearest computed curve is the fold line
        dfold = [minimum(sg -> dseg(q, sg[1], sg[2]), foldsegs) for q in inner]
        sel = [dfold[i] <= d[i] + 1e-12 for i in eachindex(inner)]
        onfold = inner[sel]
        df = dfold[sel]
        println("dcurves: r=$r stable region n-cubes=", length(ms.ncubes), ", boundary points off the gain limit: ", length(inner),
            ", distance from the computed curves: max ", maximum(d), " mean ", sum(d) / length(d),
            "; ", length(onfold), " of them along δ = b (b ", round.(extrema(q -> q[2], onfold); digits=3), "), distance from the computed fold line: max ", maximum(df))
    end
    hopf = [i for (sm, k) in zip(R.simplices, kinds) if k === :hopf for i in sm]
    fold = [i for (sm, k) in zip(R.simplices, kinds) if k === :fold for i in sm]
    mirror = [i for (sm, k) in zip(R.simplices, kinds) if k === :mirror for i in sm]
    fig = Figure(size=(1100, 520))
    ax3 = Axis3(fig[1, 1]; xlabel="δ [–]", ylabel="b [–]", zlabel="ω [–]", azimuth=-0.9, elevation=0.35, title="(a) solution curves in (δ, b, ω)",
        xspinesvisible=true, yspinesvisible=true, zspinesvisible=true, protrusions=(40, 70, 40, 20))
    linesegments!(ax3, [Point3f(P[i][1], P[i][2], w0) for i in vcat(hopf, fold)]; color=(:gray30, 0.6), linewidth=1.3)
    linesegments!(ax3, P[hopf]; color=[P[i][3] for i in hopf], colormap=:viridis, colorrange=(0, 2.575), linewidth=2.5)
    linesegments!(ax3, P[mirror]; color=(:gray50, 0.8), linewidth=2.0)
    linesegments!(ax3, P[fold]; color=:black, linewidth=2.5)
    ax = Axis(fig[1, 2]; xlabel="δ [–]", ylabel="b [–]", title="(b) projection and the stable region")
    MDBM.mdbmplot!(ax, Rs; color=(:seagreen, 0.35))
    plt = linesegments!(ax, [Point2f(P[i][1], P[i][2]) for i in hopf]; color=[P[i][3] for i in hopf], colormap=:viridis, colorrange=(0, 2.575), linewidth=2.5)
    linesegments!(ax, [Point2f(P[i][1], P[i][2]) for i in fold]; color=:black, linewidth=2.0)
    hlines!(ax, [-b_max, b_max]; color=:gray, linestyle=:dot)
    axislegend(ax, [LineElement(color=cgrad(:viridis)[0.45], linewidth=3), LineElement(color=:black, linewidth=3)],
        ["Hopf (ω > 0)", "fold (ω = 0)"]; position=:rb, framevisible=true, labelsize=18)
    Colorbar(fig[1, 3], plt; label="ω [–]")
    limits!(ax, -1, 5, -1.5, 1.5)
    colgap!(fig.layout, 1, 50)
    savefig("fig_dcurves", fig)
end

const ALL = (; fig_bisection, fig_fit, fig_acceptance, fig_neighbourhoods, fig_neighbourschedule, fig_indicator_sketch, fig_balancing, fig_chains, fig_bezier,
    fig_region_cut_snap, fig_sidedata2, fig_pinning, fig_dcurves)
for name in (isempty(ARGS) ? keys(ALL) : Symbol.(ARGS))
    ALL[name]()
end
