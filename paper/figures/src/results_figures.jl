# Figures of paper/results.md. Every figure is computed here from scratch.
# Run:  julia --project=paper/figures -t 4 paper/figures/src/results_figures.jl [name ...]
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie, LinearAlgebra, Printf, DelimitedFiles

const OUT = joinpath(@__DIR__, "..", "out")
const RES = joinpath(@__DIR__, "..", "..", "benchmarks", "results")
set_theme!(Theme(fontsize=21, Axis=(xgridvisible=false, ygridvisible=false)))
savefig(name, fig) = (save(joinpath(OUT, name * ".png"), fig; px_per_unit=2); println("saved ", name))

bump(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
dbump(x, y) = hypot(0.9 * cos(3x) - 64 * (x - 0.31) * exp(-40 * (x - 0.31)^2), 1.0)
nsphere(x...) = norm(x) - 1.0
needle(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0
axbump() = (:x => -2.0:0.5:2.0, :y => -2.0:0.5:2.0)
adaptive(f, ax, tol; kw...) = MDBM.solve!(MDBM.MDBMProblem(f, ax), 80; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=tol, selection=:count, kw...)

# ---------------------------------------------------------------------------------------------
function fig_method_circle()
    m = MDBM.solve!(MDBM.MDBMProblem(nsphere, (:x => -2.0:1.0:2.0, :y => -2.0:1.0:2.0)), 2; verbosity=0, jumpcheck=0)
    R = MDBM.reconstruct(m)
    fig = Figure(size=(980, 520))
    ax1 = Axis(fig[1, 1]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(), title="(a) n-cubes and their points")
    xo, yo = MDBM.cubeoutlines(m)
    lines!(ax1, xo, yo; color=(:gray, 0.6), linewidth=0.5)
    xe, ye = MDBM.getevaluatedpoints(m)
    scatter!(ax1, xe, ye; color=:black, markersize=3.5)
    grid0 = vec([Point2f(x, y) for x in -2:2, y in -2:2])
    scatter!(ax1, grid0; color=:transparent, strokecolor=:dodgerblue, strokewidth=2, markersize=13, label="initial grid")
    lines!(ax1, cos.(0:0.01:2π), sin.(0:0.01:2π); color=(:blue, 0.35))
    inside = [maximum(abs, d.p) <= 1 for d in m.data]
    xs, ys = MDBM.getinterpolatedsolution(m)
    scatter!(ax1, xs[inside], ys[inside]; color=:red, markersize=10, label="inside its n-cube")
    scatter!(ax1, xs[.!inside], ys[.!inside]; color=:darkorange, markersize=12, marker=:xcross, label="outside ($(count(!, inside)) of $(length(inside)))")
    Legend(fig[2, 1], ax1; orientation=:horizontal, framevisible=false, labelsize=17, colgap=12, patchlabelgap=3, tellheight=true, tellwidth=false)
    ax2 = Axis(fig[1, 2]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(), title="(b) reconstruction")
    lines!(ax2, xo, yo; color=(:gray, 0.6), linewidth=0.5)
    MDBM.mdbmplot!(ax2, R; color=:black, linewidth=1.5)
    pe = [Point2f(R.points[i]) for i in eachindex(R.points) if R.facedim[i] == 1]
    pc = [Point2f(R.points[i]) for i in eachindex(R.points) if R.facedim[i] == 2]
    scatter!(ax2, pe; color=:dodgerblue, markersize=8, label="edge points")
    scatter!(ax2, pc; color=:red, markersize=8, label="n-cube points")
    Legend(fig[2, 2], ax2; orientation=:horizontal, framevisible=false, labelsize=17, tellheight=true, tellwidth=false)
    limits!(ax1, -2.15, 2.15, -2.15, 2.15); limits!(ax2, -1.6, 1.6, -1.6, 1.6)   # (a) the whole box: the initial grid is visible
    savefig("fig_method_circle", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_adaptive_curve()
    m = adaptive(bump, axbump(), 1e-4)
    R = MDBM.reconstruct(m)
    xo, yo = MDBM.cubeoutlines(m)
    fig = Figure(size=(1000, 720))
    ax1 = Axis(fig[1, 1:2]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(), title="(a) adaptive mesh, tolerance 1e-4: $(length(m.ncubes)) n-cubes, $(length(m.fcache)) evaluations")
    lines!(ax1, xo, yo; color=(:gray, 0.7), linewidth=0.4)
    MDBM.mdbmplot!(ax1, R; color=:crimson, linewidth=1.2)
    limits!(ax1, -2, 2, -0.6, 1.3)
    ax2 = Axis(fig[2, 1]; xlabel="x [–]", ylabel="y [–]", title="(b) zoom at the peak")
    lines!(ax2, xo, yo; color=(:gray, 0.8), linewidth=0.5)
    MDBM.mdbmplot!(ax2, R; color=:crimson, linewidth=1.2)
    limits!(ax2, 0.05, 0.75, 0.25, 1.1)
    ax3 = Axis(fig[2, 2]; xlabel="x [–]", ylabel="distance error [–]", yscale=log10, title="(c) true error of the n-cube points, by level")
    xs, ys = MDBM.getinterpolatedsolution(m)
    lv = MDBM.getcubelevel(m)
    d = max.(abs.(bump.(xs, ys)) ./ dbump.(xs, ys), 1e-9)
    sc = scatter!(ax3, xs, d; color=lv, colormap=:viridis, markersize=4)
    hlines!(ax3, [1e-4]; color=:black, linestyle=:dash)
    Colorbar(fig[2, 3], sc; label="level")
    savefig("fig_adaptive_curve", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_cost_error()
    raw = readdlm(joinpath(RES, "adaptive_cost.csv"), ','; skipstart=1)
    fig = Figure(size=(1000, 430))
    for (k, (name, title)) in enumerate((("bump2D", "curve with a peak (2D)"), ("needle3D", "needle ellipsoid (3D)"), ("sphere3D", "sphere (3D)")))
        ax = Axis(fig[1, k]; xlabel="function evaluations", ylabel=k == 1 ? "largest distance error [–]" : "", xscale=log10, yscale=log10, title=title)
        for (mode, col, mk, lab) in (("uniform", :black, :circle, "uniform"), ("adaptive", :crimson, :utriangle, "adaptive"))
            rows = [i for i in axes(raw, 1) if raw[i, 1] == name && raw[i, 2] == mode]
            p = sortperm(raw[rows, 5])
            scatterlines!(ax, Float64.(raw[rows, 5][p]), Float64.(raw[rows, 6][p]); color=col, marker=mk, label=lab)
        end
        k == 1 && axislegend(ax; position=:lb, framevisible=false)
    end
    savefig("fig_cost_error", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_indicators()
    variants = (("(a) corner residual", (errorindicator=:residual,)),
        ("(b) second differences, no safeguard", (inheritederror=0.0, maxleveldiff=0)),
        ("(c) with the safeguard (default)", (;)))
    fig = Figure(size=(1000, 760))
    for (k, (title, kw)) in enumerate(variants)
        m = adaptive(bump, axbump(), 1e-4; kw...)
        R = MDBM.reconstruct(m)
        xo, yo = MDBM.cubeoutlines(m)
        ax = Axis(fig[k, 1]; ylabel="y [–]", xlabel=k == 3 ? "x [–]" : "", aspect=DataAspect(),
            title=title, titlesize=19)
        lines!(ax, xo, yo; color=(:gray, 0.7), linewidth=0.4)
        isempty(R.simplices) || MDBM.mdbmplot!(ax, R; color=:crimson, linewidth=1.2)
        lines!(ax, -2:0.002:2, x -> 0.3 * sin(3x) + 0.8 * exp(-40 * (x - 0.31)^2); color=(:blue, 0.35), linewidth=0.8)
        limits!(ax, -2, 2, -0.6, 1.3)
        xs, ys = MDBM.getinterpolatedsolution(m)
        d = max.(abs.(bump.(xs, ys)) ./ dbump.(xs, ys), 1e-9)
        ax2 = Axis(fig[k, 2]; yscale=log10, ylabel="distance error [–]", xlabel=k == 3 ? "x [–]" : "", title=@sprintf("%d evaluations, error %.1e", length(m.fcache), maximum(d)), titlesize=19)
        scatter!(ax2, xs, d; markersize=3, color=:black)
        hlines!(ax2, [1e-4]; color=:crimson, linestyle=:dash)
        ylims!(ax2, 1e-8, 1)
    end
    colsize!(fig.layout, 1, Relative(0.62))
    savefig("fig_indicators", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_surface()
    ax3 = [-2.0:0.5:2.0 for _ in 1:3]
    m = adaptive(needle, ax3, 3e-3)
    R = MDBM.reconstruct(m)
    lv = MDBM.getcubelevel(m)
    # colour a vertex by the finest level of the simplices that use it
    vlev = zeros(Float32, length(R.points))
    for (s, ic) in zip(R.simplices, R.cube), i in s
        vlev[i] = max(vlev[i], lv[ic])
    end
    fig = Figure(size=(1000, 520))
    ax = Axis3(fig[1, 1]; aspect=:data, xlabel="x [–]", ylabel="y [–]", zlabel="z [-]", azimuth=0.9, elevation=0.35,
        title="$(length(m.ncubes)) n-cubes, $(length(R.simplices)) triangles")
    plt = MDBM.mdbmplot!(ax, R; color=vlev, colormap=:viridis, wireframe=true, shading=NoShading)
    Colorbar(fig[1, 2], plt; label="level of the n-cube")
    savefig("fig_surface_adaptive", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_constraints()
    fig = Figure(size=(1000, 800))
    # (a), (b): constraint-only disc, without and with clipping
    md = MDBM.solve!(MDBM.MDBMProblem(nothing, (:x => -2.0:1.0:2.0, :y => -2.0:1.0:2.0); constraint=(x, y) -> 1 - x^2 - y^2), 40;
        verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=2e-2)
    area(R) = sum(s -> abs((R.points[s[2]][1] - R.points[s[1]][1]) * (R.points[s[3]][2] - R.points[s[1]][2]) -
                           (R.points[s[3]][1] - R.points[s[1]][1]) * (R.points[s[2]][2] - R.points[s[1]][2])) / 2, R.simplices)
    for (k, clip) in enumerate((false, true))
        R = MDBM.reconstruct(md; clip=clip)
        ax = Axis(fig[1, k]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(),
            title=(clip ? "(b) cut at c = 0" : "(a) triangles of the bracketing n-cubes") * @sprintf(": area %.4f (π = 3.1416)", area(R)))
        MDBM.mdbmplot!(ax, R; color=(:steelblue, 0.55), wireframe=true)
        lines!(ax, cos.(0:0.01:2π), sin.(0:0.01:2π); color=:crimson, linewidth=1)
        limits!(ax, -1.25, 1.25, -1.25, 1.25)
    end
    # (c): curve f = 0 ending on a constraint boundary
    f(x, y) = x^2 + y^2 - 4.0
    c(x, y) = x - y
    m = MDBM.solve!(MDBM.MDBMProblem(f, (:x => -5.0:2.5:5.0, :y => -5.0:2.0:5.0); constraint=c), 4; verbosity=0, jumpcheck=0)
    R = MDBM.reconstruct(m)
    Ru = MDBM.reconstruct(m; clip=false)
    xo, yo = MDBM.cubeoutlines(m)
    for (k, lim) in enumerate(((-2.6, 2.6, -2.6, 2.6), (1.0, 1.8, 1.0, 1.8)))
        ax = Axis(fig[2, k]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(),
            title=k == 1 ? "(c) x² + y² = 4 with the constraint x − y ≥ 0" : "(d) zoom at the upper end")
        lines!(ax, xo, yo; color=(:gray, 0.7), linewidth=0.5)
        lines!(ax, [-3, 3], [-3, 3]; color=:forestgreen, linestyle=:dash, label="x − y = 0")
        MDBM.mdbmplot!(ax, Ru; color=(:orange, 0.9), linewidth=3, label="reconstruction, not cut")
        MDBM.mdbmplot!(ax, R; color=:black, linewidth=1.5, label="reconstruction, cut")
        xs, ys = MDBM.getinterpolatedsolution(m)
        scatter!(ax, xs, ys; color=:crimson, markersize=7, label="n-cube points (pinned)")
        limits!(ax, lim...)
        k == 1 && axislegend(ax; position=:lt, framevisible=false, labelsize=10)
    end
    savefig("fig_constraints", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_sidedata()
    include(joinpath(@__DIR__, "..", "..", "..", "examples", "sidedata_delayed_oscillator.jl"))
    n2 = Threads.Atomic{Int}(0)
    t = @elapsed m = Base.invokelatest(Main.solve_delayed_oscillator)
    (δs, bs), vals = MDBM.getsidedata(m)
    R = MDBM.reconstruct(m)
    amp = [v.amplitude for v in vals]
    fig = Figure(size=(1000, 470))
    ax = Axis(fig[1, 1]; xlabel="δ [1/s²]", ylabel="b [1/s²]",
        title="stable region of x'' + 2ζx' + δx = b·x(t−2π) + cos(Ωt) within |b| ≤ 1.2;  colour: response amplitude (stored side data)")
    MDBM.mdbmplot!(ax, R; color=(:gray, 0.18), wireframe=true)
    sc = scatter!(ax, δs, bs; color=log10.(amp), colormap=:turbo, markersize=5)
    bf = MDBM.boundaryfacets(R)
    linesegments!(ax, [Point2f(R.points[i]) for e in bf for i in e]; color=:black, linewidth=1.3)
    Colorbar(fig[1, 2], sc; label="log₁₀ amplitude [-]")
    nc2 = count(v -> !isnan(v[2]), values(m.ccache))
    Label(fig[2, 1:2], @sprintf("%d n-cubes;  gain limit evaluated at %d points, stability (eigenvalues) at %d, amplitude at %d feasible points;  %.2f s",
            length(m.ncubes), length(m.ccache), nc2, length(vals), t); fontsize=16)
    savefig("fig_sidedata", fig)
    return (ncubes=length(m.ncubes), nc1=length(m.ccache), nc2=nc2, ns=length(vals), seconds=t)
end

# ---------------------------------------------------------------------------------------------
function fig_branch_codim2()
    fig = Figure(size=(1000, 470))
    mb = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x * y * (x^2 + y^2 - 0.49), (:x => -1.05:0.5:1.0, :y => -1.05:0.5:1.0)), 4; verbosity=0, jumpcheck=0)
    R = MDBM.reconstruct(mb)
    ax = Axis(fig[1, 1]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(), title="(a) branching: x·y·(x² + y² − 0.49) = 0")
    xo, yo = MDBM.cubeoutlines(mb)
    lines!(ax, xo, yo; color=(:gray, 0.6), linewidth=0.4)
    MDBM.mdbmplot!(ax, R; color=:crimson, linewidth=1.3)
    deg = zeros(Int, length(R.points)); foreach(s -> foreach(i -> deg[i] += 1, s), R.simplices)
    scatter!(ax, [Point2f(R.points[i]) for i in eachindex(deg) if deg[i] > 2]; color=:black, markersize=9, label="points with more than 2 segments")
    axislegend(ax; position=:lt, framevisible=false, labelsize=10)
    ax3 = [-2.0:1.0:2.0 for _ in 1:3]
    mc = MDBM.solve!(MDBM.MDBMProblem((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x), ax3), 4; verbosity=0, jumpcheck=0)
    Rc = MDBM.reconstruct(mc)
    ms = MDBM.solve!(MDBM.MDBMProblem(nsphere, ax3), 3; verbosity=0, jumpcheck=0)
    axb = Axis3(fig[1, 2]; aspect=:data, xlabel="x [–]", ylabel="y [–]", zlabel="z [-]", title="(b) two equations in 3D: sphere ∩ plane z = 0.3x")
    MDBM.mdbmplot!(axb, MDBM.reconstruct(ms); color=(:steelblue, 0.15), transparency=true, shading=NoShading)
    MDBM.mdbmplot!(axb, Rc; color=:crimson, linewidth=2.5)
    savefig("fig_branch_codim2", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_neighbourgraph()
    m = adaptive(bump, axbump(), 1e-4)
    xs, ys = MDBM.getinterpolatedsolution(m)
    xo, yo = MDBM.cubeoutlines(m)
    R = MDBM.reconstruct(m)
    fig = Figure(size=(1000, 430))
    stats = String[]
    for (k, (mode, title)) in enumerate(((:signchange, "(a) graph, sign-change faces"), (:touching, "(b) graph, touching faces"), (:rec, "(c) reconstruction")))
        ax = Axis(fig[1, k]; xlabel="x [–]", ylabel=k == 1 ? "y [–]" : "", title=title)
        lines!(ax, xo, yo; color=(:gray, 0.7), linewidth=0.4)
        if mode === :rec
            MDBM.mdbmplot!(ax, R; color=:black, linewidth=1.2)
            deg = zeros(Int, length(R.points)); foreach(s -> foreach(i -> deg[i] += 1, s), R.simplices)
            push!(stats, "reconstruction: $(length(R.simplices)) segments, $(count(==(1), deg)) end points, $(count(>(2), deg)) points with more than 2 segments")
        else
            e = MDBM.connect(m; mode=mode)
            linesegments!(ax, [Point2f(xs[i], ys[i]) for ed in e for i in ed]; color=:black, linewidth=1.2)
            deg = zeros(Int, length(xs)); foreach(ed -> (deg[ed[1]] += 1; deg[ed[2]] += 1), e)
            push!(stats, "$mode: $(length(e)) edges, $(count(==(0), deg)) isolated, $(count(==(1), deg)) end points, $(count(>(2), deg)) points with more than 2 edges")
        end
        scatter!(ax, xs, ys; color=:crimson, markersize=4)
        limits!(ax, 0.27, 0.45, 0.78, 1.08)
    end
    Label(fig[2, 1:3], join(stats, "\n"); fontsize=16)
    savefig("fig_neighbourgraph", fig)
    return stats
end

# ---------------------------------------------------------------------------------------------
function fig_prediction()
    raw = readdlm(joinpath(RES, "prediction.csv"), ','; skipstart=1)
    fig = Figure(size=(1000, 430))
    for (k, (name, title)) in enumerate((("circle", "circle (curve in 2D)"), ("sphere", "sphere (surface in 3D)"), ("mandelbrot", "Mandelbrot set boundary (2D)")))
        rows = [i for i in axes(raw, 1) if raw[i, 1] == name && raw[i, 2] >= 3]
        st = Int.(raw[rows, 2])
        ax = Axis(fig[1, k]; xlabel="refinement step", ylabel=k == 1 ? "predicted / actual new evaluations [-]" : "", title=title, xticks=st)
        hlines!(ax, [1.0]; color=:gray, linestyle=:dash)
        scatterlines!(ax, st, Float64.(raw[rows, 8]) ./ Float64.(raw[rows, 4]); color=:crimson, marker=:circle, label="running box-counting dimension")
        scatterlines!(ax, st, Float64.(raw[rows, 11]) ./ Float64.(raw[rows, 4]); color=:black, marker=:utriangle, label="topological, 2^(n−m)")
        ylims!(ax, 0.8, 1.2)
        ax2 = Axis(fig[2, k]; xlabel="refinement step", ylabel=k == 1 ? "running dimension [-]" : "", xticks=st)
        scatterlines!(ax2, st, Float64.(raw[rows, 6]); color=:crimson)
        k == 1 && axislegend(ax; position=:rt, framevisible=false, labelsize=10)
    end
    rowsize!(fig.layout, 2, Relative(0.35))
    savefig("fig_prediction", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_orders()
    raw = readdlm(joinpath(RES, "interpolation_orders.csv"), ';'; skipstart=1)
    names = unique(raw[:, 1])
    fig = Figure(size=(1200, 640))
    cols = (:gray40, :black, :crimson); mks = (:rect, :circle, :utriangle)
    logticks(r) = (10.0 .^ r, [rich("10", superscript(string(e))) for e in r])
    for (k, name) in enumerate(names)
        ax1 = Axis(fig[1, k]; xscale=log10, yscale=log10, xlabel="cube size h [–]", ylabel=k == 1 ? "largest error [–]" : "", title="($("abcd"[k])) " * String(name), titlesize=19,
            xticks=logticks(-3:1:0), yticks=logticks(-8:2:0))
        ax2 = Axis(fig[2, k]; xscale=log10, yscale=log10, xlabel="evaluations", ylabel=k == 1 ? "largest error [–]" : "", xticks=logticks(2:1:6), yticks=logticks(-8:2:0))
        for o in 0:2
            rows = [i for i in axes(raw, 1) if raw[i, 1] == name && raw[i, 2] == o]
            h = Float64.(raw[rows, 4]); e = Float64.(raw[rows, 7])
            scatterlines!(ax1, h, e; color=cols[o+1], marker=mks[o+1], label="order $o")
            lines!(ax1, h, e[1] .* (h ./ h[1]) .^ (o + 1); color=cols[o+1], linestyle=:dot, linewidth=1)       # slope o + 1
            scatterlines!(ax2, Float64.(raw[rows, 6]), e; color=cols[o+1], marker=mks[o+1])
        end
        k == 1 && axislegend(ax1; position=:rb, framevisible=false, labelsize=17)
    end
    savefig("fig_orders", fig)
end

# ---------------------------------------------------------------------------------------------
# largest error of the reconstruction against the number of evaluations (benchmarks/workprecision.jl first)
function fig_workprecision()
    raw = readdlm(joinpath(RES, "workprecision.csv"), ','; skipstart=1)
    logticks(r) = (10.0 .^ r, [rich("10", superscript(string(e))) for e in r])
    panels = (("peak", "(a) peak", 2:5, -6:2:0), ("chirp", "(b) y = sin(1/x)", 2:6, -6:2:0), ("ellipse30", "(c) thin ellipse turned by 30°", 2:5, -6:2:0),
        ("dcurves", "(d) D-curves, 2 eq. in 3 par.", 3:5, -6:1:0), ("needle", "(e) needle, surface", 3:5, -5:1:0), ("sphere", "(f) sphere", 2:5, -5:1:0))
    modes = (("uniform", :black, :circle, "uniform"), ("all", :crimson, :utriangle, "adaptive, every axis"), ("auto", :royalblue, :rect, "adaptive, chosen axes"))
    fig = Figure(size=(1200, 780))
    for (k, (name, title, xr, yr)) in enumerate(panels)
        ax = Axis(fig[(k-1)÷3+2, (k-1)%3+1]; xscale=log10, yscale=log10, xlabel=k > 3 ? "evaluations [–]" : "", ylabel=k % 3 == 1 ? "largest error [–]" : "", title=title, titlesize=19,
            xticks=logticks(xr), yticks=logticks(yr))
        for (mode, col, mk, _) in modes
            rows = [i for i in axes(raw, 1) if raw[i, 1] == name && raw[i, 2] == mode]
            scatterlines!(ax, Float64.(raw[rows, 5]), Float64.(raw[rows, 9]); color=col, marker=mk, markersize=11)
        end
    end
    Legend(fig[1, 1:3], [[LineElement(color=c), MarkerElement(marker=mk, color=c, markersize=12)] for (_, c, mk, _) in modes], [l for (_, _, _, l) in modes]; orientation=:horizontal, framevisible=false)
    savefig("fig_workprecision", fig)
end

# the meshes of y = sin(1/x) at small x
function fig_directional()
    fig = Figure(size=(1200, 430))
    box = (:x => 0.05:0.05:1, :y => -1.55:0.1:1.55)
    for (k, (d, name)) in enumerate(((:all, "(a) every axis"), (:auto, "(b) chosen axes")))
        m = adaptive((x, y) -> y - sin(1 / x), box, (1e-4, 1e-2); directions=d, jumpcheck=0)
        ax = Axis(fig[1, k]; limits=(0.05, 0.12, -1.15, 1.15), xlabel="x [–]", ylabel=k == 1 ? "y [–]" : "",
            title="$name: $(length(m.fcache)) evaluations", titlesize=19)
        xo, yo = MDBM.cubeoutlines(m)
        R = MDBM.reconstruct(m)
        lines!(ax, xo, yo; color=:gray40, linewidth=d === :all ? 0.15 : 0.5)      # thinner lines: the small n-cubes would merge into a grey area
        MDBM.mdbmplot!(ax, R; color=:crimson, linewidth=2.5)
        # inset: the same window of both meshes at the bend
        wx, wy = (0.0880, 0.0940), (-1.03, -0.87)
        lines!(ax, [wx[1], wx[2], wx[2], wx[1], wx[1]], [wy[1], wy[1], wy[2], wy[2], wy[1]]; color=:royalblue, linewidth=1.5)
        in = Axis(fig[1, k]; width=Relative(0.27), height=Relative(0.40), halign=0.985, valign=0.04, limits=(wx..., wy...), backgroundcolor=:white,
            leftspinecolor=:royalblue, rightspinecolor=:royalblue, topspinecolor=:royalblue, bottomspinecolor=:royalblue)
        hidedecorations!(in)
        lines!(in, xo, yo; color=:gray40, linewidth=0.6)
        MDBM.mdbmplot!(in, R; color=:crimson, linewidth=2)
        println("directional $d: ", length(m.fcache), " evaluations, ", length(m.ncubes), " n-cubes")
    end
    savefig("fig_directional", fig)
end

# ---------------------------------------------------------------------------------------------
# engineering examples (benchmarks/engineering.jl)
include(joinpath(@__DIR__, "..", "..", "benchmarks", "engineering.jl"))
function fig_engineering()
    kw = (refinementratio=0.5, selection=:count, verbosity=0, jumpcheck=0)
    fig = Figure(size=(1250, 480))
    # (a) turning
    m = MDBM.solve!(MDBM.MDBMProblem(turning, TURNBOX); abstol=TURNTOL, kw...)
    R = MDBM.reconstruct(m)
    P = [(p[1] / 1000, p[2], p[3]) for p in R.points]
    ax = Axis(fig[1, 1]; xlabel="spindle speed Ω [10³ rpm]", ylabel="depth of cut w [mm]", title="(a) turning", limits=(1.8, 18, 0, 10))
    # stable region: below the lowest lobe at every spindle speed
    ns = range(1.8, 18; length=1500)
    low = fill(10.0, length(ns))
    for (i, j) in R.simplices
        a, b = minmax(P[i][1:2], P[j][1:2])
        for q in searchsortedfirst(ns, a[1]):searchsortedlast(ns, b[1])
            t = b[1] == a[1] ? 0.0 : (ns[q] - a[1]) / (b[1] - a[1])
            low[q] = min(low[q], a[2] + t * (b[2] - a[2]))
        end
    end
    band!(ax, ns, zero(low), low; color=(:steelblue, 0.22))
    plt = linesegments!(ax, [Point2f(P[i][1], P[i][2]) for s in R.simplices for i in s]; color=[P[i][3] for s in R.simplices for i in s], colormap=:viridis, colorrange=(150, 262.5), linewidth=3)
    text!(ax, 7.6, 0.9; text="stable", fontsize=20)
    # arrows: stored gradients; combination of the two equations without a component along f, normal to the projected lobe
    x = MDBM.getinterpolatedsolution(m)
    g = MDBM.getinterpolatedgradient(m)
    last = Point2f[]
    for i in sortperm(x[1])
        v = [g[i][j, 1] * g[i][3, 2] - g[i][j, 2] * g[i][3, 1] for j in 1:2]         # (∂/∂n, ∂/∂w)
        real(-im * complex(g[i][2, 1], g[i][2, 2]) / complex(g[i][3, 1], g[i][3, 2])) * v[2] < 0 && (v = -v)
        p = Point2f(x[1][i] / 1000 / 16.2, x[2][i] / 10)                              # axis units of the box
        (p[2] > 0.93 || any(q -> hypot((q - p)...) < 0.07, last)) && continue
        push!(last, p)
        d = [v[1] * 16200, v[2] * 10]                                                  # gradient in axis units
        d = d ./ hypot(d...) .* 0.045
        a = Point2f(p[1] * 16.2, p[2] * 10)
        b = Point2f((p[1] + d[1]) * 16.2, (p[2] + d[2]) * 10)
        lines!(ax, [a, b]; color=:gray20, linewidth=1.4)
        scatter!(ax, [b]; marker=:utriangle, rotation=atan(d[2] * 1.0, d[1] * 1.15) - π / 2, color=:gray20, markersize=10)
    end
    Colorbar(fig[1, 2], plt; label="chatter frequency f [Hz]")
    Legend(fig[2, 1], [LineElement(color=cgrad(:viridis)[0.5], linewidth=3),
            [LineElement(color=:gray20, linewidth=1.4, points=Point2f[(0.5, 0), (0.5, 0.7)]), MarkerElement(marker=:utriangle, color=:gray20, markersize=10, points=Point2f[(0.5, 0.85)])]],
        ["stability boundary", "one more unstable root pair"]; orientation=:horizontal, framevisible=false, labelsize=18)
    # (b) delayed Mathieu equation
    BLAS.set_num_threads(1)
    c = MDBM.solve!(MDBM.MDBMProblem(nothing, MATHIEUBOX; constraint=margin); abstol=5e-3, kw...)
    ax = Axis(fig[1, 3]; xlabel="δ [–]", ylabel="b [–]", title="(b) delayed Mathieu equation", limits=(-1, 5, -1.5, 1.5))
    Rc = MDBM.reconstruct(c)
    MDBM.mdbmplot!(ax, Rc; color=(:steelblue, 0.35))
    xo, yo = MDBM.cubeoutlines(c)
    lines!(ax, xo, yo; color=(:gray30, 0.8), linewidth=0.5)
    linesegments!(ax, [Point2f(Rc.points[i]) for e in MDBM.boundaryfacets(Rc) for i in e]; color=:black, linewidth=1.8)
    plus, minus = criticalstiffness(0), criticalstiffness(1 / 2)
    h(q, s, l) = [ablines!(ax, s * -p, s; color=l, linestyle=:dash, linewidth=1.3) for p in q if p < 7]
    h(plus, 1, :crimson)
    h(minus, -1, :darkorange)
    Legend(fig[2, 3], [PolyElement(color=(:steelblue, 0.35), strokecolor=:black, strokewidth=1.5), LineElement(color=:crimson, linestyle=:dash), LineElement(color=:darkorange, linestyle=:dash)],
        ["stable region, n-cubes", "Hill, +1", "Hill, −1"]; orientation=:horizontal, framevisible=false, labelsize=18)
    println("engineering: turning ", length(m.fcache), " evaluations, Mathieu ", length(c.ccache), " eigenvalue problems, ", length(c.ncubes), " n-cubes")
    savefig("fig_engineering", fig)
end

# ---------------------------------------------------------------------------------------------
# distribution of the error over the segments of the reconstruction: uniform, every axis, chosen axes
module PB
import MultiDimensionalBisectionMethod as MDBM
include(joinpath(@__DIR__, "..", "..", "benchmarks", "problems.jl"))
end
function fig_histograms()
    function segmenterrors(m, d)                             # largest distance at five points of every segment
        R = MDBM.reconstruct(m)
        return [maximum(t -> d(((1 - t) .* R.points[a] .+ t .* R.points[b])...), 0:0.25:1) for (a, b) in R.simplices]
    end
    cases = (("peak", 1e-4, "peak"), ("ellipse30", 1e-4, "thin ellipse turned by 30°"), ("dcurves", 1e-3, "D-curves"))
    modes = ((:uniform, "uniform", :gray45), (:all, "every axis", :crimson), (:auto, "chosen axes", :royalblue))
    bins = -5:0.2:0.6
    fig = Figure(size=(1200, 620))
    for (k, (name, tol, title)) in enumerate(cases)
        P = PB.problem(name)
        axs = Axis[]
        for (i, (mode, label, col)) in enumerate(modes)
            m, e = nothing, Float64[]
            if mode === :uniform                             # the first uniform step that meets the tolerance
                for n in P.steps
                    m = MDBM.solve!(MDBM.MDBMProblem(P.f, P.axes), n; verbosity=0, warnings=false, jumpcheck=0)
                    e = segmenterrors(m, P.d)
                    n > 2 && maximum(e) <= tol && break
                end
            else
                m = MDBM.solve!(MDBM.MDBMProblem(P.f, P.axes), 200; PB.adaptive(tol; directions=mode)...)
                e = segmenterrors(m, P.d)
            end
            x = clamp.(log10.(e ./ tol), first(bins) + 0.01, last(bins) - 0.01)
            ax = Axis(fig[i, k]; title=i == 1 ? title : "", titlesize=19, xlabel=i == 3 ? "error / tolerance [–]" : "", ylabel=k == 1 ? "share [%]" : "",
                xticks=(-4:2:0, [rich("10", superscript(string(q))) for q in -4:2:0]), limits=(-5, 0.6, 0, 36), yticks=0:10:30, xticklabelsvisible=i == 3)
            hist!(ax, x; bins, color=(col, 0.75), strokewidth=0.5, strokecolor=:white, weights=fill(100 / length(x), length(x)))
            vlines!(ax, [0.0]; color=:black, linestyle=:dash)
            med = sort(e)[(end+1)÷2] / tol
            text!(ax, 0.03, 0.95; space=:relative, align=(:left, :top), text="$label\n$(length(m.fcache)) evaluations", fontsize=17)
            @printf("histogram %s %s: %d evaluations, %d segments, error/tolerance median %.3g, largest %.3g, share within a factor 10 of the tolerance %.0f %%\n",
                name, mode, length(m.fcache), length(e), med, maximum(e) / tol, 100 * count(>(0.1 * tol), e) / length(e))
            push!(axs, ax)
        end
    end
    rowgap!(fig.layout, 8)
    savefig("fig_histograms", fig)
end

# ---------------------------------------------------------------------------------------------
# appendix: shimmy of a towed wheel and the four-bar linkage (benchmarks/engineering.jl)
function fig_shimmy()
    kw = (refinementratio=0.5, selection=:count, verbosity=0, jumpcheck=0)
    fig = Figure(size=(1200, 470))
    ax = Axis(fig[1, 1]; xlabel="towing speed V [–]", ylabel="caster length L [–]", title="(a) without damping", titlesize=19)
    R = MDBM.reconstruct(MDBM.solve!(MDBM.MDBMProblem((V, L, ω) -> shimmy(V, L, ω, 0.0), SHIMMYBOX); abstol=SHIMMYTOL, kw...))
    plt = MDBM.mdbmplot!(ax, R; dims=(1, 2), color=[(R.points[i][3] + R.points[j][3]) / 2 for (i, j) in R.simplices], linewidth=2.2)
    Colorbar(fig[1, 2], plt; label="frequency ω [–]")
    ax3 = Axis3(fig[1, 3]; xlabel="V [–]", ylabel="L [–]", zlabel="damping ratio ζ [–]", zlabeloffset=62, zticks=0:0.02:0.04, xticks=0.2:0.2:0.6, azimuth=1.3π, title="(b) with the damping as a parameter", titlesize=19)
    S = MDBM.reconstruct(MDBM.solve!(MDBM.MDBMProblem(shimmy, SHIMMYBOX4); abstol=SHIMMYTOL4, kw...))
    plt = MDBM.mdbmplot!(ax3, S; dims=(1, 2, 4), color=getindex.(S.points, 3))
    Colorbar(fig[1, 4], plt; label="frequency ω [–]")
    colgap!(fig.layout, 2, 95)
    savefig("fig_shimmy", fig)
end
function fig_linkage()
    box = (:x => -2.5:1.0:5.5, :y => -4.5:1.0:4.5, MDBM.GridAxis(range(-π, π; length=9), :θ; periodic=true))
    solve(r2; kw...) = MDBM.reconstruct(MDBM.solve!(MDBM.MDBMProblem((x, y, θ) -> closure(x, y, θ, r2), box; kw...); abstol=1e-3, refinementratio=0.5, selection=:count, verbosity=0, jumpcheck=0))
    fig = Figure(size=(760, 450))
    cols = (:royalblue, :crimson)
    for (k, r2) in enumerate((3.5, 2.3))
        ax = Axis(fig[2, k]; xlabel="x [m]", ylabel=k == 1 ? "y [m]" : "", aspect=DataAspect(), title=k == 1 ? "(a) rocker 3.5 m" : "(b) rocker 2.3 m", titlesize=19, limits=(-2.8, 6.4, -4.3, 4.7))
        R = solve(r2)
        MDBM.mdbmplot!(ax, solve(r2; constraint=transmission); dims=(1, 2), color=(:gold, 0.7), linewidth=9)
        for (q, line) in enumerate(MDBM.polylines(R))
            lines!(ax, [Point2f(R.points[i][1], R.points[i][2]) for i in line]; linewidth=2, color=cols[q])
        end
        p = R.points[R.simplices[1][1]]                      # one position of the mechanism
        C, E = linkjoints(p...)
        poly!(ax, [Point2f(C), Point2f(E), Point2f(p[1], p[2])]; color=(:gray, 0.3), strokecolor=:gray30, strokewidth=1.2)
        lines!(ax, [Point2f(0, 0), Point2f(C)]; color=:black, linewidth=3)
        lines!(ax, [Point2f(LINK.g, 0), Point2f(E)]; color=:black, linewidth=3)
        scatter!(ax, [(0.0, 0.0), (LINK.g, 0.0)]; color=:black, marker=:utriangle, markersize=15)
        scatter!(ax, [Point2f(p[1], p[2])]; color=:black, markersize=9)
    end
    Legend(fig[1, 1:2], [LineElement(color=cols[1], linewidth=2), LineElement(color=cols[2], linewidth=2), LineElement(color=(:gold, 0.7), linewidth=9), LineElement(color=:black, linewidth=3)],
        ["circuit 1", "circuit 2", "transmission angle ≥ 45°", "crank, rocker"]; orientation=:horizontal, nbanks=2, framevisible=false, labelsize=19)
    savefig("fig_linkage", fig)
end

const ALL = (; fig_histograms, fig_shimmy, fig_linkage, fig_engineering, fig_directional, fig_method_circle, fig_adaptive_curve, fig_cost_error, fig_indicators, fig_surface, fig_constraints, fig_branch_codim2, fig_neighbourgraph, fig_prediction, fig_orders, fig_workprecision)
for name in (isempty(ARGS) ? keys(ALL) : Symbol.(ARGS))
    r = ALL[name]()
    r === nothing || r isa Bool || println(name, " => ", r)
end
