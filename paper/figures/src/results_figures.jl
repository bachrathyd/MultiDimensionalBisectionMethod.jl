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
adaptive(f, ax, tol; kw...) = MDBM.solve!(MDBM.MDBMProblem(f, ax), 80; verbosity=0, refinementratio=0.5, abstol=tol, selection=:count, kw...)

# ---------------------------------------------------------------------------------------------
function fig_method_circle()
    m = MDBM.solve!(MDBM.MDBMProblem(nsphere, (:x => -2.0:1.0:2.0, :y => -2.0:1.0:2.0)), 2; verbosity=0)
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
        ("(b) parent–child model, no safeguard", (inheritederror=0.0, maxleveldiff=0)),
        ("(c) with both safeguards (default)", (;)))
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
        title="adaptive needle x² + 16y² + 16z² = 1, tolerance 3e-3: $(length(m.ncubes)) n-cubes, $(length(R.simplices)) triangles, no open edge")
    plt = MDBM.mdbmplot!(ax, R; color=vlev, colormap=:viridis, wireframe=true, shading=NoShading)
    Colorbar(fig[1, 2], plt; label="level of the n-cube")
    savefig("fig_surface_adaptive", fig)
end

# ---------------------------------------------------------------------------------------------
function fig_constraints()
    fig = Figure(size=(1000, 800))
    # (a), (b): constraint-only disc, without and with clipping
    md = MDBM.solve!(MDBM.MDBMProblem(nothing, (:x => -2.0:1.0:2.0, :y => -2.0:1.0:2.0); constraint=(x, y) -> 1 - x^2 - y^2), 40;
        verbosity=0, refinementratio=0.5, abstol=2e-2)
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
    m = MDBM.solve!(MDBM.MDBMProblem(f, (:x => -5.0:2.5:5.0, :y => -5.0:2.0:5.0); constraint=c), 4; verbosity=0)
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
    mb = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x * y * (x^2 + y^2 - 0.49), (:x => -1.05:0.5:1.0, :y => -1.05:0.5:1.0)), 4; verbosity=0)
    R = MDBM.reconstruct(mb)
    ax = Axis(fig[1, 1]; xlabel="x [–]", ylabel="y [–]", aspect=DataAspect(), title="(a) branching: x·y·(x² + y² − 0.49) = 0")
    xo, yo = MDBM.cubeoutlines(mb)
    lines!(ax, xo, yo; color=(:gray, 0.6), linewidth=0.4)
    MDBM.mdbmplot!(ax, R; color=:crimson, linewidth=1.3)
    deg = zeros(Int, length(R.points)); foreach(s -> foreach(i -> deg[i] += 1, s), R.simplices)
    scatter!(ax, [Point2f(R.points[i]) for i in eachindex(deg) if deg[i] > 2]; color=:black, markersize=9, label="points with more than 2 segments")
    axislegend(ax; position=:lt, framevisible=false, labelsize=10)
    ax3 = [-2.0:1.0:2.0 for _ in 1:3]
    mc = MDBM.solve!(MDBM.MDBMProblem((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x), ax3), 4; verbosity=0)
    Rc = MDBM.reconstruct(mc)
    ms = MDBM.solve!(MDBM.MDBMProblem(nsphere, ax3), 3; verbosity=0)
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
    for (k, (mode, title)) in enumerate(((:signchange, "(a) neighbour graph, sign-change faces"), (:touching, "(b) neighbour graph, all touching faces"), (:rec, "(c) reconstruction inside the n-cubes")))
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
# error against the number of evaluations, uniform and adaptive refinement (benchmarks/review1.jl)
function fig_workprecision()
    raw = readdlm(joinpath(RES, "review1_workprecision.csv"), ','; skipstart=1)
    logticks(r) = (10.0 .^ r, [rich("10", superscript(string(e))) for e in r])
    titles = ("peak" => "(a) curve with a peak", "circle" => "(b) circle", "ring" => "(c) circle, 2 eq. in 3 par.", "sphere" => "(d) sphere", "needle" => "(e) needle",
        "dcurves" => "(f) D-curves, 2 eq. in 3 par.")
    fig = Figure(size=(1200, 700))
    for (k, (name, title)) in enumerate(titles)
        ax = Axis(fig[(k-1)÷3+1, (k-1)%3+1]; xscale=log10, yscale=log10, xlabel=k > 3 ? "evaluations" : "", ylabel=k % 3 == 1 ? "largest error [–]" : "", title=title, titlesize=19,
            xticks=logticks(2:1:6), yticks=logticks(-7:1:0))
        for (mode, col, mk, lab) in (("uniform", :black, :circle, "uniform"), ("adaptive", :crimson, :utriangle, "adaptive"))
            rows = [i for i in axes(raw, 1) if raw[i, 1] == name && raw[i, 2] == mode]
            p = sortperm(raw[rows, 5])
            scatterlines!(ax, Float64.(raw[rows, 5][p]), Float64.(raw[rows, 6][p]); color=col, marker=mk, label=lab, markersize=11)
        end
        k == 1 && axislegend(ax; position=:lb, framevisible=false, labelsize=18)
    end
    savefig("fig_workprecision", fig)
end

# paper/benchmarks/directional.jl first
function fig_directional()
    raw = readdlm(joinpath(RES, "directional.csv"), ','; skipstart=1)
    logticks(r) = (10.0 .^ r, [rich("10", superscript(string(e))) for e in r])
    fig = Figure(size=(1200, 860))
    box = (:x => 0.05:0.05:1, :y => -1.55:0.1:1.55)
    for (k, (d, name)) in enumerate(((:all, "(a) every axis"), (:auto, "(b) chosen axes")))
        m = adaptive((x, y) -> y - sin(1 / x), box, (1e-4, 1e-2); directions=d)
        ax = Axis(fig[1, k]; limits=(0.05, 0.12, -1.15, 1.15), xlabel="x [–]", ylabel=k == 1 ? "y [–]" : "",
            title="$name: $(length(m.fcache)) evaluations", titlesize=19)
        xo, yo = MDBM.cubeoutlines(m)
        lines!(ax, xo, yo; color=:gray, linewidth=0.6)
        MDBM.mdbmplot!(ax, MDBM.reconstruct(m); color=:crimson, linewidth=2.5)
    end
    for (k, (name, title, xr, yr)) in enumerate((("chirp", "(c) y = sin(1/x)", 2:6, -8:2:0), ("dcurves", "(d) D-curves, 2 eq. in 3 par.", 3:6, -6:1:0)))
        ax = Axis(fig[2, k]; xscale=log10, yscale=log10, xlabel="evaluations [–]", ylabel=k == 1 ? "largest error [–]" : "", title=title, titlesize=19,
            xticks=logticks(xr), yticks=logticks(yr))
        for (mode, col, mk, lab) in (("uniform", :black, :circle, "uniform"), ("all", :crimson, :utriangle, "adaptive, every axis"), ("auto", :royalblue, :rect, "adaptive, chosen axes"))
            rows = [i for i in axes(raw, 1) if raw[i, 1] == name && raw[i, 2] == mode]
            scatterlines!(ax, Float64.(raw[rows, 5]), Float64.(raw[rows, 6]); color=col, marker=mk, label=lab, markersize=11)
        end
        k == 1 && axislegend(ax; position=:lb, framevisible=false, labelsize=18)
    end
    savefig("fig_directional", fig)
end

const ALL = (; fig_directional, fig_method_circle, fig_adaptive_curve, fig_cost_error, fig_indicators, fig_surface, fig_constraints, fig_branch_codim2, fig_neighbourgraph, fig_prediction, fig_orders, fig_workprecision)
for name in (isempty(ARGS) ? keys(ALL) : Symbol.(ARGS))
    r = ALL[name]()
    r === nothing || r isa Bool || println(name, " => ", r)
end
