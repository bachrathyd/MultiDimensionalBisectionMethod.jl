# Results — what was computed, with figures

Branch `v1`, package `MultiDimensionalBisectionMethod` (`import MultiDimensionalBisectionMethod as MDBM`).
Updated 2026-12-09 (R27–R29 added the same day, after the author's review). Every figure is produced by [figures/src/results_figures.jl](figures/src/results_figures.jl); to regenerate:

```powershell
julia --project=paper/figures -t 4 paper/figures/src/results_figures.jl
```

Conventions: all runs use the order-1 interpolation, acceptance `normp = 20`, `ncubetolerance = 0.5`, neighbour check at the end, unless stated. "Step" = one halving of the cube size h. Errors are distances from the true solution set, |f|/‖∇f‖ with the exact gradient. Timings are single runs on one thread with cheap test functions.

Where to look for more: log of the package work in [progress_julia_mdbm.md](progress_julia_mdbm.md), log of the article in [progress_article.md](progress_article.md), plan and decisions in [plan.md](plan.md), manuscript in [manuscript/main.pdf](manuscript/main.pdf).

| # | Topic | Figure |
|---|---|---|
| R1 | What the method stores and what the reconstruction draws | `fig_method_circle` |
| R2 | Adaptive refinement on a curve | `fig_adaptive_curve` |
| R3 | Error indicators and why the simple ones fail | `fig_indicators` |
| R4 | Cost against accuracy, adaptive vs uniform | `fig_cost_error` |
| R5 | Surfaces with mixed cube sizes | `fig_surface_adaptive` |
| R6 | Constraints: pinned points and cut reconstruction | `fig_constraints` |
| R7 | Stored side data and ordered constraints | `fig_sidedata` |
| R8 | Branching, two equations in 3D | `fig_branch_codim2` |
| R9 | Old neighbour graph on mixed cube sizes | `fig_neighbourgraph` |
| R10 | Speed and first-call time | tables |
| R11 | Open points | — |
| R12 | Prediction of the next step (box-counting dimension), budgets | `fig_prediction` |
| R13 | Extending the range of an axis | — |
| R14 | Predictive refinement: fewer evaluations for the same result | table |
| R15 | Constraints in any dimension: lines, surfaces, volumes in 2–6 parameters | table |
| R16 | Interpolation order 2 | `fig_orders` |
| R17 | Periodic parameters; automatic lines and surfaces in plots | — |
| R18 | Fractal dimension of a known set; time prediction on long runs | table |
| R19 | Data structures: hash map, sorted vector, tree | table |
| R20 | Region boundary: cut the triangles, or move the points onto the constraint | `fig_region_cut_snap` |
| R21 | Side data as shaded surface; refinement driven by the side data | `fig_sidedata` |
| R22 | Smooth (Bézier) rendering; level grading; orientation | `fig_bezier`, `fig_balancing` |
| R23 | Explanatory figures for the article | seven sketches |
| R24 | Overhead; comparison with the brute-force evaluation on the full grid | table |
| R25 | D-curves from two equations in three parameters; error of the semi-discretized stability boundary | `fig_dcurves` |
| R27 | Accuracy of the smoothed (Bézier) points; correction of the points from stored values | `fig_bezier`, tables |
| R28 | Scaling with the number of threads, against the full grid | tables |
| R29 | User functions written without care for types | table |
| R26 | Where each result is in the manuscript (after the rewrite of 2026-12-09) | table |

---

## R1. What the method stores and what the reconstruction draws

![method](figures/out/fig_method_circle.png)

Unit circle, initial grid step 1, 2 steps (h = 0.25): 48 n-cubes.

- (a) Each bracketing n-cube stores one point: the point of its fitted line closest to the cube centre. With the default tolerance a cube is kept if that point is within 1.5 half-sizes of its centre, so **20 of the 48 cubes hold a point outside themselves** (orange). These are the "duplicate" points along a curve that you asked about.
- (b) The reconstruction does not use those points. It puts a point on every cube edge with a sign change (blue), one point in every cube that has such edges (red), and joins them. Cubes without a sign-change edge draw nothing, so no merging and no thin connecting lines are needed.

Code: `reconstruct` in [src/reconstruct.jl](../src/reconstruct.jl) (`leafpoint`, `vertexof!`, `chains!`). Tests: "reconstruction inside the n-cubes" in [test/runtests.jl](../test/runtests.jl). Manuscript: §8.2–8.3. Log: progress_julia_mdbm.md, entry "ordered constraints, side data, P7 reconstruction".

---

## R2. Adaptive refinement on a curve

![adaptive curve](figures/out/fig_adaptive_curve.png)

Test curve y = 0.3 sin 3x + 0.8 exp(−40(x − 0.31)²), initial grid step 0.5, tolerance 1e-4, refine the worst 50 % per step.

- (a), (b) 936 cubes of levels 5–7 (h = 0.0156 … 0.0039); the small cubes are at the peak.
- (c) True error of every cube point: the largest is 1.3e-4, against the requested 1e-4 (dashed).
- Uniform refinement needs 9 721 evaluations for the same largest error; the adaptive run needs 3 390.

Code: `refine!` in [src/refine.jl](../src/refine.jl) (selection rules, `balance!`), error indicator at the end of `fitcube` in [src/stage.jl](../src/stage.jl). Tests: "adaptive refinement". Benchmark: [benchmarks/adaptive_cost.jl](benchmarks/adaptive_cost.jl) → [results/adaptive_cost.csv](benchmarks/results/adaptive_cost.csv). Manuscript: §7.

---

## R3. Error indicators and why the simple ones fail

![indicators](figures/out/fig_indicators.png)

Same curve, same tolerance, three indicators. Left: mesh and reconstruction (red) over the exact curve (blue). Right: true error of each cube point.

- (a) **Corner residual** — the naive estimate: how well the fitted line reproduces the corner values. For any curve y = g(x) it is exactly zero in every cube, so nothing is refined: 18 cubes, largest error 0.15. It also fails on symmetric meshes (see the log entry "core rewrite", finding on the disc).
- (b) **Parent–child model without safeguards** — compares the line fitted in a cube with the line of its parent. It stops too early on the flank of the peak (x ≈ 0.65), where the curvature changes sign inside the parent: largest error 9.2e-4, nine times the tolerance.
- (c) **Default** — the same indicator, but a cube's error is never taken below a quarter of its parent's, and neighbouring cubes differ by at most one level: largest error 1.3e-4.

All three selection rules (worst 50 % by count, min–max midpoint, mean–max midpoint) end in the same mesh; they need 9, 15 and 21 steps.

Code: `FitOptions` (`errorindicator`, `inheritederror`) in [src/stage.jl](../src/stage.jl). Tests: "safeguards", "corner residual is blind to f = y - g(x)". Benchmark: [benchmarks/adaptive_rules.jl](benchmarks/adaptive_rules.jl). Manuscript: §7.2 (indicator (a) first, as requested), §7.3.

---

## R4. Cost against accuracy, adaptive vs uniform

![cost](figures/out/fig_cost_error.png)

| Problem | Tolerance | Adaptive: evaluations, error | Uniform with at most that error |
|---|---|---|---|
| Curve with a peak (2D) | 1e-3 | 1 212, 9.2e-4 | 4 865 (6 steps), 5.0e-4 |
| | 1e-4 | 3 390, 1.3e-4 | 9 721 (7 steps), 1.3e-4 |
| | 1e-5 | 12 757, 9.8e-6 | 38 620 (9 steps), 7.8e-6 |
| Circle | 1e-4 | 2 581, 3.1e-5 | identical mesh |
| Sphere | 1e-3 | 70 623, 9.8e-4 | 70 823 (5 steps), 2.5e-4 |
| Needle x² + 16y² + 16z² = 1 | 1e-3 | 30 853, 9.5e-4 | 56 617 (5 steps), 9.5e-4 |

- Gain where the curvature varies: about 3× on the peak curve, 1.8× on the needle.
- No gain and no loss where it is uniform. The sphere row is the unfavourable case: a tolerance just below what 4 uniform steps reach (1.02e-3 with 16 581 evaluations) costs almost a whole extra level.
- Sensitivity: one more uniform step divides the error by 4 (second order in h) in all four problems.

Source: [benchmarks/adaptive_cost.jl](benchmarks/adaptive_cost.jl). Manuscript: §7.6, Table 3.

---

## R5. Surfaces with mixed cube sizes

![surface](figures/out/fig_surface_adaptive.png)

Needle ellipsoid, tolerance 3e-3: 3 976 cubes of levels 3–5, 27 248 triangles, colour = level of the cube.

- The surface is closed: no triangle edge belongs to only one triangle, and V − E + F = 2.
- This answers the question about continuity between a large cube and its small neighbours: the large cube takes over the points and edges that the small cubes have put on the common face. The first version, without that rule, had 1 056 open edges on this surface.
- It holds with and without the 2:1 level grading.

Code: `leaf!`, `facetpoints!`, `descend!` in [src/reconstruct.jl](../src/reconstruct.jl). Test: "adaptive surface is watertight with and without level balancing". Benchmark: [benchmarks/reconstruction.jl](benchmarks/reconstruction.jl) → [results/reconstruction.txt](benchmarks/results/reconstruction.txt). Manuscript: §8.4, Table 4.

---

## R6. Constraints: pinned points and cut reconstruction

![constraints](figures/out/fig_constraints.png)

This is the explanation of "boundary cubes were not clipped". There are two different outputs:

1. **The points of the cubes** (red in (c), (d)) — these were always forced onto the constraint boundary: in a cube where the constraint changes sign and the unconstrained point would be infeasible, the constraint is added as an equation.
2. **The reconstruction** (segments, triangles) — this is new, and its first version built the pieces from the equations only. In a cube cut by the constraint the piece then ran on to the cube face: the orange segment in (d) passes the line x = y, and in (a) the triangles cover whole cubes (area 4.25 instead of π at this coarse tolerance).

Fixed: the constraint values are interpolated to the points of the reconstruction and every segment or triangle is cut where the constraint is zero (black in (d), panel (b)). With tolerance 1e-3 the disc area is 3.1399 (π = 3.1416, −0.05 %), and the circle arc ends at |x − y| < 1e-9.

Also changed: the interior cubes of a constraint-only region are no longer refined (there is nothing to fit in them); the disc needs 596 cubes instead of 2 372 for the same area.

Code: `clipconstraints!`, `constraintat` in [src/reconstruct.jl](../src/reconstruct.jl); pinning in `fitcube` in [src/stage.jl](../src/stage.jl). Tests: "branching and constraint-only region", "a curve ends on the constraint boundary", "constraints". Manuscript: §5 (pinning); the cut is not written up yet (§8.5 plan note).

---

## R7. Stored side data and ordered constraints

(The figure of this example is in R21, in its shaded form.)

Example [examples/sidedata_delayed_oscillator.jl](../examples/sidedata_delayed_oscillator.jl): delayed oscillator x'' + 2ζx' + δx = b·x(t − 2π) + cos(Ωt), ζ = 0.05, Ω = 1.3 rad/s.

```julia
problem = MDBM.MDBMProblem(nothing, (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5);
    constraint = (gain_limit, stability),          # cheap first, costly last
    sidedata   = (δ, b) -> (amplitude = amplitude(δ, b),))
MDBM.solve!(problem, 40; refinementratio = 0.5, abstol = 2e-3, selection = :count)
(δs, bs), values = MDBM.getsidedata(problem)
```

- `gain_limit` = 1.2 − |b| (cheap), `stability` = 1 − spectral radius of the semi-discretized monodromy matrix (26 × 26 eigenvalue problem, 24 steps per delay), `amplitude` = 1/|D(iΩ)|.
- Result: 704 cubes; gain limit evaluated at 1 471 points, stability at 1 419, amplitude at 661 points — only where both constraints hold. The dots are the stored amplitudes; the black line is the boundary of the cut reconstruction; the resonance at δ ≈ Ω² = 1.69 shows as the red dots.
- Discretization: 24 steps per delay period (zeroth-order semi-discretization); the chart was not re-computed with more steps, so the boundary carries that discretization error.
- Ordered constraints save little here (52 of 1 471 stability evaluations) because the initial grid is coarse. Measured separately ([benchmarks/staged_constraints.jl](benchmarks/staged_constraints.jl)): 1–8 % with an initial step of 0.5, 25–38 % with steps 0.1 and 0.02 — the saving is the part of the initial grid outside the cheap constraint, which is what makes a fine initial grid affordable for small closed curves.
- Bug found through this figure and fixed: where two constraint boundaries meet (upper right corner, δ ≈ 4.7, b ≈ 1.0) a cube was dropped when the common point of the two boundaries lay outside it, leaving a notch in the region. Such a cube is now kept with one boundary pinned, or none. Test: "region bounded by two constraints: no hole where the boundaries meet" (area within 0.2 % of a fine-grid reference, one piece without a hole); see also [examples/04_constraint_region.jl](../examples/04_constraint_region.jl).

Code: `evaluate_side!`, staged loop in `stage!` in [src/stage.jl](../src/stage.jl); `getsidedata` in [src/output.jl](../src/output.jl). Test: "ordered constraint functions and side data".

---

## R8. Branching, two equations in 3D

![branch](figures/out/fig_branch_codim2.png)

- (a) x·y·(x² + y² − 0.49) = 0: two lines and a circle. The black dots are the points with more than two segments: the branch points come out of the construction without special treatment.
- (b) Sphere ∩ plane z = 0.3x: a closed curve from two equations in three parameters. The points on the cube faces are roots of the bilinear interpolant of both equations (Newton iteration); with independent linear fits per face the curve had two gaps.
- Both examples have grid nodes lying exactly on the solution. An exact zero at a node is treated as a tiny positive value; without that the sphere came out with Euler number 8 and this curve with 40 over-connected points.

Code: `leafpoint`, `multilinear`, `nodevalue` in [src/reconstruct.jl](../src/reconstruct.jl). Tests: "closed curve of codimension 2 in 3D", "closed surface, also with a grid node exactly on it".

---

## R9. Old neighbour graph on mixed cube sizes

![graph](figures/out/fig_neighbourgraph.png)

The adaptive curve of R2 (936 cubes), zoom at the peak, three ways to draw lines:

| Method | Lines | Isolated cube points | End points | Points with more than 2 lines |
|---|---|---|---|---|
| (a) `connect(m; mode = :signchange)` | 714 | 221 | 2 | 0 |
| (b) `connect(m; mode = :touching)` | 1 159 | 0 | 2 | 385 |
| (c) `reconstruct(m)` | 1 430 | – | 2 | 0 |

- `connect` already works across cube sizes (a fine cube finds its coarser neighbour).
- (a) gives one clean polyline through 715 cubes; the 221 cubes kept only by the distance rule stay unconnected. This is the old method extended to mixed sizes, and it is the fast option for curves.
- (b) connects everything but makes small loops (385 points with more than two lines).
- Triangles from the graph (4-cycles) are not valid for mixed sizes; for surfaces the reconstruction is the only correct option at present.

---

## R10. Speed and first-call time

Same results as MDBM.jl v0.2.2 (cubes, evaluations, errors, edges identical in every unconstrained case; [results/baseline_v0.2.2.csv](benchmarks/results/baseline_v0.2.2.csv) vs [results/v1_core.csv](benchmarks/results/v1_core.csv)):

| Case | Cubes | Solve, v0.2.2 → v1 | Connect, v0.2.2 → v1 | Reconstruct (v1) |
|---|---|---|---|---|
| Circle, 8 steps | 2 704 | 0.10 s → 0.014 s | 0.34 s → 0.001 s | – |
| Sphere, 5 steps | 23 048 | 5.7 s → 0.17 s | 31 s → 0.03 s | 0.18 s |
| Sphere, 6 steps | 93 544 | not run → 1.3 s | not run → 0.16 s | – |

- The reconstruction costs about 5× the neighbour-graph edges + triangles (0.18 s vs 0.036 s for 23 048 cubes), after two fixes of 2026-12-09 (it was 12×).
- First call in a fresh session ([benchmarks/ttfx.jl](benchmarks/ttfx.jl)): first 2D solve 0.3 s, first 3D problem with two equations and a constraint 0.5 s (4.8 s and 2.8 s without the precompile workload). The package precompiles once in about 30–36 s (measured 24 s before the reconstruction and plotting code was added; the agreed limit is about 40 s).

---

## R11. Open points

- Cut of the reconstruction at constraints: implemented and tested in 2D; not yet tested on a surface in 3D with a constraint.
- A part of the solution that crosses no edge of its cube (a small closed curve inside one cube) is found by the cube points but not drawn by the reconstruction.
- Not implemented yet: order-2 interpolation, dense start / automatic strategy for cheap functions, Bézier rendering, neighbour-consistency indicator, a non-memoized mode.
- Plotting: Plots.jl recipes and the Makie extension exist ([src/plotdata.jl](../src/plotdata.jl), [ext/MultiDimensionalBisectionMethodMakieExt.jl](../ext/MultiDimensionalBisectionMethodMakieExt.jl)); all figures here use the Makie extension with CairoMakie. GLMakie was not run in this session (no display), and Plots.jl recipes are tested only through `RecipesBase`, not by rendering.
- Examples: nine scripts in the new API in [examples/](../examples) (all run in this session; five also with their plots through CairoMakie). The 35 old-API scripts are in `examples/legacy_v0.2/` and are not ported.
- Periodic axis: the neighbour check and `connect` wrap around; the reconstruction does not join the two sides of the seam (a closed curve in polar coordinates comes out as one open polyline whose two ends lie on the seam).

---

## R12. Prediction of the next step (box-counting dimension), budgets

![prediction](figures/out/fig_prediction.png)

After every refinement step `solve!` stores the number of cubes, the new evaluations and the time of the step (`mdbm.steps`). `MDBM.predictstep(mdbm)` uses the last two steps:

- growth g = N_k / N_{k−1}, running box-counting dimension D̂ = log₂ g (uniform refinement);
- next step: N_k·g cubes, (new evaluations of step k)·g evaluations, (time of step k)·g seconds.

`solve!(mdbm, n; timelimit = …, evaluationlimit = …)` stops before a step whose prediction exceeds what is left of the budget; `verbosity = 2` prints the prediction after every step.

Measured (uniform refinement, no neighbour check; top row: predicted / actual number of new evaluations):

- Circle and sphere: the running dimension tends to 1 and 2. From step 4 on the prediction of the evaluations is within 2 % for both; the topological rule 2^(n−m) is 6–17 % low on the sphere in the first steps, because the number of cubes still grows faster than h⁻².
- Mandelbrot boundary (order 0, 400 iterations per point): the running dimension rises from 1.07 to 1.20 over steps 3–9. The prediction stays within 3 %; the topological rule is 12 % low at step 9 and gets worse with every step (it assumes dimension 1).
- Time: with these cheap functions a step takes milliseconds and the measured times scatter (garbage collection), e.g. the sphere step 5 was predicted 0.46 s and took 0.05 s after a slow step 4. The time prediction is only as good as the time of the last step is representative; it was not tested with an expensive function yet.

The MATLAB version predicts with 2^(n−m) and the cumulative time (`timelength_check.m`); the fractal-aware version did not exist before.

Code: `predictstep`, `summarize!`, budget check in `solve!` in [src/solve.jl](../src/solve.jl). Test: "step prediction and budget". Benchmark: [benchmarks/prediction.jl](benchmarks/prediction.jl) → [results/prediction.csv](benchmarks/results/prediction.csv). Manuscript: §9.3 (formula written, results not yet).

---

## R13. Extending the range of an axis

`MDBM.axesextend!(mdbm, :x; prepend = [-3.0, -2.0], append = [2.0, 3.0])` adds grid ticks before and/or after the present ones. All computed values are kept (the integer coordinates are shifted when ticks are prepended), the new initial cubes are added unevaluated, and `solve!` continues.

Test "extending the range of an axis": a circle of radius 2 computed on x ∈ [−1, 1], then extended to [−3, 3] and continued, gives the full part of the circle with the same error bound (2e-3 at 6 steps) and only cubes that the direct computation on the wide range also has.

Code: `axesextend!` in [src/problem.jl](../src/problem.jl).

---

## R14. Predictive refinement: fewer evaluations for the same result

Standard refinement evaluates the corners of all 2ⁿ children of a bracketing cube, although the solution passes through only some of them. With `predictive = true` only those children are evaluated which the parent's fitted solution set passes within `1 + predictivetolerance` half-sizes of; the others are not marked as examined, so the neighbour check still finds them if the solution does go there.

Evaluations, and whether the cubes that carry the reconstruction are the same as with standard refinement:

| Problem | Standard | Predictive, tolerance 1.0 | Predictive, tolerance 0.5 | Same solution-carrying cubes |
|---|---|---|---|---|
| Circle, 8 steps | 10 405 | 8 373 (−20 %) | 7 209 (−31 %) | yes |
| Tentacle \|x\|^⅓ + \|y\|^⅓ = 1, 7 steps | 4 005 | 3 285 (−18 %) | 2 917 (−27 %) | yes |
| Sphere, 5 steps | 70 823 | 56 969 (−20 %) | 49 109 (−31 %) | yes |
| Needle, adaptive 3e-3 | 13 465 | 10 819 (−20 %) | 9 187 (−32 %) | yes |
| Curve in 3D, 2 equations, 6 steps | 12 239 | 7 626 (−38 %) | 5 358 (−56 %) | yes |
| Surface in 4D, 3 steps | 56 729 | 45 777 (−19 %) | 39 913 (−30 %) | not compared |
| Curve in 4D, 3 equations, 5 steps | 24 835 | 12 389 (−50 %) | 7 621 (−69 %) | not compared |
| Peak curve, adaptive 1e-4 | 3 390 | 2 954 (−13 %) | 2 516 (−26 %) | error 9.0e-5 (standard 1.3e-4) |

- The saving grows with the number of equations: about 20–30 % for one equation, 40–55 % for two, 50–70 % for three.
- In the uniform cases the reconstruction is identical, segment for segment. The cubes that differ are only those kept by the distance rule, which carry no part of the solution.
- With tolerance 0.25 real parts are lost (e.g. 472 cubes on the circle): too tight.
- **Adaptive runs need the neighbour check after every step.** With the check only at the end, wrongly skipped children come back without a parent and are never refined: the peak curve then ended with an error of 5.0e-4 at a tolerance of 1e-4. `solve!` switches to `neighbourcheck = :every` by itself when `predictive` and an adaptive rule are both set.
- It is off by default. It relies on the neighbour check to repair wrong predictions, so a part of the solution that is isolated from everything found so far and is skipped stays lost; this was not provoked in the tests above and remains the risk to examine.

Code: `predictedchildren` in [src/stage.jl](../src/stage.jl), switch in `solve!` ([src/solve.jl](../src/solve.jl)). Test: "predictive refinement". Benchmark: [benchmarks/predictive.jl](benchmarks/predictive.jl) → [results/predictive.csv](benchmarks/results/predictive.csv). Not in the manuscript yet.

---

## R15. Constraints in any dimension: lines, surfaces, volumes in 2–6 parameters

The point of an n-cube is defined in one way for every number of parameters, equations and constraints: **the closest point to the cube centre on the fitted solution set that satisfies the linear model of every constraint**. It is found by an active-set iteration (pin the most violated constraint; release a pinned one whose multiplier is negative). An n-cube whose linear model has no such point within the acceptance region is dropped. No point with a negative constraint is returned; the reconstruction ends on the constraint boundaries in any dimension.

| Case | n-cubes | Smallest constraint value at the points | Largest \|c\| on the boundary of the reconstruction | Length / area / volume, error |
|---|---|---|---|---|
| 2D curve, 3 constraints (arcs inside a triangle) | 344 | 0 | 0 | 3.2893, +0.00 % |
| 3D surface, 1 constraint (spherical cap) | 2 404 | +7e-3 (cube points), 2e-16 (reconstruction) | 2e-16 | 5.0209, −0.11 % |
| 3D surface, 3 constraints (patch) | 1 208 | 0 | 0 | 2.3542, −0.08 % |
| 3D curve (2 equations), 1 constraint | 619 | −6e-17 | 6e-17 | 3.7506, −0.00 % |
| 3D volume (no equation), 2 constraints (half ball) | 1 196 | 0 | 1.2e-2 | 2.0698, −1.17 % |
| 4D surface (2 equations), 1 constraint | 1 116 | 8e-17 | 8e-17 | 5.6147, −0.69 % |
| 4D volume (1 equation), 1 constraint (cap of the 3-sphere) | 8 392 | 2e-16 | 2e-16 | 7.2842, −1.21 % |
| 4D curve (3 equations), 2 constraints | 203 | −1e-16 | 1e-16 | 1.9372 (no reference) |
| 4D region (no equation), 2 constraints (half 4-ball) | 16 008 | 0 | – | 2.4161, −2.08 % |
| 5D surface (3 equations), 2 constraints | 442 | −6e-17 | 6e-17 | (no reference) |
| 6D curve (5 equations), 2 constraints | 98 | 0 | 8e-17 | (no reference) |

- Feasibility holds to round-off wherever the constraints are linear; for curved constraint boundaries (ball) the boundary of the reconstruction is the zero of the interpolated constraint, so its distance from the true boundary is the discretization error (1.2e-2 at tolerance 2e-2).
- The volume errors follow the tolerance: the half 4-ball is −8.3 % at tolerance 0.1 and 0.05, −2.1 % at 0.025 (volume ∝ r⁴, so a boundary error δ gives about 4δ).
- A constraint that excludes the whole solution gives no n-cube (test).
- 6D with a mesh size of 1 lost the curve entirely; with 0.6 it is found (38 segments; with `predictive = true` the same 38 segments from 13 537 instead of 38 174 evaluations). In 6 parameters the linear model on a coarse n-cube is poor (long diagonal); order 0 or a finer initial mesh is the remedy.
- Found on the way and fixed: in the reconstruction, the part of a coarse face next to which there was no finer n-cube was skipped. Now a coarse face that finer neighbours have subdivided is always treated in its parts, and a mid-point that no n-cube has evaluated gets the value interpolated from the coarse face. This removed the special cases and is the same rule in every dimension.

Code: `closestfeasible`, `modelfeasible` in [src/stage.jl](../src/stage.jl); `ensurechild!`, `clipconstraints!` in [src/reconstruct.jl](../src/reconstruct.jl). Tests: "constraints in n dimensions: lines, surfaces, volumes". Benchmark: [benchmarks/constraints_nd.jl](benchmarks/constraints_nd.jl) → [results/constraints_nd.csv](benchmarks/results/constraints_nd.csv).

---

## R16. Interpolation order 2

![orders](figures/out/fig_orders.png)

Order 2 keeps the selection of order 1 and then improves the point of every n-cube with a quadratic model fitted on the 4ⁿ points of the n-cube and its halo (one more grid point in every direction). The halo points that are not known are evaluated as one batch. On this stencil the functions 1, ξ_j, ξ_j² − 5, ξ_jξ_l are orthogonal, so the quadratic fit is again a set of plain averages, like the linear one; the point is then moved onto the quadratic model by a few minimum-norm Newton steps (on the model, without function evaluations).

| Problem | Observed order: 0 / 1 / 2 | Extra evaluations of order 2 | Error at the finest step: order 1 → order 2 |
|---|---|---|---|
| Circle (2D) | 1.0 / 2.0 / 2.95 | +29 % | 4.8e-7 → 3.4e-9 |
| Skew closed curve (2D) | 1.0 / 2.0 / 2.97 | +30 % | 1.4e-6 → 3.6e-9 |
| Sphere (3D) | 0.94 / 2.03 / 3.03 | +34 % | 2.5e-4 → 2.7e-5 |
| Curve, 2 equations (3D) | 0.93 / 2.01 / 3.04 | +57 % | 6.1e-5 → 3.3e-6 |

- The orders are 1, 2 and 3 in the cube size h (errors ÷2, ÷4, ÷8 per step).
- For the accuracy of the **points**, order 2 is cheaper than refining: on the skew curve, 1.7e-6 needs 3 603 evaluations with order 2 (6 steps) and about 22 000 with order 1 (9 steps).
- It does not improve what is drawn between the points: straight segments and flat triangles stay second-order accurate.
- An n-cube whose halo leaves the examined range keeps its order-1 point; so does one where the correction is larger than half a half-size.

Code: `quadraticmodel`, `quadraticeval`, `quadraticpoints!`, `halokeys` in [src/stage.jl](../src/stage.jl). Test: "interpolation order 2 (halo stencil)". Benchmark: [benchmarks/interpolation_orders.jl](benchmarks/interpolation_orders.jl).

---

## R17. Periodic parameters; automatic lines and surfaces in plots

- Reconstruction across a periodic seam: the points on the two sides of the seam are kept as two points (so nothing is drawn across the whole range) and are marked as identical in `R.twin`. `boundaryfacets` and any search for closed loops use that identification: the closed curve r = 1.5 + 0.3 cos φ has no open end. This gives what "connect across the seam, then leave those lines out when plotting" would give.
- `mdbmplot(problem)` and Plots' `plot(problem)` draw the reconstruction by default when the solution set is a curve or a surface in at most 3 parameters; `connection = false` gives the points only, `connection = true` forces it. For higher-dimensional sets nothing is reconstructed unless `reconstruct` is called. A 3-dimensional set (tetrahedra) is drawn by the triangles of its boundary.

Code: `twin` in `_reconstruct` ([src/reconstruct.jl](../src/reconstruct.jl)); `autoconnection` in [src/plotdata.jl](../src/plotdata.jl); [ext/MultiDimensionalBisectionMethodMakieExt.jl](../ext/MultiDimensionalBisectionMethodMakieExt.jl). Tests: "periodic axis", "plot data and Plots.jl recipes".

---

## R18. Fractal dimension of a known set; time prediction on long runs

Julia set of z → z² − 1, known dimension **1.2683** (the value used in the 2012 paper). Order 0, uniform refinement from a mesh size of 0.5 down to h = 1.5e-5 (15 steps, 7.7 million n-cubes, 21 million evaluations with up to 1000 iterations each, about 40 s on 8 threads). D̂ = log₂ of the ratio of the numbers of n-cubes of consecutive steps.

| Step | h | n-cubes | D̂ of the step | D̂ fitted over the last 6 steps |
|---|---|---|---|---|
| 11 | 2.4e-4 | 230 052 | 1.2657 | 1.2558 |
| 12 | 1.2e-4 | 554 664 | 1.2697 | 1.2627 |
| 13 | 6.1e-5 | 1 335 396 | 1.2676 | 1.2674 |
| 14 | 3.1e-5 | 3 213 744 | 1.2670 | 1.2681 |
| 15 | 1.5e-5 | 7 736 428 | 1.2674 | **1.2680** |

- **Accuracy: 1.2680 against 1.2683**, an error of 0.02 %; the single-step values of the last three steps are within 0.1 %. (The 2012 paper reported 1.2753 from an extrapolation over 12 steps.)
- **The neighbour check after every step is essential for this.** Without it the estimate settles at 1.168 (−8 %) and stays there down to h = 7.6e-6: a part of the set that lies in an n-cube without a sign change at a coarse level is dropped with all its finer structure and never comes back. This is the systematic error of any box count by bisection alone.
- Boundary of the Mandelbrot set (Hausdorff dimension 2): the single-step estimate rises steadily, 1.21 → 1.35 → 1.55 → 1.73 at steps 8, 10, 12, 14 (h = 3e-5), and has not converged. With 1000 iterations per point the classification of points very close to the boundary is itself approximate at that scale, so this run shows the trend towards 2 but does not determine the value.

Prediction of the next step on these runs (steps of 3 s and longer):

| Run | Step | Evaluations: predicted / actual | Time: predicted → actual |
|---|---|---|---|
| Julia set | 13 | 1.003 | 3.1 s → 3.6 s (−13 %) |
| | 14 | 1.001 | 8.7 s → 7.9 s (+10 %) |
| | 15 | 0.999 | 19.1 s → 21.0 s (−9 %) |
| Julia set, no neighbour check | 15 | 1.000 | 8.4 s → 8.6 s (−2 %) |
| | 16 | 1.000 | 19.3 s → 24.1 s (−20 %) |
| Mandelbrot boundary | 13 | 1.004 | 2.8 s → 3.3 s (−16 %) |
| | 14 | 1.010 | 10.4 s → 12.0 s (−13 %) |

- Evaluations are predicted within 1 %; the time within 2–20 %, with a tendency to underestimate the last step of a run (memory growth) and whenever the growth factor is still rising (Mandelbrot).
- As requested, `solve!` now announces a step only if it is predicted to take at least 5 s (`predictionthreshold`); shorter steps are not reported.

Benchmark: [benchmarks/fractal_dimension.jl](benchmarks/fractal_dimension.jl) → [results/fractal_dimension.csv](benchmarks/results/fractal_dimension.csv).

---

## R19. Data structures: hash map, sorted vector, tree

**What the package uses.** Every grid point and every n-cube is identified by integers on a fixed virtual grid (an initial cell is 2⁴⁰ integer steps wide, so 40 halvings are possible and nothing is renumbered when the mesh is refined; refined axis values are computed on demand, not stored).

- Function values: hash map `point → value` (`Dict`), one for f, one for the constraints, one for the side data.
- n-cubes: a vector, plus a hash set of every n-cube ever examined.
- Neighbours: the neighbour of an n-cube across a face has the same integer corner shifted by the cube size, so it is found by one hash lookup; a *coarser* neighbour is found by looking up the ancestors of that position (corner rounded down to the coarser grid), one lookup per level; a candidate that *contains* finer n-cubes is recognised through a set of all ancestors of the current n-cubes.
- Reconstruction: hash map `face → point`, with a face key that is the same from every n-cube that contains the face.

**What was not done before, and is measured now.** The sorted vector and the 2ⁿ-tree (quadtree / octree and its analogue in more dimensions) had only been planned. They are now implemented stand-alone in the benchmark and compared on the point sets and access patterns of real runs; they are not built into the solver.

Point store (time per item, single thread):

| Point set | Structure | Build, ns per point | Lookup, ns | Memory, MiB |
|---|---|---|---|---|
| Circle 2D, 12 steps, 163 069 points | hash map, tuple key (used) | 54 | 36 | 6.3 |
| | hash map, one integer key | 49 | 15 | 4.3 |
| | sorted vector, binary search | 13 | 70 | 3.7 |
| | 2ⁿ-tree | 88 | 67 | 4.0 |
| Sphere 3D, 6 steps, 289 579 points | hash map, tuple key (used) | 76 | 29 | 16.5 |
| | hash map, one integer key | 36 | 18 | 8.5 |
| | sorted vector, binary search | 13 | 63 | 8.8 |
| | 2ⁿ-tree | 62 | 42 | 5.7 |
| 3-sphere 4D, 3 steps, 56 513 points | hash map, tuple key (used) | 64 | 24 | 5.1 |
| | hash map, one integer key | 35 | 12 | 2.1 |
| | sorted vector, binary search | 10 | 55 | 2.2 |
| | 2ⁿ-tree | 168 | 31 | 1.7 |

Neighbour query on meshes of mixed cube sizes (find the n-cube across every face, same size or coarser):

| Mesh | Structure | Build, ns per n-cube | Query, ns |
|---|---|---|---|
| Peak curve 2D, adaptive 1e-6, 10 680 n-cubes | hash map + ancestors (used) | 35 | 127 |
| | sorted vector + binary search | 74 | 171 |
| | 2ⁿ-tree descent | 74 | 65 |
| Needle 3D, adaptive 1e-3, 9 624 n-cubes | hash map + ancestors (used) | 36 | 91 |
| | sorted vector + binary search | 117 | 160 |
| | 2ⁿ-tree descent | 60 | 60 |

- Lookups dominate (2ⁿ per n-cube): the hash map is 2–3 times faster than the sorted vector and 1.3–2 times faster than the tree. The sorted vector builds fastest (one merge per step) but its lookups are the slowest.
- A tree answers neighbour queries on mixed sizes 1.5–2 times faster than the hash map with the ancestor walk, as expected. But a query costs 0.06–0.13 µs either way, i.e. a few milliseconds for a whole mesh of 10⁴ n-cubes; it matters only if one function evaluation costs well under a microsecond.
- A possible gain that stays within hashing: a key that hashes as one integer halves the lookup time (15 instead of 36 ns). It is not implemented; the virtual coordinates of several axes do not fit into one 64-bit integer, so it needs a dedicated key type.
- Conclusion for the present: hash maps are kept. The tree is the candidate if neighbour queries ever dominate, which they do not in any of the runs measured here.

Benchmark: [benchmarks/storage.jl](benchmarks/storage.jl) → [results/storage.csv](benchmarks/results/storage.csv).

---

## R20. Region boundary: cut the triangles, or move the points onto the constraint

![cut and snap](figures/out/fig_region_cut_snap.png)

`reconstruct(mdbm; constraints = …)` has three modes, all for any number of parameters, equations and constraints:

- `:none` (a): the simplices of the bracketing n-cubes as they are.
- `:snap` (b): **the constraint appended as an equation** at every point where it is violated: the point is moved onto c = 0 by the smallest displacement that keeps it on the solution set (fitted gradients of the n-cubes around it). No point is created; simplices without a feasible point are dropped; the triangles at the boundary are distorted.
- `:cut` (c, default): every simplex is cut where the interpolated constraint is zero; new points are created on the boundary and the simplices keep their shape.

Disc 1 − x² − y² ≥ 0 at the coarse tolerance 2e-2: area 4.250 / 3.092 / 3.080 (π = 3.1416), with 273 / 221 / 249 points. At tolerance 1e-3 both are within 0.5 % (cut: 3.1399). On the sphere with the constraint z ≥ 0.2 the snapped boundary points satisfy |c| < 1e-9 and stay within 5e-3 of the sphere (test).

Code: `snapconstraints!`, `clipconstraints!`, `vertexgradients` in [src/reconstruct.jl](../src/reconstruct.jl). Test: "constraints in the reconstruction: cut, snap, none".

---

## R21. Side data as shaded surface; refinement driven by the side data

![side data](figures/out/fig_sidedata.png)

The delayed-oscillator example of R7, drawn as requested: the triangles are shaded by the stored amplitude, the mesh is thin and white.

- `MDBM.interpolatesidedata(mdbm, R)` gives the stored side data at the points of the reconstruction (multilinear interpolation of the values stored at the corners of each n-cube; nothing is evaluated).
- (a) The adaptive mesh follows the boundary only; the side data has no influence on it (default).
- (b) **New, optional:** `solve!(…; sidedatatol = 0.25)` also refines an n-cube if the side data varies by more than the tolerance over its corners (here log₁₀ of the amplitude; `sidedatametric` chooses the scalar). The mesh becomes fine around the resonance at δ ≈ Ω² = 1.69: 2 551 n-cubes instead of 709, stability evaluated at 3 623 instead of 1 429 points, amplitude at 2 826 instead of 666.
- The two criteria work side by side: an n-cube is split if either the boundary error or the side-data variation asks for it.
- Limit: the criterion sees the side data only at the corners of the present n-cubes, so a ridge much narrower than the coarse n-cubes is not noticed until something else refines there (in the test a tolerance of 20 on a ridge of height 100 was not triggered from the initial mesh, a tolerance of 5 was).

Code: `sideselection` in [src/solve.jl](../src/solve.jl), `interpolatesidedata` in [src/reconstruct.jl](../src/reconstruct.jl). Test: "refinement driven by side data".

---

## R22. Smooth (Bézier) rendering; level grading; orientation

![bezier](figures/out/fig_bezier.png)

- `MDBM.smooth(R, mdbm; subdivisions = 5)` replaces every segment or triangle by cubic Bézier pieces that pass through its points and are tangent there to the fitted solution set (control point = a third of the edge, projected onto the tangent space at the vertex; with the projector of the fitted gradients it holds for any number of equations). No function is evaluated.
- It makes the picture smooth with far fewer n-cubes. It does **not** make the points more accurate: the curve passes through the same points. Where the fitted gradients are inaccurate small dimples remain (visible in (b)); at a kink of the solution the rounding is wrong.
- The first version, the quadratic construction of the MATLAB code, is not tangent at the vertices (the two estimates of the edge control point are averaged) and reduced the turning angle by only 40 %; it was replaced.
- Triangles of a surface from one equation are oriented consistently, normal towards f > 0 (needed for shading; it also tells the two sides apart).

![balancing](figures/out/fig_balancing.png)

Level grading on the flank of the peak curve (tolerance 1e-4, indicator without the inherited-error safeguard): no grading 2 831 evaluations, largest error 9.2e-4; at most 2 levels between neighbours 2 862, 4.6e-4; 2:1 grading 2 883, 1.3e-4. On a curve whose curvature changes gradually (|x|⁶ + |y|⁶ = 1) the three meshes are practically the same (1 376 / 1 376 / 1 384 n-cubes at tolerance 1e-5), so that curve does not show the effect.

---

## R23. Explanatory figures for the article

Made for the engineering-style rewrite of the manuscript; all in `paper/figures/out`, script [figures/src/explain_figures.jl](figures/src/explain_figures.jl).

| Figure | Shows |
|---|---|
| `fig_bisection` | bisection of an interval; several roots on an initial mesh; bracketing squares of a curve in the plane (computed) |
| `fig_fit` | one n-cube: corner values, fitted line, closest point to the centre, gradient; two equations in a square; two equations in a cube (line and its closest point) |
| `fig_acceptance` | why a point outside its n-cube is kept: a line that cuts a corner has its closest point outside; the acceptance limits in the 2-norm and the 20-norm |
| `fig_neighbourhoods` | all / facing / sign-change neighbours in 2D; a curve from two equations leaving a cube through two faces |
| `fig_neighbourschedule` | disc with a thin arm: no neighbour check (arm lost, 2 098 evaluations), check at the end (2 622), check after every step (3 026), with the evaluated points |
| `fig_indicator_sketch` | what the three error indicators measure in one parent n-cube and its children |
| `fig_chains` | reconstruction in one n-cube: curve in a square, the ambiguous case with four sign-change edges, surface in a cube with edge / face / cube points, curve in a cube |

![fit](figures/out/fig_fit.png)
![acceptance](figures/out/fig_acceptance.png)
![chains](figures/out/fig_chains.png)
![indicator sketch](figures/out/fig_indicator_sketch.png)
![neighbour schedule](figures/out/fig_neighbourschedule.png)

Two things these figures made visible:
- `fig_chains` (b): an n-cube whose two diagonals have opposite signs has a fitted gradient of zero and is **dropped by order 1**; only order 0 keeps it. The reconstruction then joins the four edge points through one point, while the true set has two separate branches (the ambiguous case of marching squares).
- `fig_indicator_sketch` (a): for a curve y = g(x) the fitted line reproduces all four corner values exactly, so the corner residual is zero although the line is far from the curve.

---

## R24. Overhead; comparison with the brute-force evaluation on the full grid

One thread for both, best of repeated runs. "Full grid" = the function on every point of the grid with the finest cube size of the MDBM run (what a contour plot needs); in 2D the marching-squares contour (Contour.jl) is timed in addition, in 3D nothing is extracted from the grid, which favours the brute force.

| Problem | h | MDBM evaluations | MDBM time | Full-grid evaluations | Full-grid time | f cost | MDBM overhead per evaluation | Break-even cost of f |
|---|---|---|---|---|---|---|---|---|
| Circle, uniform, 6 steps | 1.6e-2 | 2 581 | 2.2 ms | 66 049 | 0.2 + 0.4 ms | 3.0 ns | 0.85 µs | 34 ns |
| Circle, uniform, 9 steps | 2.0e-3 | 20 565 | 17 ms | 4 198 401 | 15 + 33 ms | 3.5 ns | 0.84 µs | 4.2 ns |
| Peak curve, adaptive 1e-4 | 3.9e-3 | 3 390 | 7.3 ms | 1 050 625 | 17 + 6 ms | 16 ns | 2.15 µs | 6.9 ns |
| Peak curve, adaptive 1e-5 | 9.8e-4 | 12 757 | 28 ms | 16 785 409 | 272 + 135 ms | 16 ns | 2.17 µs | 1.7 ns |
| Sphere, uniform, 4 steps | 6.3e-2 | 16 581 | 20 ms | 274 625 | 1.1 ms | 3.9 ns | 1.22 µs | 78 ns |
| Sphere, uniform, 6 steps | 1.6e-2 | 289 633 | 421 ms | 16 974 593 | 63 ms | 3.7 ns | 1.45 µs | 25 ns |
| Curve in 3D (2 equations), 6 steps | 1.6e-2 | 12 279 | 12 ms | 16 974 593 | 62 ms | 3.7 ns | 0.93 µs | 0.7 ns |

- **Overhead: 0.8–2.2 µs per function evaluation** (storage, fits, selection; the adaptive runs are at the upper end).
- MDBM evaluates 0.07–6 % of the full grid.
- With these trivially cheap functions (3–16 ns) MDBM is already faster than the grid evaluation alone for the adaptive curve and the curve in 3D, level for the fine circle, slower for the coarse circle and the sphere.
- **Break-even: a function that costs more than about 0.1 µs is cheaper with MDBM in every case measured.**
- Sensitivity: single machine, single thread, timings of milliseconds; the ratios are reliable to perhaps ±20 %, not better.

Benchmark: [benchmarks/bruteforce.jl](benchmarks/bruteforce.jl) → [results/bruteforce.txt](benchmarks/results/bruteforce.txt). Manuscript: §9, Table 4.

---

## R25. D-curves from two equations in three parameters; error of the semi-discretized stability boundary

![dcurves](figures/out/fig_dcurves.png)

Delayed oscillator of R7/R21 without forcing: D(λ) = λ² + 2ζλ + δ − b·e^(−2πλ), ζ = 0.05. With λ = iω: δ − ω² − b·cos 2πω = 0 and 2ζω + b·sin 2πω = 0, two equations in (δ, b, ω).

- Box δ ∈ [−1, 5], b ∈ [−1.5, 1.5] (both in 1/s²), ω ∈ [0.0625, 2.5625] rad/s; initial mesh 0.5 × 0.5 × 0.125; adaptive, tolerance 1e-3: **1 130 n-cubes, 13 927 evaluations, 1 218 segments, six separate curves** (the sixth only touches a corner of the box), 12 open ends, all on the boundary of the box. Largest |D| at the points: 1.8e-3.
- The root ω = 0 (line δ = b) is outside the chosen ω range and is added as a straight line.
- **Independent check of the stable region of R21** (constraint from the zeroth-order semi-discretization): distance of its boundary points (those not on the gain limit) from the D-curves and the line δ = b, in the (δ, b) plane:

| Steps per delay | Largest distance | Mean distance |
|---|---|---|
| 24 (used in R7, R21) | 0.112 | 0.032 |
| 48 | 0.070 | 0.016 |
| 96 | 0.029 | 0.0080 |
| 192 | 0.015 | 0.0042 |

- The error of the stability boundary is first order in the step of the semi-discretization and, with 24 steps, **50 times larger than the tolerance of the bisection (2e-3)**. The stability chart of R21 is limited by the model, not by MDBM. If the figure of the paper should show a converged chart, 24 steps are not enough.

Script: `fig_dcurves` in [figures/src/explain_figures.jl](figures/src/explain_figures.jl). Manuscript: Appendix B.

---

## R26. Where each result is in the manuscript (after the rewrite of 2026-12-09)

The manuscript was rewritten for engineering readers: every part starts from a figure, the formulas follow in a shorter form. Ten sections and two appendices; 48 pages in the double-spaced review layout, 23 pages in the single-column journal layout (`3p`).

| Manuscript | Content | Figures / tables | Results |
|---|---|---|---|
| §2 Basic idea and problem statement | bisection → squares → n-cubes; problem; algorithm | Fig. 1 `fig_bisection`, Fig. 2 `fig_method_circle` | R1, R23 |
| §3 Selection and interpolation | order 0; order 1 as averages + pseudoinverse; acceptance region; order 2 | Fig. 3 `fig_fit`, Fig. 4 `fig_acceptance`, Fig. 5 `fig_orders` | R16, R23 |
| §4 Neighbour check | three neighbourhoods; when to run it | Fig. 6 `fig_neighbourhoods`, Fig. 7 `fig_neighbourschedule` | R9, R23 |
| §5 Constraints | closest feasible point in any dimension; ordered evaluation | Fig. 8 `fig_pinning`, Table 1 | R6, R13, R15 |
| §6 Adaptive refinement | three indicators, safeguards, selection, grading, predictive refinement, results | Fig. 9 `fig_indicator_sketch`, Fig. 10 `fig_indicators`, Fig. 11 `fig_balancing`, Table 2 | R2–R4, R14, R22 |
| §7 Reconstruction | points on edges/faces, simplices, mixed sizes, cut or move at constraints, smooth rendering | Fig. 12 `fig_chains`, Fig. 13 `fig_region_cut_snap`, Fig. 14 `fig_bezier`, Table 3 | R5, R8, R17, R20, R22 |
| §8 Regions and side data | problems without an equation; side data; refinement by side data | Fig. 15 `fig_sidedata` | R7, R21 |
| §9 Implementation and cost | storage, comparison of data structures, overhead and brute force, box-counting dimension and prediction, settings | Tables 4, 5 | R10–R12, R18, R19, R24 |
| Appendix A | listings | – | – |
| Appendix B | D-curves from two equations, check of the stable region | Fig. B.1 `fig_dcurves` | R25 |

Not in the paper, in Appendix-Extra only: classic neighbour-graph connection, quadratic Bézier of the MATLAB code, derivations, cost–error curves, adaptive surface figure, branch points, prediction figure.

---

## R27. Accuracy of the smoothed (Bézier) points; correction of the points from stored values

Question: are the points generated by `smooth` accurate, and why were the edges visible on the smoothed sphere? Checked by evaluating the exact distance from the solution set at every generated point ([benchmarks/smooth_accuracy.jl](benchmarks/smooth_accuracy.jl), output in [benchmarks/results/smooth_accuracy.txt](benchmarks/results/smooth_accuracy.txt)). Initial cell 1, range −2…2, h = cube size, every edge in 5 parts.

**Finding 1: the patches through the reconstructed points are not more accurate than the points.** Sphere x² + y² + z² = 1, largest / mean distance:

| h | vertices of the reconstruction | points of the flat pieces | cubic patches, fitted cube gradients | cubic patches, exact gradients |
|---|---|---|---|---|
| 0.5 | 9.6e-2 / 5.4e-2 | 9.4e-2 / 6.4e-2 | 9.2e-2 / 5.5e-2 | 9.2e-2 / 5.4e-2 |
| 0.25 | 2.4e-2 / 1.2e-2 | 2.3e-2 / 1.5e-2 | 2.3e-2 / 1.3e-2 | 2.3e-2 / 1.3e-2 |
| 0.125 | 5.9e-3 / 2.9e-3 | 5.8e-3 / 3.5e-3 | 5.7e-3 / 3.0e-3 | 5.7e-3 / 3.0e-3 |
| 0.0625 | 1.5e-3 / 7.1e-4 | 1.5e-3 / 8.6e-4 | 1.4e-3 / 7.5e-4 | 1.4e-3 / 7.3e-4 |

Everything is second order and equal to the error of the vertices; even exact gradients change nothing.

**Finding 2: why the edges were visible.** The vertices are roots of linear interpolants along the edges of the n-cubes. Their error is f″·t(1−t)·h²/(2|∇f|): zero at a corner, largest at the middle of an edge, so it changes from vertex to vertex, and vertices can be very close to each other. A smooth surface forced through such points must be wavy. Angle between neighbouring pieces at h = 0.25: flat triangles up to 16.1° (mean 4.2°); cubic patches up to 15.2° (mean 2.7°) with the fitted gradients and 12.4° (mean 2.6°) with the **exact** gradients. The gradients were not the cause (the mean of the fitted cube gradients is off by up to 5.6°, which adds the banding, but the dimples remain with exact gradients).

**Remedy (new, `smooth(R, mdbm; correct = true)`, the default).** The stored values contain the missing term: next to an edge with end values f₀, f₁ the values f₋₁, f₂ one cube size further out are in the hash map wherever the neighbouring n-cube was examined. The second difference d = (f₋₁ − f₀ − f₁ + f₂)/2 completes the multilinear interpolant of the n-cube, f̃ = f_ml − Σ_j ½ d_j t_j (1 − t_j) (exact for quadratic functions; divided differences are used, so unequal initial cells are allowed). Every point is moved onto f̃ = 0 by the shortest Newton step (2 iterations, mean of the n-cubes that use the point), and the gradients of f̃ at the corrected points are used for the patches. **No function evaluation.** Points on a constraint boundary are not moved, points on the boundary of the range stay on it, the two sides of a periodic seam move together, a step longer than half of the smallest n-cube at the point is not taken.

Torus (ρ − 1.1)² + z² = 0.5² (not quadratic), largest / mean distance:

| h | vertices | corrected vertices | corrected patches | improvement of the mean |
|---|---|---|---|---|
| 0.25 | 3.6e-2 / 1.5e-2 | 4.2e-3 / 2.6e-4 | 4.2e-3 / 2.7e-4 | 60× |
| 0.125 | 9.1e-3 / 3.7e-3 | 2.9e-4 / 2.3e-5 | 3.1e-4 / 2.6e-5 | 160× |
| 0.0625 | 2.3e-3 / 9.2e-4 | 3.6e-5 / 2.0e-6 | 3.6e-5 / 2.7e-6 | 450× |

- The corrected points are **third order** (the largest error falls by 15 and 8 per halving, the mean by 11).
- Sphere as a quadratic function: the model is exact, the corrected vertices are at 1e-8 and below, and the error left is that of the cubic patch: 8.2e-4, 3.5e-5, 2.5e-6, 1.7e-7 for h = 0.5 … 0.0625 (**fourth order**), against 9.4e-2 … 1.5e-3 for the flat pieces.
- Angle between neighbouring pieces on the sphere at h = 0.25: at most **1.7°** (mean 0.8°), which is the faceting of the 5 parts per edge. On the torus the mean falls from 5.8° to 1.5° at h = 0.25; single large angles remain at nearly degenerate triangles (up to 14° at h = 0.25, 37° at 0.125, 10° at 0.0625; one of 90° on the sphere at h = 0.125).
- Gradient at the points from the completed model: exact for the sphere; torus, largest angle to the exact gradient 2.2° / 0.74° / 0.21° (mean of fitted cube gradients: 9.1° / 6.5° / 4.1°).
- Curve of two equations in three parameters (sphere ∩ plane): vertices 2.2e-2 → 3.3e-8 at h = 0.25 (quadratic and linear function, exact model); patches 1.2e-5.
- Sphere of the figure (√(x²+y²+z²) − 1, not quadratic), h = 0.25, 2 160 triangles: flat 1.7e-2, patches on the reconstructed points 1.7e-2, on the corrected points 9.4e-4.
- Limits: the outer values must be stored. Where an n-cube has no examined neighbour (isolated n-cubes, boundary of the range, next to much coarser n-cubes) the second difference is one-sided or zero and the point keeps its second-order error: this is the difference between the largest and the mean error of the torus. A kink is rounded off wrongly as before. `reconstruct` is unchanged; `correct = false` gives the previous behaviour.
- Possible further use (not done): the same completed model could replace the linear interpolation in `reconstruct` itself, or give a cheap third-order alternative to interpolation order 2, which needs additional evaluations (R16).

![bezier](figures/out/fig_bezier.png)

Tests: "smooth (Bezier) version of a reconstruction" (14 tests: no evaluation, closed surface, error at least 10 times smaller for √-sphere in 2 and 3 parameters and at least 20 times smaller for a curve from two equations, cut points on a constraint not moved). Manuscript: §7.4, Fig. 14.

---

## R28. Scaling with the number of threads, against the full grid

Question: does the method scale with the number of threads, in particular the neighbour check, compared with the brute-force evaluation? Script [benchmarks/threads.jl](benchmarks/threads.jl), raw data [benchmarks/results/threads.csv](benchmarks/results/threads.csv). Intel i5-10400 (6 cores, 12 hardware threads), Julia 1.12.6; best of up to 5 runs. The cost of the function is set by an artificial loop; the cost per call is measured from the full-grid run on one thread. The full grid is evaluated with the same `Threads.@threads` loop.

**What is parallel:** only the calls of the user's function (one threaded batch per stage). Everything else is serial: finding the missing corner points, the hash maps, the fits, the selection and splitting, and the neighbour check (its candidate search is serial, the function values of the candidates are again one threaded batch).

Speed-up against one thread (MDBM / full grid):

| Cost of one call | Problem | 2 threads | 4 threads | 6 threads | 12 threads |
|---|---|---|---|---|---|
| 0.02 µs | sphere, 4 steps (16 581 evaluations) | 1.0 / 2.0 | 1.0 / 3.7 | 1.0 / 5.2 | 1.0 / 6.4 |
| 0.02 µs | sphere, 6 steps (289 633) | 1.0 / 2.0 | 1.0 / 3.6 | 1.0 / 5.0 | 1.0 / 8.2 |
| 0.9 µs | sphere, 4 steps | 1.2 / 2.0 | 1.4 / 3.9 | 1.3 / 5.2 | 1.5 / 7.1 |
| 0.9 µs | peak curve, adaptive 1e-4 (3 390) | 1.1 / 2.0 | 1.1 / 3.9 | 1.2 / 5.3 | 1.1 / 7.2 |
| 8.7 µs | sphere, 4 steps | 1.8 / 2.0 | 2.8 / 3.9 | 3.4 / 5.6 | 3.7 / 6.9 |
| 8.7 µs | peak curve, adaptive 1e-4 | 1.6 / 2.0 | 2.3 / 3.8 | 2.6 / 5.2 | 2.4 / 7.1 |
| 90 µs | sphere, 4 steps | 1.95 / – | 3.7 / – | 4.9 / – | 6.3 / – |
| 90 µs | peak curve, adaptive 1e-4 | 1.9 / – | 3.6 / – | 4.7 / – | 5.6 / – |

Time of the full grid divided by the time of MDBM, same number of threads (above 1: MDBM is faster):

| Cost of one call | Problem | 1 thread | 6 threads | 12 threads | limit (ratio of the numbers of evaluations) |
|---|---|---|---|---|---|
| 0.02 µs | sphere, 4 steps | 0.27 | 0.05 | 0.04 | 16.6 |
| 0.9 µs | sphere, 4 steps | 7.1 | 1.9 | 1.5 | 16.6 |
| 8.7 µs | sphere, 4 steps | 14.6 | 9.0 | 7.9 | 16.6 |
| 90 µs | sphere, 4 steps | – | 15.4 | 14.8 | 16.6 |
| 0.02 µs | peak curve | 3.4 | 0.58 | 0.42 | 310 |
| 0.9 µs | peak curve | 88 | 20 | 13.5 | 310 |
| 8.7 µs | peak curve | 248 | 124 | 84 | 310 |
| 90 µs | peak curve | – | 302 | 240 | 310 |

- **The method scales as well as the full grid only if the function is expensive compared with the bookkeeping.** The run time follows T ≈ n_ev·(s + c/p): s = 1.2 µs of serial bookkeeping per evaluation (sphere; 2.3 µs for the adaptive curve), c the cost of a call, p the effective number of threads (5.2–5.6 on the 6 cores). Check: sphere, c = 8.7 µs, 6 threads: 16 536·(1.19 + 8.74/5.5) µs = 46 ms, measured 48 ms.
- c = 90 µs: speed-up 4.9 on 6 cores and 6.3 with hyper-threading, within 10 % of the full grid. c = 9 µs: 3.4 (the full grid: 5.6). c ≤ 1 µs: no gain from threads. For the functions the method is meant for (milliseconds and more) the scaling is that of the function itself.
- For the adaptive curve the bookkeeping per evaluation is larger (s = 2.3 µs), so the speed-up is lower at the same cost of the function (2.6 instead of 3.4 at c = 9 µs on 6 cores); the formula gives 13.3 ms there, measured 14.2 ms, so the small batches (3 390 evaluations in 40 steps) cost little.
- **Break-even against the full grid moves up with the threads**, because the full grid has no serial part: from 78 ns (R24, sphere, one thread) to about 0.5 µs on 12 threads; at 0.9 µs MDBM is still 1.5 times faster there. The statement of R24 holds per thread count: on one thread 0.1 µs, on 12 threads about 0.5 µs for the worst case measured.
- **Neighbour check:** it is serial except for the evaluations. Profile of the sphere with 6 steps and a function of 20 ns (all of the time is bookkeeping): interpolation stage 56 % (of which finding the missing corner points 22 %, fits 17 %, collecting the unfitted n-cubes 10 %), refinement 28 %, neighbour check 16 %. With the check after every step instead of at the end the same search runs after each step.
- Not done: threading the fits and the candidate search. From the profile the fits are 17 % of the bookkeeping, so threading them alone would gain at most 14 % for cheap functions; the hash-map work (missing points, neighbours) would have to be reorganised to gain more. It does not matter for functions above 0.1 ms.

Manuscript: §9 (paragraph on threads), Appendix C (Table C.2).

---

## R29. User functions written without care for types

Question: what happens if the function returns a type that is only known at the first call, or an integer at some points and a Float64 at others: does it fail, warn, or get slow? Script [benchmarks/usertypes.jl](benchmarks/usertypes.jl), output in [benchmarks/results/usertypes_t1.txt](benchmarks/results/usertypes_t1.txt) (one thread) and `usertypes_t6.txt`. Circle x² + y² = 1.69, initial mesh 0.5, 7 steps, 13 197 evaluations; best of 7 runs; the timings of these cheap functions scatter by about ±20 %.

**It neither fails nor gets noticeably slow.** Every returned value is converted to an `SVector` of `Float64` right after the call, and all the numerical work is compiled for the problem size only, not for the user's function. A function that is not type-stable costs one dynamic dispatch per call:

| The function returns | Result | Time per evaluation, 1 thread |
|---|---|---|
| Float64 (reference) | – | 0.84 µs |
| Int at some points, Float64 at others | same n-cubes | 0.86 µs |
| always Int | same n-cubes | 0.84 µs |
| type not inferable: non-constant global | same n-cubes | 1.00 µs |
| type not inferable: parameters in an `Any[]` | same n-cubes | 1.09 µs |
| Float32 | same n-cubes | 0.64–0.83 µs |
| BigFloat (converted to Float64: the extra digits are lost) | same n-cubes | 1.5–1.7 µs |
| Rational | same n-cubes | 1.19 µs |
| vector with one element | same n-cubes | 0.63 µs |
| complex with zero imaginary part | same n-cubes | 0.63 µs |
| two equations: tuple / `Vector{Float64}` / tuple (Float64, Int or Float64) / `Vector{Any}` | same n-cubes | 0.71 / 0.71 / 0.71 / 1.04 µs |

So the largest penalty is 0.2–0.3 µs per call (30 %), for results the compiler cannot infer; nothing for a union of Int and Float64. The type of the first call decides nothing: only the *number* of values is taken from the first grid point.

Cases that needed a change (done, with tests):

| The function returns | Before | Now |
|---|---|---|
| `Bool` (e.g. `x^2 + y^2 < 1.69`) | `false` = 0 was an exact zero: the whole outside region was kept, **705 961 evaluations and 701 180 n-cubes** instead of 13 197 and 3 484 | taken as ±1, with one warning: 10 657 evaluations, 2 660 n-cubes on the boundary; located by bisection only, error up to half an n-cube. Also for constraints, where `c = x > 0` was satisfied everywhere before (0 ≥ 0) |
| complex with non-zero imaginary part | `InexactError: Float64(6.31 - 2.0im)` | "the function returned the complex value …; give the real and the imaginary part as two equations, e.g. `(real(z), imag(z))`" |
| `String`, `missing`, `nothing` after the first point | `DimensionMismatch: No precise constructor for SVector{18, Float64}`, `MethodError: length(::Missing)` | "the function returned a value of type …; a real number, or a tuple or vector of real numbers, is needed (return NaN where the function is not defined)" |
| 1 value at some points, 2 at others | `No precise constructor for SVector{2, Float64} found` | "the function returned 1 value instead of 2; the number of values must be the same at every point" |
| `NaN` or `Inf` on a part of the range | silently: n-cubes with such a corner are dropped, the rest of the curve is found (1 910 of 3 484 n-cubes) | the same, and `solve!` prints a note with the number of such points |

Unchanged: an exception thrown by the function (e.g. `DomainError` from `sqrt` of a negative number) stops the run with that exception, wrapped in a `TaskFailedException` because the calls run in a threaded loop; `nothing` at the first grid point is read as "no equation" and gives "neither a function nor a constraint returns a value".

Tests: "functions written without care for types" (17 tests). Total now 292 tests. Precompilation 42 s (was 40 s).

## R30. Number types given by the user

Question: are the user's types kept, and at what cost? Scripts: scratch (not in the repository); tests: "number types of the user".

Rule implemented. A parameter value (axis tick) needs only `+`, `-` and multiplication by a number; it keeps its type at every point (`Float32` ticks give `Float32` arguments, vectors, complex numbers, `Unitful` quantities and user structs work). A function value must be an ordered real floating-point number (sign test, least-squares fit, norms, small linear solves); the storage type follows the type returned at the first point (`valuetype` overrides it).

Measured on the sphere, 3 parameters, 148 345 evaluations, 1 thread, i5-10400, Julia 1.12.6:

| Value type | first call (compilation) [s] | run [ms] | per evaluation [µs] | memory [MiB] | point error |
|---|---|---|---|---|---|
| `Float64` (precompiled) | 1.31 | 572 | 3.86 | 31.6 | 2.59e-4 |
| `Float32` | 6.86 | 455 | 3.07 | 24.5 | 2.59e-4 |
| `BigFloat` (9 373 evaluations) | 14.06 | – | 70 | – | – |

The price of another type is the compilation at the first call (the precompiled code is for `Float64`), not the run time. `Float32` is limited to about 15–18 halvings by its resolution; `Float16` is rejected. `Double64` works; `Measurement` works and the points carry the uncertainty; `ForwardDiff.Dual` and values with units give a clear `ArgumentError` at construction (return the plain value). Ticks with units and a unitless value work in `solve!`, `getinterpolatedsolution`, `reconstruct`, not in `cubeoutlines`, `linecoordinates`, `smooth`.

## R31. Changes after the first review round (two agent referees, commit 00a9d3c reviewed)

Reports: [reviews/round1_referee1_numerics.md](reviews/round1_referee1_numerics.md), [reviews/round1_referee2_engineering.md](reviews/round1_referee2_engineering.md).

| Finding | Change in the code | Check |
|---|---|---|
| a scalar `abstol` adds distances along axes of different units | `abstol = (tol₁, …)`, one tolerance per parameter | x scaled by 1, 10, 0.001: 3 390 evaluations and levels 5–7 in all three cases (scalar tolerance: 3 390 / 5 041 / 188) |
| indicator ignores the conditioning for m ≥ 2 | `modeldistance`: largest ‖Ĝ(ĜᵀĜ)⁻¹(±Δ̂)‖/4 over the sign patterns | two lines at 90°, 30°, 10°, 3°: error / abstol = 0.87 in every case |
| fixed acceptance tolerance loses cut n-cubes for n ≥ 4 | default `max(0.5, n^(1/p)(√n + 1)/2 − 1)`: 0.5 up to n = 3; 0.61, 0.75, 0.89 for n = 4, 5, 6 | hyperplane in n = 3, 4, 5: no cut n-cube lost |
| order of the points on non-equidistant ticks | the point is mapped linearly in the n-cube's own cell; order 2 falls back to order 1 across non-uniform ticks | ticks x², 3–8 steps: 2.5e-3, 5.7e-4, 1.4e-4, 3.5e-5, 8.6e-6, 2.2e-6 (second order) |
| values of about 1e-17 at corners give points of degree 3 in the reconstruction | values below 1e-12 of the median scale are taken as positive; unused points removed | D-curve problem of Appendix B: largest degree 2 |
| side data at the boundary of a region biased (corners missing) | least-squares plane through the stored values of the n-cube and one cube size further out | `x + y` on a disc reproduced to 1e-6 (before: 3e-2) |
| segments not ordered | `polylines(R)`: ordered branches, closed ones repeat the first index | tests |
| unclear errors (unsolved problem, wrong keyword, function of one vector, plot without Makie) | `checksolved`, `fitoptions`, `applicable` check, error hint | tests |
| adaptive run stopped after the final neighbour check although new n-cubes were above the tolerance | the run continues while steps remain | finite indicators after the run |
| zeroth-order semi-discretization in the example used Δt = τ/r (first order) | Δt = τ/(r + ½) | error of the right boundary at b = 0.5 against the exact D-curve, r = 12, 24, 48, 96: 1.8e-2, 4.6e-3, 1.2e-3, 3.0e-4 (before: 1.8e-1, 9.7e-2, 5.0e-2, 2.6e-2) |

Tests: 352 passing (was 292), including Aqua. Precompilation 36 s.

## R32. Package state for registration

- Name `MultiDimensionalBisectionMethod`, version 1.0.0, UUID `97c03b9e-…` (the registered `MDBM` has another UUID); `[compat]` for every dependency; Julia ≥ 1.10; MIT licence.
- Julia conventions: `MDBMProblem` (old `MDBM_Problem` deprecated), `MDBMCore`, extension `MultiDimensionalBisectionMethodMakieExt`, `solve!` extends `CommonSolve.solve!`, `NEWS.md`, GitHub Actions (CI on Linux / Windows / macOS with Julia LTS, release, pre-release; TagBot; CompatHelper), `CITATION.bib`.
- Documentation (Documenter 1.20, 20 pages, all examples executed at build time, no warning): Getting started; Tutorials; Choosing the settings; Advanced usage (adaptive refinement, expensive functions, side data, non-smooth functions, axes, many parameters, accuracy, number types); Example (delayed oscillator); How it works; Reference (public, internals); FAQ; migration from v0.2. Every exported name has a docstring with signature, keywords, example and cross-references.
- Not done: repository rename on GitHub, registration, documentation deployment key, release tag (author's actions).

## R33. Numbers re-measured for the manuscript revision after review round 1

Date 2026-12-09. Code: working tree of branch `v1`, package version 1.0.0. Julia 1.12.6, Intel Core i5-10400 (6 cores, 12 threads), Windows 11, double precision.
Scripts: `paper/benchmarks/review1.jl` (parts `limits`, `workprecision`, `ablation`, `twosided`, `dcurves`), `paper/benchmarks/bruteforce.jl`, `paper/benchmarks/threads.jl`, `paper/benchmarks/constraints_nd.jl`, `paper/benchmarks/reconstruction.jl`, `paper/figures/src/*.jl`.
Settings of all adaptive runs unless stated: order 1, p = 20, ε = max(0.5, n^(1/p)(√n+1)/2 − 1), indicator `:model` with inherited error 0.25 and `maxleveldiff = 1`, `selection = :count`, `refinementratio = 0.5`, neighbour check at the end. The counts are deterministic.
Error = largest distance of the points of the n-cubes from the exact set (exact for circle, sphere, ring; first-order distance with the exact gradients otherwise). Uniform refinement divides the error by four per step, which is the sensitivity of all uniform numbers to one more step.

### Limits (Section 2.4)

| Case | Discretization | Result |
|---|---|---|
| `xy − 0.05` on one cell `[−1,1]²` | 5 steps | order 0: 62 n-cubes; order 1: 0 |
| same, initial mesh 0.5 | 5 steps | order 1: 322 n-cubes, both branches |
| `(x²+y²−1)²` | mesh 0.5, 5 steps | order 0: 16 n-cubes; order 1: 348, incomplete |
| `1/(x − 0.3)` | 4 steps | 128 n-cubes along x = 0.3 |
| circle with uniform noise of amplitude 1e-3 | uniform, steps 9, 10, 11 (h = 2⁻⁹…2⁻¹¹) | growth of the number of n-cubes 2.03, 2.22, 2.75; 33 787 n-cubes instead of 21 664 after step 11; point error 1.5e-3 |
| same, adaptive, tolerance 1e-4 | 14 steps | 9 602 n-cubes, 6 278 above the tolerance (700 without noise); does not stop |
| acceptance tolerance 0.5, hyperplanes (1, t, …, t) and random | n = 5; n = 6 | 392 of 10 958 and 866 of 14 053 cut n-cubes lost; none for n = 3, 4; none with the default ε(n) |

### Work–precision (Fig. 9, Table 3): evaluations / largest error

Uniform (step: evaluations / error):
- peak, steps 3–9: 592 / 1.78e-2, 1 200 / 6.2e-3, 2 398 / 1.97e-3, 4 865 / 4.99e-4, 9 721 / 1.25e-4, 19 353 / 3.13e-5, 38 620 / 7.83e-6.
- circle, steps 3–9: 321 / 2.18e-3, 661 / 5.13e-4, 1 305 / 1.26e-4, 2 581 / 3.10e-5, 5 193 / 7.68e-6, 10 405 / 1.91e-6, 20 565 / 4.78e-7.
- sphere, steps 2–6: 881 / 1.74e-2, 3 787 / 4.15e-3, 16 581 / 1.02e-3, 70 823 / 2.50e-4, 289 633 / 6.18e-5.
- needle, steps 2–6: 1 717 / 3.96e-2, 4 299 / 1.28e-2, 14 833 / 3.60e-3, 56 617 / 9.53e-4, 224 897 / 2.43e-4.
- ring, steps 3–9: 1 333 / 3.92e-3, 2 935 / 9.94e-4, 5 813 / 2.47e-4, 12 279 / 6.10e-5, 24 401 / 1.52e-5, 48 887 / 3.80e-6, 98 213 / 9.50e-7.
- D-curves, steps 1–6: 3 458 / 4.02e-2, 6 681 / 1.09e-2, 12 926 / 3.00e-3, 25 553 / 6.78e-4, 51 100 / 1.82e-4, 102 121 / 4.25e-5.

Adaptive (tolerance: evaluations / error; ratio = uniform evaluations at the same error, interpolated in the log–log plot, divided by the adaptive ones):

| Problem | Tolerance | n-cubes (levels) | Evaluations | Error | Ratio |
|---|---|---|---|---|---|
| peak | 1e-2 | 114 | 401 | 1.63e-2 | 1.56 |
| | 3.2e-3 | 210 | 747 | 2.80e-3 | 2.59 |
| | 1e-3 | 358 (3–7) | 1 297 | 9.2e-4 | 2.74 |
| | 3.2e-4 | 596 | 2 108 | 3.22e-4 | 2.88 |
| | 1e-4 | 993 (5–8) | 3 547 | 8.24e-5 | 3.37 |
| | 3.2e-5 | 1 946 | 7 045 | 2.65e-5 | 2.99 |
| | 1e-5 | 3 648 (6–10) | 13 406 | 9.77e-6 | 2.58 |
| needle | 1e-2 | | 4 097 | 8.0e-3 | 1.66 |
| | 5.6e-3 | | 5 745 | 4.87e-3 | 1.92 |
| | 3.2e-3 | | 12 505 | 3.05e-3 | 1.40 |
| | 3e-3 | 3 976 (3–5) | 13 465 | 2.52e-3 | 1.6 |
| | 1.8e-3 | | 17 973 | 1.77e-3 | 1.68 |
| | 1e-3 | 9 624 (4–5) | 30 853 | 9.53e-4 | 1.84 |
| | 5.6e-4 | | 60 817 | 5.22e-4 | 1.71 |
| | 3.2e-4 | 26 080 (5–6) | 83 261 | 3.17e-4 | 2.06 |
| circle | 1e-4 | 700 (6) | 2 581 | 3.10e-5 | 1.0 |
| | 3.2e-5 | 1 372 (6–7) | 5 033 | 3.05e-5 | 0.52 |
| | 1e-5 | | 8 269 | 7.68e-6 | 0.63 |
| sphere | 3.2e-3 | 5 792 (4–5) | 16 923 | 1.02e-3 | 0.98 |
| | 1e-3 | 22 928 (4–6) | 70 965 | 9.78e-4 | 0.24 |
| | 5.6e-4 | | 71 165 | 2.50e-4 | |
| | 3.2e-4 | | 94 619 | 2.50e-4 | |
| ring | 1e-3 | 528 (4–5) | 5 651 | 9.72e-4 | 0.53 |
| | 3.2e-4 | | 6 647 | 2.47e-4 | 0.87 |
| | 1e-4 | 992 (6) | 12 279 | 6.1e-5 | 1.0 |
| D-curves | 1e-2 | 500 | 6 616 | 1.09e-2 | |
| | 3.2e-3 | | 12 533 | 3.24e-3 | |
| | 1e-3 | 2 036 (3–5) | 23 784 | 1.28e-3 (2 points above) | 0.80 |
| | 3.2e-4 | | 40 013 | 6.0e-4 (27 above) | 0.68 |
| | 1e-4 | 4 629 (4–6) | 54 919 | 1.86e-4 (105 above) | 0.92 |
| | 3.2e-5 | | 101 360 | 5.2e-5 | 0.92 |

The two coarsest needle runs (3.2e-2: 1 269 / 5.5e-2; 1.8e-2: 2 133 / 4.3e-2) do not resolve the needle.
Reconstructed points of the D-curves: 5.2e-4 at 1e-3 and 9.0e-5 at 1e-4. Without the conditioning of the indicator the D-curve error was up to 6.7 times the tolerance (R31).
Effectivity (largest error / largest indicator): circle, sphere, ring 0.73–1.02; peak 0.85–1.02 for tolerances ≤ 3.2e-3 (1.87 at 1e-2); needle 0.85–1.12 for tolerances ≤ 1e-2 (1.99 and 2.51 on the two coarsest); D-curves 1.12–1.91.
Two-sided check on the peak: the largest distance from the exact curve to the polyline is 9.4e-4 (tolerance 1e-3) and 8.2e-5 (1e-4), equal to the vertex error.
Changed against the reviewed manuscript: peak at 1e-4 3 547 evaluations (was 3 390) and sphere at 1e-3 70 965 (was 70 623), because the n-cubes of the final neighbour check are now refined; the gain is quoted as 2.6–3.4 (peak) and 1.4–2.1 (needle) instead of "two to three times".

### Safeguards (evaluations / error): none | grading only | inherited only | both

| Problem, tolerance | none | grading | inherited | both |
|---|---|---|---|---|
| peak 1e-3 | 938 / 3.99e-3 | 970 / 2.71e-3 | 1 293 / 9.2e-4 | 1 297 / 9.2e-4 |
| peak 1e-4 | 2 988 / 9.25e-4 | 3 040 / 1.28e-4 | 3 547 / 8.24e-5 | 3 547 / 8.24e-5 |
| peak 1e-5 | 10 683 / 1.23e-5 | 10 687 / 1.23e-5 | 13 406 / 9.77e-6 | 13 406 / 9.77e-6 |
| needle 3e-3 | 10 845 / 2.87e-3 | same | 13 465 / 2.52e-3 | same |
| needle 1e-3 | 26 397 / 9.53e-4 | same | 30 853 / 9.53e-4 | same |
| D-curves 1e-3 | 21 837 / 1.57e-3 | same | 23 784 / 1.28e-3 | same |
| D-curves 1e-4 | 53 233 / 1.86e-4 | same | 54 919 / 1.86e-4 | same |

Level difference 0 / 2 / 1 on the peak at 1e-4 without the inherited error: 2 988 / 3 019 / 3 040 evaluations, errors 9.2e-4 / 4.6e-4 / 1.3e-4.

### Constraints in n parameters (table now in the supplement)

Rows changed by the new acceptance tolerance (n ≥ 4): surface in 4D (2 equations) 1 288 n-cubes, cap of the 3-sphere 8 976, half 4-ball 16 008 (−2.08 % at tolerance 0.025; −8.3 % at 0.1), 5D 714, 6D 344. Unchanged: 344, 1 208, 619, 1 196. Smallest constraint value at the points with linear constraints −7e-17.
Curved constraint `1 − (x−2)² − (y−0.3)² ≥ 0` on the circle of radius 2, 5 uniform steps (h = 1/32): true constraint −3.4e-4 at the pinned points, 1.7e-4 at the ends of the reconstruction.
Disc as a region: tolerance 2e-2 areas 4.250 (untreated), 3.092 (moved), 3.080 (cut); tolerance 1e-3: 596 n-cubes, area 3.1399 (exact 3.1416).

### Reconstruction (Table 4)

| Problem | n-cubes | points | simplices | open ends | check |
|---|---|---|---|---|---|
| circle, 6 uniform steps | 700 | 1 016 | 1 016 | 0 | degree 2 |
| sphere, 5 uniform steps | 23 048 | 76 922 | 153 840 | 0 | Euler 2 |
| ring, 5 uniform steps | 540 | 572 | 572 | 0 | degree 2 |
| peak, adaptive 1e-4 | 993 | 1 513 | 1 512 | 2 | degree 2 |
| needle, adaptive 3e-3 | 3 976 | 13 626 | 27 248 | 0 | Euler 2 |
| D-curves, adaptive 1e-3 | 2 036 | 2 100 | 2 094 | 12 | degree 2 |
| cross xy = 0, 4 uniform steps, mesh −1.05:0.5:… | 133 | 257 | 256 | 4 | degree 4 |

The row "ring" replaces the stale row 540 / 638 / 660. Reconstruction of the sphere: 0.17 s (single run, one thread).
Defect found here (fixed afterwards, see R34): D-curves at tolerance 1e-4 give 12 polylines instead of 6, with 6 zero-length segments (shortest 4.5e-14) and 4 points of degree 3, at (δ, b, ω) ≈ (0.328125, 0.088388, 0.625) and (3.703125, 0.265165, 1.875), where the curve passes through an edge of the grid. Same at 3e-4 and with `neighbourcheck = :every`; none at 1e-3. With ω ticks 0:0.125:2.5 at 1e-3: 2 223 n-cubes, 25 551 evaluations, degree 3, 15 polylines.

### Delayed oscillator (Section 8.2, Appendix B), dimensionless, τ = 2π, ζ = 0.05, Ω = 1.3

- D-curves, tolerance 1e-3: 2 036 n-cubes (levels 3–5), 23 784 evaluations, 2 100 points, 2 094 segments, six branches with 11 to 539 points; error 1.3e-3 (n-cube points), 5.2e-4 (reconstruction). Tolerance per parameter (2e-3, 2e-3, 5e-4): 1 180 n-cubes, 14 492 evaluations. Six uniform steps: 102 121 evaluations, 4.3e-5.
- Stable region, semi-discretization with r steps of Δt = τ/(r+½), tolerance 2e-3, mesh 0.25: r = 24: 728 n-cubes (levels 0–5), gain limit at 1 505, stability constraint at 1 455, amplitude at 677 points; with the side-data criterion (0.25 in log₁₀ of the amplitude) 2 417 n-cubes, 3 471 and 2 655 points. One call 0.11 ms (r = 24), 0.4 ms (r = 48).
- Error of the computed boundary at b = 0.5 against δ = 1.42941 and δ = 1.92767 (left / right): r = 12: −5.5e-3 / +1.8e-2; 24: −1.5e-3 / +4.6e-3; 48: −3.7e-4 / +1.2e-3; 96: −9.4e-5 / +3.0e-4; 192: −2.4e-5 / +7.4e-5 (second order in 1/r).
- Distance of the boundary points off the gain limit from the D-curves and the line δ = b, maximum / mean: r = 24: 9.86e-3 / 2.26e-3 (1 152 points); 48: 3.83e-3 / 8.7e-4 (1 129 points, 719 n-cubes); 96: 3.49e-3 / 4.8e-4; 192: 3.49e-3 / 4.0e-4. From r = 48 the tolerance of the bisection dominates.

### Cost against the full grid (one thread, smallest of five runs; grid: smallest of three)

| Case | h | Evaluations | Time [ms] | Grid points | Grid time [ms] (+ contour) | Overhead [µs/eval.] | Break-even [ns] |
|---|---|---|---|---|---|---|---|
| circle, 6 steps | 1.56e-2 | 2 581 | 2.3 | 66 049 (3.91 %) | 0.2 + 0.4 | 0.88 | 35.7 |
| circle, 9 steps | 1.95e-3 | 20 565 | 17.6 | 4 198 401 (0.49 %) | 14.7 + 32.5 | 0.85 | 4.2 |
| peak, adaptive 1e-4 | 1.95e-3 | 3 547 | 10.0 | 4 198 401 (0.08 %) | 68.3 + 32.3 | 2.81 | 2.4 |
| peak, adaptive 1e-5 | 4.88e-4 | 13 406 | 39.2 | 67 125 249 (0.02 %) | 1 091 + 646 | 2.91 | 0.6 |
| sphere, 4 steps | 6.25e-2 | 16 581 | 20.1 | 274 625 (6.04 %) | 1.1 | 1.21 | 77.8 |
| sphere, 6 steps | 1.56e-2 | 289 633 | 414 | 16 974 593 (1.71 %) | 62.3 | 1.43 | 24.7 |
| ring, 6 steps | 1.56e-2 | 12 279 | 12.5 | 16 974 593 (0.07 %) | 62.6 | 1.01 | 0.7 |

Break-even = (t_MDBM − n_MDBM t_f)/(n_grid − n_MDBM) with the measured cost t_f of the test function (2.9 ns circle, 16.3 ns peak); the contour time is not counted. The finest level of the adaptive peak runs is one deeper than in R24 (the n-cubes of the final neighbour check are refined), so the grids of these rows are four times larger than before; the uniform refinement reaches the error of the 1e-4 run with h between 3.9e-3 and 2.0e-3.
Changed against the reviewed manuscript: overhead 0.9–2.9 µs (was 0.83–2.2), evaluations 0.02–6 % of the grid (was 0.07–6 %).

### Threads (speed-up against one thread: method / full grid; last column: full-grid time / method time on 12 threads)

| Cost per call | Problem | 2 | 4 | 6 | 12 | grid / method |
|---|---|---|---|---|---|---|
| 0.02 µs | sphere, 4 steps | 1.0 / 1.9 | 1.0 / 3.7 | 1.0 / 5.2 | 1.0 / 6.5 | 0.04 |
| 0.9 µs | sphere | 1.3 / 2.0 | 1.4 / 3.9 | 1.5 / 5.9 | 1.5 / 7.2 | 1.5 |
| 8.6 µs | sphere | 1.8 / 2.0 | 2.8 / 3.8 | 3.4 / 5.3 | 3.9 / 7.1 | 8.0 |
| 89 µs | sphere | 2.0 / – | 3.7 / – | 5.2 / – | 6.6 / – | 16 |
| 0.9 µs | peak, adaptive 1e-4 | 1.1 / 2.0 | 1.1 / 3.6 | 1.1 / 5.5 | 1.1 / 7.3 | 43 |
| 8.6 µs | peak | 1.5 / – | 2.1 / – | 2.3 / – | 2.4 / – | 307 |
| 91 µs | peak | 1.9 / – | 3.5 / – | 4.5 / – | 5.6 / – | – |

Smallest of up to five runs within a budget of about 3 s per cell (`paper/benchmarks/results/threads.csv`); against the series of R28 the speed-ups differ by up to 0.3, which is the scatter of these numbers.

### Not repeated

Storage comparison (R-section of the storage test), predictive refinement (old counts, e.g. 3 390 for the peak), Julia-set and Mandelbrot runs, statistics of the neighbour graph (936 n-cubes), orders of the interpolation (unchanged code path), v0.2.2 baseline (5.7 s solve, 31 s connection for the sphere with 5 steps).

### Listings

The three listings of the appendices were extracted from `appendix.tex` and run as printed in one session (`julia --project=paper/figures`): uniform 152 n-cubes, adaptive 607 n-cubes (one polyline, largest finite indicator 5.2e-5), ring 248, periodic curve 208, region 136 n-cubes / 1 072 simplices / 641 side-data values, single precision 73 n-cubes with `Float32` points, D-curves 2 036 n-cubes / 23 784 evaluations / 6 polylines.

### Pages

Manuscript 56 pages in the review layout (52 before the revision; target 50 not reached), supplement 28 pages. No undefined reference or citation in either.

## R34. Coincident points in the reconstruction merged; Gemini review of the package

Found during the manuscript revision (R33): for two equations a curve that passes through an edge of the grid is found in several faces; the points coincide within round-off (about 1e-11 of the edge of the n-cube) and gave zero-length segments and points with three segments.

Change: `reconstruct` merges the points closer than 1e-8 of the edge of their n-cubes (hash map of small boxes, union–find) and removes collapsed and duplicate simplices.

| D-curve problem (Appendix B) | before | now |
|---|---|---|
| tolerance 1e-4, ω ticks 0.0625:0.125:2.5625 | 12 polylines, 6 zero-length segments, 4 points of degree 3 | 6 polylines, 4 768 points, 4 762 segments, degree ≤ 2, 12 ends |
| tolerance 3e-4 | defect | 6 polylines, degree ≤ 2 |
| tolerance 1e-3, ω ticks 0:0.125:2.5 | 15 polylines | 5 polylines, degree ≤ 2, 10 ends |

Counts that change in Table 4 of the manuscript (points merged): ring 540 n-cubes, 544 points, 544 segments (572 / 572 before); D-curves at 1e-3: 2 090 points, 2 084 segments (2 100 / 2 094), 11 to 535 points per branch. Unchanged: circle, sphere, peak, needle, cross. Duplicate simplices after the merge are kept once or removed as a fold by the parity of the simplices at their facets (4-parameter volume test: the boundary stays on the constraint).

Cost: 71 ms of 1 283 ms for the sphere with 158 536 n-cubes, 521 978 points, 1 043 952 triangles (one thread, minimum of 5 runs), i.e. 5.5 %. The surface stays closed (no open edge).

Gemini review of the package from the user's side: [reviews/gemini_package_review.md](reviews/gemini_package_review.md), mark 7.5 / 10; changes made: README figures in `assets/`, `constraints` alias, docstrings, FAQ (export snippet, glossary), CI on `v1`. Tests: 355.

## R35. Manuscript revision after review round 2 (Gemini referees on the PDF)

No new measurement; text, one figure and the PDF text layer.

- **Reports and answer:** `paper/reviews/round2_gemini_referee1_numerics.md`, `round2_gemini_referee2_engineering.md`, `round2_response.md`.
- **Text layer:** before, the extracted text of `main.pdf` contained 0 occurrences of ξ (also no ε, ∈, √); with `glyphtounicode` it contains ξ 59 times, ε 12, ∈ 9, √ 9 and no replacement character. Listings were extracted correctly before and after (`x^2`, `=`).
- **Artefacts (no change needed):** Table 3 columns and the sphere entry 9.8·10⁻⁴; Table 4 (993 n-cubes, 1 513 points for the peak at 10⁻⁴, consistent with Table 3); needle half axes (1, ¼, ¼); "(δ, b)"; Eq. (11) transpose; "version 1.0.0 of the Julia package"; Figs. 6a, 11, B.1.
- **Real defects fixed:** Fig. 4c legend over the printed norms; sentence in §6.1; Table 3 header; "≤" against "<" in the acceptance test; "monodromy matrix" wording; conclusions sentence on the reconstruction defect.
- **Checks of the referees' mathematics:** the bound |ξ*_j| ≤ ½|q_j| + ½‖q‖₂ ≤ ½(1+√n) is correct (ξ* = Πq = ½q + ½Rq with the reflection R = 2Π − I); it is attained for one equation. The stencil of order 2 has 4ⁿ = 16 / 256 / 4 096 points for n = 2 / 4 / 6. The resonance is at δ = Ω² + b cos 2πΩ = 1.69 − 0.31 b (cos(2π·1.3) = −0.309), about 1.7 for the small negative b of the lower boundary. det(ĜᵀĜ) < 10⁻¹² for two equations means gradients within 10⁻⁶ rad of parallel. In the model problem y = ax² (parent of half width H) the errors of the parent's and the child's fitted lines are aH² and aH²/4, and the largest gap between them in the child is aH²: η = d/4.
- **Pages:** `main.pdf` 58 (56 before; main text 49, appendices 4, references 5), `main_extra.pdf` 29 (28 before); abstract 250 words.
- **Open:** see section 4 of `round2_response.md`.

## R36. Fig. B.1 with the fold line (ω = 0 inside the box)

Script `paper/figures/src/explain_figures.jl` (`fig_dcurves`). Equations (B.1), ζ = 0.05, τ = 2π; box δ ∈ [−1, 5], b ∈ [−1.5, 1.5], ω ∈ [−0.05, 2.575]; initial mesh 0.5, 0.5, 0.125 (ω = 0 at 0.4 of a cell, never a grid plane); `abstol = 1e-3`, `refinementratio = 0.5`, `selection = :count`, at most 40 steps.

- 2 436 n-cubes on the levels 3–9, 28 465 evaluations; reconstruction 2 438 points, 2 432 segments (320 on the fold line, 45 with ω < 0), 9 polylines (six Hopf curves, the fold line in two pieces, the mirrored piece ω < 0). Point degrees: 14 ends, 2 423 of degree 2, one of degree 4 = crossing of the fold line and the first Hopf curve at δ = b = −0.0166, ω = 1.9·10⁻⁶ (exact double root λ = 0 at δ = b = −ζ/π = −0.0159). The n-cubes at the crossing go to level 9 (the two equations are dependent there).
- Error (first-order distance, exact Jacobian): n-cube points max 3.0·10⁻³ (20 points above 10⁻³, the largest within 0.1 of the crossing), 1.6·10⁻³ elsewhere; reconstructed points 7.5·10⁻⁴. Fold points: |δ − b| ≤ 7.9·10⁻⁴, |ω| ≤ 9.7·10⁻⁴.
- Per-parameter tolerance `abstol = (2e-3, 2e-3, 5e-4)`: 1 661 n-cubes, 18 993 evaluations.
- Stable region by semi-discretization (constraint-only, mesh 0.25, `abstol = 2e-3`): distance of its boundary points off the gain limit from the computed Hopf + fold curves: r = 24: max 9.7·10⁻³, mean 2.3·10⁻³ (728 n-cubes, 1 111 points); r = 48: 4.0·10⁻³ / 8.8·10⁻⁴ (719, 1 099); r = 96: 3.5·10⁻³ / 5.0·10⁻⁴; r = 192: 3.5·10⁻³ / 4.1·10⁻⁴. Points nearest to the fold line (b from −0.016 to 0.156): max distance 2.6·10⁻³ for r = 24, 48, 192 and 2.9·10⁻³ for r = 96, independent of r (zeroth-order semi-discretization keeps the multiplier 1 exactly at δ = b; only the two bisection tolerances remain).
- The D-curve benchmark of Tables 2–4 and Fig. 9f is unchanged (ω ∈ [0.0625, 2.5625]); Table 2 now gives its box explicitly. `main.pdf` 59 pages, `main_extra.pdf` 29.

## R37. Halving only the axes that need it (package version 1.3.0)

Script `paper/benchmarks/directional.jl`, output `results/directional.csv`, figure `fig_directional` (`paper/figures/src/results_figures.jl`). Needs the package from `main` (version 1.3.0), not the copy on this branch. Settings: `refinementratio = 0.5`, `selection = :count`, `jumpcheck = 0`, `directions = :all` or `:auto`; the six problems of `review1.jl` and three curves with strongly direction-dependent resolution.

| Problem | tolerance | evaluations `:auto` | error / tol | `:all`, same error | uniform, same error | uniform / `:auto` |
|---|---|---|---|---|---|---|
| peak | 1e-5 | 3 415 | 1.03 | 13 000 | 33 700 | 9.9 |
| needle | 1e-3 | 31 143 | 0.52 | 60 800 | 104 000 | 3.3 |
| circle | 1e-5 | 10 505 | 0.19 | 10 405 | 10 405 | 1.0 |
| sphere | 1e-3 | 70 823 | 0.25 | 71 165 | 70 823 | 1.0 |
| ring | 1e-4 | 24 427 | 0.15 | 24 401 | 24 401 | 1.0 |
| D-curves | 1e-4 | 24 839 | 0.59 | 94 900 | 87 200 | 3.5 |
| ellipse 1 × 0.04 | 1e-5 | 2 990 | 0.98 | 26 800 | 63 300 | 21 |
| cusps | 1e-4 | 4 640 | 0.88 | 18 200 | 167 000 | 36 |
| y = sin(1/x) | 1e-5 | 3 595 | 0.97 | 80 500 | 782 000 | 217 |

- Evaluations at the same error are interpolated between consecutive runs in the log–log plot.
- To the same *tolerance* `:auto` can be more expensive where the curvature is uniform: sphere at 1e-4 1 175 435 against 289 975 evaluations (error 0.15 against 0.62 of the tolerance).
- At coarse tolerances the gain is smaller (needle 1.2–2.8 for tolerances above 5e-3).
- sin(1/x) at 1e-4: 9 points above the tolerance, up to 59 times; none at 3.2e-5.
- Run time, one thread: 1.3–2.6 µs per evaluation with `:auto`, 1.0–3.1 µs with `:all`; at most about 1 µs more on the same problem.

## R38. Runs of 2026-12-16 (working copy of `main` after e7da733)

Scripts in `paper/benchmarks`, output in `benchmarks/results`. `directional.jl` (R37) is superseded by `workprecision.jl`; the D-curve numbers of R36 and before by those in the supplement, Section 14.

| Topic | Script | Result |
|---|---|---|
| Gaps of the reconstruction | `gaps.jl` | pairs of equations: 22 open cases over three meshes, 19 closed by one more uniform step; 100 random surfaces: 31 with holes, longest open edge 0.0185 |
| LEVEL (Breda et al.), run in MATLAB R2021b | `run_level.m`, `level_compare.jl`, `results/level.csv` | published counts reproduced; LEVEL needs 1.5-28 times the evaluations of MDBM at equal tolerance, 0.48-4.0 times (median 1.2) at equal error; loses the tip of the peak; stops at exact zeros |
| Dyadic grid (Min) | `related_methods.jl` | 1.0-84 times the evaluations of MDBM at equal error |
| Brute force, continuation, Mathieu equation | `bruteforce.jl`, `engineering_run.jl`, `continuation.jl` | Table 5, Appendix B |
| Shimmy, linkage | `mechanisms_run.jl` | Appendix B.3, B.4 |
| Threads, overhead | `threads.jl`, `overhead.jl` | supplement, Section 15.8 |

## R39. Everything repeated with the released version 1.3.1 (2026-12-16)

- All scripts of the paper and the supplement were run with version 1.3.1 (commit ecc582b) and the jump test switched off (`jumpcheck = 0`) everywhere, as the paper states; twelve scripts had used the default. Counts and errors of the paper are unchanged except for two values of the Mathieu example: brute-force distances 3.0e-2 and 1.4e-2 (2.9e-2, 1.3e-2) and the distance from Hill's lines 6.6e-4 at r = 80 (8.6e-4).
- Supplement: neighbour graph, selection rules, grading, sharpness, predictive refinement, storage, number types and the Julia set measured again (`indicator_stats.jl`, `numbertypes.jl` are new). `adaptive_cost.jl`, `directional.jl`, `v1.jl`, `baseline.jl`, `usertypes.jl`, `ttfx.jl` belong to earlier states and are not used by the text.
- All run times measured again on the idle computer: overhead 1.0-3.0 us per evaluation, threads 4.8 / 4.3 times on six threads at 85 us per call.
- Open in the package: `memorylimit` did not prevent an `OutOfMemoryError` at 7.7 million n-cubes (Julia set, step 15, 6.4 GB free of 15.8 GB). The estimate counts the stored arrays only (0.76 GB at 1.3 million n-cubes, peak of the process 2.2 GB), compares with half of the total instead of the free memory, and has no growth estimate in the first step of every `solve!` call.

## R40. Meshes of two equations with version 1.4.1 (2026-12-23)

Version 1.4.1 decides by the number of turns of the values around the border whether a face carries a point (paper, Sections 7.1-7.2; supplement, Section 12.2). n-cubes, points and evaluations are those of 1.4.0. Every script was run with both versions; 1.4.0 gives the numbers that were printed before.

| Quantity | Script | 1.4.0 | 1.4.1 |
|---|---|---|---|
| pairs of equations with an open end, tolerance 1e-3, mesh 0.2 / 2/11 / 0.1 | `gaps.jl` | 6 / 8 / 8 | 0 / 0 / 0 |
| the same, halving along every axis (mesh 0.2) | `random.jl` | 11 of 99 | 0 of 99 |
| the same, three uniform steps (mesh 0.2) | `random.jl`, `gaps.jl` | 3 of 99 | 1 of 99 (0 with acceptance tolerance 1, 1 135 328 instead of 769 147 evaluations) |
| shimmy curves, open ends inside the box | `mechanisms_run.jl` | 6 at three crossings | 4 at one crossing (0 with acceptance tolerance 1, 74 909 instead of 54 221 evaluations) |
| shimmy surface, triangles | `mechanisms_run.jl` | 32 146 | 32 156 |
| two surfaces in 4D: open edges / edges with more than two triangles | `gaps.jl` | 2 / 4 and 8 / 0 | 0 / 0 and 0 / 0 |

- Unchanged: table of the reconstructions (`recon_table.jl`), turning and Mathieu equation (`engineering_run.jl`), one equation (`gaps.jl`).
- All open ends that are left lie at an n-cube that is missing on the other side of the face.
- `smooth` for an axis whose ticks are vectors (an error up to 1.4.0) and for unequal initial cells (corrected points only of second order, curved pieces worse than the points up to 1.4.1): `vector_axis.jl` with version 1.4.2, supplement, Section 10. With equal cells versions 1.4.1 and 1.4.2 give the same points up to round-off; the meshes of `reconstruct` are the same.
- `fig_shimmy.png` drawn again: the small hole in the surface is gone.
