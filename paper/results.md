# Results — what was computed, with figures

Branch `v1`, package `MultiDimensionalBisectionMethod` (`import MultiDimensionalBisectionMethod as MDBM`).
Updated 2026-12-09. Every figure is produced by [figures/src/results_figures.jl](figures/src/results_figures.jl); to regenerate:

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

![side data](figures/out/fig_sidedata.png)

Example [examples/sidedata_delayed_oscillator.jl](../examples/sidedata_delayed_oscillator.jl): delayed oscillator x'' + 2ζx' + δx = b·x(t − 2π) + cos(Ωt), ζ = 0.05, Ω = 1.3 rad/s.

```julia
problem = MDBM.MDBM_Problem(nothing, (:δ => -1.0:0.25:5.0, :b => -1.5:0.25:1.5);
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
- Plotting: Plots.jl recipes and the Makie extension exist ([src/plotdata.jl](../src/plotdata.jl), [ext/MDBMMakieExt.jl](../ext/MDBMMakieExt.jl)); all figures here use the Makie extension with CairoMakie. GLMakie was not run in this session (no display), and Plots.jl recipes are tested only through `RecipesBase`, not by rendering.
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
