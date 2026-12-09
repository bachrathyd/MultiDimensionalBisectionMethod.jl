# Progress — Julia package

Plan: [plan.md](plan.md) §4. Updated: 2026-12-09.
Environment: Julia 1.12.6; package at v0.2.2 + unreleased vectorized evaluation on `master`.

## Phase status (updated 2026-12-09)

All work is on branch `v1` (pushed), package `MultiDimensionalBisectionMethod`, 292 tests passing. "Results" refers to sections of [results.md](results.md).

| Phase | Content | State | Results |
|---|---|---|---|
| P0 | Baseline tests and benchmark of MDBM.jl v0.2.2 | done (`test-baseline`) | R10 |
| P1 | Core rewrite: integer virtual grid, bits-type cubes, function-independent core, options as keywords, precompile workload | done | R10 |
| P2 | Storage: separate hash maps for f, c, side data; comparison with sorted vector and 2ⁿ-tree | hash maps in the solver; sorted vector and tree **benchmarked stand-alone only** | R19 |
| P3 | Interpolation: order 0, 1, 2 (halo stencil); constraints by closest feasible point in any dimension | done | R15, R16 |
| P4 | Neighbour check: modes `:signchange`, `:facing`, `:all`; schedule `:end`, `:every`, `:never`; mixed sizes; periodic | done | R9, R18 |
| P5 | Adaptivity: indicators `:model` (default), `:parent`, `:residual`, `:max`; inherited error; selection rules; 2:1 and global level balancing | done; neighbour-consistency indicator **not done** | R2–R4 |
| P5b | Predictive refinement (optional) | done | R14 |
| P5c | Refinement driven by side data (`sidedatatol`, optional); `interpolatesidedata` | done | R21 |
| P6 | Step log, prediction from the running box-counting dimension, time and evaluation budget, 5 s announcement threshold | done | R12, R18 |
| P6b | Dense start / automatic strategy for cheap functions, non-memoized mode | **not done** | – |
| P7 | Reconstruction inside the n-cubes: any dimension, mixed sizes, periodic seam, constraints by `:cut` or `:snap`, oriented surfaces | done | R1, R5, R6, R8, R15, R17, R20, R22 |
| P8 | Plots.jl recipes, Makie extension, automatic lines/surfaces, `smooth` (cubic Bézier, with correction of the points from the stored second differences) | done; GLMakie not run in this environment, Plots recipes not rendered | R17, R22, R27 |
| P9 | README, settings guide, Documenter pages, examples, registration files | README, 20 documentation pages (built without warning), docstrings with examples, CI / TagBot / CompatHelper, Aqua, version 1.0.0 done; repository rename, registration, docs deployment **not done** (author) | R32 |
| P10 | Live plotting during long runs | **not done** | – |
| P11 | Swept-domain wrapper (separate publication) | **not done** | – |
| P12 | Port of the remaining MATLAB / old Julia examples | 9 new examples; 35 old scripts in `examples/legacy_v0.2/` **not ported** | – |
| – | `axesextend!`, ordered constraints, side data, contour levels (`recreate`), vectorized evaluation | done | R7, R13 |
| – | Overhead and comparison with the brute force (benchmark) | done: 0.8–2.2 µs per evaluation | R24 |
| – | Scaling with threads (benchmark) | measured: only the function calls are parallel; speed-up 4.9 on 6 cores at 90 µs per call, none below 1 µs. Threading of the bookkeeping **not done** | R28 |
| – | Robustness to the return type of the user's function | done: conversion with clear messages, Bool as ±1, note on NaN | R29 |

## Found in the code survey (2026-12-08) — nothing measured yet

Correctness
- `fit_hyperplane!`: the guard `length(As) <= N` on active constraints is always true, so more constraints than free dimensions can be activated (over-constrained cube). Marked `ISSUE` in the source.
- `connect` / `triangulation` assume equal-size cubes; they give wrong or missing connections after adaptive refinement.

Complexity
- `checkneighbour!`: each candidate is tested by a linear overlap scan over all checked cubes → O(N²) and serial.
- `cube_unify!` and `connectoverlap`: `overlapping_vector` over the whole pool for every cube → O(N²).
- `SortedCache`: the sorted key vector is re-merged on every batch.

Type stability / allocations
- `MDBMProblem.contour_level_fc::Vector`, `MemF.fvec::Any`, `Axis.name` untyped.
- `isless(::NCube, ::NCube)` and `==` build temporary arrays; they are called inside every sort.
- `interpsubcubesolution!` calls `T11pinvmaker(Val(length(free_dims)))` with a runtime value, and refits shared faces for both neighbours.
- `Nf`, `Nc` are obtained by calling `f` and `constraint` at the first grid point (twice each).

Switches hidden in the source
- Neighbour mode (`if false` in `generateneighbours`), error definition and selection rule (`if true` twice in `refine!`).

Storage
- f and c are stored as one tuple, so f is evaluated even where every constraint is negative.

Missing relative to MATLAB
- Order-2 interpolation, constraint-dominant point selection, Bézier-simplex plotting, time-limit prediction.

Tests
- 47 lines; no accuracy, constraint, neighbour, adaptive or connection test.

## Measurements

See the dated entries below.

## Other branches present

`errore_based_refinement`, `subcube_interp`, `orderedset_memo`, `contour_levels`, `vectorized-eval` (local and remote), `Ncube_creation`, `Remaster_NumFOCUS` (remote). Not yet compared with `master`; to be checked in P0 for unmerged work.

## 2026-12-08 — P0 baseline (branch `test-baseline`, not committed)

Added: `paper/benchmarks/baseline.jl`, `paper/benchmarks/results/baseline_v0.2.2.csv`, testset "baseline regression" in `test/runtests.jl` (18 tests, all pass together with the existing ones).

Measured with Julia 1.12.6, 1 thread, initial grid −2:1:2 per axis, k refinements (cube size h = 2^−k), default acceptance (`normp = 20`, `ncubetolerance = 0.5`):

| Case | k | cubes | evaluations | max radius error | solve | connect |
|---|---|---|---|---|---|---|
| circle, order 1 | 4 / 6 / 8 | 172 / 700 / 2 704 | 661 / 2 581 / 10 405 | 5.1e-4 / 3.1e-5 / 1.9e-6 | 0.006 / 0.020 / 0.10 s | – / 0.02 / 0.34 s |
| circle, order 0 | 4 / 6 / 8 | 132 / 516 / 2 052 | 553 / 2 113 / 8 281 | 3.5e-2 / 1.0e-2 / 2.7e-3 | – / 0.015 / 0.08 s | |
| sphere 3D, order 1 | 3 / 4 / 5 | 1 352 / 5 720 / 23 048 | 3 787 / 16 581 / 70 823 | 4.2e-3 / 1.0e-3 / 2.5e-4 | 0.08 / 0.41 / 5.7 s | 0.30 / 2.7 / 31 s |
| curve in 3D (codim 2) | 5 | 540 | 5 813 | 2.5e-4 | 0.06 s | 0.12 s |

Findings
- Order 1: error falls by ≈ 16 per two halvings on the circle (second order in h) and by ≈ 4 per halving on the sphere; order 0: ≈ 3.3–3.8 per two halvings (first order). Sensitivity to one more refinement: factor ≈ 4 (order 1), ≈ 2 (order 0).
- Solve and connection time grow almost quadratically with the number of cubes (sphere k = 4 → 5: cubes ×4, solve ×14, connect ×12). Connection is 5× slower than the solve itself.
- Allocation ≈ 30 kB per final cube (777 MB for 23 048 cubes).
- Order 1 keeps ≈ 30 % more cubes than order 0, yet `connect` returns the same number of edges for both (520 at k = 6) — the extra cubes are not connected. To be examined in P7.
- Not conclusive: the adaptive circle run (`refinementratio = 0.5`, `abstol = 1e-4`, up to 12 steps) ended with exactly the uniform k = 6 result and took 1.8 s; that time includes first-call compilation of the adaptive path and was not re-measured. The tentacle case gave identical results for all three neighbour schedules, so it does not yet exercise the neighbour check; a harder variant is needed.

## 2026-12-08 — corrections from the manuscript cross-check against the code

- Constraint guard `length(As) <= N` in `fit_hyperplane!`: `As` has the fixed length m+k, so the guard does not depend on the cube. For m+k ≤ n every mixed constraint is pinned; for m+k > n **no** constraint is ever pinned. (The earlier note "always true" was wrong.)
- Order 1 has no sign test: a cube is kept only by ‖ξ*‖_p < 1 + tol, so order-1 cubes are not a subset of order-0 cubes.
- `connect` makes edges only across faces with a sign change. This explains the equal edge counts for order 0 and order 1: cubes accepted without a sign change get no edge.
- Parent–child error: `getscaled_local_point` scales by the full cube size, not the half size, so the stored value is twice the physical distance; the projection is orthogonal in ξ, not in x (differs for unequal cell sizes).
- A rank-deficient fit rejects the cube; it can only come back through the neighbour check.

## 2026-12-08 — core rewrite on branch `v1` (package `MultiDimensionalBisectionMethod`, local commits only)

Implemented (`src/`: `grid`, `problem`, `stage`, `refine`, `neighbours`, `connect`, `solve`, `output`, `precompile`):
- `GridAxis`; axes also as ranges or `:name => ticks` pairs. Refined axis values are not stored: integer coordinates on a fixed virtual grid (40 halvings possible), values interpolated on demand.
- Cube = bits type (integer corner + level per axis); per-cube results in a parallel array.
- `MDBMCore` (grid, caches, cubes) holds no user function, so the numerical code compiles once per (N, Nf, Nc); `MDBMProblem` = functions + core.
- f and c cached separately in hash maps. One stage = batch c → drop infeasible cubes → batch f → fit → select; refinement and each neighbour front are one batch (threaded, or one `vectorized` call).
- Interpolation order 0 and 1; options `normp`, `ncubetolerance`, `requiresignchange`, `constraintpinning`, `errorindicator`.
- Constraints: a mixed constraint is pinned only if the f-only point violates it (`:infeasible`), or in every mixed cube (`:mixed`, default for constraint-only problems); never more than N − Nf pinned, chosen by smallest |c̄|/‖g‖.
- `refine!` with selection rules `:minmax`, `:meanmax`, `:count`; anisotropic directions.
- `checkneighbour!` with modes `:signchange`, `:facing`, `:all`; schedule `:end`, `:every`, `:never`; hashed visited set; mixed cube sizes.
- `connect` (modes `:signchange`, `:touching`, also to coarser neighbours), `triangulation`, periodic axes, `recreate` (contour levels), step log, verbosity 0–3.
- Tests: 113, all pass (4 threads), including the reference values of v0.2.2.

Results, same cases as the baseline (1 thread, `results/v1_core.csv`). Cubes, evaluations, errors and edge counts are identical to v0.2.2 in every unconstrained case.

| Case | cubes | v0.2.2 solve | v1 solve | v0.2.2 connect | v1 connect |
|---|---|---|---|---|---|
| circle, 8 refinements | 2 704 | 0.10 s | 0.009 s | 0.34 s | 0.0014 s |
| sphere 3D, 4 refinements | 5 720 | 0.41 s | 0.13 s (GC-affected; 0.055 s in an earlier run) | 2.7 s | 0.007 s |
| sphere 3D, 5 refinements | 23 048 | 5.7 s | 0.11 s | 31 s | 0.037 s |
| sphere 3D, 6 refinements | 93 544 | not run | 0.92 s | not run | 0.18 s |

Overhead per evaluation ≈ 1.5–3 µs (was 10–80 µs) and no longer grows with the problem size; allocation ≈ 2.8 kB per final cube (was ≈ 30 kB). Timings are single runs, not statistics.

First call in a fresh session (`benchmarks/ttfx.jl`), user functions unknown to the package:

| | without workload | with precompile workload |
|---|---|---|
| first 2D solve + connect | 4.8 s | 0.31 s |
| first 3D, 2 equations + constraint | 2.8 s | 0.45 s |
| package load | 0.3 s | 0.3 s |
| one-time precompilation of the package | ≈ 1.3 s | ≈ 18–23 s |

Findings on adaptivity (`benchmarks/adaptive_rules.jl`, curve y = 0.3 sin 3x + 0.8 exp(−40(x−0.31)²), grid step 0.5, `abstol = 1e-4`, ratio 0.5):
- All three selection rules end in the same mesh (1 250 cubes before the overlap fix, 1 246 after); they differ only in the number of steps: `:count` 12, `:minmax` 37, `:meanmax` 53.
- **The adaptive result is worse than uniform refinement at equal cost here:** adaptive 1 250 cubes / 4 747 evaluations gives max |f| = 4.8e-3 at the interpolated points; uniform with 6 refinements, 1 302 cubes / 4 865 evaluations, gives 5.0e-4. The parent–child indicator declares cubes converged (below 1e-4) whose true error is ≈ 50 times larger. This is the weakness to solve in P5.
- The corner-residual indicator is exactly zero for any f = y − g(x) (no mixed term): no cube is refined at all. Alone it is unusable; kept as a test.
- A cube without a parent (initial grid, neighbour check) now counts as not converged. Before this change a constraint-only disc on a symmetric grid was never refined, because the corner values 1, 0, 0, −1 are exactly linear.

Bug found and fixed: in adaptive runs the neighbour check could add a coarse cube on top of finer cubes already found inside it (overlap). Candidates that contain a current finer cube are now skipped; test added.

Differences from v0.2.2 behaviour: constrained circle 314 cubes / 1 198 evaluations instead of 310 / 1 177 (new pinning rule).

Not done yet: order-2 interpolation, level balancing (2:1), dense start / strategies, predictive refinement, in-cube reconstruction, Bézier, plot recipes, `axesextend!`, non-memoized mode, time prediction, examples port (`examples/` still uses the old API), README/docs.

## 2026-12-08 — branch review

Fetched `origin`. Every branch is fully contained in `master` (`contour_levels`, `errore_based_refinement`, `orderedset_memo`, `subcube_interp`, `vectorized-eval`, `Ncube_creation`, `Remaster_NumFOCUS`) except one:

- `origin/backup/ifac-tutorial-2026-02` — 3 commits not in `master` (2026-02-08 … 2026-11-20). No change to the core sources. Contains: `DOCS.md` (API and feature overview: periodic axes, vector-valued axes, sub-cube paths, `axesextend!`, contour levels, examples gallery), `tex_docs/README.md` (the referenced `main.tex` is not in the branch), `examples/double_constraint.jl` (sphere in 3D with two constraints), `examples/milling_stability_chart.jl` and `examples/milling_simulation` (unfinished, with TODOs), Nyquist / argument-principle examples (differ from the versions in `master`), scratch scripts in `src/` (`Mathieu_stab_chart.jl`, `Ncirc_stab_test.jl`, `temp_escooter.jl`).
- One local stash on `errore_based_refinement`: two signature fixes that are already in `master`.

Used from it: the double-constraint case and the vector-valued axis are now tests of the new package; `DOCS.md` is the starting point for the new guide (P9); the examples go into the example port (P12).

## 2026-12-08 — P5 adaptivity (branch `v1`, pushed)

Implemented
- Error indicator `:model` (new default): largest difference inside the cube between the parent's and the cube's linear model, as a distance, divided by 4. Each child stores its parent's point, linear model and indicator. Indicators `:residual` (the naive corner-residual estimate), `:parent`, `:max` remain selectable.
- Safeguard `inheritederror = 0.25`: a cube's indicator is at least a quarter of its parent's.
- Level balancing in `refine!`: `maxleveldiff = 1` (2:1 grading over face, edge and corner neighbours, hash lookups through ancestors), `globalleveldiff`.
- Tests: 120, all pass. New: tolerance met with < 40 % of the uniform evaluations; each safeguard alone suffices, none fails; 2:1 grading; uniform curvature gives exactly the uniform mesh; sphere in 3D with two constraints; vector-valued axis; continuation from one cube across a periodic axis.

Results (`benchmarks/adaptive_cost.jl` → `results/adaptive_cost.csv`; error = largest |f|/‖∇f‖ at the interpolated points, exact gradient; ρ = 0.5 by count; 1 thread)

| Problem | tolerance | adaptive: evaluations, error | uniform with at most that error |
|---|---|---|---|
| curve with a peak (2D) | 1e-3 | 1 212, 9.2e-4 | 4 865 (6 steps), 5.0e-4 |
| | 1e-4 | 3 390, 1.3e-4 | 9 721 (7 steps), 1.3e-4 |
| | 1e-5 | 12 757, 9.8e-6 | 38 620 (9 steps), 7.8e-6 |
| circle | 1e-4 | 2 581, 3.1e-5 | identical mesh (6 steps) |
| sphere | 1e-3 | 70 623, 9.8e-4 | 70 823 (5 steps), 2.5e-4; 4 steps give 1.02e-3 with 16 581 |
| needle ellipsoid (3D) | 1e-3 | 30 853, 9.5e-4 | 56 617 (5 steps), 9.5e-4 |

- Equal largest error with 2.9–3.0× fewer evaluations on the peak curve and 1.8× on the needle; no gain and no loss where the curvature is uniform. The sphere row shows the unfavourable case: a tolerance just below what a uniform level reaches forces almost a whole extra level.
- Tolerance met within a factor 1.3 except at the coarsest setting on the peak curve (tolerance 1e-2 → 1.6e-2).
- True error / indicator over cubes with a parent (peak curve, 1e-4): at most 1.3, median 0.44.
- Without safeguards the `:model` indicator stops 9× too early on the flank of the peak (curvature changes sign inside the parent). Either safeguard alone fixes it.
- All three selection rules give the same final mesh; steps: by count 9, min–max 15, mean–max 21.
- Balancing changed the evaluation count in one run only; it costs time (sphere, 1e-3: 0.57 s with, 0.28 s without).
- 35 % of the accepted cubes of the peak-curve run hold a point outside their own cube (`ncubetolerance = 0.5`); this is the duplicate-point issue for the reconstruction phase.
- Precompilation of the package: 24 s (limit agreed: not much more than 40 s). First 2D solve in a fresh session 0.36 s.

Open in P5: neighbour-consistency indicator, an expensive-f test (delay characteristic equation), a constraint-only region in the cost table, error histograms for the figure.

## 2026-12-08 — ordered constraints, side data, P7 reconstruction (branch `v1`, pushed)

Ordered constraint functions
- `constraint = (c1, c2, …)`: each function is evaluated only in the cubes that are not entirely infeasible for the previous ones (a generalisation of the existing "constraints first, then f" stage; about 50 lines). A component not yet evaluated at a point is stored as NaN.
- Measured saving of evaluations of the last (expensive) constraint, constraint-only problem, cheap disc + expensive lobed region (`benchmarks/staged_constraints.jl`): 1–8 % with an initial grid step of 0.5, 25–38 % with steps 0.1 and 0.02. The saving is the part of the initial grid that lies outside the cheap constraint; during refinement almost nothing is saved, because the mesh only follows the feasible set.
- A short-circuit inside the user's own function (returning a fake negative value) is **not** equivalent: in a cube where the cheap constraint changes sign it creates a false boundary of the expensive one.
- Result identical to the joint evaluation (test).

Side data
- `sidedata = s`: `s(x...)` is evaluated, as one threaded batch per stage, at the corner points of the bracketing cubes where every constraint is non-negative, and cached; `getsidedata(m)` returns points and values. Any return type.

P7 reconstruction (`src/reconstruct.jl`, `reconstruct`, `boundaryfacets`)
- Bottom-up: points on the lowest faces (dimension Nf; sign rule for one equation, Newton on the multilinear interpolant for several), then one point per higher face (fitted point if inside, else mean of its facet points), simplices = chains cube ⊃ … ⊃ lowest face. Shared faces computed once (hash by canonical face key).
- Mixed sizes (experiment E1): cubes are processed fine to coarse; a coarse face adopts the parts registered by finer cubes. Outcome: watertight in every test, with and without 2:1 balancing; first version without this had 1 056 open facets on the adaptive needle.
- Near-corner duplicates (E2): cubes kept only by the distance rule have no point on their boundary and produce no simplex; no merging or thin connection is needed. Circle, 6 steps: 700 cubes, of which fewer carry a segment; all point degrees are 2.
- Exact zero at a grid node: replaced by a tiny positive value, consistently for all faces. Without it the sphere on a symmetric grid had Euler number 8 instead of 2, and the curve on it had 40 over-connected points.
- Results (`results/reconstruction.txt`): closed curves and surfaces have no boundary facet; Euler number 2 for sphere and needle (uniform and adaptive); adaptive peak curve has exactly its two domain ends; cross x·y = 0 has four ends and one point of degree 4; constraint-only disc has Euler number 1.
- Cost: about 10× the neighbour-graph connection (sphere, 5 steps: see the first line above; single runs).
- Tests: 158, all pass.

Not done in P7: clipping of the simplices by pinned constraints (constraint-only disc area 3.32 instead of π); E3 (neighbour graph across levels) only checked for isolated cubes; a part of the solution set that crosses no lowest face of its cube is not represented; speed.

## 2026-12-09 — constraints in the reconstruction, plotting, prediction, range extension, examples (branch `v1`, pushed)

See [results.md](results.md) for figures; section numbers below refer to it.

Implemented
- Reconstruction cut at constraint boundaries (`clipconstraints!`), R6. Disc area 3.1399 (π) at tolerance 1e-3.
- Reconstruction 3× faster: explicit `hash`/`==` for `NCube` and `Face` (the default struct hash goes through `objectid`), and the coarse–fine checks are skipped on uniform meshes (a wrong `init` had kept them on). Sphere, 5 steps: 0.18 s (was 0.42–0.55 s); neighbour graph 0.036 s. R10.
- Interior cubes of constraint-only problems are not refined (nothing is fitted in them): disc 596 cubes instead of 2 372.
- Plotting: `src/plotdata.jl` (RecipesBase recipes for Plots.jl; `linecoordinates`, `cubeoutlines`, `EvaluatedPoints`, `CubeOutlines`) and the Makie extension `ext/MultiDimensionalBisectionMethodMakieExt.jl` (`mdbmplot`, `mdbmplot!`).
- `predictstep`, per-step summaries `mdbm.steps`, `timelimit` / `evaluationlimit` in `solve!`, R12.
- `axesextend!` (with `initialcubes = false` for continuation), R13.
- Bug fixed: a cube in which two constraint boundaries meet was dropped when their common point lay outside it (notch in the region), R7.
- Bug fixed: unevaluated coarse cubes blocked the neighbour check after a range extension.
- Examples: 9 scripts in the new API; 35 old scripts moved to `examples/legacy_v0.2/`. README rewritten.
- Tests: 197, all pass. Package precompilation 27–36 s.

Measured
- Neighbour graph on the adaptive peak curve (R9): sign-change mode gives one clean polyline through 715 of the 936 cubes and leaves 221 cubes unconnected; touching mode connects all but has 385 points with more than two lines.
- Step prediction (R12): evaluations within 2–3 % from step 4 on for circle, sphere and the Mandelbrot boundary; the rule 2^(n−m) is 12 % low on the Mandelbrot boundary at step 9. Time predictions scatter for cheap functions.

Not done
- Order-2 interpolation, dense start / automatic strategy, predictive refinement, Bézier rendering, neighbour-consistency indicator, non-memoized mode, swept-domain wrapper.
- Reconstruction across a periodic seam; cut at constraints tested in 2D only.
- GLMakie not run (no display in this session); Plots.jl recipes tested through RecipesBase only.
- Documenter pages (`docs/`) not updated.

## 2026-12-09 — predictive refinement (P5b)

- `predictive = true`, `predictivetolerance = 1.0` in `FitOptions`: only the children that the parent's linear model predicts to bracket are evaluated; skipped children stay unexamined so that the neighbour check can recover them.
- Evaluations saved (results.md R14): 18–20 % (one equation, tolerance 1.0), 27–32 % (tolerance 0.5), 38–56 % for two equations in 3D, 50–69 % for three equations in 4D. The reconstruction is identical to standard refinement in the uniform cases that were compared.
- Adaptive + predictive needs the neighbour check after every step (enforced in `solve!`); with the check only at the end the peak curve ended at 5.0e-4 instead of 1e-4.
- Tolerance 0.25 loses real parts.
- Tests: 206, all pass.
- Manuscript: not yet written (belongs to §7 or §9).

## 2026-12-09 — general constraints, order 2, fractal dimension, storage benchmark, snap, side-data refinement, smoothing

- Constraints (R15): point of an n-cube = closest point to its centre on the fitted solution set satisfying every constraint (`closestfeasible`, active set). Tested for curves, surfaces, volumes in 2–6 parameters; feasibility to round-off for linear constraints.
- Reconstruction: a coarse face subdivided by finer neighbours is always treated in its parts; a mid-point without an evaluation gets the value interpolated from the coarse face (`ensurechild!`). The special fallbacks were removed.
- Reconstruction with constraints: `constraints = :cut` (new boundary points, undistorted simplices), `:snap` (infeasible points moved onto c = 0 within the solution set, no new point; the variant "append the constraint as an equation"), `:none`. Disc area: cut 3.1399, snap within 0.5 % of π.
- Periodic seam: points on the two sides identified (`R.twin`); plots unchanged.
- Order 2 (R16): closed-form orthogonal quadratic fit on the halo stencil; measured orders 1 / 2 / 3; +27…57 % evaluations.
- Box-counting dimension (R18): Julia set c = −1: 1.2680 (reference 1.2683) with the neighbour check after every step; 1.168 without it. Time prediction within 2–20 % for steps of 3–24 s.
- Storage (R19): hash map kept; tree 1.5–2× faster for neighbour queries, slower for point lookups; all below 0.2 µs per operation.
- Side data: `sidedatatol` / `sidedatametric` refine where the stored quantity varies strongly; off by default.
- `smooth(R, mdbm)`: cubic Bézier pieces tangent to the fitted solution set (PN-triangle construction with the projector of the fitted gradients); gives gentler turning, not more accurate points (the first, quadratic version copied from the MATLAB code was not tangent at the vertices and was replaced).
- Plots: lines/surfaces drawn by default for curves and surfaces in ≤ 3 parameters; a 3-dimensional set is drawn by its boundary triangles.
- Precompilation of the package: 32–41 s (limit about 40 s) — at the limit; the workload has to be trimmed if more is added.

**2026-12-09 — orientation, side-data interpolation, cost benchmark**
- `reconstruct`: triangles (and higher simplices) of a hypersurface from one equation are oriented, normal towards f > 0 (`orient!`); test added (268 tests).
- `interpolatesidedata(mdbm, R)`: stored side data at the points of a reconstruction, multilinear from the corners, no evaluation.
- `paper/benchmarks/bruteforce.jl`: overhead 0.8–2.2 µs per evaluation on one thread; break-even against the full-grid evaluation below 0.1 µs per function call in all cases (R24).
- Found while making the figures: an n-cube with the corner pattern (+, −, −, +) has a zero fitted gradient and is dropped by order 1 (kept by order 0); it is recovered at the next level by the neighbour check. Stated in the manuscript §3.2 and §7.1.
- Appendix example (R25): D-curves of the delayed oscillator as 2 equations in 3 parameters, 13 927 evaluations; shows that the semi-discretized stability boundary with 24 steps per delay is off by up to 0.11 (first order in the step).
- Unchanged open items: P6b, P10, P11, P12, docs build, registration / repository rename, single-integer hash key, precompile time at the 40 s limit.

**2026-12-09 — after the author's review: accuracy of the smoothed points, threads, return types**
- `smooth`: measured by evaluating the distance at every generated point (R27). The patches through the reconstructed points are as inaccurate as the points (second order), also with exact gradients, and wavy: this was the reason of the visible edges. New: `pointmodels` / `correctedgrid` complete the multilinear interpolant of an n-cube with the second differences of the values stored one cube size further out, and move the points onto its zero set (no evaluation). Third-order points (torus: mean error 60–450 times smaller), fourth-order patches for a quadratic function, crease angle on the sphere 12° → 1.7°. `smooth(R, mdbm; correct = true)` is the default; `correct = false` is the old behaviour. `reconstruct` is unchanged.
- Threads (R28): only the calls of the user's function are threaded. T ≈ n_ev·(s + c/p) with s = 1.2–2.3 µs. Good scaling needs a function of about 0.1 ms or more; the break-even against the full grid rises from 0.1 µs (1 thread) to about 0.5 µs (12 threads). Profile of the bookkeeping: missing points 22 %, fits 17 %, refinement 28 %, neighbour check 16 %.
- Return types (R29): Int / Union / non-inferable results work and cost at most 0.3 µs per call. Changed: `Bool` is taken as ±1 with a warning (before: `false` was an exact zero and the whole region was kept, 700 000 n-cubes; a Bool constraint was satisfied everywhere); clear `ArgumentError` / `DimensionMismatch` messages for complex values, non-numbers and a changing number of values; `solve!` prints a note if the function was NaN or Inf at evaluated points.
- Tests: 292 passing. Precompilation 42 s (limit about 40 s).
- Repository name decided by the author: `MultiDimensionalBisectionMethod` (URL in the manuscript: `…/MultiDimensionalBisectionMethod.jl`); the rename on GitHub and the registration are still to be done.
- Possible next step found here (not done): use the completed model in `reconstruct` itself, or as a third-order point of the n-cubes without the additional evaluations of interpolation order 2.

## 2026-12-09 — review round 1, number types, Julia conventions, documentation

- Two agent referees reviewed commit 00a9d3c (reports in `reviews/`); code changes and checks: results R31. Manuscript-level findings: see `progress_article.md`.
- Number types of the user: results R30 (`valuetype`, tick type kept, clear errors for unsupported value types).
- Renamed to the Julia conventions: `MDBMProblem`, `MDBMCore`, `MultiDimensionalBisectionMethodMakieExt`, `NEWS.md`; `solve!` is `CommonSolve.solve!`; `.travis.yml` replaced by GitHub Actions.
- New: `polylines`, per-parameter `abstol`, `valuetype`.
- Documentation built without warning; package state: results R32.
- Tests: 352 passing. Precompilation 36 s.
- Left in place, to be decided by the author: `examples/depdin_FRFs.mat`, `examples/escooter_steering_hierarchical 2`, `examples/test.ipynb`, `.vscode/settings.json`; the `paper/` folder (about 15 MB) is part of the package download as long as it is in the same repository.

## 2026-12-09 — Gemini reviews, merging of coincident points

- Gemini review of the package from the user's side (7.5 / 10): `reviews/gemini_package_review.md`; changes in results R34 (README figures in `assets/`, `constraints` alias, docstrings, FAQ export snippet and glossary, CI on `v1`). Not changed, author's decision: `contour_level_f` / `contour_level_c` keep their underscores; 32 exported names.
- `reconstruct` merges coincident points and removes collapsed simplices (results R34); found by the manuscript revision on the D-curves.
- Installation from GitHub checked in a clean environment: 56 s including precompilation, first `solve!` 0.29 s. The installed package is 21 MB, of which `paper/` 15 MB and `examples/depdin_FRFs.mat` 4.8 MB.
- Tests: 357 passing. Branch `v1` pushed (commit e8f63fe for the package; the manuscript revision follows).
- Open for the registration (author): repository name on GitHub, where `paper/` lives, merge of `v1` into the default branch, `DOCUMENTER_KEY`, tag v1.0.0 through Registrator.
