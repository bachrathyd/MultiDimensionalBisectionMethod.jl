# Manuscript — open items taken out of the LaTeX sources

Created 2026-12-09 when the manuscript was cut from 60 to 30 pages. Nothing in this file is in the paper any more.
Companion: [manuscript_structure.md](manuscript_structure.md) (what is where and why).

Contents
1. Slots left in the paper for results that are being produced
2. Plan-only sections and paragraphs removed from the paper
3. Figures still to be made (the removed `\figplaceholder` environments)
4. All `% PLAN`, `% CODE`, `% TODO`, `% SOURCE`, `% STATUS` comments of the 60-page sources, verbatim, by file and section

Section numbers: "old" = 60-page version (10 sections), "new" = 30-page version (9 sections; the old §6 "Connecting the n-cubes" became §7.1, so old §7–§10 are new §6–§9).

---

> **Update 2026-12-09:** slots S1–S5 are filled and the manuscript was rewritten (ten sections, two appendices, 16 figures; 48 pages in the review layout). The current map of sections, figures and results is in [../results.md](../results.md) R26; the tables below describe the state before the rewrite and are kept for the removed plan-only items.

## 1. Slots left in the paper

Each slot is one comment line `% SLOT: …` at the place where the text goes. Budget: the paper is at 30 pages with about 5 free lines, so every slot that is filled needs an equal cut elsewhere (see the recommendations in manuscript_structure.md).

| # | Slot | File, place | What goes there | Status |
|---|---|---|---|---|
| S1 | Order-2 interpolation on the halo stencil | `sections/03_interpolation.tex`, end of §3.4 | closed-form orthogonal quadratic fit, solution point, number of additional evaluations, measured error orders of orders 0/1/2 | open |
| S2 | General constraint handling in n dimensions | `sections/05_constraints.tex`, end of §5.1 | closest feasible point of the linear model by an active-set iteration; tests for lines, surfaces, volumes in 3–6 parameters | open |
| S3 | Periodic parameters in the reconstruction | `sections/08_reconstruction.tex`, end of §7.4 | faces identified across the seam; replaces the clause "the two sides of the seam of a periodic parameter are not joined" | open |
| S4 | Storage comparison | `sections/09_implementation.tex`, paragraph "Storage and evaluation" | hash map / sorted vector / tree: look-up, batch insert, neighbour query | open |
| S5 | Fractal dimension and long runs | `sections/09_implementation.tex`, paragraph "Prediction of the next step" | box-counting dimension of a Julia set against its known value; time prediction with an expensive function | open |
| S6 | Predictive refinement | `sections/07_adaptive_refinement.tex`, §6.2 | written from results.md R14 (ranges in the paper, full table in Appendix-Extra §11.7) | done |
| S7 | Recommended settings | `sections/09_implementation.tex`, Table 3 | written from the manuscript and results.md | done, to be checked by the author |

---

## 2. Plan-only sections and paragraphs removed from the paper

| Old place | Content (plan only, no written text) | Now |
|---|---|---|
| §3.5 Comparison of the orders | 1D sketch of order 0/1/2 estimates; measured error-versus-cube-size slopes | header removed; covered by slot S1; listed in Appendix-Extra §14 |
| §7.2 (d) Neighbour consistency | indicator from the neighbours' fitted manifolds | removed; Appendix-Extra §14 |
| §7.2 (e) Curvature from the halo stencil | indicator from the 4^n stencil | removed; Appendix-Extra §14 |
| §7 lead, §7.1 lead, §7.3 lead, §7.5 note | goals of the adaptive refinement; virtual grid; histograms; balancing of n-cubes added by the neighbour check | one lead sentence written for §6; virtual grid stated in §8 |
| §8.4 note | why unregistered parts of a facet carry no part of the solution | Appendix-Extra §14 |
| §9 lead | package name, version, licence, Julia versions, software-only features | name and repository URL written; version and licence still missing |
| §9.1 Memoization and storage | separate caches, back-ends, timing table | one paragraph written from the plan comment and the README (author to check); table = slot S4 |
| §9.2 Batched and threaded evaluation | threaded loop or one vectorized call; thread scaling | one sentence in the storage paragraph; scaling measurement open |
| §9.4 Type-stable design and user interface | type parameters, static arrays, options struct, ten-line listing | short paragraph on the interface in §8; listing in Appendix-Extra §13 |
| §10 Conclusions | five planned points | written (11 lines) from statements and numbers that are in the paper |
| Appendix A.1–A.7 | seven planned examples and the code listing | all removed; the new Appendix A is the side-data example (written, measured); the planned examples are listed in Appendix-Extra §14 |
| main.tex | `% TODO: e-mail address of the author`, `% \ead{}` | removed; the e-mail address is still to be added |

---

## 3. Figures still to be made

All `\figplaceholder` environments were removed from the paper. Script names are those given in the old `% SOURCE` comments (the scripts do not exist yet).

| Old number | Planned script | Content (old caption) | Old section |
|---|---|---|---|
| Fig. 1 | `figures/src/fig01_motivation_delay_chart.jl` | Motivation: stability boundary of a delayed system as a curve in (p1, p2, ω) (n = 3, m = 2) and its projection to the plane (p1, p2) | §1 |
| Fig. 3 | `figures/src/fig03_hyperplane_fit.jl` | Hyperplane fit in a square (n = 2) and in a cube (n = 3): corner values, zero set of the fitted model, the point closest to the centre, the normal direction | §3.2 |
| Fig. 4 | `figures/src/fig04_acceptance_region.jl` | Acceptance region: three positions of the fitted line relative to a square (point inside; point outside while the line still cuts the n-cube near a corner; line outside); dashed contour of the limit | §3.3 |
| Fig. 5 | `figures/src/fig05_interpolation_orders.jl` | Left: estimates of the root in a bracketing interval from the models of order 0, 1, 2. Right: measured error of the interpolated points against the cube size for the three orders | §3.5 (slot S1) |
| Fig. 6 | `figures/src/fig06_neighbour_strategies.jl` | Neighbour strategies on a solution set with thin, tentacle-like parts: candidates of the three rules and their numbers of function evaluations | §4.1 |
| Fig. 8 | `figures/src/fig08_connection_bezier.jl` | Classic connection: edges and triangles from 4-cycles; loop artefact of an accepted point outside its n-cube; the same triangles as quadratic Bézier simplices | §6 (now Appendix-Extra §9–§10) |
| Fig. 10 | `figures/src/fig10_selection_histograms.jl` | Histograms of the error indicator after successive refinement steps for the three selection rules | §7.3 |
| Fig. 12 | `figures/src/fig12_face_hierarchy.jl` | Face hierarchy and the resulting simplices: curve in a square, surface in a cube, schematic for n = 4 | §8.3 |
| Fig. A1 | `figures/src/figA1_constraints_min_vs_vector.jl` | Several constraints as one scalar minimum and as a vector: end of the manifold at the boundaries and at their intersection | App. A.1 |
| Fig. A2 | `figures/src/figA2_two_delay_stability.jl` | Stability chart of a system with two delays: boundaries and the stable region as a constraint-only problem | App. A.2 |
| Fig. A3 | `figures/src/figA3_degenerate_mixed_dimension.jl` | A degenerate function whose zero set consists of isolated points, curves and surfaces | App. A.3 |
| Fig. A4 | `figures/src/figA4_branching_sharp_corner.jl` | Branching point and sharp corner: bracketing n-cubes, points, reconstructed segments (the branching part exists as `fig_branch_codim2.png`, Appendix-Extra §12.2) | App. A.4 |
| Fig. A5 | `figures/src/figA5_blackbox_panel.jl` | Black-box functions: fractal boundary, noisy function, eigenvalue-based function, function with a pole and a jump | App. A.5 |
| Fig. A6 | `figures/src/figA6_pure_box_continuation.jl` | Zeroth-order box continuation from a single bracketing n-cube: evaluated points and visited n-cubes | App. A.6 |

Existing figures (`paper/figures/out/*.png`, all from `paper/figures/src/results_figures.jl`; the side-data figure also needs `examples/sidedata_delayed_oscillator.jl`) and where they are now:

| File | Paper | Appendix-Extra |
|---|---|---|
| `fig_method_circle.png` | Fig. 1 (§2) | – |
| `fig_constraints.png` | Fig. 2 (§5) | – |
| `fig_indicators.png` | Fig. 3 (§6.1) | – |
| `fig_sidedata.png` | Fig. A.1 (Appendix A) | – |
| `fig_adaptive_curve.png`, `fig_cost_error.png` | – | Fig. 2 (§11.6) |
| `fig_surface_adaptive.png` | – | Fig. 3 (§12.1) |
| `fig_branch_codim2.png` | – | Fig. 4 (§12.2) |
| `fig_neighbourgraph.png` | – (was not in the manuscript) | Fig. 1 (§9) |
| `fig_prediction.png` | – | Fig. 5 (§13) |

All figures are raster PNG with axis labels of about 4–5 pt at the widths now used (0.66–0.75 of the 13.5 cm text width); they have to be regenerated as vector graphics with larger fonts for the final width.

---

## 4. Comments of the 60-page sources, verbatim

`L…` is the line number in the old file (commit 2db6f40). Headings in bold are the nearest `\section` / `\subsection` / `\paragraph` above the comment.

### `main.tex`

**(top of file)**

```
L25: % TODO: e-mail address of the author
L26: % \ead{}
```

### `sections/00_abstract.tex`

**(top of file)**

```
L1: % No numerical results here until the experiments of Sections 7--9 are done.
```

```
L13: % TODO(measure): one sentence with the measured saving of the adaptive refinement and one with the accuracy of the time prediction.
```

### `sections/01_introduction.tex`

**section: Introduction**

```
L20: % SOURCE: figures/src/fig01_motivation_delay_chart.jl
```

**subsection: Scope**

```
L111: % TODO(measure): support "usually still needs less time" by the benchmark of Section 9 or remove it.
```

### `sections/02_problem_statement.tex`

**subsection: Baseline algorithm**

```
L73: % SOURCE: paper/figures/src/results_figures.jl
```

### `sections/03_interpolation.tex`

**paragraph: Solution point closest to the centre**

```
L132: % CODE: T11pinvmaker (last row -1, scaled by 1/2^N); fit_hyperplane!: As = -fbar, ns = G, posinterp = a*((a'a)\d).
```

**paragraph: Rank-deficient case**

```
L160: % SOURCE: figures/src/fig03_hyperplane_fit.jl
```

**subsection: Acceptance region**

```
L177: % CODE: filter!(nc -> norm(nc.posinterp.p, normp) < 1.0 + ncubetolerance, ncubes), normp = 20, ncubetolerance = 0.5 (strict inequality).
```

**paragraph: Cost of a generous limit**

```
L211: % TODO(measure): number of bracketing n-cubes and of lost pieces as a function of (p, tol) on the test set; recommend a default.
```

```
L215: % SOURCE: figures/src/fig04_acceptance_region.jl
```

**subsection: Order 2: quadratic fit on a halo stencil**

```
L240: % TODO(measure): fraction of halo points that are new evaluations, for n = 2, 3, 4.
L241: % TODO(check): the plan argues with ill-conditioning in higher n. On the full product stencil the columns
L242: %   1, xi_j, xi_j^2 - 5, xi_j*xi_l are mutually orthogonal, so the fit itself is well conditioned;
L243: %   the conditioning argument has to be made for the Newton solve or for incomplete stencils, or dropped.
```

```
L248: % TODO(measure): error and evaluations of order 2 versus one additional order-1 refinement (Section 3.5).
```

**subsection: Comparison of the orders**

```
L253: % PLAN: 1D sketch of a bracketing interval with its neighbours: order-0 estimate (midpoint), linear estimate,
L254: %   quadratic/cubic estimates from the halo points.
L255: % PLAN: measured error-versus-cube-size slopes of orders 0, 1, 2 on a transcendental test problem with known
L256: %   solution; state the initial grid, the number of refinements, p and tol, and the sensitivity to one more refinement.
L257: % TODO(measure): no convergence order is stated in the text before this measurement exists.
```

```
L261: % SOURCE: figures/src/fig05_interpolation_orders.jl
```

### `sections/04_neighbours.tex`

**subsection: Neighbourhoods**

```
L27: % TODO(measure): evaluations and recovered length per strategy on the tentacle problem ||x||_{1/3} = 1 (Fig. 6).
L28: % CODE: generateneighbours implements "sign-change faces" (active) and "facing neighbours" (inactive branch).
```

```
L32: % SOURCE: figures/src/fig06_neighbour_strategies.jl
```

**subsection: When to run the check**

```
L50: % TODO(measure): wall time, end-only versus per-step, serial and threaded, on the tentacle problem.
```

### `sections/05_constraints.tex`

**subsection: Three classes of n-cubes**

```
L40: % SOURCE: paper/figures/src/results_figures.jl
```

**paragraph: Over-constrained n-cubes**

```
L74: % TODO(measure): test this rule on the two-sphere-with-box-walls problem; compare with (i) the joint solution of f and c
L75: %   accepted only inside the n-cube, else the f-only point if it is on the feasible side (MATLAB rule), (ii) dropping the n-cube.
L76: % CODE: fit_hyperplane! guards the appending of a constraint by `length(As) <= N`; `As` has the fixed length m + k,
L77: %   so the guard does not depend on the n-cube: for m + k <= n all mixed constraints are pinned, for m + k > n none is.
```

**subsection: Ordered evaluation and side data**

```
L88: % SOURCE: paper/benchmarks/staged_constraints.jl; test "ordered constraint functions and side data".
```

```
L95: % SOURCE: paper/figures/src/results_figures.jl, examples/sidedata_delayed_oscillator.jl
```

**subsection: Constraint-only problems**

```
L112: % TODO(measure): evaluations, uniform versus adaptive, on the two-delay stability example with islands (Appendix A2).
```

### `sections/06_connection.tex`

**paragraph: Triangles**

```
L25: % CODE: triangulation(): i > j, i > k, j > m, m != j, i in L[m]; triangles (i,j,k) and (k,i,m).
```

**paragraph: Higher simplices**

```
L30: % CODE: only edges (connect) and triangles (triangulation) exist in the Julia package; q >= 3 is not implemented.
```

**paragraph: Limitations**

```
L41: % SOURCE: figures/src/fig08_connection_bezier.jl
```

### `sections/07_adaptive_refinement.tex`

**section: Adaptive refinement**

```
L4: % STATUS: indicators (a)-(c), safeguards, selection, balancing and the results table are written from the
L5: %   measurements of 2026-12-08 (rewritten core, branch v1). Indicators (d), (e) and the figures are open.
```

```
L7: % PLAN (section lead): uniform refinement halves every bracketing n-cube; where the manifold is nearly flat the
L8: %   linear model is already accurate and the refinement only adds evaluations. State the goal: equal error
L9: %   everywhere at the smallest number of evaluations, with an error estimate that costs no extra evaluation.
```

**subsection: Mixed-size n-cubes**

```
L14: % PLAN: integer description on a fixed virtual grid (initial cell index times 2^Lmax, Section 9): an n-cube is
L15: %   its lower corner and its level; halving changes neither the other n-cubes nor any stored axis value.
```

**paragraph: Safeguards**

```
L108: % SOURCE: test "safeguards" in test/runtests.jl; paper/benchmarks/adaptive_cost.jl.
```

**paragraph: (d) Neighbour consistency**

```
L111: % PLAN: distance of the point of n-cube a from the fitted manifolds of its neighbours b in N(a),
L112: %   eta_d(a) = max_b dist(x*_a, M_b), or the angle between the fitted normals for m = 1;
L113: %   needs a neighbourhood whose extent is proportional to the cube size (mixed sizes).
L114: %   Failure mode: isolated n-cubes and ends of the manifold have no neighbour.
L115: % TODO(measure): not implemented in the rewritten core yet; added value over (c) versus the cost of the queries.
```

**paragraph: (e) Curvature from the halo stencil**

```
L118: % PLAN: estimate Q from the 4^n stencil of Section 3.4 and predict the error of the linear model directly;
L119: %   the stencil is in general not completely evaluated around an n-cube, so the estimate is under-determined
L120: %   unless extra points are computed.
```

```
L124: % SOURCE: paper/figures/src/results_figures.jl
```

**subsection: Selection rule**

```
L133: % PLAN: refine a fraction of the n-cubes in each step instead of everything above a tolerance; an interrupted
L134: %   run then still has a balanced error distribution. Show the error histograms step by step (Fig. 10).
```

```
L146: % SOURCE: paper/benchmarks/adaptive_rules.jl (indicator :model).
L147: % TODO(measure): histograms under the three rules for Fig. 10.
```

```
L151: % SOURCE: figures/src/fig10_selection_histograms.jl
```

**subsection: Level balancing**

```
L167: % SOURCE: paper/benchmarks/adaptive_cost.jl, rows adaptive / adaptive_nobalance.
```

**subsection: Neighbour check with mixed sizes**

```
L174: % PLAN: interplay with the balancing rule (cubes added by the neighbour check at the end are not graded).
```

**subsection: Results**

```
L216: % SOURCE: paper/benchmarks/adaptive_cost.jl -> results/adaptive_cost.csv (1 thread, single runs).
L217: % TODO(measure): delay characteristic equation (expensive f) and a constraint-only region; mean error; run time.
```

```
L221: % SOURCE: paper/figures/src/results_figures.jl
```

### `sections/08_reconstruction.tex`

**section: Simplicial reconstruction inside the n-cubes**

```
L4: % STATUS: skeleton. The construction that is fixed by the present code (interpsubcubesolution!, PositionTree,
L5: % extract_paths) is written out; everything that depends on experiments E1-E3 of the plan is a PLAN comment.
```

**subsection: Simplices from chains of faces**

```
L47: % SOURCE: figures/src/fig12_face_hierarchy.jl
```

**subsection: Shared faces and mixed sizes**

```
L65: % PLAN: argument why the unregistered parts of a facet carry no part of the solution set (a finer n-cube behind
L66: %   such a part would bracket it); what happens if that n-cube was lost.
```

**paragraph: Cost and remaining artefacts**

```
L106: % SOURCE: paper/results.md R6, R9, R10.
L107: % SOURCE: paper/benchmarks/reconstruction.jl -> results/reconstruction.txt; tests "reconstruction inside the n-cubes".
```

```
L111: % SOURCE: paper/figures/src/results_figures.jl
```

### `sections/09_implementation.tex`

**section: Implementation**

```
L4: % STATUS: skeleton. The package is written in Julia \cite{Bezanson2017}; version, name and repository are fixed
L5: % at release (plan, phase P9). No timing is stated before the benchmarks exist.
```

```
L8: % PLAN (section lead): package name and version, repository, licence, supported Julia versions; one sentence each on
L9: %   range extension, stepwise continuation of the iterations, contour levels and periodic axes (software-only
L10: %   features, cf. plan Section 2, items 19-20).
```

**subsection: Memoization and storage**

```
L15: % PLAN: every grid point is a corner of up to 2^n n-cubes, so function values are stored and looked up by the
L16: %   integer grid coordinate; f and c in separate caches; f is requested at the corners of every n-cube that is not
L17: %   entirely infeasible, missing points are queued and evaluated as one batch.
L18: % PLAN: three back-ends behind one interface: sorted vector (binary search, merge on batch insert), hash map,
L19: %   linear 2^n-tree with Morton keys and level. The same structure answers the n-cube queries of Sections 4, 6-8
L20: %   (duplicate test, neighbours, face cache).
L21: % PLAN: timing table: lookup, batch insert, neighbour query for 10^4 ... 10^7 points.
L22: % TODO(measure): the table; decide whether the tree is kept.
```

**subsection: Batched and threaded evaluation**

```
L27: % PLAN: each stage (initial grid, refinement, neighbour sweep) collects its new points and evaluates them
L28: %   (i) in a threaded loop over the user function, which must then be thread-safe, or (ii) by one call of a
L29: %   user-supplied vectorized function (e.g. one GPU kernel launch per stage).
L30: % PLAN: consequence for the neighbour check schedule (Section 4.2): batch size per sweep.
L31: % TODO(measure): scaling with the number of threads for an expensive f.
```

**subsection: Running box-counting dimension and time prediction**

```
L36: % PLAN: lead-in: the user needs to know before starting a refinement step whether it will finish in acceptable
L37: %   time and memory.
```

```
L62: % SOURCE: paper/benchmarks/prediction.jl; paper/results.md R12.
L63: % TODO(measure): time prediction with an expensive f; storage back-ends (not implemented beyond the hash map).
```

```
L67: % SOURCE: paper/figures/src/results_figures.jl
```

**subsection: Type-stable design and user interface**

```
L76: % PLAN: dimensions n, m, k as type parameters, static arrays for the 2^n-corner operations, the pseudoinverse
L77: %   T^T/2^n generated once per n; options struct instead of keyword lists.
L78: % PLAN: user interface in about ten lines of code (problem definition, solve, points, simplices, plot).
L79: % TODO: listing after the interface of the new package is frozen.
```

### `sections/10_conclusions.tex`

**section: Conclusions**

```
L4: % STATUS: placeholder; written after Sections 7-9.
L5: % PLAN: (1) what is now fully specified: closed-form fit, acceptance limits, neighbour strategies, constraints,
L6: %   connection and Bezier rendering; (2) the measured effect of the adaptive refinement and which indicator and
L7: %   selection rule are recommended; (3) the in-cube reconstruction and its behaviour on mixed sizes;
L8: %   (4) limits of the method as in the scope of Section 1; (5) availability of the package.
L9: % TODO(measure): no quantitative statement before the experiments.
```

### `sections/appendix.tex`

**section: Examples**

```
L4: % STATUS: skeleton. Each example states: f, c, the box, the initial grid, the number of refinement steps,
L5: % p and tol, the number of evaluations, and the sensitivity of the reported quantity to one more step.
```

**subsection: Several constraints: scalar minimum versus vector**

```
L10: % PLAN: two-sphere constraints with box walls; the same feasible region given as min(c_1, c_2) and as (c_1, c_2);
L11: %   zig-zag versus pinned edge and the behaviour at the corner where both constraints are active (Section 5.2).
L12: % TODO(measure): distance of the boundary points from the exact boundary for both formulations.
```

```
L16: % SOURCE: figures/src/figA1_constraints_min_vs_vector.jl
```

**subsection: Delay stability chart with two delays**

```
L25: % PLAN: characteristic equation of a system with two delays; (i) boundary curves from Re D = 0, Im D = 0 in
L26: %   (p_1, p_2, omega); (ii) the stable region as a constraint-only problem with islands (Section 5.3), with the
L27: %   function value taken from an eigenvalue computation; optional: number of unstable roots per region by the
L28: %   argument principle on a coarse grid.
L29: % TODO(measure): evaluations and time, uniform versus adaptive; timings quoted in the plan are to be re-measured.
```

```
L33: % SOURCE: figures/src/figA2_two_delay_stability.jl
```

**subsection: Degenerate function with points, lines and surfaces**

```
L42: % PLAN: one function whose zero set contains components of different dimension; which components are found by
L43: %   order 0 and order 1, and the role of the neighbour check.
```

```
L47: % SOURCE: figures/src/figA3_degenerate_mixed_dimension.jl
```

**subsection: Branching and sharp corners**

```
L56: % PLAN: x y = 0 type crossing and lemniscate (rank-deficient fit at the branch point, Section 3.2); |x| - y
L57: %   (sharp corner); classic connection versus in-cube reconstruction.
```

```
L61: % SOURCE: figures/src/figA4_branching_sharp_corner.jl
```

**subsection: Non-smooth, fractal, noisy and eigenvalue-based functions**

```
L70: % PLAN: one dense panel figure: Mandelbrot set boundary (fractal, running dimension of Section 9.3); a function
L71: %   with additive noise (band of bracketing n-cubes of the width of the noise); an eigenvalue-based function;
L72: %   a function with a pole and with a floor() jump (sign change without root, and its filtering, Section 2.1).
```

```
L76: % SOURCE: figures/src/figA5_blackbox_panel.jl
```

**subsection: Pure box continuation**

```
L85: % PLAN: the algorithm started from one bracketing n-cube with the sign-change-face neighbourhood and no
L86: %   refinement (Section 4.4); evaluated points compared with the full-grid start.
```

```
L90: % SOURCE: figures/src/figA6_pure_box_continuation.jl
```

**subsection: Code listing and package metadata**

```
L99: % PLAN: complete script of one example; table with package name, version, repository URL, licence, Julia version,
L100: %   dependencies, and the commit that produced the figures.
```

