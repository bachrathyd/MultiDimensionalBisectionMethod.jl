# Round 1 — response to the two referee reports (manuscript side)

Date: 2026-12-09. Reviewed state: commit 00a9d3c, 52-page PDF. Revised state: working tree on branch `v1` (not committed), package version 1.0.0.
Scope of this document: the manuscript (`paper/`). Changes of the package made in the same round are listed in `paper/results.md`, R31 and R32; where an answer depends on them, it says so.

Status words: **done**, **partly** (what is missing is stated), **not done** (with the reason).
Numbering of the revised paper: Sections 1–10 as before; new subsections 2.4 (What the method does not guarantee) and 2.5 (Test problems and error measure); Section 6 has 6.1 indicators, 6.2 selection, 6.3 results. Tables: 1 novelty, 2 test problems, 3 adaptive refinement, 4 reconstruction. Figures: 1 bisection, 2 circle, 3 fit, 4 acceptance, 5 neighbourhoods, 6 pinning, 7 indicator sketch, 8 indicators, 9 work–precision, 10 reconstruction in one n-cube, 11 side data, B.1 D-curves. "Supplement" is `paper/manuscript/extra/main_extra.pdf`.

All numbers quoted below were re-measured with the present code; they are collected in `paper/results.md`, R33.

## Length

The reviewed PDF had 52 pages; the target of this revision was 50. **Not reached: the revised PDF has 56 pages** (supplement: 28 pages).
The additions asked for by the referees (limits, test-problem table, novelty table, related work with 17 more references, work–precision figure, effectivity, two-equation results, computational setup, number types, corrected engineering example) add about 9 pages.
Moved to the supplement in exchange (about 9 pages): storage comparison, Julia-set study, predictive refinement, formulas and convergence figure of order 2, max-norm aside, neighbour-schedule figure, table of the n-D constraint tests, table of the safeguards, level-grading figure, cut/move figure, completed-model formula and Bézier figure of Section 7.4, settings table, Appendix C (two cost tables), list of solver options.
What would bring the paper to 50 pages is a decision for the author; candidates, with the approximate saving in review pages: Appendix A listings (1.5), Section 8.2 side-data-driven refinement and the second half of Appendix B (1.5), Fig. 8 with indicators (a) and (b) (1.2), Section 7.5 and Table 4 (1.3), Section 2.1 with Fig. 1 (1.3).

## Referee 1 (numerical methods)

### Major comments

**M1 (guarantees, "all branches", order 1 and sign change)** — done.
New Section 2.4 states that the method is a sampling method without guarantees and lists the failure cases with measured examples: (b) `xy − 0.05` on one cell `[−1,1]²` (order 0: 62 n-cubes after 5 steps; order 1: none; with mesh 0.5: 322), (e) even multiplicity `(x²+y²−1)² = 0` (16 n-cubes with order 0, an incomplete set of 348 with order 1), poles (128 n-cubes along `x = 0.3`), noise. (a) "Order 1 is not a sign-change test" is said in 2.4 and 3.2; the option that requires the sign change in addition is mentioned. (c) Text and code are reconciled in 3.2: the rank test (unit gradients, determinant below 1e-12, zero gradient with non-zero mean) and the case `g = 0, f̄ = 0` (equation left out, cell kept: `xy = 0` is kept, `xy − 0.05` is dropped). (d) "all branches" is removed everywhere; the abstract says "provided that the initial mesh resolves them"; Section 4 says that the check tests "every n-cube into which the solution can continue" with the selection rule and cannot find a component of which no n-cube was kept. The selection, the indicator and the stopping rule are called heuristics; no bound under a second-derivative condition is given (not derived).

**M2 (acceptance region)** — done.
(a), (b) The default tolerance now depends on n: ε = max(0.5, n^(1/p)(√n+1)/2 − 1), i.e. 0.5 up to n = 3 and 0.61, 0.75, 0.89 for n = 4, 5, 6 (code and Eq. (8) of the paper). Measured with the least favourable and with random hyperplanes: ε = 0.5 loses 392 of 10 958 cut n-cubes for n = 5 and 866 of 14 053 for n = 6; none is lost with the default. (c) The bound is stated for any m with the argument of the referee (sphere over the segment centre–q). (d) "The statement concerns the fitted flat" is said. Closedness of the reconstruction: tested up to n = 4 (stated in 7.2); n = 5, 6 are not tested for closedness — partly.

**M3 (units of the tolerance)** — done.
One tolerance per parameter (`abstol = (tol₁, …, tolₙ)`): the parameters are divided by their tolerances before the distances are computed, and the indicator is compared with 1 (paragraph "Tolerance per parameter" in 6.1; listing in Appendix A with rpm-like and mm-like axes; Appendix B gives the result of `abstol=(2e-3, 2e-3, 5e-4)`: 1 180 n-cubes, 14 492 evaluations). The paper says that a single tolerance is meaningful only for parameters of the same unit and scale. The example of Appendix B is now dimensionless (see Referee 2, M9).

**M4 (conditioning for m ≥ 2)** — done.
The indicator is now the largest displacement of the minimum-norm solution over the sign patterns, η = ¼ max ‖Ĝ(ĜᵀĜ)⁻¹[±d₁ … ±d_m]ᵀ‖ (Eq. (11)); the factor 1/sin θ is stated. Two problems with two equations (ring, D-curves) are in Fig. 9 and Table 3 with measured errors. Result: ring below the tolerance; D-curves 1.0–1.9 times the tolerance, up to 105 of 4 629 points above (6.7 times without the conditioning). The cause of the remaining excess was not isolated; the paper says so and calls the tolerance "a target … not a bound" for two equations.

**M5 (heuristic, effectivity, path independence, ablation)** — done, ablation table in the supplement.
(a), (b) Section 6 opens with "a heuristic that is calibrated on test problems, not a bound"; paragraph "Effectivity" gives error/indicator for all runs (0.73–1.02 circle, sphere, ring; 0.85–1.02 peak; 0.85–1.12 needle; 1.1–1.9 D-curves; 1.9–2.5 on the coarsest runs). The 25 % underestimate for a mixed term is not discussed. (c) The sentence on path independence is removed from the paper (it was restricted to "this problem only" and then cut for length). (d) Ablation of the two safeguards on peak, needle and D-curves: numbers in the text of 6.1 (without safeguards the error is 4.0 and 9.2 times the tolerance on the peak; grading alone up to 2.7 times; the inherited error costs 19–38 %, 17–24 %, 3–9 % more evaluations); the table of the four combinations is in the supplement. The referee's observation that the inherited error "costs 18 % without benefit" at 1e-4 is confirmed for that row and contradicted at 1e-3, where grading alone leaves 2.7 times the tolerance.

**M6 (Table 2, "nothing is lost")** — done.
The sentence is removed. (a) Work–precision curves for six problems (Fig. 9), 4–10 tolerances each; Table 3 gives the uniform cost at the same error by interpolation on the uniform curve. The sphere row now reads 70 965 evaluations against about 17 300 (ratio 0.24) and is discussed as the worst case; the circle (0.52) and the ring (0.53) are also below 1. (b) The error of the reconstructed points is given for the D-curves, and the distance from the exact curve to the polyline was computed for the peak (equal to the vertex error, 9.4e-4 and 8.2e-5); a two-sided distance for the other problems is not computed — partly. (c) The abstract now says "1.4 to 3.4 times fewer … where the curvature is uniform it brings no gain and can cost up to four times more".

**M7 (constraints)** — partly.
"No point with a negative constraint" is replaced by "satisfy the linear models of the constraints", with the measured values of the referee's example (−3.4e-4 at the pinned points, 1.7e-4 at the ends of the reconstruction, h = 1/32, decreasing with h²). (a) The table of the n-D tests was regenerated with the new tolerance for n ≥ 4 (1 288, 8 976, 16 008, 714, 344 n-cubes) and has a description of every row; it is now in the supplement, the steps per row are in the text of 5.1. "min c" is the value of the fitted model — not labelled as such in the table. (b) The classification assumption is stated; whether the neighbour check recovers an n-cube dropped as infeasible is not discussed. (c) The active-set iteration is described in words (most violated constraint added, released if the point would move to its feasible side); the multiplier form, the iteration cap and dependent gradients are not described. (d) Eq. (11) names "equations and active constraints"; the code question (all constraints with a sign change) was not re-checked on the manuscript side.

**M8 (non-equidistant ticks)** — partly (paper side).
The paper states that order 2 keeps the order-1 point where the stencil is not equidistant (3.4) and that the correction of Section 7.4 is not applied next to n-cubes of other size. The mapping of points accepted outside their n-cube across an initial tick is a package question (R31); no test with non-equidistant ticks was added to the paper.

**M9 (reconstruction)** — partly.
(a) 7.1 now says when a lowest face carries a point for m ≥ 2 (Newton from the root of the linear fit converges to a root inside the face) and why the multilinear interpolant is used; that only one root per face is found, and the parity argument, are not discussed. (b) The claim is restricted: "tested … up to four parameters with mixed sizes, and no proof of a gap-free result is given". (c) The stale row is corrected: ring, 5 steps, 540 n-cubes, 572 points, 572 segments, degree 2. (d) Table 4 has a check column (largest vertex degree for curves, Euler number for surfaces). A pinch-point check for surfaces is not added. (e) The asymptotic decider is cited (Nielson and Hamann 1991, verified against Crossref) with the reason for not using it.
New in this round: a defect found with the check column is reported in 7.5 (see "Code defect" below).

**M10 (curved form)** — done by shortening.
Section 7.4 is reduced to nine sentences: optional step, cubic pieces, why the patches alone do not help, corrected points from second to third order on uniform meshes (torus, three mesh sizes, largest distance), C⁰ only, where no correction is made. The formulas, the figure, the factor 60/160/450 and the fourth-order statement are in the supplement and are not claimed in the paper. (c), (e) are not answered.

**M11 (prior work, novelty)** — done.
Paragraph "Related methods" in Section 1 with 17 additional references (31 instead of 14): interval methods (reworded: they need an inclusion function), marching cubes, dual contouring, n-D isosurfaces, Bloomenthal's polygonizer, AUTO, MatCont, DDE-BIFTOOL, COCO, BifurcationKit, multi-parameter and PL continuation, homotopy continuation, multilevel subdivision (GAIO), cell mapping, Babuška–Rheinboldt and Dörfler for indicators and marking, 2:1 balancing. All 13 previously uncited entries are cited; four entries were added after a check against Crossref (Dörfler 1996, Babuška–Rheinboldt 1978, Nielson–Hamann 1991, Bloomenthal 1988). Not cited, because not verified: Plantinga–Vegter 2004, Snyder 1992, Lopes et al., Ho et al. 2005, Boissonnat et al. (listed in `paper/notes/unverified_references.md`). (e) Table 1 separates the 2012 paper, MDBM.jl v0.2.2 and this work.

**M12 (noise, non-smooth functions)** — partly.
The claim of applicability to noisy data is withdrawn; 2.4 gives the experiment (growth factors 2.03, 2.22, 2.75 per step at h = 2⁻⁹…2⁻¹¹, error stays at 1.5e-3, the adaptive run does not stop: 9 602 n-cubes after 14 steps, 6 278 above the tolerance) and the rule "tolerance above the noise band". No automatic stopping rule. The behaviour at the kinks of the spectral radius (levels in Fig. 11) is not analysed.

**M13 (experiments)** — partly.
(a) Not done: no baseline other than the full grid; the paper says so in Sections 1, 9 and 10 instead of claiming superiority. (b) The cost of the eigenvalue problem is given (0.11 ms per call for r = 24, 0.4 ms for r = 48); no run-time comparison on it. (c) Done: paragraph "Computational setup" (Intel Core i5-10400, 6 cores/12 threads, Windows 11, Julia 1.12.6, package 1.0.0, smallest of up to five runs, compilation excluded). Scatter is not reported. (d) Softened: speed-ups are quoted as measured (4.5–5.2 on six threads at 90 µs, full grid 5.2–5.9), "more expensive functions were not measured". (e) Not discussed beyond the sentence that a smaller ρ takes smaller steps. (f) No example with isolated roots — not done. (g) Done: defaults (`:minmax`, ρ = 1) and paper settings (`:count`, ρ = ½) are both stated in 6.2 and 6.3.

**M14 (order 2)** — partly.
The section is shortened to one paragraph; figure and formulas are in the supplement. (c) The paper says where the order-1 point is kept. (a) The statement on the cost is tied to the four problems (n ≤ 3). (b), (d) Not answered: the halo evaluation without feasibility test and a comparison with the correction of Section 7.4.

**M15 (reproducibility)** — partly.
Version 1.0.0 is named in Section 9 and in the data-availability statement; the supplement is declared supplementary material. No DOI (none exists; none was invented). The AI declaration has a new sentence ("All numerical results were produced by the scripts in the repository and checked by the author") which the author must confirm. Tag, registration and archive are the author's actions.

### Minor comments

| # | Status | Where / remark |
|---|---|---|
| m1 | done | "fifteen years" removed; "published in 2012 as an idea" |
| m2 | done | "it cannot diverge" removed; 2.1 says the root stays enclosed (1-D only) |
| m3 | partly | 2.2: region for m = 0, boundary c_l = 0; the role of the border of the box is not spelled out |
| m4 | partly | 2.4: poles are kept like roots (128 n-cubes, order 1); removal "by the magnitude of the corner values", no procedure |
| m5 | partly | n-cube defined in 2.1 as a product of intervals; "half size" and "level" defined in 2.2; "side" in 7.1 |
| m6 | partly | termination of the adaptive loop in 6.2; level limit 40 in Section 9; no pseudo-code |
| m7 | partly | "safe selection" in quotation marks; the zero convention is stated in 7.1 only; Eq. (3) is still non-strict |
| m8 | done | no design matrix in the paper |
| m9 | done | G only (7.4 uses G_a) |
| m10 | done | 3.2, rank test |
| m11 | done | max-norm aside moved to the supplement |
| m12 | done | 3.2, 7.1 and Fig. 10b |
| m13 | partly | "in the tests it is as accurate"; the reference is to the measurement in 3.4 |
| m14 | done | formulas moved to the supplement, where ⟨·⟩ is defined |
| m15 | not done | ranges only (0.93–1.0, 2.0, 2.95–3.04); the per-problem values are in `paper/benchmarks/results` |
| m16 | not done | qualifier "in the sign-change mode" not added |
| m17 | not done | n-cubes with c_l = 0 exactly at a corner |
| m18 | partly | the table (now in the supplement) still prints +0.00 % and −0.00 %; 1.2e-2 is assigned to the ball |
| m19 | not done | the disc / lobed-curve problem of 5.2 is defined only in `paper/benchmarks/staged_constraints.jl` |
| m20 | partly | (a) and (b) in words in 6.1, formulas in the supplement |
| m21 | not done | parent model in child coordinates (supplement); maximum over the n-cube versus the acceptance region not discussed |
| m22 | not done | raw or inherited parent value |
| m23 | partly | "an n-cube without a parent counts as not converged"; exclusion from N, min, max and ties not stated |
| m24 | not done | predictive refinement moved to the supplement, norm not named |
| m25 | not done | the supplement table lists the runs |
| m26 | done | 2.5 |
| m27 | done | Fig. 9 and paragraph "Effectivity" |
| m28 | not done | triangle quality not reported; the shortest segment (4.5e-14) is reported with the defect |
| m29 | partly | "converges to a root inside the face"; stopping rule not given |
| m30 | partly | "1e-12 times the largest magnitude of that equation" is stated; the consequence of a pole is not |
| m31 | done | "Surfaces from one equation are oriented" |
| m32 | partly | exact area 3.1416 is given next to 3.080 and 3.1399; no percentages |
| m33 | not done | moved to the supplement, angle not defined |
| m34 | done | Table 2; shifted mesh of the cross stated in 7.5 |
| m35 | done | 7.5: reconstruction 0.17 s (single run); Section 9: connection of v0.2.2 against 0.03 s — different operations, named |
| m36 | not done | "monodromy matrix" kept |
| m37 | done | δ ≈ Ω² + b cos 2πΩ ≈ 1.7 |
| m38 | done | caption of the table (supplement) gives the formula and says that the contour time is not counted; overhead re-measured: 0.9–2.9 µs, 0.02–6 % |
| m39 | done | n_thr, t_f, t_0 |
| m40 | partly | study moved to the supplement; reference value "as quoted in [2]"; McMullen not cited (not verified) |
| m41 | not done | one clause in the supplement |
| m42 | done | abstract and conclusions agree (1.4–3.4; 2.6–3.4 and 1.4–2.1) |
| m43 | partly | comment "tolerance, <= 40 steps"; `:snap` is still the keyword for "moving" |
| m44 | partly | "the sixth only touches a corner of the box", 11 to 539 points per branch |
| m45 | done | rewritten with the corrected step (Referee 2, M8) |
| m46 | partly | caption only |
| m47 | done | lettering enlarged in all explanatory figures, legend of Fig. 4 moved, mesh lines of Fig. 11; the regenerated figures were checked at print size |
| m48 | done | verified 2026-12-08 (`paper/notes/unverified_references.md`) |
| m49 | done | "the paper does not rely on it"; note that more material is now in the supplement |
| m50 | done | defaults in 6.2, ε(n) in Eq. (8); the settings table is in the supplement |

## Referee 2 (engineering and software)

### Major comments

**M1 (what is new)** — done.
Table 1: component by component for Ref. [2], MDBM.jl v0.2.2 and this work. It states that v0.2.2 already had `abstol` and `refinementratio` with the parent-point indicator (indicator (b) of 6.1) and no safeguard. Not done: a separate MATLAB column (no citable version; the text mentions the MATLAB implementations) and a citation of the earlier software with a DOI (none known). The title is unchanged — author's decision.

**M2 (related work, uniqueness claim)** — done. See Referee 1, M11. The claim now reads "To the author's knowledge there is no other tool that can be applied directly to several black-box equations with more unknowns than equations and that returns the branches without a starting point; no comparison with continuation or with interval codes was made".

**M3 (baselines)** — not done.
Only the full grid is measured; the paper says so three times and no longer argues from it beyond the count of evaluations. The supplement table notes that the full grid of an adaptive run is up to four times larger than an equally accurate one. Reason: a fair comparison with continuation, an adaptive plotter and an interval code is a study of its own.

**M4 (setup, statistics)** — partly. See Referee 1, M13(c). The break-even formula is in the table caption. The "8 threads" of the Julia-set run are in the supplement as measured then. Median and spread are not reported; no commit hash (version 1.0.0).

**M5 (tolerance met?)** — done. See Referee 1, M4–M6. (a) The D-curves (not a distance function, two equations) and the ring are in Fig. 9 and Table 3. (c) The referee's table is reproduced in kind: 1.3 and 1.9 times the tolerance at 1e-3 and 1e-4 with the corrected indicator (2.6 and 6.7 before). (e) See the ablation.

**M6 (units)** — done. See Referee 1, M3. The keyword name `abstol` is unchanged.

**M7 (engineering example)** — not done.
No time-periodic example was added; it is named as an open point in the conclusions. Done in the text: the equation is dimensionless, the cost of the constraint is given, the side data is called "the amplitude of the stationary forced response". Not said: that this amplitude has a closed form and that the forcing has no influence on the stability.

**M8 (semi-discretization)** — done.
The example uses Δt = τ/(r+½). Errors at b = 0.5 against the exact points: −1.5e-3 and +4.6e-3 for r = 24, divided by four per doubling of r (r = 12…192; all values in the supplement), which reproduces the referee's mid-step row. Distances of the stable-region boundary from the D-curves: at most 9.9e-3 (mean 2.3e-3) for r = 24; 3.8e-3, 3.5e-3, 3.5e-3 for r = 48, 96, 192. New conclusion: at r = 24 the model error and the tolerance are of the same size; from r = 48 the tolerance dominates; the two should be balanced. Fig. B.1 is redrawn. The distance is still taken to the nearest D-curve.

**M9 (units, ω ticks)** — done.
The equation is dimensionless (time scaled so that τ = 2π); axis labels carry [–]; the ω ticks 0.0625:0.125:2.5625 are explained in Appendix B (ω = 0 would be a face of the box on which one equation vanishes at every grid point), including what happens with 0:0.125:2.5 (15 polylines instead of 6).

**M10 (reconstruction at grid nodes and edges)** — partly; code defect open.
Table 4 has a check column and was regenerated; the stale row is corrected. With the present code the D-curve result at 1e-3 is clean (2 100 points, 2 094 segments, six branches, twelve ends, degree 2). At 1e-4 the defect described by the referee remains in another form (six zero-length segments, four points with three segments, twelve polylines instead of six) and is reported in 7.5 as a known defect. A relative treatment of near-zero values is a package change (not made here).

**M11 (side data at the boundary)** — done in the text. 8.2 describes the boundary treatment (least-squares linear fit of the corner values that exist; extrapolation over less than one cube size). Its order is not measured in the paper. Unused points: package side.

**M12 (reproducibility of the experiments)** — partly.
Table 2 defines the seven problems that are used repeatedly (function, box, mesh, distance measure); the steps and tolerances are in the text of every result; every table and figure names or implies its script under `paper/`. Still defined only in scripts: the disc with a thin arm, the lobed curve of 5.2, the problems of the n-D constraint table (described in words), the torus, the predictive tests, the Mandelbrot run.

**M13 (software state)** — package side (R32). In the paper: one URL, version 1.0.0, Julia 1.12.6; no installation line.

**M14 (validation, defaults)** — package side (R31). In the paper: the sentence on error messages was removed with the shortening of "Number types"; uniform refinement as the default of `solve!(p, k)` and the default selection are stated; the n-cubes added by the final check are now refined (stated in Sections 4 and 6.2).

**M15 (length)** — partly; see "Length" above. All six candidates of the referee were moved or shortened.

### Minor comments

| # | Status | Where / remark |
|---|---|---|
| m1 | partly | abstract rewritten, 248 words (n-cubes introduced by "recursively halved"; "published in 2012 as an idea"); no application named |
| m2 | not done | author's decision (corresponding-author e-mail) |
| m3 | partly | n-cube, bracketing, level, half size, D-curves (Appendix B) defined; "seam" explained in Section 4 |
| m4 | done | "brute-force evaluation" |
| m5 | partly | see Referee 1, m4 |
| m6 | partly | "h" is the size of the smallest n-cubes for adaptive runs (supplement table); anisotropic cells not discussed |
| m7 | partly | 2.4: the initial mesh should resolve the distance of neighbouring branches; refining the initial mesh as the practical test; no diagnostic in the paper |
| m8 | done | 3.2 gives the threshold; 2.4 says what the neighbour check cannot recover |
| m9 | done | see Referee 1, M2 |
| m10 | not done | Eq. (7) has "≤", the code "<" with the tolerance enlarged by 1e-9; no difference in the results |
| m11 | partly | "in the tests"; near-duplicate points are mentioned in 3.3 and Fig. 2 |
| m12 | done | fit range h = 2⁻²…2⁻⁹ stated; 29–57 % |
| m13 | done | 5.2: "the ordering pays for a fine initial mesh" |
| m14 | done | "non-negative to round-off (the smallest value is −7e-17)" |
| m15 | done | defaults stated; the path-independence sentence is removed |
| m16 | not done | predictive refinement not validated on an expensive function; moved to the supplement, off by default |
| m17 | partly | one sentence in Section 9 ("must be thread-safe (no shared work arrays)") |
| m18 | partly | see Referee 1, m40 |
| m19 | done | conclusions: "faster … for functions that cost more than a fraction of a microsecond" is now tied to the measured break-even; open points are specific |
| m20 | done | lettering enlarged |
| m21 | done | caption of Fig. 2 rewritten; axis labels with [–] everywhere |
| m22 | done | legend moved |
| m23 | partly | figure moved to the supplement; reference slopes are drawn; tick labels as before |
| m24 | done by removal | figure moved to the supplement |
| m25 | partly | mesh lines redrawn; colour map unchanged |
| m26 | partly | Fig. B.1 redrawn; 3-D panel size unchanged |
| m27 | partly | see Referee 1, m18 |
| m28 | partly | formula and "contour time not counted" in the caption; the routine is not named |
| m29 | not done | caption does not say that the cost is artificial |
| m30 | done by removal | settings table moved to the supplement |
| m31 | done | `c1`, `c2`, `s` defined; all listings were run as printed (version 1.0.0, one session) |
| m32 | done | `using CairoMakie  # or GLMakie` |
| m33 | not done | Fig. 6 says four refinements, the listing five; the mesh is in the listing only |
| m34 | done | the re-solve is removed; one sentence says that a second call continues |
| m35 | — | README (package side) |
| m36 | — | package side |
| m37 | done | `polylines(reconstruct(p))`, used in both appendices |
| m38, m39 | — | package side |
| m40 | partly | Insperger–Stépán cited for semi-discretization; earlier software, marching squares, box counting not added |
| m41 | partly | new sentence in the AI declaration, to be confirmed by the author |
| m42 | done | dimensionless; Δt defined |

## Where a referee is not right for the present code

- Referee 1, M5(d) and Referee 2, M5(e): "the inherited error costs 18 % without benefit". True for the peak at 1e-4 only. At 1e-3 grading alone leaves an error of 2.7 times the tolerance, the inherited error 0.92 times.
- Referee 2, M10: "three spurious loops and six vertices of degree 3" at 1e-3. Not present any more: 2 100 points, 2 094 segments, every vertex of degree at most 2. The defect is still there at 1e-4 (see below).
- Referee 2, M14, last item: the n-cubes of the final neighbour check are now refined until they meet the tolerance.
- Referee 1, M2(b): 634 of 10 125 lost cells for n = 5. With the default ε(n) none is lost (392 of 10 958 with the old value in our test).
- Referee 2, M8: the first-order behaviour belonged to Δt = τ/r; with τ/(r+½) the example is second order, as the referee states.

## Code defect found while revising (not fixed, reported to the package side)

For two equations the reconstruction produces coincident points where the curve passes exactly through an edge of the grid that is not a grid point.
**Fixed after this response was written** (results R34): the reconstruction now merges such points; the reproducer returns 6 polylines with every vertex of degree at most 2, and §7.5 of the manuscript was changed accordingly.
Reproducer: `D(d,b,w) = (d - w^2 - b*cos(2pi*w), 2*0.05*w + b*sin(2pi*w))`, axes `(-1:0.5:5, -1.5:0.5:1.5, 0.0625:0.125:2.5625)`, `solve!(p, 40; abstol=1e-4, refinementratio=0.5, selection=:count)`; `polylines(reconstruct(p))` returns 12 polylines instead of 6, with 6 segments of zero length and 4 vertices of degree 3, near (δ, b, ω) = (0.328125, 0.088388, 0.625) and (3.703125, 0.265165, 1.875). Same at `abstol=3e-4`; none at `1e-3`. With the ticks `0:0.125:2.5` for ω it also occurs at `1e-3` (15 polylines).

## Open decisions for the author

1. Length: 56 pages against the target of 50 (candidates above).
2. The sentence "All numerical results were produced by the scripts in the repository and checked by the author" in the AI declaration.
3. Title ("Adaptive …") and the wording "published in 2012 as an idea described in words".
4. Engineering example: a time-periodic system (delayed Mathieu, milling) was asked for by Referee 2.
5. Table 1 without a MATLAB column.
6. Whether the tables moved to the supplement (n-D constraints, safeguards, settings, cost) should return to the paper.
7. Corresponding-author e-mail on the title page.
