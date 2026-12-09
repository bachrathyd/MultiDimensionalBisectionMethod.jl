# Response to review round 2 (Gemini referees G1 and G2)

Reports: `round2_gemini_referee1_numerics.md` (G1), `round2_gemini_referee2_engineering.md` (G2), both on `paper/manuscript/main.pdf` of 2026-12-09 (56 pages). Both recommend a major revision.

Every finding was checked against the LaTeX source and the rendered PDF before anything was changed. Status words: **done** (changed, with the place), **artefact** (the source and the rendered page are correct; the referee read a damaged text layer or misread a table), **wrong** (the claim of the referee does not hold), **not done** (with the reason).

Result: `main.pdf` 58 pages (56 before), `extra/main_extra.pdf` 29 pages (28 before), no undefined reference or citation, abstract 250 words. Section and equation numbers below are those of the revised PDF.

## 0. The text layer of the PDF

Both referees worked from extracted text. In the PDF of 2026-12-09 the Computer Modern mathematical fonts had no Unicode map, so the text layer contained no ξ, ε, ∈, Ω, √ at all (0 occurrences of ξ; "written in ;", "= max(0.5, n^(1/p) (n + 1) − 1)"), the sans-serif transpose T of Eq. (11) was returned as a dagger, superscripts and fractions were flattened, and table columns were re-flowed. The rendered pages were correct.

**Done:** `\input{glyphtounicode}` and `\pdfgentounicode=1` in `main.tex` and `extra/main_extra.tex`. The text layer now contains the symbols (ξ 59 times, ε 12, ∈ 9, √ 9, no replacement character); "All formulas of the paper are written in ξ;", "ε = max(0.5, …√…)", "stencil leaves Ω". Fractions and superscripts in a text layer stay flattened (1/4 as "1 4", 10^-4 as "10−4"); that is a property of PDF text extraction, not of the document.

Findings that are artefacts of this kind, each verified in the source:

| Finding | Referee | Source |
|---|---|---|
| "All formulas of the paper are written in ;" (line 121) | G1, G2 | `$\vxi$` present (`02_problem_statement.tex`) |
| Eq. (8) without ε and √; ε missing in lines 238, 260; ∈ missing in lines 121, 219, 275, 654, 669 | G1, G2 | all present |
| "whose stencil leaves or is not equidistant" (§3.4) | G2 m5 | `$\dom$` (Ω) present |
| Eq. (11) "Ĝ†Ĝ" against "ĜᵀĜ" in the prose | G1 M2, G2 m4 | both are `\hat{\mG}^{\T}\hat{\mG}`; `\T` is a sans-serif T |
| Eq. (1): c(x) ≥ 0 runs into Ω = ∏ | G1 | separated by `\qquad` and a comma |
| p. 27: "T_min", "η_max" inconsistent | G1 | ϑ, η_min, η_max, η̄ as defined in the sentence before Eq. (12) |
| Table 2 caption `[-2,2]"` | G2 m1 | `$[-2,2]^{\npar}$` |
| Table 2 needle "(half axes 1, 1, 1)" | G1 M5, G2 m1 | source and page: "(half axes 1, ¼, ¼)"; the fractions were lost |
| "in the plane (d, b)" (p. 39) | G1, G2 m2 | `$(\delta,b)$` |
| δ against d, ω against w | G1 m2, G2 | the text and the figures use δ, ω throughout; `d`, `w` occur only as ASCII argument names in the listing of Appendix B, next to Eq. (B.1) |
| "version 1.0.0 the of Julia package" (p. 47, line 878) | G1 m1, G2 m10 | source and text layer: "The software is version 1.0.0 of the Julia package"; the quoted wording is not in the document |
| "MultiDimensionalBisection Method" | G1 m1 | written in one piece in `\texttt{}` at all four places |
| "(its faces of dimension k − 1 carries one" (line 583) | G2 m6 | parenthesis closed in source and page |
| Fig. 6a: caption "constraintx", stray characters in the panel title | G2 M7 | caption "constraint $x-y\ge0$"; panel title "(a) x² + y² = 4 with the constraint x − y ≥ 0" (checked on the rendered page) |
| Fig. 11: tick labels "-0.5, -0.0, --0.5", axis label "8 [-]" | G2 M7 | ticks −0.5 … 1.5 with a proper minus sign, axis "δ [–]" (rendered page) |
| Figs. 1, 9, B.1: garbled labels | G1 m3, G2 M7 | rendered pages checked, no overlap; the labels are embedded Makie text, which a text extractor interleaves |
| Listings: "x∩2", "r 1.5 0.3cos(phi)", "zeta, tau 0.05, 2pi" | G2 m8 | the text layer has `x^2`, `=`, `-` (checked before and after the font map: `f(x, y) = x^2 + y^2 - 4.0`); the listings are copy-safe |
| Table 3: columns swapped or shifted; sphere error "10⁻⁴"; "2.6" in the slot of the uniform evaluations | G1 M5, G2 M4 | every row checked: nine cells per row in the order of the header; sphere row 2 has the error 9.8·10⁻⁴; peak row 3 has 34 600 uniform evaluations and the ratio 2.6 |
| Table 4, peak at 10⁻⁴: "1 513 n-cubes, 993 points" against 993 n-cubes in Table 3 | G2 M4 | Table 4 reads 993 n-cubes, 1 513 points, 1 512 simplices; the two columns were exchanged by the referee |

Although Table 3 was correct, its header was made harder to misread (**done**): rules under "adaptive" and "uniform", the last column is headed "uniform / adaptive", and the caption defines it.

## 1. Referee G1 (numerical analysis)

### Major comments

**G1-M1. Acceptance tolerance, Eqs. (7)–(9).**
The referee's objection is **wrong**: the bound |ξ*_j| ≤ ½|q_j| + ½‖q‖₂ ≤ ½(1+√n) is correct and sharper than the bound √n that follows from ‖ξ*‖₂ ≤ ‖q‖₂; it is a bound on a component, not on the length. It was, however, stated without a proof. **Done** (§3.3): if the fitted flat passes through a point q of the n-cube, Gᵀq = −f̄, then by Eq. (5) ξ* = Πq with the orthogonal projector Π = G(GᵀG)⁻¹Gᵀ; R = 2Π − I is a reflection, so ξ* = ½q + ½Rq with ‖Rq‖₂ = ‖q‖₂, which gives the new Eq. (8) component by component. The text now says that this holds for any number of equations and for the closest feasible point with constraints (the closest point ξ* of a convex set to the centre satisfies ξ*ᵀ(q − ξ*) ≥ 0, so it lies in or on the same sphere), that the bound is sharper than √n, and that ‖ξ‖_p ≤ n^(1/p)‖ξ‖_∞ for every vector, which is the step to the finite p of Eq. (9). The acceptance test is now printed with the strict inequality that the code uses.

**G1-M2. Rank deficiency, inconsistent systems, excess for two equations.**
- "Gᵀξ = −f̄ may be inconsistent": **wrong** for the case in which Eq. (5) is used. G has m ≤ n columns; with independent gradients it has full column rank, the m equations in n unknowns always have solutions, and Eq. (5) satisfies them exactly (the shortest solution, not a least-squares compromise). **Done:** this is now said after Eq. (5).
- Nearly dependent columns: **done** (§3.2). The n-cube is dropped if det(ĜᵀĜ) < 10⁻¹² on unit columns (for two equations: gradients within 10⁻⁶ rad of parallel); no other solution is attempted, and a piece lost in this way can only be recovered from a bracketing neighbour. The test does not depend on the scaling of the equations and, being written in ξ, not on the units of the parameters; it measures the angle in the coordinates in which the n-cube is [−1,1]ⁿ (the same metric as the closest point).
- Ĝ†Ĝ in Eq. (11): **artefact** (table above).
- Cause of the excess (up to 1.9 times the tolerance) on the D-curves: **not done.** No new experiment was made in this round. The statement "the cause of the excess was not isolated" stays, the excess is now announced at the beginning of §6 and repeated in the recommended procedure, and it is listed as an open point in the conclusions.

**G1-M3. Order 2, Newton safeguards, validity of the reconstruction.**
- **Done** (§3.4): the model and its coefficients are in the main text (a = ⟨f⟩, b_j = ⟨ξ_j f⟩/5, q_jj = ⟨(ξ_j² − 5)f⟩/16, q_jl = ⟨ξ_jξ_l f⟩/25; 4ⁿ values for 1 + 2n + n(n−1)/2 coefficients in the least-squares sense), and the safeguards are listed: the order-1 point is kept if the stencil leaves Ω or is not equidistant, if the gradients of the model fail the rank test, if the iteration does not converge in ten steps or moves the point by more than half a half size, or if the new point violates the model of a constraint (as in the code). The stencil counts given in the report (256 / 4 096 / 262 144 for n = 2 / 4 / 6) are **wrong**; they are 16 / 256 / 4 096.
- Self-intersection: **done as a statement of what is checked** (§7.2): the results are verified by open ends, simplices per point and Euler number (Table 4); an intersection of simplices with each other was not tested for. A proof is **not done**.
- False merging at 10⁻⁸: **done** (§7.5). Two points are merged only if they are closer than 10⁻⁸ of the edge of their n-cubes; two branches that close lie in the same n-cubes and are joined through the points of those n-cubes in any case, so the merging joins nothing that the mesh resolves. The remaining simplices keep the order of their vertices, hence their orientation.
- Kinks of c = −max Re λ: **done** (§8.1). Only the kinks on the boundary c = 0 matter; there the linear model cuts the corner off, the error is of first order, and the indicator decreases at the same slower rate, so these n-cubes are refined further (stated as not measured separately); two separate constraints reproduce a corner.

**G1-M4. Broader evaluation.**
- Comparison with a continuation, subdivision or interval code: **not done** (no experiment with other software in this round; decision of the author). The limitation is now stated once, early and plainly, at the end of the paragraph on related methods: the baseline of all cost comparisons is the full grid with a contour routine, no continuation and no interval code was run, and nothing is claimed about problems to which those apply. It is repeated in the conclusions and listed as an open point.
- Two-sided distance beyond the peak; n ≥ 4 or disconnected components in adaptive mode: **not done** (would need new measurements). The D-curves are six separate branches in adaptive mode, and the regions in 3 and 4 parameters of §5.1 are adaptive runs; the text does not claim more.

**G1-M5. Tables and typesetting:** all items are **artefacts** (table above); the header of Table 3 was clarified.

### Minor comments

1. Package name and "version 1.0.0 the of": **artefact.**
2. δ/d, ω/w: **artefact** in the text; the listing of Appendix B keeps ASCII names.
3. Figures: Fig. 4 **done** — the legend lay over the printed norms of panel (c); it is now below the three panels (`paper/figures/src/explain_figures.jl`, `fig_acceptance` regenerated). Figs. 1, 9, B.1: **artefact.**
4. Median and spread of the timings: **not done** (no re-measurement in this round). The counts of evaluations, which are deterministic, are the primary measure; the times are stated to be the smallest of up to five runs.
5. Why a delay equation with constant coefficients: **done** (§8.2): it was chosen because its stability boundaries also follow from the characteristic function, which gives a reference for the black-box computation; for a time-periodic system the matrix is the product of the step matrices over the principal period (the monodromy matrix) and nothing else changes in the call. The wording "monodromy matrix" for the example itself was corrected to "transition matrix over one step of the semi-discretization".

### Other points of the body
- "No additional function evaluation": **done** (§6.1): the indicator uses the corner values of the child, which the refinement has computed in any case, and the stored model of the parent.
- Factor ¼: **done** (§6.1), see G2-M6.
- Exact Jacobians in the error measure: **done** (§2.5), see G2-M5.
- Length, supplement: see G2-M3.

## 2. Referee G2 (engineering user)

### Major comments

**G2-M1. No comparison with existing tools.** **Not done** as an experiment (decision of the author); stated early and in the conclusions, see G1-M4. The full grid is described as what it is: the baseline of the common practice (grid and contour routine), not the state of the art for problems in which a point of every branch is known.

**G2-M2. No time-periodic example.** **Not done** as an example (decision of the author). **Done** as framing: "Scope and limits" of the introduction now says that the engineering example is a delayed oscillator with constant coefficients, that a time-periodic system changes only the function that is called, that no such example is included and that the functions measured cost at most a fraction of a millisecond per call; §8.2 and the conclusions say the same. The abstract makes no claim about chatter or periodic systems.

**G2-M3. Length.** **Partly done.** Moved to the supplement: the listings of Appendix A except one quick-start listing of 15 lines; the counts of the dropped n-cubes for n = 5, 6; the set-up and the secondary numbers of the nine constraint tests; the percentages of the safeguards; the timings of the number types; the counts of the examples of §2.4 and of the noise test; the example of order 2 on the skew curve; the description of predictive refinement; the projector and the continuity statement of the curved form; secondary numbers of Appendix B. The conclusions were shortened. The derivations and statements asked for by both referees (proof of the bound, rank test, order-2 formulas and safeguards, factor ¼, error measure, kinks, merging, recommended procedure, framing) add more than was moved: 58 pages against 56. A reduction to 25–30 pages is **not done**; it would mean moving whole subsections (candidates: §3.4, §5.2, §7.4, the related-methods paragraph, parts of §9) and is a decision of the author. The explanatory figures of Sections 2–3 were not touched. The title was not changed.

**G2-M4. Table 3 alignment; 993 against 1 513 n-cubes.** **Artefact / misreading** (table above); header of Table 3 clarified.

**G2-M5. "Exact gradients" for black boxes.** **Done** (§2.5): the first-order distance is one Newton step towards the solution set; its gradients are the analytic derivatives of the test functions, written out in the benchmark scripts, used only to verify the results on these problems and never given to the method. In an application the accuracy is judged from the indicator that the package returns for every n-cube and from the change of the result when the tolerance is halved (also item (v) of the recommended procedure).

**G2-M6. Justification of ε, of the factor ¼ and of the conditioning; practical guide.**
- ε and p: **done**, see G1-M1; p = 20 is the value of the earlier code (n^(1/p) = 1.04–1.09 for n = 2…6).
- Factor ¼: **done** (§6.1) with a model problem instead of the loose sentence: for y = ax² in a parent of half width H the fitted line of the parent is at most aH² from the curve, the fitted line of a child (the chord over half the width) at most aH²/4, and the largest gap between the two lines inside the child is aH². The gap d is the error of the parent's model, d/4 that of the child's model, which is kept; to leading order for a smooth function, not a bound.
- Conditioning matrix of Eq. (11): unchanged; it is derived in the sentence before the equation (a change of equation i by ±d_i moves the minimum-norm solution by Ĝ(ĜᵀĜ)⁻¹[±d_i]).
- Guide: **done**, new paragraph "Recommended procedure" at the end of §6.3: initial mesh by the smallest feature and the test by halving it; a few uniform steps first, then one tolerance or one per parameter, not below the noise band or the model error; selection by count with ρ = ½ against the default; uniform refinement where the curvature is uniform; check by the indicators and by a second run with half the tolerance.

**G2-M7. Figures.** Fig. 4c: **done** (legend moved below the panels). Figs. 6a, 11, B.1: **artefact.**

### Minor comments

1. Table 2: **artefact.**
2. "(d, b)": **artefact.**
3. Resonance estimate: the value 1.7 is right; **done** (§8.2): δ ≈ Ω² + b cos 2πΩ = 1.69 − 0.31 b ≈ 1.7, where the real part of the characteristic function at iΩ vanishes (cos(2π·1.3) = −0.309; b is small and negative on the lower boundary).
4. Eq. (11): **artefact.**
5. §3.4, missing symbol: **artefact.**
6. §7.1, parenthesis: **artefact.**
7. Corrupted mathematics in the PDF: **done** by the Unicode map of the fonts (section 0).
8. Listings: **artefact**; the listings are extracted correctly.
9. Thread safety and undefined values: **done** (§9): no shared work arrays and no call of a library or an external program that keeps a state; a function that is not thread-safe is run on one thread or through the vectorized call. A value that is not a number drops the n-cubes with such a corner, so the solution ends within one cube size of such a point.
10. Proofreading: line 412 **done** ("the difference between the two is an estimate of the error of the first one"); line 878 **artefact.**

### Other points of the body
- Terms before their definition: "bracketing n-cube" is defined in the sentence before the step list (**no change**); "first-order distance" now has its explanation where it is introduced (§2.5); "2:1 balancing" and "marking" are glossed in the introduction; "side data" is explained in the caption of Table 1 (**done**).
- Limits of adaptivity stated too late: **done** — the two negative results (up to four times more evaluations where the curvature is uniform; up to 1.9 times the tolerance for two equations) are stated at the beginning of §6.
- Regions (m = 0) in the abstract: **done** ("without an equation the constraints bound a region").
- Matrix size of the semi-discretization: **done** (§8.2): the state consists of x, ẋ and the r delayed values of x, 26 × 26 for r = 24.
- Memory figures in the main text; costly simulation in run time: **not done** (no new measurement).
- Notation h (edge length and generic size): **no change**; "where one number suffices the cube size is denoted by h" is said in §2.2.

## 3. Changes made in passing

- Conclusions: the sentence "One defect remains for two equations …" was out of date after the merging of coincident points (results R34) and was replaced.
- "Monodromy matrix" for the constant-coefficient example replaced by "transition matrix over one step of the semi-discretization" (§1, §8.2, Appendix B).
- Acceptance test printed with "<" as in the code (Eq. (7), caption of Fig. 4).

## 4. Open decisions for the author

1. A comparison with other software (BifurcationKit.jl, DDE-BIFTOOL, IntervalRootFinding.jl, or at least grid + contour on the stability chart in run time): asked for by both referees.
2. A time-periodic delay example with a function that is expensive in run time (milling stability lobes): asked for by both referees; the introduction is now framed so that the paper does not promise it.
3. Length: 58 pages in the review layout. Both referees ask for less (G2: 25–30 pages).
4. Title: G2 proposes "Adaptive multi-dimensional bisection for black-box curves, surfaces, and feasible regions"; not changed.
5. The cause of the excess over the tolerance for two equations (D-curves) is still not isolated.
6. Timings as median with spread; two-sided distances for all problems; an adaptive test with n ≥ 4 and equations: new measurements.
7. To be re-checked after the merging step of the reconstruction is committed (not re-measured here): the remark in Appendix B that the unshifted ticks of ω give 15 polylines instead of 6, and the numbers of §7.5 that depend on the reconstruction.
