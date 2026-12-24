# Progress — article

Plan: [plan.md](plan.md) §3. Updated: 2026-12-09.

## Status (updated 2026-12-09)

Manuscript: `manuscript/main.tex`, 56 pages in the review layout (1.5 line spacing, 12 pt) after the revision of review round 1 (52 before; target 50 not reached), no undefined reference or citation. Supplement: `manuscript/extra/main_extra.tex`, 28 pages; it reads the labels of the paper from `../main.aux` (compile the paper first). Map of the re-measured numbers: [results.md](results.md) R33; answers to the referees: [reviews/round1_response.md](reviews/round1_response.md).

| Item | State | Note |
|---|---|---|
| Rewrite for engineering readers (figures first, shorter formulas) | done | all sections |
| §1 Introduction | written | brute-force contour as the common practice; "no comparable tool for several equations" is stated as the author's knowledge |
| §2 Basic idea and problem statement | written | new: bisection → squares → n-cubes |
| §3 Selection and interpolation, orders 0, 1, 2 | written | Lagrange derivation removed; pseudoinverse and scaling in plain form; max-norm remark |
| §4 Neighbour check | written | |
| §5 Constraints in any dimension | revised | claim "satisfy the linear models"; table of the n-D tests regenerated and moved to the supplement |
| §6 Adaptive refinement (main result) | rewritten | heuristic; conditioning for m ≥ 2; tolerance per parameter; safeguards (table in the supplement); work–precision figure; Table 3 with honest ratios; effectivity |
| §7 Reconstruction | revised | relation to isosurface methods, asymptotic decider cited, generality restricted, §7.4 shortened, Table 4 with a check column, known defects |
| §8 Regions and side data | revised | dimensionless oscillator, Δt = τ/(r + ½), boundary treatment of the side data |
| §9 Implementation and cost | rewritten | computational setup, re-measured overhead and thread scaling, number types; storage comparison, Julia set, settings table moved to the supplement |
| §10 Conclusions | written | |
| Appendix A (listings), B (D-curves example) | rewritten | listings run as printed with version 1.0.0; Appendix C (cost tables) moved to the supplement |
| Figures | 12 in the paper (11 numbered + B.1), all computed by scripts in `figures/src` | `fig_method_circle`, `fig_indicators`, `fig_workprecision`, `fig_sidedata` are PNG; moved to the supplement: `fig_orders`, `fig_neighbourschedule`, `fig_balancing`, `fig_region_cut_snap`, `fig_bezier` |
| References | 31 cited of 31 in the `.bib` | four added in the revision (Dörfler 1996, Babuška–Rheinboldt 1978, Nielson–Hamann 1991, Bloomenthal 1988), checked against Crossref; see `notes/unverified_references.md` |
| Journal requirements (checked in the guide for authors, 2026-12-09) | no page or word limit; abstract ≤ 250 words (248 now); 1–7 keywords (6); highlights file (3–5 bullets of ≤ 85 characters) **not written**; CRediT, competing-interest, data-availability and generative-AI declarations in `main.tex`; figures also as separate files at submission | the new sentence of the AI declaration ("All numerical results were produced by the scripts in the repository and checked by the author") must be confirmed by the author |
| Review round 1 (two agent referees, `reviews/round1_*.md`) | code-level findings fixed (results R31); **manuscript revised** (results R33, `reviews/round1_response.md`) | not done: baselines other than the full grid, a time-periodic example, a convergence analysis, some minor points (listed in the response) |
| Open | length (56 pages; candidates for further cuts in the response); AI-declaration sentence; title; "published in 2012 as an idea"; MATLAB column of Table 1; tables moved to the supplement; e-mail address; D1 status of the journal; highlights; reconstruction defect for two equations at grid edges (code) | author's decisions |

## Findings log

**2026-12-08**
- The 2012 paper gives no formula for any interpolation, no constraints, no connection algorithm, no adaptivity. Everything in plan §2 rows 3–18 is unpublished.
- The closed-form pseudoinverse on [−1,1]ⁿ (TᵀT = 2ⁿI) is implemented in `T11pinvmaker` but never written down anywhere; it is the natural centrepiece of §3.2.
- The corner residual of the linear fit cannot see pure axis-aligned curvature (ξ_i² = 1 on every corner); the parent–child indicator fails in symmetric set-ups. The two are complementary — to be confirmed numerically before it is claimed.
- MATLAB time prediction uses 2^(n−m) only. The fractal-dimension-based prediction described for the article does not exist in any code yet.
- Interval methods: the accurate contrast is "needs interval-evaluable, differentiable code", not "analytic functions only".
- Citations of the 2012 paper: 116 (OpenAlex), 83 (Crossref). Google Scholar count not retrieved.
- A 2025 Numerical Algorithms paper (Chueca-Díez & Gañán-Calvo) and a 2015 AMC paper on adaptive root bracketing are the closest recent competitors and must be discussed.

## Unverified items to check before they enter the manuscript

- D1 status of the chosen journal (MTMT).
- All DOIs and the authors of the 2015 AMC paper.
- Impact factors, APC, page limits of the chosen journal.

**2026-12-08 — manuscript skeleton**
- `manuscript/` builds with `latexmk -pdf main.tex` (45 pages in double-spaced review layout, 20 figure placeholders). Drafted: abstract, §1–§2, §3.1–3.4, §4, §5, §6. Skeleton with fixed formulas only: §3.5, §7–§10, appendix. 25 `TODO(measure)` markers.
- `references.bib`: 26 entries checked against Crossref; caveats in `notes/unverified_references.md` (co-authors of Dellnitz 2002 to confirm on the PDF; two software entries without DOI).
- The 2015 AMC paper is M. A. Razbani, Appl. Math. Comput. 268 (2015) 628–635; it is univariate and cites the 2012 MDBM paper.
- Notation: refinement step index is r (k is the number of constraints); Bézier vertices indexed a, b.
- Added by the drafting agent, to be checked by the author: closed-form bound for the acceptance tolerance in §3.3 (m = 1: a cut cube has ‖ξ*‖₂ ≤ √n and ‖ξ*‖∞ ≤ (1+√n)/2); the order-2 stencil {−3,−1,1,3}ⁿ has orthogonal columns, so the "ill-conditioned" argument planned for §3.4 was not written and is marked `TODO(check)`.
- Address written as "Műegyetem rkp. 3" (the 2012 paper used rkp. 5) — to confirm. E-mail left as TODO.

**2026-12-08 — §7 written from measurements**
- §7.2 reordered as requested: (a) corner residual (the direct estimate from the fitted hyperplane at the corners) first, with the derivation of what it cannot see and its two failure cases (explicit curve y = g(x); disc on a symmetric mesh); (b) parent–child point; (c) parent–child model (new, default) with the 1D derivation of the factor 1/4; safeguards; (d), (e) still plans.
- §7.3 selection rules: measured statement that the rule changes the number of steps, not the mesh.
- §7.4 balancing and §7.5 mixed-size neighbour check: algorithm as implemented.
- §7.6 results: Table of evaluations and error, adaptive vs uniform, four problems.
- §4: sentence on periodic parameters (modulo wrap of the neighbour check and of the connection). Appendix example still to add.
- PDF builds, 51 pages in review layout, no undefined references.

**2026-12-08 — §8 written from the implementation**
- §8 now describes the implemented bottom-up construction (differs from the plan, which fitted every face independently and accepted by distance): sign rule on edges, multilinear roots on lowest faces of several equations, mean of facet points as fallback, cone structure, shared faces, coarse faces adopting the parts of finer neighbours, convention for exact zeros at grid nodes.
- Table of reconstructions with boundary counts and Euler numbers.
- To add: figure 12 and 13, clipping by constraints, cost comparison, side data and ordered constraints (one paragraph each in §5 / §9).
- PDF: 54 pages in review layout, no undefined references.

**2026-12-09 — figures and new text in the manuscript**
- Figures from `paper/figures/out` replace the placeholders of Fig. 2 (method on the circle), Fig. 7 (constraints: pinned points, cut reconstruction), Fig. 9 (indicators), Fig. 11 (adaptive mesh and cost–error curves), Fig. 13 (adaptive surface; branching; two equations in 3D), Fig. 14 (step prediction). New figure: side data (§5).
- New text: §5 "Ordered evaluation and side data"; §5 constraint-only: corner rule and unrefined interior; §8.5 "Cut at the constraint boundaries", cost and remaining artefacts with the neighbour-graph comparison; §9.3 prediction results and budget.
- Still placeholders: Fig. 1 (motivation: delay stability chart in 3D), 3–5 (hyperplane fit, acceptance region, orders), 6 (neighbourhoods), 8 (classic connection, Bézier), 10 (histograms), 12 (face hierarchy schematic), appendix A1–A6.
- Still plan-only text: §3.5, §7.2 (d)–(e), §9.1–9.2, §9.4, §10, appendix.
- PDF: 60 pages in the double-spaced review layout, no undefined references. All figures in the manuscript are raster PNG at present; vector output is needed for submission.
- A measured overview for the author, with the same figures and pointers into code, tests and benchmarks: `paper/results.md`.

**2026-12-09 — rewrite for engineering readers**
- Every part starts from an explanatory figure (R23): bisection, fit in one n-cube, acceptance region, neighbourhoods, neighbour schedule, indicator sketch, grading, chains, cut/move, Bézier.
- Formulas shortened: no Lagrange derivation of the closest point (pseudoinverse only), scaling to physical units as "multiply / divide by the half size", residual formula and parent-to-child transformation removed from the paper (they are in Appendix-Extra).
- Max-norm closest point: closed form only for one equation (−f̄·sgn(g)/‖g‖₁), linear program for several → one sentence in §3.2, not adopted.
- Newton iteration in the reconstruction: stated explicitly that it runs on the multilinear interpolant of stored corner values, without function evaluations, and why (continuity across faces).
- Slots S1–S5 filled (order 2, n-D constraints, periodic seam, data structures, Julia set).
- New measurements for the paper: brute-force comparison (R24), D-curve example with the error of the semi-discretization (R25).
- Not done: shortening to 30 review pages. The figures and the new parts asked for add about 18 pages; candidates to move to Appendix-Extra are listed in the report to the author.

**2026-12-09 — after the author's review**
- §7.4 rewritten as "Curved form and corrected points": accuracy checked by evaluation; why the patches alone are wavy; the completed model with second differences (new Eq. for f̃), third-order points; Fig. 14 redrawn with four panels (flat, patches on reconstructed points, patches on corrected points, one coarse triangle with distinct gradients, control points and curved edges).
- §9: break-even statement kept in the text (emphasised), Table of the comparison moved to the new Appendix C; new paragraph on thread scaling with Table C.2; two sentences on return types. Conclusions: one sentence each on the correction and on threads.
- Repository URL changed to the decided name. Front/back matter: CRediT, competing interest, data availability, generative-AI declaration.
- PDF: 52 pages in the review layout (48 before), no undefined references.

**2026-12-09 — manuscript revision after review round 1**
- Claims: "all branches", "no point with a negative constraint", "nothing is lost by switching it on", the noise claim and the sign-change wording for order 1 are removed or qualified; new §2.4 "What the method does not guarantee" with measured examples (saddle `xy − 0.05`, even multiplicity, poles, noise band).
- New in the paper: Table 1 (2012 paper / MDBM.jl v0.2.2 / this work), paragraph on related methods with 17 more references, Table 2 (test problems), default tolerance ε(n) with its derivation for any number of equations, conditioning of the indicator for m ≥ 2, tolerance per parameter, defaults against the settings of the experiments, work–precision figure for six problems, effectivity, two problems with two equations, computational setup, number types.
- Changed numbers: peak at 1e-4 3 547 evaluations (3 390), sphere at 1e-3 70 965 against ≈17 300 for the uniform refinement (ratio 0.24; the old table said 1.0), gain 2.6–3.4 and 1.4–2.1 ("two to three times" before), overhead 0.9–2.9 µs (0.83–2.2), evaluations 0.02–6 % of the full grid (0.07–6 %), ring row of the reconstruction table 572 / 572 (638 / 660), n-D constraint rows for n ≥ 4, all numbers of the delayed oscillator (Δt = τ/(r + ½)).
- Engineering example: dimensionless; the semi-discretization error is second order (−1.5e-3 / +4.6e-3 at r = 24); new conclusion: model error and tolerance are of the same size at r = 24 and should be balanced.
- Moved to the supplement: storage comparison, Julia-set study, predictive refinement, order-2 formulas and convergence figure, max-norm aside, neighbour-schedule figure, table of the n-D constraint tests, table of the safeguards, grading figure, cut/move figure, completed-model formula and Bézier figure, settings table, cost tables (former Appendix C), list of solver options.
- Length: 56 pages. The additions asked for by the referees outweigh what was moved; the 50-page target was not reached (the guide for authors has no page limit).
- Found while revising: for two equations the reconstruction returns coincident points where the curve passes through an edge of the grid (D-curves at tolerance 1e-4: 12 polylines instead of 6). Fixed in the package afterwards (results R34); §7.5 describes the repair step.
- Not done: baselines other than the full grid; a time-periodic example; convergence analysis; re-measurement of the storage, predictive and Julia-set numbers of the supplement.

**2026-12-09 — manuscript revision after review round 2 (two Gemini referees on the PDF)**
- Reports: `reviews/round2_gemini_referee1_numerics.md`, `reviews/round2_gemini_referee2_engineering.md` (both: major revision); point-by-point answer in `reviews/round2_response.md`.
- Most "defects" of both reports were artefacts of the PDF text layer (no Unicode map of the mathematical fonts: no ξ, ε, ∈, √ in the extracted text, transpose read as dagger, re-flowed tables). Fixed at the root with `\input{glyphtounicode}` and `\pdfgentounicode=1` in `main.tex` and `extra/main_extra.tex`; Table 3, Table 4, Table 2, "(δ, b)", "version 1.0.0 of the", the listings and Figs. 6, 11, B.1 were correct in the source and on the page.
- Real defects fixed: legend over the norms in Fig. 4c (legend now below the panels, `fig_acceptance` regenerated); ambiguous sentence in §6.1 ("estimates the error of the first"); header of Table 3 (rules, "uniform / adaptive"); acceptance test printed with "≤" although the code uses "<"; "monodromy matrix" for the constant-coefficient example; out-of-date sentence on the reconstruction defect in the conclusions.
- New in the text: proof of the component bound of §3.3 with the projector Π and the reflection R = 2Π − I, for any number of equations and with constraints, and the step to the p-norm (the claim of referee G1 that the bound is wrong does not hold); consistency of Gᵀξ = −f̄ for full column rank, the rank test and what happens when it fails; order-2 coefficients and Newton safeguards (§3.4); the factor ¼ of the indicator from the model problem y = ax² (§6.1); the error measure with analytic gradients is for verification only, and what a user can monitor instead (§2.5); merging cannot join branches that the mesh resolves (§7.5); kinks of −max Re λ (§8.1); "Recommended procedure" (end of §6.3); the two negative results of the adaptive refinement announced at the start of §6.
- Framing: the introduction says that the engineering example has constant coefficients, that no time-periodic example is included, and that the full grid with a contour routine is the only baseline; the abstract mentions regions.
- Moved to the supplement: the listings of Appendix A except a 15-line quick start, counts of dropped n-cubes (n = 5, 6), set-up and secondary numbers of the constraint tests, safeguard percentages, number-type timings, counts of the §2.4 examples and of the noise test, the order-2 example on the skew curve, predictive refinement, details of the curved form, secondary numbers of Appendix B.
- Length: 58 pages (56 before), supplement 29 (28); abstract 250 words; no undefined reference. The requested derivations add more than was moved.
- Not done (decisions of the author): comparison with other software; time-periodic example with an expensive function; reduction to 25–30 pages; title; cause of the excess for two equations; timings as median and spread; two-sided distances for all problems. To re-check after the merging step is committed: the "15 polylines instead of 6" remark of Appendix B.

**2026-12-15 — halving only the axes that need it**
- New §6.4 (Eqs. 14–15, Table 4, Fig. 10; results R37): which axes an n-cube is halved along, at no additional evaluation. Matching edits: abstract (249 words), Table 1, §1, §2.2, recommended procedure, conclusions, version statements (§6.4 was computed with 1.3.0, everything else with 1.0.0 and halving along all axes). New reference: Kearfott and Novoa 1990 (maximal-smear rule), checked against Crossref.
- Length: 63 pages (59 before), supplement 29; no undefined reference.
- Not done: `main_3p.pdf` is still the version of the first rewrite.

**2026-12-15 — author's handwritten comments before Section 3**
- All comments on the abstract, §1 and §2 (PDF of 2026-12-09) are worked in. Changed text is blue through `\rev{...}` in `main.tex`; for the final version redefine it as `\newcommand{\rev}[1]{#1}`. Deleted text leaves no mark.
- Fig. 1b has a double root that the mesh misses; Fig. 2a shows the 25 points of the initial grid (axes widened to the whole box).
- "Four times more" was the number of function evaluations, not the bookkeeping. Removed from the abstract; §6 (introduction), §6.4 and the conclusions now separate equal error (0.76-1.01 times the cheapest uniform level, chosen axes) from equal tolerance (about 2 times on curves, at most 3.9; up to 4.4 on the sphere), from `benchmarks/results/directional.csv`.
- MDBM.jl v0.2.2 is called the legacy code everywhere; its neighbour check after every step was an option.
- Open: comments from Section 3 on; `main_3p.pdf` is not rebuilt.

**2026-12-16 — revision after review round 3** (status per point: `reviews/round3_action_list.md`, part D)
- All results recomputed with the working copy of the package (called 1.3.1 in the text; to be repeated with the final version before submission); halving along the chosen axes is the method, along every axis the comparison.
- New: paragraph on the two closest methods (Breda et al. 2009, Min 2003), Algorithms 1-2, problems turned against the axes, Fig. 9 (distribution of the error), brute force at equal error, threads, gap study, Appendix B with four engineering examples.
- Removed from the paper, kept in the supplement: old Appendix B (D-curves), Fig. of the three indicators and of the safeguards. `main.pdf` 22 pages in the two-column layout, `main_extra.pdf` 34 pages.

**2026-12-22 — package 1.3.3, figures and the author's comments before Section 3 applied to the rest** (note: `notes/speedup_2026-12-22.md`)
- All run times measured again with version 1.3.3; the numbers of n-cubes and evaluations did not change. Changed text and numbers are red through `\red{...}` (paper and supplement); for the final version redefine it as `\newcommand{\red}[1]{#1}`.
- New numbers: overhead 0.28-0.72 µs per evaluation (1.0-3.0 with v1.3.2), 12-147 times faster than the legacy code, brute force equally fast at 0.1-23 ns per call, 5.1 times on six threads for the sphere at 85 µs.
- New in the supplement: table of the package against the legacy code (`benchmarks/legacy.jl`). New script `benchmarks/equalerror.jl` (D-curves at equal error).
- Supplement, Julia set: the predicted run time of the next step is now too high by 4-11 % (it was too low by 5-12 %).
- Not repeated: the timings on the 72-thread computer in the documentation of the package. `main_3p.pdf` is still the version of the first rewrite.
- Later the same day, supplement: Table 2 got the row "brute force" and the order of the evaluations of every family (checked by `benchmarks/orders.jl`); Table 3 got the run times of LEVEL and MDBM at equal error (`benchmarks/level_time.m`, `level_time.jl`; LEVEL itself is not in the repository). One sentence each in Section 1. `main_extra.pdf` 36 pages.
- After the author's comments, supplement: LEVEL got a row in Table 2; the statement that the language explains most of the run time was corrected with measurements (`benchmarks/level_language.jl`: LEVEL translated to Julia in `level_port.jl`, MDBM in MATLAB, MDBM.jl v0.2.2 and v1.3.3 at the same steps); new paragraph on the scope of LEVEL and its behaviour on special cases (`level_special.m`, `level_special.jl`). Section 1: the sentence on the run time of LEVEL replaced by one on its scope. LEVEL named as the available alternative in MATLAB for n = 2, m = 1, and `ContourPlot`/`ContourPlot3D` of Mathematica for m = 1, n = 2 and 3 (from the documentation, not run), in Section 1 and in the supplement (row in Table 2, paragraph).
**2026-12-22 — use from Python and MATLAB (package 1.4.0)**
- Paper: two sentences in Section 9 and half a sentence in the list of the supplement in Section 1. Supplement: new last section 17 (requirements, installation, listings for two equations in three parameters with uniform halving and with a tolerance, specifics, the reduced version in MATLAB alone, overhead). All red.
- Numbers: `benchmarks/wrappers.jl`, `.py`, `.m` and `wrappers_parallel.py`, `.m`; `results/wrappers.csv`. Measured with the working copy of 1.4.0; the other run times of the paper are still those of 1.3.3. The listings were run as printed.
- Version 1.4.0 was registered the same day; both installations described in the supplement were tested from the registry (Windows). MATLAB File Exchange: new entry 185614 (Julia-based), old entry 69414 marked as no longer maintained.
- `main.pdf` 22 pages, `main_extra.pdf` 40 pages.

**2026-12-23 — meshes of two equations without gaps, `smooth` for vector-valued axes (package 1.4.1)** (numbers: `results.md` R40)
- Paper: rule of the number of turns (Section 7.1), division at the edges (7.2), vector-valued axes in the optional correction (7.3), the paragraph on gaps for several equations rewritten (7.4), conclusions, shimmy example and its figure, versions in Section 9 and in the data availability. Supplement: new Section 12.2, vector-valued axes in the section on the completed interpolant, list of open points.
- Deleted: "one more uniform step closed 19 of 22 cases ...", "6 of 99 random problems had an open end" and "the most important open point of the method" (conclusions), "six open ends" (shimmy).
- New text is red. `main.pdf` 22 pages, `main_extra.pdf` 41 pages.

**2026-12-24 — `smooth` for unequal initial cells (package 1.4.2)**
- Supplement, Section 10: positions are lengths along the axes (before: cells of the initial grid), new numbers for unequal cells and for vectors; paper, Section 7.3: the same in one sentence; version 1.4.2 in Section 9 and in the data availability.
- Deleted: "in physical units" (gradients at the points, supplement, Section 10).
