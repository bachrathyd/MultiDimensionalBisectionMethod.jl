# Progress — article

Plan: [plan.md](plan.md) §3. Updated: 2026-12-09.

## Status (updated 2026-12-09)

Manuscript: `manuscript/main.tex`, 48 pages in the double-spaced review layout (23 pages in the single-column journal layout), no undefined reference. Supplement: `manuscript/extra/main_extra.tex`, 19 pages. Map of sections, figures and results: [results.md](results.md) R26.

| Item | State | Note |
|---|---|---|
| Rewrite for engineering readers (figures first, shorter formulas) | done | all sections |
| §1 Introduction | written | brute-force contour as the common practice; "no comparable tool for several equations" is stated as the author's knowledge |
| §2 Basic idea and problem statement | written | new: bisection → squares → n-cubes |
| §3 Selection and interpolation, orders 0, 1, 2 | written | Lagrange derivation removed; pseudoinverse and scaling in plain form; max-norm remark |
| §4 Neighbour check | written | |
| §5 Constraints in any dimension | written | Table 1 from R15 |
| §6 Adaptive refinement (main result) | written | indicator sketch, grading figure |
| §7 Reconstruction | written | cut / move, curved form with corrected points (§7.4 rewritten from R27), periodic seam |
| §8 Regions and side data | written | moved behind the adaptive section; refinement by side data |
| §9 Implementation and cost | written | data structures, break-even statement (table moved to Appendix C), thread scaling, return types, Julia-set dimension |
| §10 Conclusions | written | |
| Appendix A (listings), B (D-curves example), C (cost tables: full grid, threads) | written | listings were run as printed |
| Figures | 16, all computed by scripts in `figures/src` | 11 vector PDF; `fig_method_circle`, `fig_orders`, `fig_indicators`, `fig_bezier`, `fig_sidedata` are PNG |
| References | 14 cited of 27 in the `.bib` | DOIs of the others unverified, see `notes/unverified_references.md` |
| Journal requirements (checked in the guide for authors, 2026-12-09) | no page or word limit; abstract ≤ 250 words (244 now); 1–7 keywords (6); highlights file (3–5 bullets of ≤ 85 characters) **not written**; CRediT, competing-interest, data-availability and generative-AI declarations added to `main.tex`; figures also as separate files at submission | AI declaration wording to be checked by the author |
| Review round 1 (two agent referees, `reviews/round1_*.md`) | code-level findings fixed (results R31); **manuscript revision in progress** | wording of the guarantees, indicator as heuristic, conditioning, defaults against the settings of the tests, Table 2 and 3, Appendix A and B (Δt = τ/(r + ½)), related work, setup paragraph, notation, units, length |
| Open | page count now 52 (author: the length may stay); title; e-mail address; package version; D1 status of the journal; highlights | author's decisions |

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
