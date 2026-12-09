# Unverified references

Checked on 2026-12-08. No entry of `paper/manuscript/references.bib` carries `note = {UNVERIFIED}`.

All entries with a DOI were compared with their Crossref record (authors, title, year, venue, volume, issue, pages). Points where the record was incomplete or a different source was used:

| Key | Remark |
|---|---|
| `Bachrathy2012` | Crossref has the first page (81) only; the range 81–86 is from the paper itself. |
| `Dellnitz2002` | Crossref and OpenAlex list M. Dellnitz as the only author. The co-authors O. Schütze and S. Sertl are from the Semantic Scholar record of the same DOI; the publisher page (OUP) refused automated access. Check the author list on the PDF. |
| `SandersBenetIRF` | Software without DOI. Authors from `LICENSE.md` of the repository, version 0.7.2 from `Project.toml`, release date 2026-06-24 from the GitHub releases. If the authors prefer a different citation form, replace it. |
| `Veltz2020` | No Crossref record; taken from the `CITATION.bib` of the BifurcationKit.jl repository (HAL hal-02902346). |
| `Doedel1991` | Used as the journal reference for AUTO; the AUTO manuals themselves are technical reports without DOI and were not added. |
| `Dankowicz2013` | Crossref print date 2013-10-05; publisher location Philadelphia from Crossref. |
| `Moore2009`, `Sommese2005` | Publisher address omitted (not in the Crossref record). |
| `Allgower1990`, `Hsu1987` | Titles as in Crossref, without the subtitles printed on the covers. |

Mentioned in the plan (§1.6) without a bibliographic entry, hence not in the `.bib`: IBEX as software (represented by `Chabert2009`), octree variants of marching cubes, Henderson's Multifario as software (represented by `Henderson2002`).

## Update 2026-12-09 (manuscript revision after review round 1)

All 31 entries of `references.bib` are cited in the paper. Four entries were added and compared with their Crossref records on 2026-12-09 (authors, title, year, venue, volume, pages, DOI):

| Key | Reference |
|---|---|
| `Dorfler1996` | W. Dörfler, A convergent adaptive algorithm for Poisson's equation, SIAM J. Numer. Anal. 33 (1996) |
| `Babuska1978` | I. Babuška, W. C. Rheinboldt, Error estimates for adaptive finite element computations, SIAM J. Numer. Anal. 15 (1978) |
| `Nielson1991` | G. M. Nielson, B. Hamann, The asymptotic decider: resolving the ambiguity in marching cubes, Proc. Visualization '91 |
| `Bloomenthal1988` | J. Bloomenthal, Polygonization of implicit surfaces, Comput. Aided Geom. Des. 5 (1988) |

Named by the referees, not verified and therefore **not cited**:

| Work (as named by the referee) | Where it would be used |
|---|---|
| Plantinga and Vegter (2004), isotopic approximation of implicit curves and surfaces | related methods, subdivision with topological guarantees |
| Snyder (1992), interval analysis for computer graphics | same |
| Lopes, Oliveira and de Figueiredo (about 2002), robust adaptive polygonal approximation of implicit curves | same |
| Ho et al. (2005), cubical marching squares | adaptive crack-free isosurface extraction |
| Boissonnat, Kachanovich and Wintraecken, tracing isomanifolds in R^d | black-box manifolds in higher dimension |
| McMullen (1998), Hausdorff dimension and conformal dynamics III (Amer. J. Math.) | primary source for the dimension 1.2683 of the Julia set of z² − 1; the supplement quotes the value "as quoted in" the 2012 paper |
| A citable version (DOI) of MDBM.jl v0.2.2 and of the MATLAB implementation | Table 1, Section 9 |
| Sources for marching squares and for box counting | asked for by Referee 2, m40 |
