# Gorenstein formats, canonical and Calabi-Yau threefolds (2022)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gavin Brown, Alexander M Kasprzyk and Lei Zhu
- Published: Experimental Mathematics, 31 (2022), no. 1, 146-164.
- Links: [PDF](https://kasprzyk.work/research/pdf/Formats.pdf) (24 pages) · [arXiv:1409.4644](https://arxiv.org/abs/1409.4644) · [doi:10.1080/10586458.2019.1592036](https://doi.org/10.1080/10586458.2019.1592036) · MathSciNet MR4399115

**Summary.** Gives an algorithm enumerating polarised orbifolds whose equations follow a prescribed Gorenstein format, using orbifold Riemann–Roch and knapsack-type searches, and applies it to threefolds. The headline results are lists of canonical threefolds that are not complete intersections: 18 deformation families in codimension 3 in weighted Grassmannian Gr(2,5) format, 57 in codimension 4 in Gr(2,5) ∩ H format and 21 in codimension 5 in orthogonal Grassmannian OGr(5,10) format (of which five are verified to exist and the rest are plausible candidates), each within a bound on the sum of the ambient weights. The same search gives candidate Calabi–Yau threefolds and recovers known lists of Fano threefolds.

**Background.** A Gorenstein format of codimension c is a Gorenstein affine "key variety" V ⊂ ℂ^n of codimension c with a diagonal ℂ^* action and a graded minimal free resolution; varieties in the format are projectivised regular pullbacks of V. A candidate is essentially a set of ambient weights and a basket of quotient singularities compatible with a Hilbert series, and may or may not be realised by a variety. Canonical threefolds have ℚ-factorial canonical singularities and ample canonical class.

**Main results.**
- Theorem 1.1: there are 18 deformation families of canonical threefolds whose general member embeds pluricanonically in codimension three, X ⊂ ℙ(a_0,…,a_6), with equations in weighted Grassmannian Gr(2,5) format and Σ a_i ≤ 70 (Table 3); Corti–Reid had found one. The authors consider it possible that this list is complete in codimension 3, apart from complete intersections and their degenerations.
- Theorem 1.2(a): there are 57 families of canonical threefolds in codimension four with 6 equations in format Gr(2,5) ∩ H (Gr(2,5) format with a residual hypersurface) and Σ a_i ≤ 45. The list is certainly not complete: the paper exhibits a quasismooth canonical threefold X ⊂ ℙ(4,5,6,6,7,7,8,9) beyond the search range.
- Theorem 1.2(b): there are 21 families in codimension five in OGr(5,10) format with Σ a_i ≤ 147 (Table 4), possibly the complete list. Only the first five entries of Table 4 are verified to exist; the paper says the others should be treated only as plausible candidates.
- Theorem 3.11 computes the orbifold Riemann–Roch contribution P_orb of a terminal quotient singularity 1/r(−1,a,−a) on a canonically polarised threefold. By Corollary 3.12 its coefficients vanish in degrees 0, 1, 2 and are strictly negative in every degree ≥ 3, which bounds the number of singularities of X in terms of p_g and P_2.
- Table 1 counts candidates, after removing obvious failures, for 3-dimensional orbifolds with K_X = kA, k = −1, 0, 1, and isolated canonical quotient singularities. For Calabi–Yau threefolds (k = 0) these number 401 and 22 for complete intersections in codimensions 2 and 3, 187 in Gr(2,5) format, 14 in Gr(2,5) ∩ H format and 23 in OGr(5,10) format; the authors say this is certainly not all of them. For Fano threefolds (k = −1) it recovers the known 95 hypersurfaces, 85 codimension 2 complete intersections and 69 codimension 3 Gr(2,5) cases.
- Examples: a non-ℚ-factorial Calabi–Yau threefold X ⊂ ℙ(1,1,2,5,8,13,19) with a single node, which unprojects to a quasismooth Calabi–Yau threefold Y ⊂ ℙ(1,1,2,5,8,13,19,37) in codimension 4; and threefolds of general type with K_X = 2A, 3A and 4A.

**Methods.** For a fixed key variety the algorithm runs over gradings in increasing adjunction number; for each it lists the finitely many ambient weights, writes down the Hilbert series, and solves for the baskets whose orbifold Riemann–Roch contributions (Buckley–Reid–Zhou) complete the initial term to that series, as integer points of a polyhedron. Baskets are an output, not an input. The search has no stopping condition. Candidates are accepted or rejected case by case, using Bertini's theorem or computer algebra checks of quasismoothness.

**Data and code.** Magma code that makes such searches for a prescribed format is available from the Graded Ring Database, http://www.grdb.co.uk/, where further results are listed. Tables 3 and 4 list each family with its basket, K_X^3, χ and K_X c_2.

**Context.** Extends the lists of canonical threefold complete intersections of Iano-Fletcher, proved complete by Chen–Chen–Chen, to non-complete intersections, using the weighted Grassmannians of Corti–Reid. For hypersurfaces it points to the algorithm implemented in "Four-dimensional projective orbifold hypersurfaces" (2016).

**Keywords.** Gorenstein format, canonical threefold, Calabi–Yau threefold, weighted Grassmannian, orthogonal Grassmannian, orbifold Riemann–Roch, Hilbert series, basket of singularities
