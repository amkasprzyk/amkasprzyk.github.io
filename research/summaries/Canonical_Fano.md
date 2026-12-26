# Canonical toric Fano threefolds (2010)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Alexander M Kasprzyk
- Published: Canadian Journal of Mathematics, 62 (2010), no. 6, 1293-1309.
- Links: [PDF](https://kasprzyk.work/research/pdf/Canonical_Fano.pdf) (21 pages) · [arXiv:0806.2604](https://arxiv.org/abs/0806.2604) · [doi:10.4153/CJM-2010-070-3](https://doi.org/10.4153/CJM-2010-070-3) · MathSciNet MR2760660
- Supporting data: [Zenodo](https://zenodo.org/record/5866330)

**Summary.** Gives an inductive method for classifying toric Fano varieties with at worst canonical singularities, and carries it out in dimension three: up to isomorphism there are exactly 674,688 toric Fano threefolds with at worst canonical singularities. Equivalently, up to GL(3,ℤ)-equivalence there are 674,688 three-dimensional convex lattice polytopes whose only interior lattice point is the origin.

**Background.** A canonical (resp. terminal) Fano polytope P is called minimal if, for every vertex v, the convex hull of the lattice points of P other than v is no longer a canonical (resp. terminal) Fano polytope of the same dimension. Every Fano polytope can be obtained from a minimal one by successively adding vertices.

**Main results.**
- Structure of minimal polytopes (Proposition 2.2): a minimal canonical (resp. terminal) Fano n-tope is either a simplex, or has the form conv(S ∪ P') with S a minimal Fano k-simplex and P' a minimal Fano (n−k+r)-tope, where 0 ≤ r < k < n and r is the number of vertices that S and P' share. Consequently a minimal Fano polytope P has at most 2·dim P vertices, and is centrally symmetric if it has exactly 2·dim P (Corollaries 2.3 and 2.4, results of Steinitz).
- There are 26 minimal canonical Fano polytopes in dimension three up to GL(3,ℤ): 16 tetrahedra (Theorem 3.5, Table 2) and 10 non-simplices with five or six vertices (Lemmas 3.8–3.13, Table 4). The minimal tetrahedra have one of 14 weights, from (1,1,1,1) to (3,4,5,7) (Proposition 3.3).
- The paper recalls from Borisov–Borisov (1992) that there are 225 Fano tetrahedra in total, which the author has verified using the bounds of "Bounds on fake weighted projective space"; these tetrahedra have 104 distinct weights, listed in Table 3.
- Degree bound (Theorem 3.6): a toric Fano threefold X with at worst canonical singularities has (−K_X)^3 ≤ 72, and if (−K_X)^3 = 72 then X is ℙ(1,1,1,3) or ℙ(1,1,4,6). This is the toric analogue of Prokhorov's theorem for Gorenstein Fano threefolds with canonical singularities.
- Classification (Theorem 4.2): up to isomorphism there are exactly 674,688 toric Fano threefolds with at worst canonical singularities, of which 12,190 are ℚ-factorial. The classification contains three earlier classifications, which the paper recalls: 18 of the varieties are smooth (Batyrev; Watanabe–Watanabe), 634 have at worst terminal singularities ("Toric Fano threefolds with terminal singularities"), and 4,319 are Gorenstein (Kreuzer–Skarke). Among the ℚ-factorial ones the Picard rank satisfies ρ ≤ 7, with equality in exactly two cases (one terminal, one canonical).

**Methods.** Two steps: classify the minimal polytopes, then "grow" them by repeatedly adding a lattice point as a new vertex, keeping the result when it is again a canonical Fano polytope and discarding duplicates up to GL(3,ℤ). Only finitely many points can be added: a new vertex v, together with some vertices of P, spans a Fano simplex of dimension d ≤ n containing the origin in its relative interior, and there are finitely many Fano simplices, so candidates for v are read off from the possible weights. The minimal non-simplices are found from Proposition 2.2 by a case analysis. The computer classification (Algorithm 4.1), written in C, took a month on a parallel computing system; it contains several previously known classifications as subcases and can be checked independently with PALP.

**Data and code.** The classification is available in searchable form from the Graded Ring Database, http://www.grdb.co.uk/. The code is available from the author on request. Table 1 collects the known numbers of toric Fano n-folds: smooth 5, 18, 124, 866, 7,622, 72,256, 749,892 for n = 2,…,8; terminal 5 (n = 2) and 634 (n = 3, of which 100 Gorenstein and 233 ℚ-factorial); canonical 16 (n = 2) and 674,688 (n = 3); Gorenstein canonical 473,800,776 for n = 4.

**Context.** Extends the method of the author's "Toric Fano threefolds with terminal singularities" (2006), which follows an approach outlined in unpublished work of A. Borisov and L. Borisov. The work forms part of the author's PhD thesis.

**Keywords.** toric Fano threefold, canonical singularities, Fano polytope, lattice polytope with one interior lattice point, minimal Fano polytope, Fano simplex, weights, classification, Graded Ring Database
