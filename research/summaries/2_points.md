# Three-dimensional lattice polytopes with two interior lattice points (preprint, 2016)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gabriele Balletti and Alexander M Kasprzyk
- Status: Preprint; first posted to the arXiv in 2016
- Links: [PDF](https://kasprzyk.work/research/pdf/2_points.pdf) (16 pages) · [arXiv:1612.08918](https://arxiv.org/abs/1612.08918)

**Summary.** Classifies the three-dimensional lattice polytopes with exactly two interior lattice points (2-point polytopes): up to unimodular equivalence there are exactly 22,673,449. This verifies, for d = 3 and k = 2 only, the conjecture that the Zaks–Perles–Wilkes simplex maximises the volume of a k-point d-dimensional lattice polytope, and supports two new conjectural inequalities on the Ehrhart δ-vector in dimension three.

**Background.** Conjecture 1.5 states that for d ≥ 3 and k ≥ 1 a d-polytope with k interior lattice points has normalised volume at most (k + 1)(s_d − 1)^2, where s_d is the Sylvester sequence 2, 3, 7, …, with equality only for the Zaks–Perles–Wilkes simplex S^d_k, except when d = 3, k = 1.

**Main results.**
- Classification (Theorem 1.1): exactly 22,673,449 2-point lattice 3-polytopes, of which 471 are simplices and 162,479 are simplicial. The simplex S^3_2 = conv{(0,0,0), (2,0,0), (0,3,0), (0,0,18)} uniquely maximises the normalised volume (108), the normalised boundary volume (102) and the number of lattice points (55). The maximum numbers of vertices, edges and facets are 18, 30 and 18 (attained by 2, 2 and 31 polytopes; Table 2). With an interior point at the origin, the largest dual volume, 243/2, is attained by conv{(−1,−1,−1), (0,−1,−1), (−1,0,−1), (7,7,8)}.
- Conjecture 1.5 holds for d = 3, k = 2 (Corollary 5.2).
- There are five 2-point lattice triangles, with eight weights (Lemma 2.1), and 471 2-point tetrahedra, with 548 weights listed in Table 5 (Theorem 3.4).
- A minimal three-dimensional polytope (non-hollow, but hollow once any vertex is removed) is a minimal 1-point polytope or a non-hollow tetrahedron with collinear interior points (Proposition 4.2); there are five minimal 2-point tetrahedra (Table 1).
- For a polytope with between 1 and K interior lattice points, only finitely many lattice points can be added as vertices keeping at most K interior points (Proposition 5.1).
- The most common normalised volume is 52 (845,345 polytopes) and the most common number of vertices is 10 (6,137,658 polytopes) (Tables 3, 4). The pairs (δ_1, δ_2) of 1- and 2-point polytopes fill a much smaller region than the one bounded by the known inequalities δ_3 ≤ δ_1 ≤ δ_2 and the conjectured bound Vol(P) ≤ 36(δ_3 + 1), bounded by the δ-vectors (1, 35, 35, 1) of S^3_1 and (1, 51, 54, 2) of S^3_2 (Figure 5).
- Conjecture 6.1: every non-hollow lattice 3-polytope satisfies δ_1 ≤ 16δ_3 + 19 and δ_2 ≤ 19δ_3 + 16, with equality in the first exactly for S^3_{δ_3}, whose δ-vector is (1, 16k + 19, 19k + 16, k). It implies Conjecture 1.5 in dimension three.

**Methods.** Generalises the inductive algorithm used for 1-point polytopes: starting from the minimal 1-point polytopes and minimal 2-point tetrahedra, polytopes are grown by adding vertices determined by the weights of 1- and 2-point simplices (Algorithm 1). The algorithm, implemented in Magma, independently re-checks the 1-point classification and agrees with Blanco–Santos's classification where they overlap.

**Data and code.** Source code and output can be downloaded from the Graded Ring Database (http://www.grdb.co.uk/).

**Context.** Extends the 1-point classification in "Canonical toric Fano threefolds" (2010); Wei–Ding had classified 2-point polygons. Recalls that Conjecture 1.5 is known for 1-point simplices of dimension d ≥ 4 (Averkov–Krümpelmann–Nill) and for reflexive polytopes ("On the maximum dual volume of a canonical Fano polytope").

**Keywords.** lattice polytope, two interior lattice points, classification, ehrhart δ-vector, volume bound, zaks–perles–wilkes simplex, minimal polytope, weights
