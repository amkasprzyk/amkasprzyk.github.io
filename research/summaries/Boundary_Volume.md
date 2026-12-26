# The boundary volume of a lattice polytope (2012)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gábor Hegedüs and Alexander M Kasprzyk
- Published: Bulletin of the Australian Mathematical Society, 85 (2012), 84-104.
- Links: [PDF](https://kasprzyk.work/research/pdf/Boundary_Volume.pdf) (21 pages) · [arXiv:1002.2815](https://arxiv.org/abs/1002.2815) · [doi:10.1017/S0004972711002577](https://doi.org/10.1017/S0004972711002577) · MathSciNet MR2862314

**Summary.** For a d-dimensional convex lattice polytope P, derives a formula for the boundary volume vol(∂P) in terms of the number of boundary lattice points on the first ⌊d/2⌋ dilations of P. Applications: a necessary and sufficient condition for a Fano polytope to be reflexive, formulae for the f-vector of a smooth polytope in dimensions 3, 4 and 5, and results on order polytopes and the Birkhoff polytope.

**Background.** vol(∂P) is the sum of the volumes of the facets of P, each normalised with respect to the sublattice in its affine hull. Write L_P(m) = |mP ∩ ℤ^d| and L_{∂P}(m) = |∂(mP) ∩ ℤ^d|. P is Fano if the origin is its only interior lattice point, and smooth if the vertices of any facet form a ℤ-basis of ℤ^d.

**Main results.**
- Theorem 1.2: (d − 1)!·vol(∂P) is an explicit alternating sum, with binomial coefficients, of the numbers L_{∂P}(m) for 0 ≤ m ≤ ⌊d/2⌋, with the convention L_{∂P}(0) := 1. This generalises the three-dimensional identity vol(∂P) = |∂P ∩ ℤ^3| − 2. Table 1 lists the formula for 4 ≤ d ≤ 10, e.g. 3!·vol(∂P) = L_{∂P}(2) − 2L_{∂P}(1) if d = 4.
- Corollary 3.3 (from Hibi's Lower Bound Theorem): if P has an interior lattice point then d!·vol(P) ≥ (d − 1)|P ∩ ℤ^d| − d^2 + 3, and this is sharp in each dimension.
- Theorem 3.4 lists equivalent conditions for a d-dimensional Fano polytope P: P is reflexive; L_P(m) = L_{∂P}(m) + L_P(m − 1) for all m > 0; d·vol(P) = vol(∂P); the δ-vector is palindromic. The paper proves a further one (Theorem 3.7): an explicit linear relation between the numbers L_P(m) and L_{∂P}(m), 0 ≤ m ≤ ⌈d/2⌉ (again with L_{∂P}(0) := 1), listed in Table 2 for 3 ≤ d ≤ 8.
- For reflexive P, vol(P) is an explicit combination of L_P(m), 0 ≤ m ≤ ⌊d/2⌋ (Corollary 3.6); if d is odd, the values L_P(m), 0 ≤ m ≤ ⌈d/2⌉, satisfy an explicit linear relation (Theorem 3.8), which for d = 3 reads L_P(2) − 5L_P(1) + 10 = 0.
- Corollary 3.9 gives sharp bounds for reflexive polytopes: 6·L_P(1) ≤ L_P(2) + 15 if d = 4; L_P(1) ≤ (1/7)L_P(2) + 3 and L_P(2) ≤ (1/4)L_P(3) + 7 if d = 5.
- Theorem 4.2: the f-vector of a smooth polytope, with f_0 = L_{∂P}(1), is (f_0, 3f_0 − 6, 2f_0 − 4) if d = 3 and (f_0, L_{∂P}(2) − f_0, 2L_{∂P}(2) − 4f_0, L_{∂P}(2) − 2f_0) if d = 4; if d = 5 each entry is an explicit linear expression in f_0 and L_{∂P}(2). Applying to these f-vectors inequalities of Batyrev and of Bremner–Klee (recalled as Theorem 4.3) gives Corollary 4.4: 5f_0 − 10 ≤ L_{∂P}(2) ≤ 5f_0 if d = 4, and 42f_0 − 105 ≤ 7L_{∂P}(2) ≤ 52f_0 − 90 if d = 5.
- Order polytopes: if Q is a graded poset of rank r with d elements and e(Q) linear extensions, then vol(∂O(Q)) = (r + 2)e(Q)/(d − 1)! (Proposition 5.9) and (r + 2)O(Q) is a translate of a reflexive polytope (Lemma 5.10).
- Birkhoff polytope B(d) of d × d doubly stochastic matrices: dB(d) is a translate of a reflexive polytope (Lemma 6.3). Hence vol(B(d)) is an explicit combination of the numbers H_d(md) of d × d magic squares with linear sums md, 0 ≤ m ≤ ⌊(d − 1)^2/2⌋ (Corollary 6.5), and for d even the numbers H_d(dm) satisfy a linear relation (Theorem 6.6).

**Methods.** By Ehrhart's theorem the coefficient of m^{d−1} in L_P is (1/2)vol(∂P); Ehrhart–Macdonald reciprocity gives a Vandermonde linear system for alternate coefficients of L_P in terms of the values L_{∂P}(m), solved by Cramer's rule and by an explicit inverse. The applications use Hibi's Lower Bound and Palindromic Theorems, the Dehn–Sommerville equations, and Stanley's results on order polytopes.

**Data and code.** Tables 4 and 5 list, by ID in the Graded Ring Database, the smooth polytopes of dimensions 4 and 5 attaining the bounds of Corollaries 3.9 and 4.4, found from Øbro's classification. The upper bound of Corollary 4.4 in dimension five is not sharp.

**Context.** Theorem 2.5 combines the volume formulae of Macdonald (even d) and Kołodziejczyk (odd d) in a single form similar to Theorem 1.2.

**Keywords.** boundary volume, reflexive polytope, smooth Fano polytope, f-vector, order polytope, Birkhoff polytope
