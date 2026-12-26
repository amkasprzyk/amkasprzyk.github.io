# Is there a smooth lattice polytope which does not have the integer decomposition property? (2025)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Johannes Hofscheier and Alexander M Kasprzyk
- Published: Snapshots of Modern Mathematics from Oberwolfach, Mathematisches Forschungsinstitut Oberwolfach, 2025, SNAP-2025-008-EN.
- Links: [PDF](https://kasprzyk.work/research/pdf/snap-oda.pdf) (9 pages) · [arXiv:2512.20680](https://arxiv.org/abs/2512.20680) · [doi:10.14760/SNAP-2025-008-EN](https://doi.org/10.14760/SNAP-2025-008-EN)

**Summary.** An expository article in the series Snapshots of Modern Mathematics from Oberwolfach; it claims no new results. It introduces Oda's question, posed at Oberwolfach in 1997 and described as still wide open: does every smooth lattice polytope have the integer decomposition property? The question is not answered; it is motivated through the two-dimensional case, including a proof of Pick's Theorem.

**Background.** A lattice polytope P has the integer decomposition property if each lattice point at height m in the cone over P × {1} is a sum of m (not necessarily distinct) lattice points at height one. P ⊂ ℝ^d is smooth if, for every vertex v, cone(P − v) can be identified with cone(e_1,…,e_d) via a change of basis of ℤ^d.

**Main points.**
- Recalls Ehrhart's theorem (Theorem 1) that the number of lattice points in mP is a polynomial in m of degree dim(P), and proves Pick's Theorem (Theorem 2): vol(P) = |P° ∩ ℤ^2| + |∂P ∩ ℤ^2|/2 − 1 for a lattice polygon P.
- Shows that unimodular simplices, and hence lattice polytopes covered by them, have the integer decomposition property (Examples 2 and 3); this includes all lattice polygons, which can be covered by empty triangles. In higher dimensions it is typically very hard to determine whether such a covering exists.
- Example 4: the Reeve tetrahedra R_r = conv((0,0,0), (1,0,0), (0,1,0), (1,1,r)), r ≥ 1, have exactly four lattice points and volume r/6. For r > 1 they admit no unimodular covering and fail the integer decomposition property: (1,1,1,2), at height two in the cone, is not a sum of two lattice points at height one.
- Question 2 (Oda's Oberwolfach Question): the article reports no general consensus on the likely answer. Towards a positive answer, it notes that smoothness ensures each corner of P is covered by a dilation of a unimodular simplex, and mentions the speculation that these corner covers extend to a unimodular covering.
- Reports substantial efforts to find a counterexample, citing Bruns (2013), and says the question has led to results by a variety of authors, citing Beck–Haase–Higashitani–Hofscheier–Jochemko–Katthän–Michałek (2019), Gubeladze (2012), Haase–Hofmann (2017) and Haase–Paffenholz–Piechnik–Santos (2021).

**Methods.** Pick's Theorem is proved by induction on the number of lattice points. The base case is an empty triangle (its only lattice points are its vertices), whose vertices are shown to form an affine basis of ℤ^2; the inductive step cuts the polygon into two or three subpolygons.

**Keywords.** lattice polytope, smooth polytope, integer decomposition property, Oda's question, Pick's theorem, Ehrhart polynomial, unimodular covering, Reeve tetrahedron
