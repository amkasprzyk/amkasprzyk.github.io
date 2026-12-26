# Normal forms of convex lattice polytopes (preprint, 2013)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Roland Grinis and Alexander M Kasprzyk
- Status: Preprint; first posted to the arXiv in 2013
- Links: [PDF](https://kasprzyk.work/research/pdf/normal_form.pdf) (26 pages) · [arXiv:1301.6641](https://arxiv.org/abs/1301.6641)

**Summary.** Describes algorithms, based on a labelled face graph, for deciding whether two convex polytopes in a lattice are isomorphic under GL_n(ℤ) or equivalent under affine lattice automorphisms, and for computing automorphism groups. Also documents the normal form of Kreuzer and Skarke's PALP software (isomorphic polytopes are exactly those with equal normal forms), gives an alternative algorithm for polytopes with many symmetries, and defines a normal form for Laurent polynomials.

**Background.** For a lattice polytope P of maximum dimension, the vertex–facet pairing matrix PM records the lattice height of each vertex above each facet; it is invariant under GL_n(ℤ) and lattice translation. PM^max is the lexicographically maximal matrix obtained from PM by permuting rows and columns.

**Main results.**
- Isomorphism test (§2), for rational polytopes of any codimension: the face graph of P is labelled by the dimension and a lattice index |F : Λ| of each face (Definition 2.5). Every lattice isomorphism from P to P′ factors as φ∘χ, with φ a fixed isomorphism of labelled graphs and χ an automorphism of the labelled graph of P, and each χ is tested by linear algebra.
- Equivalence and automorphisms (§2.4–2.5): P and P′ are equivalent if and only if their vertex averages b_P, b_{P′} differ by a lattice point and P − b_P is isomorphic to P′ − b_{P′}. Aut(P) is constructed from automorphisms of the labelled graph, and the affine automorphism group by embedding P at height one in Λ × ℤ.
- Table 1 counts the 473,800,776 four-dimensional reflexive polytopes by |Aut(P)|: 467705246 have trivial group, and exactly one, the reflexive realisation of the 24-cell, has |Aut(P)| = 1152, with Aut(P) isomorphic to the Weyl group W(F_4) (Example 2.12).
- Normal form (Definition 3.2), for a lattice polytope P of maximum dimension with vertex matrix V: NF(P) = min{H(σ∘σ_max V) | σ ∈ Aut(PM^max)}, where H denotes Hermite normal form and σ_max a permutation realising PM^max. Sections 3.2–3.4 treat non-zero codimension, an affine normal form (equal exactly for equivalent polytopes) and PALP's additional reordering of the columns of PM^max.
- Symm (§4, Appendix B) computes PM^max inductively on rows: it takes the largest row up to the permitted column permutations, restricts to the permutations fixing that row, and recurses on the matrix with the row deleted, skipping isomorphic cases. PALP's algorithm (Appendix A) does not take the symmetries into account.
- Timings (Table 2), on polytopes sampled from Øbro's classification of smooth Fano polytopes (the entire classification in small dimensions), for both P and P*: in dimension 8 (#P = 281629) PALP's algorithm took 611795.13 seconds in total and Symm 152902.73; in dimension 4 (#P = 248), 6.28 and 4.48. In Example 4.1 (dimension six, |Aut(PM)| = 10,080) PALP took 512.88 seconds and Symm 5.83; in Example 4.2 (dimension six, |Aut(PM)| = 16), 0.55 and 4.30. The authors stress that smooth Fano polytopes are atypical in having many symmetries, so favour Symm; they suggest the proxy r := |Aut(PM)|/n_v, PALP often performing better when r < 1.
- Laurent polynomials (§5, Definition 5.3): NF(f) is obtained by transforming f so that its Newton polytope P (of maximum dimension) becomes NF(P), then minimising the coefficient vector over Aut(NF(P)). Lattice points need not be enumerated: in Example 5.5, |P ∩ Λ| = 285241 but ten points suffice.

**Methods.** The paper proceeds by definitions, remarks, worked examples and pseudo-code: it contains no theorems, formal proofs or complexity analysis (the stated "if and only if" properties are asserted, not proved). Graph isomorphism can be handled by tools such as McKay's Nauty. The §2 algorithms were implemented in Magma in 2008 (released in V2.16), and the authors reimplemented PALP normal form in Magma V2.18.

**Data and code.** Appendix A follows the PALP source file Polynf.c (PALP 1.1); Appendix B gives pseudo-code for Symm. The Magma code is in package/Geometry/ToricGeom/polyhedron/; a Sage port by Samuel Gonshaw, assisted by Tom Coates and the second author, is at http://trac.sagemath.org/sage_trac/ticket/13525.

**Context.** Kreuzer and Skarke used this normal form in constructing their classifications of three- and four-dimensional reflexive polytopes; the work forms part of the PALP++ project.

**Keywords.** lattice polytope, isomorphism testing, normal form, PALP, vertex–facet pairing matrix, automorphism group, face graph, Laurent polynomial
