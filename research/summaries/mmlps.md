# Maximally mutable Laurent polynomials (2021)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Alexander M Kasprzyk, Giuseppe Pitton and Ketil Tveiten
- Published: Proceedings of the Royal Society Series A, 477: 20210584 (2021).
- Links: [PDF](https://kasprzyk.work/research/pdf/mmlps.pdf) (22 pages) · [arXiv:2107.14253](https://arxiv.org/abs/2107.14253) · [doi:10.1098/rspa.2021.0584](https://doi.org/10.1098/rspa.2021.0584) · MathSciNet MR4340449
- Supplement: [appendix](https://kasprzyk.work/research/pdf/mmlps_appendix.pdf) (PDF, 322 pages)

**Summary.** Introduces maximally mutable Laurent polynomials (MMLPs), which the authors believe correspond under mirror symmetry to Fano varieties; the rigid ones are expected to correspond to Fano varieties with terminal locally toric singularities. Proves that mutation classes of rigid MMLPs in two variables correspond one-to-one with the 10 deformation families of smooth del Pezzo surfaces and, with computer assistance, that those with three-dimensional reflexive Newton polytope correspond one-to-one with the 98 deformation families of three-dimensional Fano manifolds with very ample anticanonical bundle.

**Background.** The classical period π_f of a Laurent polynomial f is the generating function of the constant terms of its powers; f is a mirror partner for a Fano manifold X if π_f equals the regularised quantum period of X. A mutation replaces each monomial x^v of f by x^v a^{w(v)}, for w a primitive dual vector and a factor a ∈ ℂ[w^⊥ ∩ N], when the result is a Laurent polynomial; it preserves π_f. Laurent polynomials and mutation factors are taken with non-negative integer coefficients and coefficient 1 at each vertex of the Newton polytope; the mutation graph of f records its iterated mutations, labelled by Newton polytopes, and mutation graphs are partially ordered by label-preserving injection. Such an f is maximally mutable if its Newton polytope is Fano, its constant term is zero and its mutation graph is maximal; it is then rigid if every g with zero constant term, the same Newton polytope and the same mutation graph equals f.

**Main results.**
- Two variables (Propositions 3.7 and 3.9, Corollary 3.10): the paper proves that the MMLPs with a given Fano Newton polygon P are exactly the specialisations of one general Laurent polynomial, whose free parameters are in bijection with any choice of residual points of P; every vertex of an MMLP's mutation graph is n-valent, where (n, B) is the singularity content of P.
- Theorem 3.12: mutation-equivalence classes of rigid MMLPs in two variables correspond one-to-one with qG-deformation families of smooth del Pezzo surfaces; each of the 10 mutation-equivalence classes of Fano polygons with singularity content (n, ∅), from "Minimality and mutation-equivalence of polygons", supports exactly one. The authors conjecture that the classical period of the general MMLP is a complete invariant for mutation of Fano polygons.
- Theorem 4.1 (computer-assisted): mutation-equivalence classes of rigid MMLPs with three-dimensional reflexive Newton polytope correspond one-to-one to the 98 deformation families of three-dimensional Fano manifolds with very ample anticanonical bundle; all 105 deformation families of three-dimensional Fano manifolds have rigid MMLP mirrors. Systematic searches for non-rigid mirrors on reflexive polytopes found none.
- For non-reflexive Newton polytopes in three variables there exist rigid MMLPs not mirror to a Fano manifold. Example 4.2 is a rigid MMLP mirror to X_{3,3} ⊂ ℙ(1^5,2), which has a 1/2(1,1,1) singularity; in Example 4.3 a rigid MMLP gives, by Laurent inversion, a Fano threefold of codimension 10 in ℙ(1^12,2^2) with 2 such singularities.
- Conjecture 5.1: rigid MMLPs in n variables, up to mutation, are in one-to-one correspondence with pairs (X, D), up to qG-deformation, where X is a Fano n-fold of class TG with terminal locally toric qG-rigid singularities and D ∈ |−K_X| is a general elephant. Every known mirror to a Fano manifold in dimension four or more is a rigid MMLP.
- Section 5 explains why mirror symmetry in dimension four and higher necessarily involves singular varieties: a simplicial terminal Fano polytope P supports a unique normalised Laurent polynomial, which is a rigid MMLP, and X_P is a ℚ-factorial terminal Fano variety that is rigid under deformation (de Fernex–Hacon).
- On three-dimensional reflexive polytopes the binomial ansatz gives mirror partners for 92 of the 105 Fano manifolds, but also more than 2000 Laurent polynomials mirror to none; the Minkowski ansatz of "Mirror symmetry and Fano manifolds" produces 67 classical periods that are not quantum periods of three-dimensional Fano manifolds, and is not closed under mutation.

**Methods.** The two-variable proofs determine coefficients by descending induction on the height of lattice points, using divisibility conditions imposed by mutability. The rigid MMLPs on each of the 4319 three-dimensional reflexive polytopes were computed in Magma by an algorithm to be described elsewhere; mirrors for the seven remaining Fano manifolds were verified to be rigid.

**Data and code.** A separate 322-page appendix of 100 tables lists the rigid MMLPs supported on three-dimensional reflexive polytopes, with the degree, Minkowski ID, period sequence and number of rigid MMLP mirrors of each of the 98 Fano manifolds, and the Fano manifolds mirror to rigid MMLPs on each polytope.

**Context.** The two-variable results complete part of the program of "Mirror symmetry and the classification of orbifold del Pezzo surfaces".

**Keywords.** mirror symmetry, Fano variety, mutation, maximally mutable Laurent polynomial, rigid, classical period, regularised quantum period, singularity content, reflexive polytope
