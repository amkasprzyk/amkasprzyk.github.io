# Laurent inversion (2019)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Alexander M Kasprzyk and Thomas Prince
- Published: Pure and Applied Mathematics Quarterly, 15 (2019), no. 4, 1135-1179.
- Links: [PDF](https://kasprzyk.work/research/pdf/inversion.pdf) (31 pages) · [arXiv:1707.05842](https://arxiv.org/abs/1707.05842) · [doi:10.4310/PAMQ.2019.v15.n4.a5](https://doi.org/10.4310/PAMQ.2019.v15.n4.a5) · MathSciNet MR4085668

**Summary.** Describes Laurent inversion, a method for constructing a Fano manifold X from a Laurent polynomial f that corresponds to X under mirror symmetry, by inverting the Givental/Hori–Vafa construction of Laurent polynomial mirrors to Fano toric complete intersections. Its input is a scaffolding of the Newton polytope P of f; the paper proves that a scaffolding with smooth shape determines an embedding of X_P, the toric variety defined by the spanning fan of P, into an ambient toric variety. Applications are a four-dimensional Fano manifold presented as new and models of del Pezzo surfaces with 1/3(1,1) singularities.

**Background.** A scaffolding of a Fano polytope P ⊂ N_ℚ, where N = N̄ ⊕ N_U with dual splitting M = M̄ ⊕ M_U, is a set S of pairs (D, χ), called struts, with D a nef divisor on a fixed projective toric variety Z (the shape), given by a fan in M̄ whose rays span M̄, and χ ∈ N_U, such that P is the convex hull of the translates P_D + χ of the polyhedra of sections of the divisors D.

**Main results.**
- Lemma 3.2: the Przyjalkowski method, recalled in Section 2, assigns a Laurent polynomial mirror f to a Fano complete intersection X defined by convex line bundles on a toric orbifold Y; f then comes with a scaffolding of Newt(f) whose shape is a product of projective spaces.
- Algorithm 5.1 turns a scaffolding S of P into a weight matrix M which, with a stability condition ω (by default the sum of the first |S| columns of M), defines a toric variety Y_ω. Theorem 5.5, proved in the appendix for this choice: if the shape Z is smooth, S determines an embedding of toric varieties X_P → Y_ω.
- Section 8: if the shape is a product of projective spaces, X_P is the common zero locus of sections of linear systems on Y and a flat degeneration of the zero locus X of a general section, often a smoothing of X_P; this was found independently by Doran–Harder.
- Proposition 9.1: for a reflexive polytope P, a distinguished scaffolding with a single strut gives the anticanonical embedding of X_P in ℙ^{ρ−1}, where ρ is the number of integral points of P*. Proposition 9.4, stated here and to be proved in forthcoming work: for a scaffolding of a Fano polygon P whose shape is ℙ^2 blown up in two points, X_P deforms inside Y to a variety defined by the 4 × 4 Pfaffians of an explicit 5 × 5 skew-symmetric matrix if and only if each strut admits certain mutations.
- Section 7: Examples 7.1 and 7.2 give four-dimensional Fano manifolds X_1 and X_2, hypersurfaces in Fano toric orbifolds, whose regularised quantum periods are not among the known ones. X_1, obtained from a rigid maximally mutable Laurent polynomial, is not new: it is the blow-up of ℙ^4 in a plane conic, as Casagrande pointed out to the authors. For X_2 the authors know of no classical construction, and derive one from its toric model by wall-crossing, which they describe as in a sense classical but not very natural. A search of the Kreuzer–Skarke four-dimensional reflexive polytopes for scaffoldings with shape ℙ^1 giving an embedded smoothing of X_P, under an extra simplifying condition, yields 450 examples with 170 regularised quantum periods: 152 of known Fano manifolds, the two above, 3 beyond the reach of current mirror theorems, and 13 previously unknown ones, to be discussed elsewhere.
- Section 10 obtains models used in the Corti–Heuberger classification: the del Pezzo surfaces X_{2,5/3} and X_{3,1}, with 2 and 3 singular points of type 1/3(1,1), as hypersurfaces in toric varieties, and X_{5,5/3} as a degeneracy locus given by 4 × 4 Pfaffians in a rank 5 toric variety.
- Proposition 12.2: an amenable collection of Doran–Harder determines and is determined by a tower of projective space bundles Z, and their toric degeneration of X to X_P equals the embedding of Theorem 5.5 for a scaffolding with shape Z. Section 11 defines Fano nef partitions, which scaffoldings generalise.

**Methods.** The proof of Theorem 5.5 constructs a polytope Q_S whose normal fan defines Y, and shows that this fan pulls back to the spanning fan of P. Regularised quantum periods are computed as classical periods of the Laurent polynomials.

**Context.** The paper addresses how to construct X from f; which Laurent polynomials f arise is the subject of "Maximally mutable Laurent polynomials". X_1 and X_2 were not found in "Four-dimensional Fano toric complete intersections", which considered only ambient Fano toric manifolds.

**Keywords.** Laurent inversion, scaffolding, mirror symmetry, Fano manifold, toric complete intersection, toric degeneration, nef partition, orbifold del Pezzo surface
