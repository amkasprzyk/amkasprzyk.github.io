# Mirror symmetry and Fano manifolds (2013)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Alessio Corti, Sergey Galkin, Vasily Golyshev and Alexander M Kasprzyk
- Published: In "Proceedings of the 6th European Congress of Mathematics", European Mathematical Society, 2013, pp. 285-300.
- Links: [PDF](https://kasprzyk.work/research/pdf/proc_ems.pdf) (16 pages) · [arXiv:1212.1722](https://arxiv.org/abs/1212.1722) · [doi:10.4171/120](https://doi.org/10.4171/120) · MathSciNet MR3469127

**Summary.** An expository sketch of mirror symmetry for Fano manifolds that also announces computational results, without proofs, and outlines a programme to classify Fano 4-folds. According to the reported computations, each of the 98 deformation families of 3-dimensional Fano manifolds with very ample anticanonical bundle is mirror-dual to a Minkowski polynomial in 3 variables.

**Background.** The classical period π_f(t) of a Laurent polynomial f is a torus integral equal to Σ_m c_m t^m, with c_m the constant term of f^m. The quantum period G_X(t) = 1 + Σ_{m≥2} p_m t^m of a Fano manifold X has as coefficients the genus-zero one-point descendant Gromov–Witten invariants p_m = ∫_{[X_{0,1,m}]^{vir}} ψ^{m−2} ev^*(pt) of anticanonical degree m; the regularised quantum period is Ĝ_X(t) = 1 + Σ_{m≥2} m! p_m t^m, and f is mirror-dual to X if π_f = Ĝ_X. A local system V on ℙ^1∖S is extremal (a notion of Golyshev) if it is irreducible, nontrivial and its ramification rf V = Σ_{s∈S} dim(V_x/V_x^{T_s}) equals 2 rk V.

**Main points.**
- Theorems 3.2 and 4.3: π_f and G_X satisfy ordinary differential equations with polynomial coefficients (proofs outlined from known results). Theorem 4.7 extends Givental's formula for G_X of a toric Fano manifold (recalled as Theorem 4.6), using the quantum Lefschetz theorem (Kim, Lee, Coates–Givental), to smooth complete intersections of nef line bundles L_i in a Fano toric manifold F with −(K_F + Σ L_i) ample.
- Minkowski ansatz (§6): a recipe that uses lattice Minkowski decompositions of the faces of a reflexive polytope P of dimension ≤ 3 to write down Laurent polynomials with Newton polytope P, the Minkowski polynomials (MPs), which are "experimentally and conjecturally" of low ramification.
- In 2 variables: the 16 reflexive polygons each support exactly one MP, giving 8 distinct classical period sequences, the regularised quantum period sequences of the del Pezzo surfaces of degree ≥ 3; all but two (the mirrors of 𝔽_1 and dP_7) are extremal.
- In 3 variables (attributed to http://www.fanosearch.net): the 4,319 reflexive 3-topes (Kreuzer–Skarke) have 344 distinct facets, with 79 lattice Minkowski irreducible pieces, the admissible ones being A_n-triangles for 1 ≤ n ≤ 8; MPs give only 165 classical period sequences, all extremal.
- Fano 3-folds: exactly 98 of the 165 Minkowski Picard–Fuchs operators Σ_k t^k P_k(t d/dt) are of manifold type (all roots of P_0 are integers); the authors state that they verified, by direct computation of invariants on both sides, that these mirror the 98 deformation families of 3-dimensional Fano manifolds with −K_X very ample and, by direct computer calculation, that the solutions of the regularised quantum differential equation of a 3-dimensional Fano manifold form an extremal local system.
- Hope 7.1 (attributed to Galkin, Golyshev, Iritani and van Straten, with numerical evidence claimed): for a 3-dimensional Fano manifold X, the small J-function divided by its degree-zero component tends to Γ̂(T_X) as t → +∞.
- Programme (§8): starting from the over 473 million reflexive polytopes in 4 dimensions (Kreuzer–Skarke), classify MPs and more general low-ramification Laurent polynomials in 4 variables, their period sequences and Picard–Fuchs operators, to obtain candidate families of Fano 4-folds.

**Methods.** Picard–Fuchs operators are guessed by linear algebra from the first terms of the period sequence. Ramification is then computed by elementary Fuchsian theory.

**Keywords.** mirror symmetry, Fano manifold, classical period, regularised quantum period, extremal local system, Minkowski polynomial, Fano 4-folds
