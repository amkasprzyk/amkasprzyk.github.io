# Four-dimensional Fano toric complete intersections (2015)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Alexander M Kasprzyk and Thomas Prince
- Published: Proceedings of the Royal Society Series A, 471:20140704 (2015).
- Links: [PDF](https://kasprzyk.work/research/pdf/toric_ci.pdf) (77 pages) · [arXiv:1409.5030](https://arxiv.org/abs/1409.5030) · [doi:10.1098/rspa.2014.0704](https://doi.org/10.1098/rspa.2014.0704) · MathSciNet MR3303391

**Summary.** Uses computer algebra to find all four-dimensional Fano manifolds X that are smooth complete intersections in a toric Fano manifold Y defined by a regular section of a sum of c ≤ 4 nef line bundles L_1,…,L_c such that −K_Y − Λ is ample, where Λ = Σ_i c_1(L_i). The search gives at least 738 non-isomorphic Fano manifolds, of which 717 have Fano index 1 and at least 527 are new. For each, the authors compute the quantum period, the regularized quantum differential equation and a mirror Laurent polynomial.

**Background.** The quantum period G_X(t) = 1 + Σ_{d≥1} c_d t^d of a Fano manifold X is a generating function for certain genus-zero Gromov–Witten invariants c_d of X; the regularized quantum period Ĝ_X(t) = 1 + Σ_{d≥1} d! c_d t^d satisfies the regularized quantum differential equation L_X Ĝ_X ≡ 0. X is mirror-dual to a Laurent polynomial f if Ĝ_X coincides with the classical period π_f of f. A local system V on ℙ^1 minus a finite set S has ramification defect rf(V) − 2 rk(V), where rf(V) = Σ_{s∈S} dim(V_x/V_x^{T_s}) and T_s is the monodromy around s; it is called extremal if the defect is zero.

**Main results.**
- Search (§2): for each toric Fano manifold Y of dimension 4 + c the authors find all nef Λ ∈ H^2(Y;ℤ) with −K_Y − Λ ample and all decompositions of Λ as a sum of c nef line bundles. This gives 117173 distinct triples (X; Y; L_1,…,L_c), with 17934 distinct ambient toric varieties Y. The search will probably not find all 4-dimensional Fano toric complete intersections, since −K_X can be ample when −K_Y − Λ is not (Remark 2.2).
- Count (§§2–3): the triples fall into 738 "buckets" according to the first 20 terms of Ĝ_X, and the paper proves that manifolds in the same bucket have the same quantum period, by exhibiting chains of mutations between their mirror Laurent polynomials. Hence there are at least 738 non-isomorphic Fano manifolds; the authors believe there are precisely 738, since no distinct Fano manifolds with the same quantum period are known. Eliminating the quantum periods found in "Quantum periods for certain four-dimensional Fano manifolds" shows that at least 527 are new.
- Mirrors (§5): for each triple a Laurent polynomial f mirror-dual to X is constructed by a slight generalization of a technique of Przyjalkowski, based on the mirror theorems of Givental and Hori–Vafa. The paper quotes from Prince's PhD thesis (in preparation) that different choices in the construction give Laurent polynomials related by a mutation (Theorem 5.1).
- Quantum differential operators (§3): for each of the 738 quantum periods the regularized quantum differential operator L_X is computed from f; the authors state that the result is, with high confidence, the Picard–Fuchs operator of f, although this is not proven.
- Fourth-order operators (Remark 3.3): 26 operators have order N = 4; they coincide with or are equivalent to the fourth-order Calabi–Yau differential operators with AESZ IDs 1, 3, 4, 5, 6, 15–23, 34, 369, 370 and 424 in the Calabi–Yau Operators Database, together with one new such operator (period sequence ID 469).
- Ramification (§4, Table 1): for 575 of the 738 operators the ramification defect is computed: it is 0 in 92 cases, 1 in 290, 2 in 167 and 3 in 26; for the remaining 163 the computation is prohibitively expensive. The authors regard this as some support for Golyshev's conjecture that the Picard–Fuchs operator of a Laurent polynomial mirror-dual to a Fano manifold should be extremal or of low ramification.
- Geography (§7): the degree (−K_X)^4 varies from 5 to 800, the order N of L_X lies in {4, 6, 8, 10, 12}, and the Euler number ranges from −112 (ℙ^1 × V^3_4) (V^3_4 a quartic hypersurface in ℙ^4) to 825 (a quintic hypersurface in ℙ^5).

**Methods.** The search relies on the classification of toric Fano manifolds up to dimension 8. Lairez's generalized Griffiths–Dwork algorithm, applied to f, gives an operator that annihilates π_f with very high probability; its recurrence yields 2000 Taylor coefficients, from which linear algebra finds the annihilating operator of lexicographically minimal order and degree. Ramification is computed as in "Quantum periods for certain four-dimensional Fano manifolds".

**Data and code.** Appendix A: Table 2 lists the 738 regularized quantum period sequences in lexicographic order, with a description only where a Fano manifold with that period sequence was previously known; ten terms of the Taylor expansion distinguish them. Tables 3–7 (717, 16, 3, 1 and 1 entries, for Fano index r = 1,…,5) give for each X a representative construction as a toric complete intersection, with degree, Euler number and first two terms of the Hilbert series. Machine-readable results and full source code in Magma are in the ancillary files accompanying the paper on the arXiv, under a Creative Commons CC0 license.

**Context.** Motivated by the program of "Mirror symmetry and Fano manifolds" (2013) to classify Fano manifolds in higher dimensions using mirror symmetry. The paper recalls from "Quantum periods for 3-dimensional Fano manifolds" (2016) that 8 of the 10 del Pezzo surfaces and at least 78 of the 105 smooth 3-dimensional Fano manifolds are complete intersections in toric Fano manifolds, and notes that the 35 four-dimensional Fano manifolds of higher Fano index are classified.

**Keywords.** Fano manifolds, toric complete intersections, 4-folds, quantum period, regularized quantum differential equation, mirror symmetry, Laurent polynomial mirrors, mutations, Picard–Fuchs equations, ramification defect
