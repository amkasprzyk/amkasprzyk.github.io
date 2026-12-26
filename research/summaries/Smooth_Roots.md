# Roots of Ehrhart polynomials of smooth Fano polytopes (2011)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gábor Hegedüs and Alexander M Kasprzyk
- Published: Discrete and Computational Geometry, 46 (2011), no. 3, 488-499.
- Links: [PDF](https://kasprzyk.work/research/pdf/Smooth_Roots.pdf) (10 pages) · [arXiv:1004.3817](https://arxiv.org/abs/1004.3817) · [doi:10.1007/s00454-010-9275-y](https://doi.org/10.1007/s00454-010-9275-y) · MathSciNet MR2826966

**Summary.** Proves a conjecture of V. Golyshev: for every smooth polytope P of dimension d ≤ 5, each root z ∈ ℂ of the Ehrhart polynomial L_P has real part −1/2. The proof is elementary, does not use the known classifications, and gives the roots explicitly in each dimension. Examples show that the result cannot be extended to dimension six.

**Background.** A d-dimensional convex lattice polytope P is called smooth if the vertices of any facet form a ℤ-basis of ℤ^d; such polytopes are simplicial and reflexive, and correspond bijectively to non-singular toric Fano varieties. Here f_0 = |∂P ∩ ℤ^d| (the number of vertices when P is smooth) and b_2 = |∂(2P) ∩ ℤ^d|.

**Main results.**
- Theorem 1.5 (Golyshev's "canonical line hypothesis"; proved in Propositions 2.5, 3.4 and 3.7): if P is a smooth polytope of dimension d ≤ 5 and z ∈ ℂ is a root of L_P, then Re(z) = −1/2.
- Lemma 2.2 and Corollary 2.3: a d-dimensional smooth polytope with f-vector (f_{−1}, f_0, …, f_d) has L_P(m) equal to the sum over i = −1, …, d−1 of f_i·binom(m, i+1). For d = 2, …, 5 the paper gives L_P explicitly in terms of f_0 and, when d = 4 or 5, of b_2; for example L_P(m) = 1 + (1/6)(f_0 + 10)m + (1/2)(f_0 − 2)m^2 + (1/3)(f_0 − 2)m^3 if d = 3.
- Theorem 1.6 (Corollaries 2.6 and 3.8), for a root z = −1/2 + βi: β^2 = −1/4 + 2/f_0 if d = 2; β = 0 or β^2 = −1/4 + 6/(f_0 − 2) if d = 3; if d = 4, and if d = 5 apart from the root with β = 0, β^2 is given by a closed formula in f_0 and b_2 involving a square root.
- Example 1.7: exactly four smooth polytopes of dimension six (IDs 1895, 1930, 4853 and 5817 in the Graded Ring Database) have roots z of the Ehrhart polynomial with Re(z) ≠ −1/2; in each case z is not real. The second polytope in this list has roots with Re(z) > 0 and with Re(z) < −1, so the more general "canonical strip hypothesis" does not hold in dimension six.

**Methods.** A reflexive polytope satisfies L_P(m) = L_{∂P}(m) + L_P(m − 1); for smooth P this expresses L_P through the f-vector, and the f-vectors of low-dimensional smooth polytopes calculated in "The boundary volume of a lattice polytope" then give L_P in terms of f_0 and b_2. Substituting z = α + βi and separating real and imaginary parts reduces the theorem to sign conditions on discriminants and coefficients. These follow from Casagrande's bound on the number of vertices and from inequalities between f_0 and b_2, two recalled from that paper and two proved here (Lemmas 3.2 and 3.6). Section 4 gives an alternative proof in dimension four using a criterion of Bey–Henk–Wills (2007) for four-dimensional reflexive polytopes.

**Data and code.** Tables 1 and 2 list the possible pairs (f_0, b_2) for the 124 four-dimensional and the 866 five-dimensional smooth polytopes; the values of b_2 can be calculated from Øbro's classification.

**Context.** The conjecture is from Golyshev's "On the canonical strip" (2009).

**Keywords.** smooth Fano polytope, Ehrhart polynomial roots, Golyshev's conjecture, canonical line hypothesis, canonical strip hypothesis, f-vector, reflexive polytope
