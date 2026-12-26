# Ehrhart polynomial roots of reflexive polytopes (2019)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gábor Hegedüs, Akihiro Higashitani and Alexander M Kasprzyk
- Published: Electronic Journal of Combinatorics, 26 (2019), no. 1, P1.38.
- Links: [PDF](https://kasprzyk.work/research/pdf/CL_polytopes.pdf) (18 pages) · [arXiv:1503.05739](https://arxiv.org/abs/1503.05739) · [doi:10.37236/7780](https://doi.org/10.37236/7780) · MathSciNet MR3934369

**Summary.** For a d-dimensional reflexive polytope P, characterises when all roots z ∈ ℂ of the Ehrhart polynomial L_P satisfy Re(z) = −1/2 (Golyshev's canonical line hypothesis) for d ≤ 7, proves the half-strip condition −d/2 ≤ Re(z) ≤ d/2 − 1 for d ≤ 5, and gives a 10-dimensional reflexive polytope violating it, improving on an example of Ohsugi–Shibata in dimension 34.

**Background.** P is called a CL-polytope if all roots of L_P satisfy Re(z) = −1/2, and real if all roots are real. The half-strip condition is denoted (HS). Volumes are not normalised.

**Main results.**
- Lemma 1.2: a lattice polytope is reflexive, up to lattice translation, if and only if the roots of L_P sum to −d/2.
- Propositions 2.1, 2.2: a reflexive P is a CL-polytope if and only if vol(P) ≤ 4 (equivalently |P ∩ ℤ^2| ≤ 9) when d = 2, and vol(P) ≤ 8 (equivalently |P ∩ ℤ^3| ≤ 27) when d = 3. It is real if and only if the reverse inequalities hold, and then its roots lie strictly between −1 and 0.
- Corollaries 3.6, 4.2 (d = 4, 5): a reflexive P is a CL-polytope if and only if either vol(P) = 16 and |P ∩ ℤ^4| = 81, respectively vol(P) = 32 and |P ∩ ℤ^5| = 243, or three explicit inequalities in vol(P) and |P ∩ ℤ^d| hold. Reversing the first inequality characterises the real polytopes (Theorems 3.7, 4.3).
- Theorems 5.3, 5.4, 5.6, 5.7 (d = 6, 7): CL-polytopes and real reflexive polytopes are characterised by conditions on (δ_1, δ_2, δ_3) involving an explicit cubic and its discriminant. A CL-polytope has δ_1 ≤ 722, δ_2 ≤ 10543, δ_3 ≤ 23548 if d = 6, and δ_1 ≤ 2179, δ_2 ≤ 60657, δ_3 ≤ 259723 if d = 7.
- Corollary 1.6: a CL-polytope of dimension d ≤ 7 has |P ∩ ℤ^d| ≤ 3^d. The authors conjecture this for all d; equality holds for the cube {−1, 1}^d.
- Theorem 6.1: for reflexive P, every real root α of L_P satisfies −⌊d/2⌋ < α < ⌊d/2⌋ − 1, and if d ≤ 5 every root satisfies −⌊d/2⌋ < Re(α) < ⌊d/2⌋ − 1. Hence (HS) holds when d ≤ 5, and for arbitrary d when P is real (Theorem 1.7).
- Sections 6.2–6.3: a method for deciding whether a palindromic δ-vector with δ_1 = 1 arises from a lattice polytope (necessarily a terminal reflexive simplex) yields a 10-dimensional reflexive simplex with δ-vector (1,1,1,1,9,28,9,1,1,1,1), corresponding to a quotient of ℙ(1^6,2^3,3^2) by a group of order 3, whose Ehrhart polynomial has a root with Re(z) < −5 and a root with Re(z) > 4.

**Methods.** By Macdonald's Reciprocity Theorem the roots of L_P for reflexive P are symmetric about Re(z) = −1/2. Substituting z = −1/2 + βi gives a quadratic (d = 4, 5) or cubic (d = 6, 7) in β^2, and the conditions come from the signs of its coefficients and its discriminant.

**Context.** Golyshev's conjecture for smooth Fano polytopes with d ≤ 5 was proved in "Roots of Ehrhart polynomials of smooth Fano polytopes". Section 6.2 uses "Bounds on fake weighted projective space" and "Classifying terminal weighted projective space".

**Keywords.** reflexive polytope, Ehrhart polynomial roots, canonical line hypothesis, half-strip condition, fake weighted projective space
