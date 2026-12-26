# Quasi-period collapse for duals to Fano polygons: an explanation arising from algebraic geometry (preprint, 2018)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Alexander M Kasprzyk and Ben Wormleighton
- Status: Preprint; first posted to the arXiv in 2018
- Links: [PDF](https://kasprzyk.work/research/pdf/qperiod_collapse.pdf) (8 pages) · [arXiv:1810.12472](https://arxiv.org/abs/1810.12472)

**Summary.** Explains quasi-period collapse for the rational polygons P* dual to Fano polygons P, using mutation of polygons and ℚ-Gorenstein (qG-) deformations of orbifold del Pezzo surfaces. The main theorem expresses the quasi-period and the denominator of P* as least common multiples of local indices of the singularities making up the singularity content of P.

**Background.** The quasi-period π_P of a rational polytope P is the minimum period of its Ehrhart quasi-polynomial L_P; the denominator r_P is the smallest positive integer with r_P·P a lattice polytope; quasi-period collapse means π_P ≠ r_P. For a Fano polygon P with toric surface X_P, T denotes the collection of T-singularities on X_P, B the basket of R-singularities, and ℓ_σ the local index of a singularity σ. An invisible basket IB ⊂ B is a maximal union of cancelling tuples (tuples whose orbifold correction terms in the Hilbert series sum to zero), and RB = B \ IB is the reduced basket.

**Main results.**
- Sections 2.1–2.4 recall, from "Minkowski polynomials and mutations" and "Mirror symmetry and the classification of orbifold del Pezzo surfaces", that a mutation Q of a lattice polytope P with the origin in its strict interior induces a piecewise-GL_d(ℤ) map taking P* to Q*, so L_{P*} = L_{Q*}, and that Fano polygons related by mutations give a qG-deformation between X_P and X_Q, which preserves the anti-canonical Hilbert series (the Ehrhart series of P*) but not in general the Gorenstein index (equal to r_{P*}).
- Theorem 3.4: for a Fano polygon P, π_{P*} = lcm{ℓ_σ | σ ∈ RB} and r_{P*} = lcm({π_{P*}} ∪ {ℓ_σ | σ ∈ IB ∪ T}) (convention: lcm ∅ = 1). P* exhibits quasi-period collapse if and only if some τ ∈ IB ∪ T has local index not dividing lcm{ℓ_σ | σ ∈ RB}. The choice of IB is irrelevant (Remark 3.5).
- Corollary 3.6: r_{P*}/π_{P*} equals lcm{ℓ_σ | σ ∈ IB ∪ T} divided by gcd{lcm{ℓ_σ | σ ∈ RB}, lcm{ℓ_σ | σ ∈ IB ∪ T}}.
- Examples 2.5, 3.7: the triangle Q = conv{(1,0), (0,1), (−1,−4)}, a mutation of conv{(1,0), (0,1), (−1,−1)}, has singularity content (3, ∅) and r_{Q*} = 2π_{Q*}.
- Example 3.8: for a Markov triple (a, b, c), satisfying a^2 + b^2 + c^2 = 3abc, the Fano triangle P with X_P = ℙ(a^2, b^2, c^2) has π_{P*} = 1 and r_{P*} = abc, so r_{P*} can be arbitrarily large.
- Remark 3.9: the Fano triangle conv{(3,2), (−1,2), (−1,−2)} has r_{P*} = 2 and π_{P*} = 1 but does not arise from Example 3.8.

**Methods.** The Hilbert series of an orbifold del Pezzo surface with basket B is, by a formula recalled from "Singularity content", an initial term plus orbifold correction terms Q_σ, σ ∈ B, each contributing a quasi-polynomial of quasi-period ℓ_σ. The terms from IB cancel, giving π_{P*}; r_{P*} is the Gorenstein index lcm{ℓ_σ | σ ∈ B ∪ T}. Reduced and invisible baskets come from Wormleighton's study of these Hilbert series.

**Context.** Haase–McAllister describe quasi-period collapse through GL_d(ℤ)-scissor congruence and ask for a systematic technique implementing it. The graph of mutations of ℙ^2 in Example 3.8 is from "Mutations of fake weighted projective planes" and Hacking–Prokhorov.

**Keywords.** quasi-period collapse, Ehrhart quasi-polynomial, Fano polygon, mutation, singularity content, qG-deformation, orbifold del Pezzo surface, Markov triple
