# On the Fine interior of three-dimensional canonical Fano polytopes (2022)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Victor Batyrev, Alexander M Kasprzyk and Karin Schaller
- Published: In "Interactions with Lattice Polytopes", Springer, 2022, pp. 11-47.
- Links: [PDF](https://kasprzyk.work/research/pdf/Fine_Interior.pdf) (27 pages) · [arXiv:1911.12048](https://arxiv.org/abs/1911.12048) · [doi:10.1007/978-3-030-98327-7_2](https://doi.org/10.1007/978-3-030-98327-7_2) · MathSciNet MR4461063

**Summary.** Computes the Fine interior Δ^{FI} of each of the 674,688 canonical Fano 3-topes and relates it to the minimal model S_Δ of a non-degenerate surface Z_Δ ⊂ (ℂ^×)^3 with Newton polytope Δ. The dimension of Δ^{FI} takes only the values 0, 1 and 3: 665,599 polytopes have Δ^{FI} = {0} (S_Δ a K3 surface), 9,020 + 20 have one-dimensional Fine interior (S_Δ elliptic of Kodaira dimension 1), and 49 have three-dimensional Fine interior (S_Δ of general type).

**Background.** The Fine interior of Δ is the rational polytope obtained by moving every supporting half-space of Δ inwards by lattice distance one; by results recalled from Reid, Ishii and Batyrev, Z_Δ has non-negative Kodaira dimension exactly when Δ^{FI} is non-empty. A canonical Fano 3-tope is almost reflexive if the convex hull [Δ^*] of the lattice points of its dual is reflexive. The canonical hull Δ^{can} ⊇ Δ is cut out by those supporting half-spaces of Δ whose shifted versions touch Δ^{FI}.

**Main results.**
- The paper proves that an almost reflexive canonical Fano d-tope has Δ^{FI} = {0} (Proposition 2.2), and, for d ∈ {3, 4}, that Δ is reflexive if and only if |Δ ∩ M| = |(2Δ)° ∩ M| (Proposition 2.5), and that if 0 is interior to [Δ^*] then Δ is almost reflexive and [Δ^*]^* is the smallest reflexive polytope containing Δ (Proposition 2.6, Corollary 2.7).
- For canonical Fano 3-topes, six conditions are equivalent, among them Δ^{FI} = {0}, 0 being interior to [Δ^*], Δ lying in a reflexive 3-tope, [2Δ°] having exactly one interior lattice point, and Z_Δ being birational to a K3 surface (Proposition 3.1, using a result of Skarke). Exactly 665,599 polytopes satisfy them, including all 4,319 reflexive ones; for exactly 211,941 of these [2Δ°] is reflexive, and iterating Δ ↦ [2Δ°] reaches the reflexive hull in at most five steps (Remarks 2.8, 2.9).
- Asymmetric one-dimensional Fine interior: exactly 9,020 polytopes, characterised by 0 lying in the relative interior of a facet Θ of [Δ^*], or by [2Δ°] having exactly 2 interior lattice points, or by [2Δ°] having exactly 2 interior lattice points. Then Δ^{FI} = conv(0, λv_Δ) with λ ∈ {1/2, 2/3}, where v_Δ is the interior point of a reflexive facet of Δ of one of three types; v_Δ defines a birational elliptic fibration and S_Δ is simply connected. The facet types occur 3,038, 4,663 and 1,319 times (Table 1).
- Symmetric one-dimensional Fine interior: exactly 20 polytopes, characterised by [Δ^*] being a two-dimensional reflexive polytope. Always Δ = Δ^{can} and Δ^{FI} = conv(−λv_Δ, λv_Δ), with λ = 1/2 exactly when |π_1(S_Δ)| = 2 and λ = 2/3 exactly when |π_1(S_Δ)| = 3; the facet types occur 7, 9 and 4 times (Table 1).
- Three-dimensional Fine interior: exactly 49 polytopes, characterised by 0 being a vertex of [Δ^*]. Three give S_Δ with fundamental group of order 2 and K^2 = 2, all with Δ = Δ^{can}; the other 46 give simply connected S_Δ with K^2 = 1, and exactly 26 of them have Δ = Δ^{can}.
- Hollow 3-topes (Appendix B): of the 12 maximal exceptional hollow 3-topes found by Averkov et al., exactly 9 have non-empty Fine interior and none of these contains a proper lattice 3-subpolytope with non-empty Fine interior; so exactly 9 hollow 3-topes have non-empty Fine interior. Its dimension is 0 (five cases), 1 (three) or 3 (one), with |π_1(S_Δ)| equal to 2, 3 and 5 respectively (Table B.1).

**Methods.** Δ^{FI} is computed from the half-spaces given by the Hilbert bases of the cones of the normal fan of Δ (Remark 1.10), using the Graded Ring Database's list of canonical Fano 3-topes and MAGMA; all statements are checked by computer.

**Data and code.** Polytopes carry their Graded Ring Database IDs (http://www.grdb.co.uk/forms/toricf3c). Appendix A tabulates vertices, Fine interior and support for all 20 symmetric cases, for all 49 three-dimensional cases (with canonical hull and |π_1(S_Δ)|) and for 9 asymmetric cases (with the weights of a weighted projective space from Corti–Golyshev); pictures are in Schaller's thesis (2018).

**Context.** Uses the classification in "Canonical toric Fano threefolds" (2010). Motivated partly by Corti–Golyshev's 9 canonical Fano 3-simplices whose surfaces Z_Δ are birational to elliptic surfaces of Kodaira dimension 1.

**Keywords.** fine interior, canonical fano polytope, almost reflexive polytope, reflexive hull, canonical hull, kodaira dimension, elliptic surface, surfaces of general type, hollow polytope
