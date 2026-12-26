# On the maximum dual volume of a canonical Fano polytope (2022)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gabriele Balletti, Alexander M Kasprzyk and Benjamin Nill
- Published: Forum of Mathematics, Sigma, 10 (2022), e109.
- Links: [PDF](https://kasprzyk.work/research/pdf/dualvolume.pdf) (17 pages) · [arXiv:1611.02455](https://arxiv.org/abs/1611.02455) · [doi:10.1017/fms.2022.93](https://doi.org/10.1017/fms.2022.93) · MathSciNet MR4522695
- Supporting data: [Zenodo](https://zenodo.org/record/6913383)

**Summary.** Proves a sharp upper bound on the volume of the dual P* of a d-dimensional canonical Fano polytope P (a lattice polytope with exactly one interior lattice point) for d ≥ 4: vol(P*) ≤ 2(s_d − 1)^2/d!, where s_i is the Sylvester sequence, with equality for a single reflexive simplex. Sharp bounds follow for the volume of a reflexive polytope and for the anti-canonical degree of a Fano toric variety with at worst canonical singularities.

**Background.** The Sylvester sequence is s_1 = 2, s_{i+1} = s_1⋯s_i + 1, and R_{(d)} = S_{(d)} − (e_1 + ⋯ + e_d), where S_{(d)} = conv{0, 2(s_d − 1)e_d, s_{d−1}e_{d−1}, …, s_1e_1}, is a reflexive simplex. A d-dimensional canonical Fano polytope P ⊂ N_ℝ is minimal if, for each vertex v, conv(P ∩ N \ {v}) is not a d-dimensional canonical Fano polytope. Here vol denotes the relative lattice volume.

**Main results.**
- Theorem 1.1: a d-dimensional canonical Fano polytope P with d ≥ 4 satisfies vol(P*) ≤ 2(s_d − 1)^2/d!, with equality if and only if P = R_{(d)}*.
- Corollary 1.2: a d-dimensional reflexive polytope P with d ≥ 4 satisfies vol(P) ≤ 2(s_d − 1)^2/d!, with equality if and only if P = R_{(d)}. The same bound is conjectured for all canonical Fano polytopes with d ≥ 4 and remains open in general.
- Corollary 1.3: a d-dimensional Fano toric variety X with at worst canonical singularities, d ≥ 4, satisfies (−K_X)^d ≤ 2(s_d − 1)^2, with equality if and only if X is isomorphic to ℙ(1, 1, 2(s_d − 1)/s_{d−1}, …, 2(s_d − 1)/s_1).
- The case d = 3 is recalled from "Canonical toric Fano threefolds": vol(P*) ≤ 12, with equality for the duals of two distinct simplices, corresponding to ℙ(1,1,1,3) and ℙ(1,1,4,6).

**Methods.** Since P ⊊ Q implies vol(Q*) < vol(P*), it suffices to treat minimal polytopes; simplices are covered by Averkov–Krümpelmann–Nill. A minimal polytope P that is not a simplex is conv(S_1 ∪ ⋯ ∪ S_t) for minimal canonical Fano simplices S_i, with 2 ≤ t ≤ d (Corollary 2.3). Then P* embeds in S_1* × ⋯ × S_t*, and monotonicity of the normalised volume with the simplex bound leaves five families of decompositions, with t = 2 or 3 (Corollary 3.1). For t = 2, P* is sliced into products of slices of the dual simplices, and integration bounds vol(P*) by the barycentric coordinates of the origin in S_1 and S_2. For t = 3 the relevant minimal polytopes whose vertices generate the lattice are classified in Magma: exactly four four-dimensional polytopes decomposing into three two-dimensional simplices, and 147 minimal four-dimensional polytopes decomposing into two three-dimensional simplices.

**Data and code.** Source code and output are available from Zenodo, doi:10.5281/zenodo.6913383. Table 1 lists the 13 weights of minimal canonical Fano simplices in dimension three; a footnote states that (2,2,3,5), listed in "Canonical toric Fano threefolds", is not such a weight.

**Context.** Averkov–Krümpelmann–Nill proved the analogue of Theorem 1.1 for canonical Fano simplices, and Nill that of Corollary 1.2 for reflexive simplices. The decomposition of minimal polytopes comes from "Canonical toric Fano threefolds", and barycentric coordinates of canonical Fano simplices up to dimension four from "Classifying terminal weighted projective space".

**Keywords.** canonical Fano polytope, dual polytope, Sylvester sequence, reflexive polytope, Fano toric variety, anti-canonical degree, canonical singularities
