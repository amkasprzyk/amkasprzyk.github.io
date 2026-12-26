# On the combinatorial classification of toric log del Pezzo surfaces (2010)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Alexander M Kasprzyk, Maximilian Kreuzer and Benjamin Nill
- Published: LMS Journal of Computation and Mathematics, 13 (2010), 33-46.
- Links: [PDF](https://kasprzyk.work/research/pdf/toric_log_del_Pezzo.pdf) (16 pages) · [arXiv:0810.2207](https://arxiv.org/abs/0810.2207) · [doi:10.1112/S1461157008000387](https://doi.org/10.1112/S1461157008000387) · MathSciNet MR2593911

**Summary.** Studies toric log del Pezzo surfaces through the corresponding LDP-polygons: convex lattice polygons containing the origin in their interior and having only primitive vertices. The authors bound the volume and the number of boundary lattice points of such polygons, classify directly the thirty LDP-polygons of index two and, by computer, all toric log del Pezzo surfaces of index ℓ ≤ 16.

**Background.** An IP-polygon is a lattice polygon Q with the origin in its interior; LDP-polygons are those with primitive vertices. The local index l_F of a facet F is its integral distance from the origin, the maximal local index m_Q is the largest l_F, and the index ℓ_Q is their least common multiple, so m_Q ≤ ℓ_Q. Toric log del Pezzo surfaces X_Q correspond to LDP-polygons Q up to unimodular equivalence; ℓ_Q is the index of X_Q, and X_Q has rank (Picard number) one exactly when Q is a triangle.

**Main results.**
- Bounds (Theorems 1.1 and 4.4, Corollary 4.5): an IP-polygon Q with m_Q = k ≥ 2 has |∂Q ∩ N| ≤ 4k^2+8k and Vol(Q) ≤ 4k^3+8k^2, where Vol is twice the Euclidean volume. For an LDP-polygon, |∂Q ∩ N| ≤ 4k(k+2)−2 and Vol(Q) ≤ 4k^3+8k^2−2k; if also k ≥ 3 is prime, |∂Q ∩ N| ≤ 4k(k+1)−2 and Vol(Q) ≤ 4k^3+4k^2−2k.
- Sharpness: the asymptotic order of these bounds is optimal for IP-polygons (Example 4.2); the paper states that it is unknown whether they are asymptotically optimal for LDP-polygons, and leaves open whether LDP-polygons can have volume growing cubically in the index ℓ (Example 4.2 gives O(ℓ^{3/2})).
- Facets (Proposition 4.1): for an IP-polygon Q of order I (the least k ≥ 1 such that Q/k has no non-zero interior lattice point), every facet F has |F ∩ N| ≤ 2I(l_F+1)+1; the paper calls this sharp.
- Index two (Theorem 3.1): there are precisely thirty LDP-polygons of index two, up to unimodular equivalence.
- Index at most 16 (Theorem 1.2): for k = 1,…,16 the number n(k) of isomorphism classes of toric log del Pezzo surfaces with index k is 16, 30, 99, 91, 250, 379, 429, 307, 690, 916, 939, 1279, 1142, 1545, 4312, 1030, and the number m(k) of rank one is 5, 7, 18, 13, 33, 26, 45, 27, 51, 51, 67, 53, 69, 74, 133, 48.
- Recalled as known: the sixteen reflexive polygons (index one), five of them triangles, and Dais's results on the LDP-triangles of index two (seven) and three (eighteen).

**Methods.** The index-two classification uses a projection lemma (Lemma 2.1) to confine Q to a small region. Algorithm 5.3 classifies LDP-polygons of bounded order and volume, and hence, by Corollary 4.5, those of bounded maximal local index, by adding vertices to LDP-sub-triangles and sub-parallelograms; equivalent polygons can be identified with PALP normal forms. Algorithm 6.3 fixes the index, starts from a special facet in the sense of Øbro and adds vertices within a bounded region; a computer implementation of it produced Theorem 1.2.

**Data and code.** The resulting classifications can be obtained via the Graded Ring Database at http://www.grdb.co.uk/.

**Context.** The paper uses Dais–Nill's bound on the number of vertices of an LDP-polygon and the special facets introduced by Øbro in an algorithm classifying smooth Fano polytopes.

**Keywords.** toric log del Pezzo surface, LDP-polygon, IP-polygon, index, maximal local index, special facet, classification, Graded Ring Database
