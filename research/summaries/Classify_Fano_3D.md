# Toric Fano threefolds with terminal singularities (2006)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Alexander M Kasprzyk
- Published: Tohoku Mathematical Journal, 58 (2006), no. 1, 101-121.
- Links: [PDF](https://kasprzyk.work/research/pdf/Classify_Fano_3D.pdf) (22 pages) · [arXiv:math/0311284](https://arxiv.org/abs/math/0311284) · [doi:10.2748/tmj/1145390208](https://doi.org/10.2748/tmj/1145390208) · MathSciNet MR2221794

**Summary.** Classifies all toric Fano 3-folds with terminal singularities, via the equivalent combinatorial problem of finding, up to the action of GL(3,ℤ), all convex lattice polytopes in ℤ^3 whose only non-vertex lattice point is the origin. Up to isomorphism there are exactly 233 with at worst ℚ-factorial singularities and a further 401 with terminal singularities that are not ℚ-factorial.

**Background.** In this paper a lattice polytope in ℤ^3 is called Fano if it is convex and its only non-vertex lattice point is the origin, lying strictly in its interior. It is minimal if deleting any vertex leaves a polytope that is not Fano, and maximal if no lattice point can be added as a new vertex to give a Fano polytope. For a Fano tetrahedron the origin has barycentric coordinate (λ_1,…,λ_4)/h, with the λ_i coprime and h = λ_1 + … + λ_4.

**Main results.**
- Classification (Theorem 0.1): among toric Fano 3-folds with terminal singularities there are, up to isomorphism, exactly 233 with at worst ℚ-factorial singularities, 18 of them smooth (the smooth count is recalled as known), and an additional 401 that are not ℚ-factorial.
- Minimal and maximal cases (Theorem 0.1): there are 12 minimal cases with at worst ℚ-factorial singularities (eight, two and two with Picard number 1, 2 and 3) and one minimal case that is not ℚ-factorial, whose polytope has 5 vertices. The nine maximal cases have polytopes with 8 (three cases), 9, 10 (two cases), 11, 12 and 14 vertices; only those with 8 vertices are ℚ-factorial.
- Counts by number of vertices (Table 7): there are 8, 38, 95, 144, 151, 107, 59, 21, 8, 2, 1 Fano polytopes with 4, 5, …, 14 vertices, of which 8, 35, 75, 74, 35, 5, 1 (those with 4 to 10 vertices) are simplicial, the ℚ-factorial case.
- Fano tetrahedra (Propositions 1.4 and 1.8, Corollary 1.5, Table 4): the fractional parts {λ_i κ/h} sum to 2 for every κ ∈ {2,…,h−2}, the λ_i are pairwise coprime, and each is coprime to h. From this and a bound h ≤ 30 the paper deduces that (λ_1,…,λ_4), in increasing order, is one of (1,1,1,1), (1,1,1,2), (1,1,2,3), (1,2,3,5), (1,3,4,5), (2,3,5,7), (3,4,5,7); up to the action of GL(3,ℤ) there are eight Fano tetrahedra, two for (1,1,1,1) and one for each other case. The paper notes that Proposition 1.4 is a special case of a proposition of Borisov–Borisov (1993), proved here by elementary combinatorial means, that an alternative proof of Proposition 1.8 is in the same work, and that Table 4 repeats, more explicitly, results obtained there.
- Minimal non-tetrahedra (Lemmas 3.4–3.6, Table 5): up to the action of GL(3,ℤ) there are five: two octahedra, two polytopes with 5 vertices formed by a Fano triangle and a pair of opposite points, and one with 5 vertices, four of which form a parallelogram.

**Methods.** Following steps outlined in unpublished work of A. Borisov and L. Borisov, the paper classifies the minimal Fano polytopes (tetrahedra via their barycentric coordinates, non-tetrahedra directly) and grows them by a recursive computer algorithm, every Fano polytope arising from a minimal one by adding vertices. The bound h ≤ 30 comes from a recursive computer search over sequences of the integers ⌈λ_i κ/h⌉, for which the paper gives no a priori guarantee of termination. The vertices of the tetrahedra are found using two results of Scarf (1985) on lattice tetrahedra with no non-vertex lattice points. Growing terminates because a new vertex must be −x_i, or −x_i − x_j, or complete a Fano tetrahedron with three existing vertices; the classification took under 20 minutes on an average personal computer.

**Data and code.** The final list is not printed in the paper. The source code is at http://www.grdb.co.uk/files/toricf3t/Polytope_Classify.c; the list, with a table of the parents and children of each Fano polytope, is at http://www.grdb.co.uk/files/toricf3t/Fano_List.pdf (or .ps). Tables 4–6 list the Fano tetrahedra, minimal polytopes and maximal polytopes.

**Context.** The paper says that the classification is inspired by the work of A. Borisov and L. Borisov, whose results ensure that a finite classification is possible. For 2-folds it recalls from Ewald's book the corresponding list of precisely five polytopes, two minimal and one maximal.

**Keywords.** toric Fano 3-fold, terminal singularities, ℚ-factorial, convex lattice polytope, Fano polytope, Fano tetrahedron, barycentric coordinates, minimal and maximal polytopes, classification
