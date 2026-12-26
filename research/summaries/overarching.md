# Mirror symmetry, Laurent inversion and the classification of ℚ-Fano threefolds (2025)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Liana Heuberger and Alexander M Kasprzyk
- Published: Transactions of the London Mathematical Society, 12 (2025), no. 1, e70012.
- Links: [PDF](https://kasprzyk.work/research/pdf/overarching.pdf) (33 pages) · [arXiv:2210.07328](https://arxiv.org/abs/2210.07328) · [doi:10.1112/tlm3.70012](https://doi.org/10.1112/tlm3.70012) · [MathSciNet MR4962802](https://mathscinet.ams.org/mathscinet-getitem?mr=4962802)

**Summary.** Sets out a program to classify ℚ-Fano threefolds (three-dimensional Fano varieties with at worst ℚ-factorial terminal singularities) up to qG-deformation, based on a conjectural mirror correspondence with rigid maximally mutable Laurent polynomials (MMLPs) in three variables. Gives a conceptual interpretation of Laurent inversion, a method for constructing a Fano variety X from a Laurent polynomial f that corresponds to X under mirror symmetry, when the shape variety is a tower of projective bundles. A random search yields 333 ℚ-Fano threefold hypersurface examples with 130 distinct period sequences.

**Background.** A Fano variety is of class TG if it occurs as the general fiber of a qG-degeneration with reduced fibers and special fiber a normal toric variety.

**Main results.**
- Conjecture 2: qG-deformation families of ℚ-Fano threefolds X of class TG correspond bijectively to mutation-equivalence classes of rigid MMLPs f in three variables, with the regularised quantum period of X equal to the classical period π_f. This specialises Conjecture 5.1 of "Maximally mutable Laurent polynomials"; X is expected to qG-degenerate to the toric variety X_f defined by the spanning fan of the Newton polytope of f.
- Proposition 8 (immediate from the definition) gives a sufficient criterion for a normalised, centered Laurent polynomial to be a rigid MMLP: uniqueness given its Newton polytope and the mutations it admits. The authors believe the converse holds.
- Section 3 (Propositions 10, 11 and 14): given a tower of bundles for a quasismooth, well-formed Fano complete intersection X in a Fano toric orbifold Y, the Givental/Hori–Vafa mirror of X is proved isomorphic to an open set in the total space E of a direct sum of anti-nef line bundles over a tower of projective bundles ℙ, with superpotential extending holomorphically across the locus (θ_1 = 0, …, θ_k = 0). When the tower contains a basis, a fiberwise partial compactification has toric fiber Z, either ℙ or such a total space over ℙ, and yields a Laurent polynomial f with a distinguished scaffolding from which X ⊂ Y can be reconstructed.
- Section 4.3: from scaffoldings, with shapes 𝔽_1 and ℙ^1 × ℙ^1, of two rigid MMLPs f_1 and f_2 with the same canonical Newton polytope (GRDB ID 427129), Laurent inversion constructs ℚ-Fano threefolds X_1 and X_2, hypersurfaces in toric orbifolds, each with exactly two singularities, of type 1/2(1,1,1). Their regularised quantum periods differ, so they are not deformation equivalent.
- Section 5: of just under 5,000,000 random pairs of a 2 × 6 weight matrix and a line bundle, filtering leaves 354 whose Givental/Hori–Vafa mirror is a rigid MMLP, of which 333 have a randomly chosen section that is quasismooth with isolated singularities. These give 130 distinct period sequences: 32 are not among those of rigid MMLPs with canonical Newton polytope, and 15 occur in Heuberger's "ℚ-Fano threefolds and Laurent inversion", so at most 115 new qG-deformation families are expected.
- Figure 1 compares, for Fano index 1 and by estimated codimension and genus g, the possible Hilbert series in the Graded Ring Database (a set of 39,550 rational functions determined by Reid and his collaborators) with those from rigid MMLPs on canonical polytopes and on a sample of polytopes with two interior points, and from constructed examples; a canonical Newton polytope forces g(X) ≥ 3.
- Section 6 poses Problems A–E: generalise Laurent inversion to Fano varieties in Pfaffian format (A) and to quiver flag zero loci (B); automate it by effective algorithms (C); relate Tom and Jerry, or more generally projection and unprojection, to mirror symmetry (D); define singularity content combinatorially in all dimensions (E).

**Methods.** Rigid MMLPs are sought algorithmically on classes of lattice polytopes, beginning with the canonical polytopes classified in "Canonical toric Fano threefolds", then partitioned into mutation-equivalence classes. Regularised quantum periods of X_1 and X_2 are computed using a mirror theorem of J. Wang.

**Data and code.** The rigid MMLPs behind Figure 1(b), believed an almost-complete collection, are cited as a Zenodo dataset (doi:10.5281/zenodo.6636221).

**Context.** Builds on "Mirror symmetry and Fano manifolds" and "Laurent inversion"; Section 3 reformulates and extends ideas of Doran, Harder and Prince.

**Keywords.** ℚ-Fano threefold, mirror symmetry, Laurent inversion, scaffolding, maximally mutable Laurent polynomial, mutation, qG-deformation, Graded Ring Database
