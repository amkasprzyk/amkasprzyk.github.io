# Minkowski polynomials and mutations (2012)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Mohammad Akhtar, Tom Coates, Sergey Galkin and Alexander M Kasprzyk
- Published: SIGMA, 8 (2012), 094, 707 pp.
- Links: [PDF](https://kasprzyk.work/research/pdf/mutations.pdf) (14 pages) · [arXiv:1212.1785](https://arxiv.org/abs/1212.1785) · [doi:10.3842/SIGMA.2012.094](https://doi.org/10.3842/SIGMA.2012.094) · MathSciNet MR3007265
- Supplement: [appendices](https://kasprzyk.work/research/pdf/sigma12-094Appendices.pdf.gz) (gzipped PDF, 690 pages)

**Summary.** Defines mutations of Laurent polynomials in n variables, generalising the two-variable mutations of Galkin–Usnich, and their combinatorial counterparts for Newton polytopes. Mutations preserve the period, map Fano polytopes to Fano polytopes and preserve the Ehrhart series of the dual polytope. By computer search, three-dimensional Minkowski polynomials, which give 165 distinct period sequences, have the same period sequence if and only if they are connected by mutations.

**Background.** A mutation is a birational map of (ℂ^×)^3 of the form (x,y,z) ↦ (x,y,A(x,y)z), with A a Laurent polynomial in x and y, composed on both sides with GL_3(ℤ)-equivalences (monomial changes of coordinates); it relates Laurent polynomials f and g if φ*f = g. Three-dimensional Minkowski polynomials are Laurent polynomials with reflexive Newton polytope and zero constant term whose terms on each facet are determined by a lattice Minkowski decomposition of the facet into length-one line segments and A_n triangles.

**Main results.**
- Laurent polynomials related by a mutation have the same period (Lemma 2.8).
- The combinatorial mutation mut_w(P,F) of a lattice polytope P (Definition 3.3) depends on a primitive vector w of the dual lattice, measuring height, and a factor F, a lattice polytope at height 0 such that for each height h < 0 the slice of P at height h is, up to its non-vertex lattice points, a Minkowski sum G_h + (−h)F. The mutation is the convex hull of the G_h for h < 0 together with the slices at h ≥ 0 with hF added; it does not depend on the choice of the G_h (Proposition 3.8). A mutation of f induces one of Newt(f) with factor Newt(A) (Example 3.4).
- mut_w(P,F) is a Fano polytope if and only if P is (Proposition 3.11); a lattice polytope with the origin in its strict interior has, up to isomorphism, finitely many combinatorial mutations (Proposition 3.13).
- If the origin lies in the strict interior of P, combinatorial mutation preserves the Ehrhart series of the dual polytope (Proposition 3.15), giving examples of quasi-period collapse.
- A three-dimensional canonical polytope is combinatorial mutation equivalent to a reflexive polytope if and only if it is reflexive (Corollary 3.17, using the classification in "Canonical toric Fano threefolds").
- The 4319 three-dimensional reflexive polytopes support 3747 Minkowski polynomials, distinct up to GL_3(ℤ)-equivalence; 1294 of them support none (§4). The first eight terms of the period sequence, which determine the whole sequence for these polynomials (Corollary 5.1), sort them into 165 buckets; any two polynomials in a bucket are connected by mutations, in all but two buckets (IDs 148 and 161) through Minkowski polynomials only (§5).
- For three-dimensional Minkowski polynomials f and g with the same period sequence, the toric varieties X_f and X_g are fibres of a flat family over a possibly-reducible rational curve (Proposition 5.2).

**Methods.** Period invariance follows from a change of variables in the period integral; Ehrhart invariance uses a piecewise-linear map on the dual lattice analogous to a cluster transformation. The computer search relies on Proposition 3.13, and Proposition 5.2 combines its output with a theorem of Ilten (2012).

**Data and code.** The appendices, a separate 690-page file, list the 165 period sequences with IDs (Appendix A) and, bucket by bucket, the Minkowski polynomials with explicit mutations connecting them (Appendix B).

**Context.** The paper recalls from "Mirror symmetry and Fano manifolds" that 98 of the 165 periods are the quantum periods of the three-dimensional Fano manifolds with very ample anticanonical bundle.

**Keywords.** mirror symmetry, Laurent polynomial, mutation, Minkowski polynomial, period sequence, Ehrhart series, quasi-period collapse
