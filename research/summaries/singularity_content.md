# Singularity content (preprint, 2014)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Mohammad Akhtar and Alexander M Kasprzyk
- Status: Preprint; first posted to the arXiv in 2014
- Links: [PDF](https://kasprzyk.work/research/pdf/singularity_content.pdf) (8 pages) · [arXiv:1401.5458](https://arxiv.org/abs/1401.5458)

**Summary.** Decomposes a cyclic quotient surface singularity σ into elementary T-singularities and one cyclic quotient singularity, the residue of σ, and shows that σ has a ℚ-Gorenstein (qG) deformation whose general fibre is the residue. Defines the singularity content of a Fano polygon P, proves that it is invariant under mutation, and expresses the degree and Hilbert series of the toric surface X_P in terms of it.

**Background.** A two-dimensional cone C with primitive ray generators u, v has width w, the lattice length of v − u, and local index ℓ, the lattice height of the segment uv above the origin; write w = nℓ + ρ with 0 ≤ ρ < ℓ. Its singularity is a T-singularity (one admitting a qG one-parameter smoothing) if and only if ρ = 0, and elementary if moreover n = 1.

**Main results.**
- A cone C of singularity type (1/r)(1, a−1) has a crepant decomposition into n cones of width and local index ℓ and, if ρ ≠ 0, one cone of width ρ whose singularity type (1/(ρℓ))(1, ρa/w − 1) depends only on C (Proposition 2.4). This is the residue res(C), empty if ρ = 0; the singularity content of C is (n, res(C)) (Definition 2.5).
- A cone has empty residue if and only if w is a multiple of ℓ, if and only if it is a T-singularity 1/(nℓ^2)(1, nℓc − 1) with gcd{ℓ, c} = 1 (Corollary 2.7); hence a cyclic quotient singularity σ admits a qG-smoothing if and only if res(σ) = ∅, and otherwise σ has a qG-deformation whose general fibre is a cyclic quotient singularity of type res(σ) (Proposition 2.8); so a normal surface with isolated cyclic quotient singularities qG-deforms to one with their residues as singularities.; so a normal surface with isolated cyclic quotient singularities qG-deforms to one with their residues as singularities.
- The singularity content (n, B) of a complete toric surface X sums the n_i over the cones of its fan; B, the residual basket, lists the non-empty residues (Definition 3.1). Then K_X^2 = 12 − n − Σ_{σ∈B} A_σ, where A_σ is computed from the Hirzebruch–Jung continued fraction and discrepancies of σ (Theorem 3.3).
- Hilb(X, −K_X) equals (1 + (K_X^2 − 2)t + t^2)/(1 − t)^3 plus one term for each σ ∈ B, given by Dedekind sums (Corollary 3.5).
- Singularity content of Fano polygons is invariant under mutation (Theorem 3.8). The polygons of ℙ(5,7,12) and ℙ(3,112,125) both have degree 48/35 but singularity contents (12, {(1/5)(1,1), (1/7)(1,1)}) and (5, {(1/14)(1,9), (1/125)(1,79)}), so are not related by mutations (Example 3.9).
- The Picard rank of X_P is at most n + |B| − 2 (Lemma 3.10); so for a (fake) weighted projective plane with n + |B| = 3 the full mutation graph equals the one-step mutation graph (Example 3.11).

**Methods.** Proposition 2.8 writes the deformation explicitly from the canonical cover of σ. Theorem 3.3 crepantly subdivides cones to separate T-singular subcones from residues, resolves the residual cones and applies Noether's formula. Theorem 3.8 uses the piecewise-linear action of mutation on the dual lattice: mutation exchanges T-singular subcones between the faces of P at minimum and maximum height, leaving residues unchanged.

**Context.** Motivated by the programme to classify Fano manifolds via mirror symmetry, which needs mutation invariants of polygons, mutation being as in "Minkowski polynomials and mutations". Example 3.11 refers to "Mutations of fake weighted projective planes". It uses Kollár–Shepherd-Barron deformation theory and notes that Altmann had proved Corollary 2.7 from another viewpoint.

**Keywords.** singularity content, cyclic quotient singularity, T-singularity, residue, ℚ-Gorenstein deformation, Fano polygon, mutation, Hilbert series
