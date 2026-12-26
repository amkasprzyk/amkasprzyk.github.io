# On K-moduli of quartic threefolds (2025)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Hamid Abban, Ivan Cheltsov, Alexander M Kasprzyk, Yuchen Liu and Andrea Petracci
- Published: Algebraic Geometry (Foundation Compositio), 12 (2025), no. 3, 382-417.
- Links: [PDF](https://kasprzyk.work/research/pdf/quartic_threefolds.pdf) (29 pages) · [arXiv:2210.14781](https://arxiv.org/abs/2210.14781) · [doi:10.14231/AG-2025-011](https://doi.org/10.14231/AG-2025-011) · [MathSciNet MR4902433](https://mathscinet.ams.org/mathscinet-getitem?mr=4902433)

**Summary.** Studies the connected component M of the K-moduli space containing the smooth Fano 3-folds of Picard rank 1 and anticanonical volume 4: quartic 3-folds and double covers of the quadric 3-fold, all of which are complete intersections X_{2,4} ⊂ ℙ(1^5,2). The paper proves that M also contains K-polystable Fano 3-folds not of this form, namely complete intersections X_{2,2,4} ⊂ ℙ(1^5,2^2), and that the locus of such "pure" (2,2,4)-complete intersections is closed in the K-moduli space. It describes this locus through K-moduli of pairs (S, cΔ), with S a del Pezzo surface of degree 4 and Δ ∼ −4K_S, and finds the four walls for c ∈ (0, 1/16].

**Background.** A (2,2,4)-complete intersection in ℙ(1^5,2^2) is pure if it is not a (2,4)-complete intersection in ℙ(1^5,2); those studied are given by y_0y_1 = f, g = h = 0, with f a quartic and g, h quadrics in x_0,…,x_4. 𝔐_c denotes the K-moduli space of the pairs (S, cΔ) above, with S ℚ-Gorenstein smoothable. The base field is algebraically closed of characteristic zero.

**Main results.**
- Theorem 1.2: there exist K-polystable non-smooth Fano 3-folds that are smoothable to a quartic 3-fold and are not (2,4)-complete intersections in ℙ(1^5,2).
- Toric examples (Proposition 2.1, Remarks 2.2, 2.3): the toric variety given by the spanning fan of the tetrahedron with vertices (3,2,4), (1,4,0), (1,0,0), (−5,−6,−4) is a ℚ-factorial K-polystable Fano 3-fold with exactly two non-Gorenstein points; it is cut out in ℙ(1^5,2^2) by y_0y_1 = x_0^4, x_2^2 = x_0x_3, x_3^2 = x_1x_4 and deforms to a quartic 3-fold. Two more toric examples are given; the paper conjectures that these three and the toric quartic {x_1x_2x_3x_4 = x_0^4} ⊂ ℙ^4 are the only K-polystable Fano toric 3-folds that deform to quartic 3-folds.
- Infinite family (Theorems 3.1, 4.1): if S = {g = h = 0} ⊂ ℙ^4 is a smooth surface and Δ = {f = g = h = 0} a smooth curve, then X = {y_0y_1 = f, g = h = 0} ⊂ ℙ(1^5,2^2) is a klt Fano 3-fold with a faithful action of ℂ^* ⋊ ℤ/2ℤ, and is K-polystable. Theorem 3.1 proves K-polystability when Δ avoids the 40 intersection points of the 16 lines on S; Theorem 4.1 removes this condition.
- Theorem 4.3: there is a finite injective morphism from 𝔐_{1/16} to the K-moduli space whose image is the closure of the locus of pure (2,2,4)-complete intersections. This locus has dimension 42; dim M = 45.
- Proposition 4.4, Corollary 4.5 (Theorem 1.4): a K-polystable pair (S, cΔ) in 𝔐_c with c ∈ (0, 1/16] has S smooth or with only A_1, A_2 or A_3 singularities, and A_3 occurs only for c = 1/16, S ≅ {y_3^2 = y_2y_4} ⊂ ℙ(1,2,3,4) and Δ = {y_4^4 = 0}. Hence the K-moduli compactification of pure (2,2,4)-complete intersections consists only of complete intersections of the same type.
- Wall crossing (Theorems 5.1, 5.2, 5.8): the four walls for c ∈ (0, 1/16] are 1/28, 1/22, 1/19 and 1/16. The new K-polystable pairs on the walls (K-unstable for every other c) are classified: their surfaces are №25, №29 and №33 in Cheltsov–Prokhorov's table, №29 on all four walls and the others only at c = 1/16. At c = 0 there is a surjective morphism 𝔐_ε → 𝔐_0 with connected fibres and general fibre ℙ^40/μ_2^4.

**Methods.** The toric examples come from a Magma search among Laurent polynomials mutation-equivalent to (1+x+y+z)^4/(xyz) − 24, the unique rigid maximally mutable Laurent polynomial whose Newton polytope gives this toric quartic, keeping those whose Newton polytope has polar with barycentre at the origin (equivalent to K-polystability). Theorem 3.1 uses equivariant K-stability and Abban–Zhuang's admissible flags on a Mori Dream Space model of X, a conic bundle over S. Section 4 uses cyclic covers, the cone construction (Proposition 4.2), interpolation and the local-global volume comparison.

**Context.** For cubic 3-folds (Liu–Xu) and cubic 4-folds (Liu) the K-moduli space coincides with the GIT moduli space; the paper presents quartic 3-folds as the simplest case where this fails. The toric search uses "Minkowski polynomials and mutations" (2012) and "Maximally mutable Laurent polynomials" (2021).

**Keywords.** K-stability, K-moduli, quartic threefolds, weighted complete intersections, toric varieties, del Pezzo surfaces, wall crossing, mutation
