# Computational birational geometry of minimal rational surfaces (preprint, 2009)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gavin Brown, Alexander M Kasprzyk and Daniel Ryder
- Status: Preprint; first posted to the arXiv in 2009
- Links: [PDF](https://kasprzyk.work/research/pdf/Min_Rational_Surfs.pdf) (20 pages) · [arXiv:0901.1293](https://arxiv.org/abs/0901.1293)

**Summary.** Explains algorithms, implemented in Magma, that realise links of type II between minimal del Pezzo surfaces over ℚ or a number field: the Geiser and Bertini involutions. As an application, it factorises an explicit birational selfmap of a cubic surface into such involutions, following the inductive step in the proof of Iskovskikh's factorisation theorem.

**Background.** Surfaces are nonsingular over a perfect field k, and rational means rational over the algebraic closure. A link of type II X ⇢ X′ factors through a surface Y blowing up an irreducible closed point of each.

**Main results.**
- The paper recalls Noether–Castelnuovo and Iskovskikh's analogue over k (Theorems 1.1, 1.2): a birational map between minimal rational surfaces is a composite of links of types I–IV and an automorphism, all defined over k. Of Iskovskikh's 41 classes of links, it describes the tools central to seven, the Geiser and Bertini involutions on del Pezzo surfaces of degrees 2, 3, 4 and 5, and applies them to surfaces of degrees 3 and 4.
- Following Iskovskikh, for a minimal del Pezzo surface X ⊂ ℙ^d of degree d with hyperplane section A, the Geiser involution centred at a closed point P of degree d − 2 (d = 3, 4, 5) is given by |(d − 1)A − dP|, and the Bertini involution centred at a point of degree d − 1 (d = 2, 3, 4, 5) by |(2d − 1)A − 2dP|.
- Main algorithm (Section 2): given X ⊂ ℙ^d, a point P ∈ X, k-rational or not, and a linear system H ⊂ |nA|, compute the subsystem H(−mP) of divisors with multiplicity at least m at P.
- Examples over ℚ (Sections 3.3–4): both involutions on a degree 4 del Pezzo surface in ℙ^4 and on the cubic surface x^3 + 2y^3 + 3z^3 + 4t^3 = 0. Their composite h on the cubic has degree 10; the code finds a maximal centre of degree 2 in its base locus, untwists by the Bertini involution to a map of degree 2, then by a Geiser involution at a rational point to the identity. The paper recalls from Manin that these involutions and linear automorphisms generate Bir(X) of a minimal cubic surface.
- Section 5 lists what a full Sarkisov programme would still need: the involutions in degrees 2 and 5 (degree 5 currently too slow), automorphisms of del Pezzo surfaces, and links of conic bundles embedded in scrolls.

**Methods.** Near the exceptional divisor E of the blowup of P, the equations are solved by implicit functions as power series over k(E), and vanishing of the generic element of H to order m becomes linear equations in its coefficients; a point of higher degree is handled at one geometric point over a splitting field. A basis of the linear system gives the involution only up to a linear automorphism of ℙ^d, found from d + 2 points and their images, with equations over various fields replaced by their traces over k (Lemma 3.1). After untwisting, lower-degree equations are found by interpolation at points of degree 3.

**Data and code.** The Magma code, examples and output are available at www.grdb.co.uk.

**Context.** Uses Mori theory and the Sarkisov programme after Corti and Iskovskikh; Iskovskikh (1996) gives the full account.

**Keywords.** minimal rational surface, del Pezzo surface, Geiser involution, Bertini involution, birational link, Sarkisov programme, Magma
