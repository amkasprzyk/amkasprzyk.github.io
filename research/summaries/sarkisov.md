# Toric Sarkisov links of toric Fano varieties (2023)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gavin Brown, Jarosław Buczyński and Alexander M Kasprzyk
- Published: In "Birational Geometry, Kähler–Einstein Metrics and Degenerations", Springer, 2023, pp. 129-144.
- Links: [PDF](https://kasprzyk.work/research/pdf/sarkisov.pdf) (12 pages) · [arXiv:2207.08278](https://arxiv.org/abs/2207.08278) · [doi:10.1007/978-3-031-17859-7_6](https://doi.org/10.1007/978-3-031-17859-7_6) · MathSciNet MR4606633

**Summary.** Describes toric Sarkisov links from toric Mori–Fano n-folds (the weighted and fake weighted projective spaces with terminal singularities) for n = 3 and 4. For n = 3 it lists all such links between the 8 varieties, completing the web of links, starting with Kawamata blowups of quotient singularities, that Prokhorov (2010) worked out between 7 of them. For n = 4 it computes links from each of the 35,947 toric Mori–Fano 4-folds, subject to a bound on the discrepancy of the initial blowup, and finds over a million, recorded online.

**Background.** A Mori–Fano n-fold is a ℚ-factorial terminal Fano n-fold of Picard rank 1. A Sarkisov link from such an X is an extremal extraction Y_1 → X, then generalised flips (flips, flops or antiflips), then an extremal contraction to another Fano n-fold X′ or a strict Mori fibre space; it is bad if an antiflip produces non-terminal singularities.

**Main results.**
- Dimension 3 (Table 1, §4): lists all toric Sarkisov links between the 8 toric Mori–Fano 3-folds ℙ(1,1,1,1), ℙ(1,1,1,2), ℙ(1,1,2,3), ℙ(1,2,3,5), ℙ(1,3,4,5), ℙ(2,3,5,7), ℙ(3,4,5,7) and ℙ^3/(1/5)(1,2,3,4), and from them to some Mori fibre spaces: 35 numbered links, plus inverses.
- Extractions in dimension 3 (§4.2, §4.4): the only toric extremal extraction of ℙ^3/(1/5)(1,2,3,4) is the (1/5)(1,2,3) blowup of any of its four quotient singularities, which extends to a link to ℙ(1,2,3,5). Infinitely many terminal extractions start from a smooth point, but those leading to a link are bounded: the (a,1,b) blowup of a point of ℙ^3, with a > b > 1 coprime, requires a ≤ 5 and b = 2.
- Dimension 4 (§5): for each of the 35,947 toric Mori–Fano 4-folds, computes all toric point, curve and surface blowups of discrepancy at most 5 and extends each to a Sarkisov link or discards it as bad; a complete classification of links is not attempted. Under these restrictions there are 275 links from ℙ(1,2,3,4,5).
- Phenomena in dimension 4 (§5.1–5.3): examples show an antiflip followed by a flip, and two consecutive flips in a link between the fake weighted projective spaces ℙ(2,3,5,5,13)/(1/5)(0,1,3,4,3) and ℙ(4,5,6,7,17)/(1/2)(1,1,1,0,0); in each, an intermediate variety Y_i is a Fano 4-fold of Picard rank 2. From ℙ^4 the extraction is typically followed by an antiflip.
- Midpoints (§2.3): the 4-fold links provide around 10,000 flopping bases, each a toric Fano 4-fold with terminal singularities and Picard rank 1 that is not ℚ-factorial; for example, blowing up a smooth point of ℙ(1^4,2) and contracting a flopping curve gives a Gorenstein Fano 4-fold in ℙ^114 of degree 567.

**Methods.** Links are built by operations on simplicial fans, following Reid's "Decomposition of toric morphisms" (1983): an extraction subdivides the fan at a new primitive vertex, and a flip, flop or antiflip replaces one simplicial subdivision of a cone on n+1 vertices by the other. The computations use Magma.

**Data and code.** Full details of the links are on the Graded Ring Database webpage, http://www.grdb.co.uk, under "Downloads", with the Magma code that generates them.

**Context.** The 35,947 4-folds are those of "Classifying terminal weighted projective space" (preprint). The paper recalls that Guerreiro (2022) computes all 421 Sarkisov links from ℙ^4 that start with the blowup of a point.

**Keywords.** Sarkisov links, toric Fano varieties, fake weighted projective space, Mori–Fano 4-folds, terminal singularities, antiflips, Graded Ring Database
