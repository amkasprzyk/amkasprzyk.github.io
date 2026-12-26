# Fano 3-folds in ℙ^2 × ℙ^2 format, Tom and Jerry (2018)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gavin Brown, Alexander M Kasprzyk and Muhammad Imran Qureshi
- Published: European Journal of Mathematics, 4 (2018), no. 1, 51-72.
- Links: [PDF](https://kasprzyk.work/research/pdf/p2xp2.pdf) (19 pages) · [arXiv:1707.00736](https://arxiv.org/abs/1707.00736) · [doi:10.1007/s40879-017-0200-2](https://doi.org/10.1007/s40879-017-0200-2) · MathSciNet MR3769375

**Summary.** Studies ℚ-factorial terminal Fano 3-folds X ⊂ wℙ^7 in codimension 4 whose equations are the 2 × 2 minors of a 3 × 3 matrix of forms (ℙ^2 × ℙ^2 format); these have Picard rank 2. A computer search, not claimed to be exhaustive, gives 53 cases of the format with the Hilbert series of a Fano 3-fold; Table 1 records each outcome. These yield new deformation families sharing a Hilbert series with known ones, a ℙ^2 × ℙ^2 model in each of the 29 known "second Tom" families, and Fano 3-folds for two Hilbert series with no Type I projection.

**Background.** Type I projections of codimension 4 Fano 3-folds are of Tom or Jerry type (Brown–Kerber–Reid, 2012).

**Main results.**
- Proposition 2.1: the key varieties V(a,b), of which X is a regular pullback, are 4-dimensional ℚ-factorial projective toric varieties of Picard rank 2.
- Theorem 1.1: there are three deformation families of Fano 3-folds with Hilbert series number 26989 in the Graded Ring Database (Grdb), with general members X ⊂ ℙ(1^7,2) in codimension 4, −K_X^3 = 17/2 and a single 1/2(1,1,1) singularity. Family 1 (Takagi's No. 1.4) has ρ_X = 1, e(X) = −14, h^{2,1} = 9; Family 2 (ℙ^2 × ℙ^2 format) has ρ_X = 2, e(X) = −16, h^{2,1} = 11; Family 3 (Jerry unprojection) has e(X) = −12, and ρ_X = 2, h^{2,1} = 9 by computer algebra (h^{2,1} with Ilten's Macaulay2 package). The authors do not know whether there are others.
- Section 4.1: each of the Hilbert series 1396, 5302, 5858, 5962, 11436, 20543, whose default Grdb model is a codimension 3 Pfaffian, is also realised by a ℙ^2 × ℙ^2 model in a different deformation family, and sometimes a third.
- Theorem 1.2: there are two deformation families with Hilbert series number 548 and −K_X^3 = 1/15: X ⊂ ℙ(1,3,4,5,6,7,10) with e(X) = −42 and X ⊂ ℙ(1,3,4,5,6,7,9,10) with e(X) = −40 (no ℙ^2 × ℙ^2 model exists).
- Theorem 5.1: for every Hilbert series in the Big Table of Brown–Kerber–Reid realised by two distinct Tom projections, there is a Fano 3-fold in ℙ^2 × ℙ^2 format on the family with the smaller Euler characteristic. There are 29 such series (Table 2); no new families result.
- Section 6: five Hilbert series (360, 577, 648, 878, 1766) admit no Type I projection. Quasismooth Fano 3-folds in ℙ^2 × ℙ^2 format realise two of them, X ⊂ ℙ(1,3^2,4^2,5^2,6) for 878 and X ⊂ ℙ(1,2,3^3,4^2,5) for 1766, the only Fano 3-folds known to realise these; for the other three the model is not terminal.

**Methods.** The 53 cases come from the algorithm of "Gorenstein formats, canonical and Calabi-Yau threefolds" (then a preprint), run up to adjunction index 31 (none after 23), with no termination condition. Families are told apart by Euler characteristic, computed following Brown–Kerber–Reid from a smoothing of a Gorenstein projection Y of X and the number of nodes of Y on its unprojection divisor D. New families arise from degenerations of complete intersections to Pfaffians through which D does not persist.

**Data and code.** The Grdb is at http://www.grdb.co.uk/; the Big Table is cited via http://grdb.co.uk/Downloads/.

**Context.** Inspired by Szendrői's unpublished 2005 manuscript on the ℙ^2 × ℙ^2 case.

**Keywords.** Fano 3-fold, ℙ^2 × ℙ^2 format, Gorenstein format, unprojection, Tom and Jerry, Hilbert series
