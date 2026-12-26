# Kawamata bounds for Fano threefolds and the Graded Ring Database (2026)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gavin Brown, Alexander M Kasprzyk and Miles Reid
- Published: Nagoya Mathematical Journal, 261 (2026), e41 1-32.
- Links: [PDF](https://kasprzyk.work/research/pdf/grdb.pdf) (29 pages) · [arXiv:2201.07178](https://arxiv.org/abs/2201.07178) · [doi:10.1017/nmj.2026.10122](https://doi.org/10.1017/nmj.2026.10122) · [MathSciNet MR5130678](https://mathscinet.ams.org/mathscinet-getitem?mr=5130678)
- Supporting data: [Zenodo](https://zenodo.org/record/5820338)

**Summary.** Makes Kawamata's boundedness theorem for Fano 3-folds explicit by constructing a list F_3 of 39,550 rational functions containing the anticanonical Hilbert series of every Fano 3-fold X with canonical singularities satisfying −K_X^3 ≤ −3K_X c_2, and hence of every prime Fano 3-fold. These are candidate Hilbert series, not a classification of varieties: a series may be realised by no Fano 3-fold, or by several deformation families. For each series the Graded Ring Database (Grdb) suggests weights for an anticanonical embedding in weighted projective space; the paper explains how these are chosen and where known Fano 3-folds lie.

**Background.** Here a Fano 3-fold is a projective 3-fold over ℂ with canonical singularities and −K_X ample, of genus g = h^0(X,−K_X) − 2; it is prime if it has ℚ-factorial terminal singularities and class group of rank 1. The Hilbert series is equivalent to the pair (g, B), where the basket B is a collection of terminal quotient singularities 1/r(1,a,−a).

**Main results.**
- Theorem 1.2: a Fano 3-fold X with −K_X^3 ≤ −3K_X c_2 has Hilbert series in F_3 (the authors call the proof folklore). Kawamata proves the inequality for semistable prime Fano 3-folds and Liu–Liu the strict inequality for all prime Fano 3-folds, so F_3 contains the Hilbert series of every prime Fano 3-fold (Corollary 1.4). Only 208 of the 39,550 fail the strict inequality, none currently realised.
- The weaker condition −K_X^3 ≤ −4K_X c_2 gives a list F_4 ⊃ F_3 of 52,646 rational functions, containing the Hilbert series of every Fano 3-fold with isolated canonical singularities and ρ_X = 1 (Corollary 1.5, again using Liu–Liu).
- Table 1, which the authors call the main result, arranges F_3 by genus and estimated minimal codimension. Codimensions 1, 2 and 3 contain 95, 85 and 70 series, all realised: by the weighted hypersurfaces of Reid, Johnson–Kollár and others, by Iano-Fletcher's complete intersections, and by X_{2,2,2} ⊂ ℙ^6 with 69 Pfaffian cases. For every series whose Grdb model has codimension 4 the paper states that a variety matching that model has been constructed, citing unprojection and format constructions from other work (one of them in progress), in the majority of cases with 2 or more deformation families.
- Weights in higher codimension follow an Ansatz modelled on Type I unprojection, which a computer check shows to be well defined (Lemma 3.3). Only 1087 of the 39,370 pairs outside codimension ≤ 2 fail its numerics; this is not a claim that the unprojections exist.
- Proposition 1.7: the 674,688 toric Fano 3-folds with canonical singularities realise 5772 different Hilbert series, all in F_4 and 5760 in F_3. Only eight of the toric cases are prime Fano 3-folds (§4.5.1).
- Section 4 locates known classes of Fano 3-folds in the database: the 105 families of nonsingular Fano 3-folds (Table 2); Takagi's 35 families of prime Fano 3-folds with g ≥ 2 and basket N × 1/2(1,1,1), matching 23 of the 272 pairs in F_3 with such a basket (Table 3); and, for Fano index ι ≥ 2, candidate Hilbert series from the possible baskets found by Suzuki (Table 4), which are candidates rather than a classification.
- The authors expect that many of the high-codimension, lower-genus series are realised by no Fano 3-fold, but know only one position in Table 1 where this is proven: genus 35, by Karzhemanov's nonexistence result (§4.2).

**Methods.** The formula 24χ(O_X) = −K_X c_2(X) + Σ_B (r − 1/r) of Kawamata and Reid leaves 8314 possible baskets, the inequality then bounds the genus, and eight series that begin 1 + t + ⋯ + t^n with zero coefficient of t^{n+1} (n = 2 or 4) are discarded (Proposition 2.10). Weights are assigned in four steps: known weighted complete intersections; the "graded ring game", which reads necessary generator degrees off the series; extra generators to polarise the basket; and the unprojection Ansatz. Most calculations were made in Magma.

**Data and code.** The Fano 3-fold database (F_3 ⊂ F_4 with weights) is searchable at http://www.grdb.co.uk; the raw data is on Zenodo in SQL format under a CC0 licence, https://doi.org/10.5281/zenodo.5820338. Code generating the data is available for Magma (via the Grdb webpage) and for Go (https://bitbucket.org/pcas/fano3/). The Grdb also contains the toric classification (https://doi.org/10.5281/zenodo.5866330), linked to the Hilbert series.

**Context.** The study of the graded rings of all Fano 3-folds was initiated by Reid (Altınok–Brown–Reid, 2002). The toric data is from "Canonical toric Fano threefolds" (2010); on formats it cites "Fano 3-folds in ℙ^2 × ℙ^2 format, Tom and Jerry" (2018) and "Gorenstein formats, canonical and Calabi-Yau threefolds" (2022).

**Keywords.** Fano 3-fold, prime Fano 3-fold, Hilbert series, basket of singularities, Kawamata boundedness, Graded Ring Database, unprojection
