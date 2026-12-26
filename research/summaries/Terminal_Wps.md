# Classifying terminal weighted projective space (preprint, 2013)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Alexander M Kasprzyk
- Status: Preprint; first posted to the arXiv in 2013
- Links: [PDF](https://kasprzyk.work/research/pdf/Terminal_Wps.pdf) (20 pages) · [arXiv:1304.3029](https://arxiv.org/abs/1304.3029)

**Summary.** Classifies the four-dimensional weighted projective spaces with at worst terminal or canonical singularities (28 686 and 338,752 weights respectively) and, as a corollary, the four-dimensional one-point lattice simplices (35 947 equivalence classes). It also classifies the terminal Gorenstein weighted projective spaces up to dimension ten.

**Background.** A one-point lattice simplex has its vertices as its only boundary lattice points and exactly one interior lattice point; these correspond to the terminal fake weighted projective spaces. mult(P) is the index of the sublattice its vertices generate.

**Main results.**
- Criteria (Propositions 2.3 and 2.5): for well-formed weights with sum h, ℙ(λ_0,…,λ_n) has at worst terminal (n ≥ 3), respectively canonical (n ≥ 2), singularities if and only if the sum of the fractional parts {λ_i κ/h} lies in {2,…,n−1}, respectively {1,…,n−1}, for every κ ∈ {2,…,h−2}. If terminal, any n−1 of the weights are coprime (Proposition 2.4).
- Dimension four (Theorems 3.5 and 3.6): up to reordering there are precisely 28,686 weights giving at worst terminal and 338,752 giving at worst canonical singularities. The maximum h is 881, only for (20,21,123,287,430), respectively 3486, only for (41,42,498,1162,1743); the maximum degree (−K_X)^4 is 3418801/1764, only for (1,1,6,14,21), respectively 3528, only for (1,1,12,28,42).
- Lemma 3.7 proves that ℙ(1,1,t_{n−1}/y_{n−2},…,t_{n−1}/y_0), where y_m is the Sylvester sequence and t_m = y_m − 1, is terminal for n ≥ 2 with shifted palindromic δ-vector; Remark 3.8 notes that this agrees with the largest degree, 800, of a terminal Gorenstein toric Fano 4-fold, and so with the conjecture, suggested by the case n = 4, that for n ≥ 4 it is the unique terminal toric Fano n-fold of maximum degree.
- One-point lattice simplices (Theorem 3.12): there are 35,947 equivalence classes of one-point lattice 4-simplices, exactly 7,261 with mult(P) > 1. The largest multiplicity, 41, occurs only once, with weights (1,1,1,1,1); the largest volume, 881, occurs only once, for ℙ(20,21,123,287,430).
- Terminal Gorenstein (Proposition 4.5, Theorems 4.6, 4.7 and 5.3): a criterion like the above with sums in {2,…,n−2} for κ ∈ {2,…,h−3}. Up to isomorphism the terminal Gorenstein weighted projective spaces are ℙ^4 and ℙ(1,1,1,1,2) in dimension four, ℙ^5, ℙ(1^4,2^2), ℙ(1^2,2^2,3^2) and ℙ(1^3,2,3,4) in dimension five, and eighteen in dimension six (Table 4). Table 1 gives 1, 2, 4, 18, 135, 1342, 21703, 591540 classes in dimensions 3 to 10; Tables 5 and 6 list the weights of maximum degree and maximum h.

**Methods.** In dimension four the bound of Averkov, Krümpelmann and Nill (2013) on the volume of simplices with one interior lattice point gives h < 3528; for each h a computer search uses Proposition 2.4 and a bound on λ_i/h from "Bounds on fake weighted projective space", then tests candidates with the criteria. The one-point simplices follow via recalled results on fake weighted projective spaces (Theorem 3.10). Dimensions four and five of the Gorenstein case are proved by hand; higher dimensions use a computer search bounding k_i = h/λ_i, with an inequality recalled from the author's thesis (Proposition 5.2).

**Data and code.** Source code and classifications are at http://www.grdb.co.uk/files/wps/dim4/ (dimension four) and http://www.grdb.co.uk/files/wps/reflexive/ (terminal Gorenstein).

**Context.** Proposition 2.3 generalises a result of "Toric Fano threefolds with terminal singularities"; the paper recalls from it and "Canonical toric Fano threefolds" that in dimension three there are 7 terminal and 104 canonical weighted projective spaces.

**Keywords.** weighted projective space, fake weighted projective space, terminal singularities, canonical singularities, Gorenstein, one-point lattice simplex, Sylvester sequence
