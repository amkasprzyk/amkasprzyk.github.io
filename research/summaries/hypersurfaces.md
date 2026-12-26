# Four-dimensional projective orbifold hypersurfaces (2016)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gavin Brown and Alexander M Kasprzyk
- Published: Experimental Mathematics, 25 (2016), no. 2, 176-193.
- Links: [PDF](https://kasprzyk.work/research/pdf/hypersurfaces.pdf) (25 pages) · [arXiv:1503.02288](https://arxiv.org/abs/1503.02288) · [doi:10.1080/10586458.2015.1054054](https://doi.org/10.1080/10586458.2015.1054054) · MathSciNet MR3463567

**Summary.** Classifies well-formed quasismooth hypersurfaces X_d ⊂ ℙ(a_1,…,a_6) of dimension four with ω_X = O_X(k) for k = 1, 0 and −1, by a terminating computer search, and determines which have canonical or terminal singularities: among them are 649 canonical fourfolds, 1,100,055 Calabi–Yau fourfolds and exactly 11,618 Fano fourfolds. The Johnson–Kollár conjecture on infinite series of hypersurfaces with ω_X = O_X(−1) is verified in dimension four. Results in dimensions two and three and for other k, including Fano threefold hypersurfaces of higher index, are tabulated.

**Background.** X_d ⊂ ℙ(a_1,…,a_s) denotes a general member of |O(d)| and stands for its whole deformation family. Canonical and Calabi–Yau fourfolds are allowed canonical singularities; Fano fourfolds are required to have ℚ-factorial terminal singularities.

**Main results.**
- Theorem 1.1: there are 1,338,926 deformation families of well-formed, quasismooth four-dimensional hypersurfaces with ω_X = O(1). Of these, 649 have a member with canonical singularities, and in each of these the general member has terminal singularities. The smallest degree among the 649 is K_X^4 = 1/830,280.
- Theorem 1.2: there are 1,100,055 deformation families with ω_X = O_X; in each the general member has canonical singularities and is a Calabi–Yau fourfold. Of these, 360,346 are double covers, two are nonsingular and 32,715 are singular with only isolated singularities.
- Theorem 1.3: a well-formed quasismooth X_d ⊂ ℙ(a_1,…,a_6) with ω_X = O_X(−1) either lies in one of 1597 infinite series X_{2kΣb_i} ⊂ ℙ(−1 + kΣb_i, kb_1, kb_2, kb_3, kb_4, 2), k odd, or is one of 1,233,322 sporadic cases. Exactly 11,618 of these have terminal ℚ-factorial singularities, and the same number have canonical singularities; four are nonsingular.
- Corollary 1.4: the Johnson–Kollár conjecture holds when dim X = 4: the 1597 series correspond exactly to the quasismooth Calabi–Yau threefold double covers S_{2Σb_i} ⊂ ℙ(Σb_i, b_1,…,b_4) with ℙ(b_1,…,b_4) well-formed (1597 of 2390 such double covers).
- Tables 5 and 6: 1036 of the Fano fourfold hypersurfaces have |−K_X| empty; of the 8697 with h^0(X,−K_X) = 1, 6014 have a quasismooth Calabi–Yau threefold as anticanonical divisor for general X.
- By criteria of Johnson–Kollár, 443,485 of the sporadic cases with k = −1 have no tiger, and in 490,083 every quasismooth member admits a Kähler–Einstein metric; only one and eight of these, respectively, have terminal singularities.
- Fano threefold hypersurfaces with canonical singularities: 96, 100 and 78 of index two, three and four (Theorems 3.3–3.5), 46 of index five and 88 of index six. Theorem 3.1 lists the well-formed index two del Pezzo hypersurfaces with log terminal singularities (nine series and 32 sporadic cases), a classification that also appears elsewhere in the literature.
- Section 3.4 (experimental): for fourfold hypersurfaces with k = −2 (index two), rejecting every series with no well-formed quasismooth element among its first 100 terms leaves 4151 one-dimensional series, with 2,088,986 sporadic cases as an upper bound. The rejected series are not proven to contain no such element.

**Methods.** Following Johnson–Kollár and Reid, the algorithm uses that quasismoothness at each coordinate point requires a monomial x_i^{m−1} x_j in the equation: each choice imposes a linear condition on (a_1,…,a_s,d), and Lemmas 2.2 and 2.3 bound m, giving a terminating search whose solutions are integer points of polyhedra. The conditions are only necessary, so infinite series need further tests and case-by-case analysis. Canonical and terminal singularities are detected with the Reid–Shepherd-Barron–Tai criterion. The code runs in Magma, in dimension four on a cluster of about 200 cores.

**Data and code.** The Magma implementation and the results (plain-text files, also searchable online) are available from the Graded Ring Database, http://www.grdb.co.uk/. Tables 7, 9 and 11 give the counts in dimensions two, three and four for k = −2, …, 5.

**Context.** Johnson–Kollár classified the threefold case ω_X = O_X(−1), and Reid used the algorithm to find the 95 K3 hypersurfaces. As checks the paper recovers these, the 7555 quasismooth Calabi–Yau threefold hypersurfaces in the Kreuzer–Skarke list and Iano-Fletcher's 23 canonical threefold hypersurfaces. It cites "Classifying terminal weighted projective space" (preprint) for the terminal weighted projective 4-spaces.

**Keywords.** weighted hypersurface, quasismooth, well-formed, Fano fourfold, Calabi–Yau fourfold, canonical fourfold, Johnson–Kollár conjecture, Graded Ring Database
