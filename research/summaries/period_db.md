# Databases of quantum periods for Fano manifolds (2022)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates and Alexander M Kasprzyk
- Published: Scientific Data, 9 (2022), 163.
- Links: [PDF](https://kasprzyk.work/research/pdf/period_db.pdf) (11 pages) · [arXiv:2112.00632](https://arxiv.org/abs/2112.00632) · [doi:10.1038/s41597-022-01232-6](https://doi.org/10.1038/s41597-022-01232-6)
- Supporting data: [dimension 1](https://zenodo.org/record/5708188) · [dimension 2](https://zenodo.org/record/5708232) · [dimension 3](https://zenodo.org/record/5708272) · [dimension 4](https://zenodo.org/record/5708307)

**Summary.** A data descriptor for four databases of regularized quantum periods of Fano manifolds in dimensions one to four, on Zenodo. The databases in dimensions one, two and three are complete (1, 10 and 105 deformation families); the four-dimensional one will be updated as new four-dimensional Fano manifolds are discovered and new regularized quantum periods computed.

**Background.** The regularized quantum period Ĝ_X(t) = 1 + Σ_{d≥2} c_d t^d, with c_d = r_d d! and r_d a genus-zero Gromov–Witten invariant, is a deformation invariant of a Fano manifold X. It is annihilated by a differential operator L = Σ_k l_k t^{n_k} D^{m_k}, D = t d/dt, which determines all c_d from the first few.

**Main results.**
- Contents: in dimensions one to three each entry is a deformation class of Fano manifolds. In dimension four each entry is a regularized quantum period sequence, possibly known only to finitely many terms; sequences count as distinct unless proven equal. The four-dimensional entries are: complete intersections in smooth Fano toric varieties of dimension up to 8 (Coates–Kasprzyk–Prince); Fano manifolds with classical constructions, including all of Fano index greater than one, products of lower-dimensional Fano manifolds, and the Strangeway fourfolds (Coates–Galkin–Kasprzyk–Strangeway); and a representative of each of the 749 classes into which Kalashnikov partitions Fano quiver flag zero loci in ambient spaces of dimension up to 8 by (c_0, …, c_15).
- Format: each database is an ASCII file smooth_fano_N.txt (N the dimension) of records separated by a blank line, one "key: value" pair per line. The keys (Table 1) are id, period (the first few c_d), names (from published classifications, Tables 2 and 3), pf_coefficients and pf_exponents (the l_k and pairs [m_k, n_k]), pf_proven, notes and duplicate. For some four-dimensional entries L is unknown and its keys are omitted. pf_proven is false wherever L is known, since at the time of writing it is not proven that the operators annihilate Ĝ_X; the key duplicate is absent from all four databases at the time of writing, and will be used in dimension four to mark entries later proven to coincide.
- Technical validation: each period sequence is annihilated by its operator. All operators in dimensions one to three are Fuchsian and of low ramification, and extremal except for dP(7) and dP(8) (ramification defect 1). In dimension four every operator for which the checks were feasible is Fuchsian and of low ramification.

**Methods.** In dimensions one to three the operators are computed with Lairez's generalised Griffiths–Dwork algorithm from a mirror Laurent polynomial (given by the Givental and Hori–Vafa constructions for toric complete intersections, and in dimension three taken from "Quantum periods for 3-dimensional Fano manifolds"). In dimension four the operators for toric complete intersections and for the manifolds with classical constructions are taken from the earlier papers and normalised; for products they are computed with the Lairez algorithm from the sum of the factors' Laurent polynomials, and for the Strangeway fourfolds by numerical linear algebra on closed formulas for the c_d. In dimension three the mirror correspondence follows from the Givental/Hori–Vafa construction for 89 of the 105 families and is otherwise conjectural, supported by strong numerical evidence. Neither method proves that L annihilates Ĝ_X, though the probability of error is estimated as tiny.

**Data and code.** Zenodo, CC0 licence, versioned DOIs: 10.5281/zenodo.5708188 (dimension one), 10.5281/zenodo.5708232 (two), 10.5281/zenodo.5708272 (three), 10.5281/zenodo.5708307 (four). The four-dimensional database is searchable at http://grdb.co.uk/forms/smoothfano4 and through the Graded Ring Database API. The Fanosearch Magma library used is at https://bitbucket.org/fanosearch/magma-core, CC0; Lairez's implementation is at https://github.com/lairez/periods (CeCILL licence).

**Context.** Aggregates data from "Quantum periods for 3-dimensional Fano manifolds" (2016), "Four-dimensional Fano toric complete intersections" (2015), "Quantum periods for certain four-dimensional Fano manifolds" (2020) and Kalashnikov's "Four dimensional Fano quiver flag zero loci" (2019).

**Keywords.** regularized quantum period, Fano manifold, database, Picard–Fuchs operator, Lairez algorithm, ramification defect, mirror symmetry, Zenodo
