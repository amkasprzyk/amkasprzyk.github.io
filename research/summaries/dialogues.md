# Computation and data in the classification of Fano varieties (2026)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Gavin Brown, Tom Coates, Alessio Corti, Tom Ducat, Liana Heuberger and Alexander M Kasprzyk
- Published: In "Nankai Symposium on Mathematical Dialogues", Springer, 2026, pp. 93-108.
- Links: [PDF](https://kasprzyk.work/research/pdf/dialogues.pdf) (11 pages) · [arXiv:2211.10069](https://arxiv.org/abs/2211.10069) · [doi:10.1007/978-981-19-2328-9_11](https://doi.org/10.1007/978-981-19-2328-9_11) · [MathSciNet MR5089195](https://mathscinet.ams.org/mathscinet-getitem?mr=5089195)

**Summary.** A survey of computation and database methods in the classification of Fano varieties over ℂ, chiefly ℚ-Fano threefolds (ℚ-factorial terminal singularities), for which there is as yet no classification. It reviews classical constructions and the mirror-symmetry approach via Laurent polynomials, proposes a programme combining them, reports initial experiments and tabulates predicted numbers of deformation families. It contains no theorems.

**Main points.**
- Recalls that the Graded Ring Database (http://www.grdb.co.uk) records the possible Hilbert series of ℚ-Fano threefolds (strictly, of Mori–Fano threefolds), each realised by zero, one or many deformation families, and that classical constructions are comprehensive only in low codimension: exactly 95 families of quasismooth weighted hypersurfaces and 85 of codimension-two weighted complete intersections.
- Recalls the conjecture, cited from Coates–Kasprzyk–Pitton–Tveiten (2021), that mirror symmetry gives a one-to-one correspondence between deformation-equivalence classes of Fano varieties with ℚ-factorial terminal locally toric singularities that admit a toric degeneration and mutation-equivalence classes of rigid maximally mutable Laurent polynomials (rigid MMLPs).
- Reports that initial experiments indicate ∼15% of the 674,688 three-dimensional canonical Fano polytopes support at least one rigid MMLP, giving approximately 8300 mutation-equivalence classes, the majority in quite high codimension.
- Gives two examples that mirror symmetry methods alone are not expected to find: X_66 ⊂ ℙ(1,5,6,22,33), whose Givental/Hori–Vafa mirror has Newton polytope a simplex with 43,680 interior lattice points, well beyond current classification methods; and X_{12,14} ⊂ ℙ(2,3,4,5,6,7), which has dim H^0(X, −K_X) = 0 and so can never deform to a toric variety.
- Proposes a hybrid approach (Section 9): list the possible Hilbert series by graded ring methods; for each candidate H(t), classify rigid MMLPs supported on Fano polytopes P whose dual P* has Ehrhart series H(t), predicting the number of deformation families and their toric degenerations; then construct each family by deformation, Laurent inversion or unprojection.
- Predicts (Table 1) 1, 1, 1, 3, 7, 11, 11, 4, 0 deformation families of ℚ-Fano threefolds Y^(i) ⊂ ℙ(1,1,1,1,1,2,…,2) in codimension i + 1, i = 0,…,8, arising by successively unprojecting i planes in a quartic threefold; at a coarse level the final zero matches an observation of Brown–Ducat that a quartic threefold can contain at most seven planes meeting only pairwise in points.

**Methods.** Rigid MMLPs are sought, up to mutation, on classified Fano polytopes. The authors state that analysis beyond particular cases will require cluster-scale computation and database methods (thousands of deformation families, hundreds of thousands of polytopes).

**Context.** Draws on "Kawamata bounds for Fano threefolds and the Graded Ring Database", "Canonical toric Fano threefolds", "Maximally mutable Laurent polynomials" and "Laurent inversion"; points to "Mirror symmetry, Laurent inversion and the classification of ℚ-Fano threefolds" for a substantial step in the proposed direction.

**Keywords.** Fano variety, ℚ-Fano threefold, classification, mirror symmetry, Graded Ring Database, Hilbert series, unprojection, maximally mutable Laurent polynomial, Fano polytope
