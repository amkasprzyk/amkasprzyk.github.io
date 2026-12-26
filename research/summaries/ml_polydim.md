# Machine learning the dimension of a polytope (2023)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Johannes Hofscheier and Alexander M Kasprzyk
- Published: In "Machine Learning in Pure Mathematics and Theoretical Physics", World Scientific, 2023, pp. 85-104.
- Links: [PDF](https://kasprzyk.work/research/pdf/ml_polydim.pdf) (13 pages) · [arXiv:2207.07717](https://arxiv.org/abs/2207.07717) · [doi:10.1142/9781800613706_0003](https://doi.org/10.1142/9781800613706_0003) · MathSciNet MR4619160
- Supporting data: [lattice polytopes](https://zenodo.org/record/6614821) · [rational polytopes](https://zenodo.org/record/6614829)

**Summary.** Uses machine learning to recover the dimension and volume of a lattice polytope from its Ehrhart series, with almost 100% accuracy, and the dimension, volume and quasi-period of a rational polytope (quasi-period accuracy up to 95.3%), and proposes mathematical explanations. The same techniques fail to predict the Gorenstein index of a Fano polytope from the Ehrhart series of its polar polytope.

**Background.** The Ehrhart vector of P is (y_0, …, y_1100), where y_m = L_P(m) counts the lattice points of mP; the logarithmic Ehrhart vector consists of the log y_m. The quasi-period ρ of a rational polytope is the minimum number of polynomials needed to express L_P as a quasi-polynomial.

**Main results.**
- Dimension of lattice polytopes (§2.2, §2.4): on 2918 distinct entries with 2 ≤ d ≤ 8 (convex hulls of random lattice points in [−5, 5]^d), a linear support vector machine (SVM) classifier on the first two principal components of the logarithmic Ehrhart vector predicts the dimension with 100% accuracy, which the paper explains by the asymptotics log y_m ∼ d log m + log vol(P); on the full Ehrhart vector the accuracy is 98.7%, on its first 30 principal components 93.7%, and on its first two 43.3%.
- Volume of lattice polytopes (§2.3): linear support vector regression on the Ehrhart vector recovers the normalised volume with R^2 = 1.000 over the full dataset (volumes up to approximately 4.5 million); on the logarithmic Ehrhart vector, restricted to volume less than 10 000, R^2 is 0.432.
- Rational polytopes (§3.1–3.2): on 84,000 distinct entries, 2000 for each (d, ρ) with d ∈ {2, 3, 4} and ρ ∈ {2, 3, …, 15}, the first two principal components of the logarithmic Ehrhart vector again fall into linear clusters by dimension, and regression on the Ehrhart vector predicts the volume with R^2 = 1.000.
- Quasi-period (§3.3–3.4, Table 2): for d = 2, 3, 4 respectively, a linear SVM classifier predicts the quasi-period from the Ehrhart vector with accuracy 80.6%, 94.0% and 95.3%, and from the logarithmic Ehrhart vector with accuracy 79.7%, 85.2% and 83.2%. The proposed explanation is that, in fixed dimension, Ehrhart vectors of given quasi-period k lie in a linear subspace, the kernel of a power of the k-step forward difference operator.
- Gorenstein index (§4): the techniques did not predict the Gorenstein index of a Fano polytope from the Ehrhart series of its polar polytope. Mutation preserves this Ehrhart series but need not preserve the Gorenstein index: the triangles associated with ℙ(a^2, b^2, c^2), for Markov triples (a, b, c), have Gorenstein index abc while the Ehrhart series of the polar polygon is fixed (Example 4.1).

**Methods.** Data are generated in Magma and analysed with scikit-learn, training on 50% of the data. The paper notes that the first principal component alone, responsible for more than 99.999% of the variation, would have hidden the positive results.

**Data and code.** Data and code are on Zenodo (code under MIT, data under CC0): doi:10.5281/zenodo.6614821 (lattice polytopes) and doi:10.5281/zenodo.6614829 (rational polytopes).

**Context.** Cites "Polytopes and machine learning" and "Hilbert series, machine learning, and applications to physics"; the mutation explanation follows "Quasi-period collapse for duals to Fano polygons: an explanation arising from algebraic geometry".

**Keywords.** Ehrhart series, rational polytope, quasi-period, support vector machine, principal component analysis, Gorenstein index, mutation
