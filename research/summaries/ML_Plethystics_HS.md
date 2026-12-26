# Hilbert series, machine learning, and applications to physics (2022)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Jiakang Bao, Yang-Hui He, Edward Hirst, Johannes Hofscheier, Alexander M Kasprzyk and Suvajit Majumder
- Published: Physics Letters B, 827, 136966 (2022).
- Links: [PDF](https://kasprzyk.work/research/pdf/ML_Plethystics_HS.pdf) (10 pages) · [arXiv:2103.13436](https://arxiv.org/abs/2103.13436) · [doi:10.1016/j.physletb.2022.136966](https://doi.org/10.1016/j.physletb.2022.136966) · MathSciNet MR4385221

**Summary.** Shows that simple machine learning methods recover geometric data from the Taylor coefficients of a Hilbert series (HS): on randomly generated "fake" HS, neural networks predict embedding weights to mean absolute error (MAE) about 1, classify the Gorenstein index and dimension with accuracy above 0.9 from low-order coefficients, detect the Gorenstein property and complete intersections, and separate fake HS from those of three-dimensional ℚ-Fano varieties.

**Background.** Form (1) of an HS is P(t)/∏(1 − t^{p_i})^{q_i} (p_i the ambient weights, q_i their multiplicities); form (2) is P̃(t)/(1 − t^j)^{dim+1}, where j is the Gorenstein index, and its numerator is palindromic if the coordinate ring is Gorenstein. "Real" HS are candidates conjecturally associated to three-dimensional ℚ-Fano varieties with Fano index one; "fake" HS are random rational functions of these forms (numerator degree d, coefficients a_i, s denominator factors).

**Main results.**
- Weights (Table I): for ∼10,000 fake HS of form (1) with d = 3, s = 3, |a_i| ≤ 10, p_ℓ ≤ 10, a regression network predicts the weights (with multiplicity) with MAE 1.94 ± 0.11 from the coefficients of orders 0 to 100 and 1.04 ± 0.12 from orders 1000 to 1009.
- Gorenstein index and dimension (Table II): for ∼10,000 fake HS of form (2) with d = 5, |a_i| ≤ 50, j ≤ 5, dim ≤ 5, a classifier network attains accuracy 0.934 ± 0.008 for j and 0.995 ± 0.005 for dim from orders 0 to 100, but 0.780 ± 0.018 and 0.865 ± 0.024 from orders 1000 to 1009 (log-normalised; 8711 HS).
- Gorenstein property (Table III): on equally many fake HS of form (2) with and without palindromic numerator (d = 9, |a_i| ≤ 50, j = 5, dim + 1 = 6), a binary classifier attains accuracy 0.844 ± 0.087 from orders 0 to 100 and 0.954 ± 0.043 from orders 1000 to 1009.
- Real versus fake: on ∼29,000 real HS from the GRDB and as many fake HS with parameters drawn from distributions fitted to the real data, accuracy exceeds 0.99 for both ranges of orders; the authors note that fake and real coefficients differ by orders of magnitude, possibly making this far easier.
- Complete intersections (Table IV): on 10,000 fake HS of complete intersections in projective space and 10,000 fake non-complete-intersection HS, obtained from such HS by adding or subtracting a binomial in the numerator, principal component analysis of quotients of successive Taylor coefficients followed by a random forest, trained on 10% of the data, gives accuracy 0.806 ± 0.016 from orders 0 to 100 and 0.965 ± 0.003 from orders 0 to 300; against real non-complete intersections, ∼0.8.

**Methods.** The first four investigations use feed-forward networks with 4 hidden dense layers of 1024 neurons, in Keras with the TensorFlow backend; results are averages over 5-fold cross-validation (10-fold for complete intersections), with standard error.

**Data and code.** Scripts and datasets are at https://github.com/edhirst/HilbertSeriesML.git; the real HS come from the Graded Ring Database (http://www.grdb.co.uk/) and the Fano 3-fold database on Zenodo (https://doi.org/10.5281/zenodo.5820338).

**Context.** The real HS are those constructed by Altınok–Brown–Reid and in "Kawamata bounds for Fano threefolds and the Graded Ring Database". The motivation is the plethystic programme in physics.

**Keywords.** Hilbert series, machine learning, plethystic programme, Gorenstein index, complete intersection, ℚ-Fano threefolds
