# Machine learning the dimension of a Fano variety (2023)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Alexander M Kasprzyk and Sara Veneziale
- Published: Nature Communications, 14 (2023), 5526.
- Links: [PDF](https://kasprzyk.work/research/pdf/ml_dimension.pdf) (28 pages) · [arXiv:2309.05473](https://arxiv.org/abs/2309.05473) · [doi:10.1038/s41467-023-41157-1](https://doi.org/10.1038/s41467-023-41157-1)
- Supporting data: [weighted projective space](https://zenodo.org/record/5790079) · [toric Picard rank 2](https://zenodo.org/record/5790096)

**Summary.** Asks whether the regularized quantum period of a Fano variety X determines the dimension of X. Machine learning models predict the dimension from period data with accuracy 99.99% for weighted projective spaces and 97.7% for toric varieties of Picard rank two, in each case with terminal quotient singularities; the second figure is measured on the 61,164 of the 200,000 toric examples of dimension at least six with standard error below 0.3 for the y-intercept of the fitted linear model. The paper then proves asymptotics for the period coefficients of these two classes of varieties, which imply that the quantum period determines the dimension.

**Main results.**
- Datasets: 150,000 distinct weighted projective spaces (random weights a_1 ≤ … ≤ a_N with a_N ≤ 10N) and 200,000 distinct toric varieties of Picard rank two (random weight matrices with entries between 0 and 5, deduplicated using a normal form of the fan), all with terminal quotient singularities and dimension up to 10.
- Features: writing the regularized quantum period as Σ c_d t^d, the slope and y-intercept of a linear model fitted to (d, log c_d) over the non-zero coefficients computed (about 100,000 terms for weighted projective spaces; every 100th term with 1000 ≤ d ≤ 20,000 for toric varieties).
- Weighted projective spaces: a linear-kernel SVM trained on 10% of the 149,998 examples of dimension three to ten predicts the dimension with accuracy 99.99%.
- Toric varieties: on the 67,443 examples with y-intercept standard error s_int < 0.3, using 70% for training, the supplementary methods report validation accuracy 88.2% for an SVM and 89.4% for a Random Forest Classifier; the main text quotes 87.7% and 88.6%, which Table 4 gives for the 61,164 examples of dimension at least six.
- Neural networks, on those 61,164 examples: an MLP with three hidden layers attains 88.7% using slope and intercept (89.0% in the main text), 97.7% when log c_d for 1 ≤ d ≤ 100 are added as features, and only 62% from those coefficients alone.
- Theorem 5: for X = ℙ(a_1,…,a_N), with a = a_1 + ⋯ + a_N and p_i = a_i/a, the paper proves that the non-zero coefficients satisfy log c_d ∼ Ad − (dim X/2) log d + B as d → ∞, where A = −Σ p_i log p_i and B = −(dim X/2) log(2π) − (1/2) Σ log p_i.
- Theorem 6: for a toric variety of Picard rank two with weight matrix columns (a_i, b_i) summing to (a, b), the paper proves the same asymptotics with p_i = (μ a_i + ν b_i)/(μ a + ν b), where [μ : ν] is the unique root of an explicit homogeneous polynomial with a_i μ + b_i ν ≥ 0 for all i, and with the extra term −(1/2) log(Σ (a_i b − b_i a)^2/(ℓ^2 p_i)) in B, where ℓ = gcd{a, b}. Neither theorem requires a terminality hypothesis.
- Clusters (Proposition 7): for weighted projective spaces the fitted slope is approximately A and the fitted y-intercept approximately B − (9/2) dim X. Plotted for terminal weighted projective spaces with all a_i ≤ 25, the clusters of (A, B) by dimension are linearly bounded (in dimension five, B + (5/2)A ≥ 41/8) but not linearly separable.

**Methods.** Theorem 5 follows from Stirling's formula; Theorem 6 from a Central Limit-type "Local Theorem", generalising the De Moivre–Laplace theorem, which approximates the terms of the closed formula for the period by a rescaled Gaussian. The models are built with scikit-learn; SHAP values show slope and intercept to be substantially more important to the many-feature MLP than any coefficient c_d. The authors note that reading the dimension from the asymptotics is impractical, as the series converge extremely slowly.

**Data and code.** The two datasets and the Magma code that generated them are on Zenodo under a CC0 license (doi:10.5281/zenodo.5790079, doi:10.5281/zenodo.5790096); code to replicate the results is on Bitbucket under an MIT license (https://bitbucket.org/fanosearch/mldim).

**Context.** Gives evidence for the conjecture of "Mirror symmetry and Fano manifolds" that the regularized quantum period determines a Fano variety. Uses period formulas from "Quantum periods for 3-dimensional Fano manifolds" and terminality criteria from "Classifying terminal weighted projective space" and "Bounds on fake weighted projective space".

**Keywords.** regularized quantum period, Fano variety, weighted projective space, toric variety of Picard rank two, terminal quotient singularities, machine learning, asymptotics
