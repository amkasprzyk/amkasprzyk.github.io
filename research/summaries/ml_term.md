# Machine learning detects terminal singularities (2024)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Tom Coates, Alexander M Kasprzyk and Sara Veneziale
- Published: Neural Information Processing Systems (NeurIPS) (2024), 67183-67194.
- Links: [PDF](https://kasprzyk.work/research/pdf/ml_term.pdf) (20 pages) · [arXiv:2310.20458](https://arxiv.org/abs/2310.20458) · [NeurIPS proceedings](https://proceedings.neurips.cc/paper_files/paper/2023/hash/d453490ada2b1991852f053fbd213a6a-Abstract-Conference.html)
- Supporting data: [Zenodo](https://zenodo.org/records/10046893)

**Summary.** Uses supervised machine learning to decide whether a ℚ-factorial Fano toric variety of Picard rank two and dimension eight has terminal singularities, that is, is a ℚ-Fano variety. A neural network does so from the weight matrix with 95% accuracy, and is used to generate 100M probably-ℚ-Fano examples as a first sketch of the ℚ-Fano landscape in dimension eight. The paper also proves a combinatorial criterion for terminality in terms of the weight matrix.

**Background.** A Fano toric variety X of Picard rank two and dimension N − 2 is encoded by a 2 × N weight matrix of non-negative integers. Its fan has N rays, whose first lattice points e_1,…,e_N are the vertices of a polytope P.

**Main results.**
- Dataset (§1, §3): ten million ℚ-factorial Fano toric varieties of Picard rank two and dimension eight, balanced between terminal and non-terminal, given by 2 × 10 weight matrices with entries chosen uniformly at random from {0,…,7} (with minor exceptions) and labelled by testing terminality from the fan. Generating and post-processing it took around 30 CPU years.
- Classifier (§4): a multilayer perceptron with three hidden layers, with input the standardised entries of the weight matrix and a train–validate–test split of 4M–1M–5M, attains 95% accuracy on the test split.
- Out-of-sample (§7, §D): the classifier's accuracy falls to 62%, 52% and 50% for entries bounded by eight, nine and ten respectively (balanced sets of 10,000 random examples). On a new balanced dataset of 20 million weight matrices with entries bounded by ten, labelled using Algorithm 1, the same architecture attains 90% accuracy trained on 5M samples and tested on the remaining 15M, and 94% trained on 10M and tested on the remaining 10M.
- Criterion (Proposition 3): for a well-formed weight matrix of a ℚ-factorial Fano toric variety of Picard rank two, the paper proves that the simplex Δ_i spanned by the vertices of P other than e_i is mostly empty (each of its lattice points is a vertex or the origin) if and only if a finite list of conditions holds on the fractional parts of rational numbers computed from the weight matrix.
- Algorithm 1 (§5): the simplices Δ_i indexed by the columns on one side of the sum of the columns form a triangulation of P, so X has terminal singularities if and only if these are all mostly empty. Algorithm 1 tests this on the side with fewer columns; it is approximately 15 times faster than the fan-based test used to label the dataset.
- Landscape (§6, §B): the classifier is used to generate 100M further examples (entries at most seven) that it predicts to be terminal, in under 120 CPU hours, against an estimated 600 CPU years by conventional methods. Plotted using the coefficients A and B of the asymptotics log c_d ∼ Ad − (dim X/2) log d + B of the period sequence (Theorem 4, recalled from "Machine learning the dimension of a Fano variety"), the data appears to fill out a wedge-shaped region bounded by two straight lines, with large overlapping clusters corresponding to different Fano indices.

**Methods.** The labelled data are generated in Magma by rejection sampling; the network is built with PyTorch and scikit-learn. The authors note that the network cannot be doing anything analogous to Algorithm 1, which relies on divisibility relations that standardising the weights destroys, and believe that a simpler criterion exists.

**Data and code.** The datasets and the code that generates them are on Zenodo under a CC0 license (doi:10.5281/zenodo.10046893); all code and the trained models are on BitBucket (https://bitbucket.org/fanosearch/ml_terminality).

**Context.** In Picard rank one a combinatorial formula for terminality exists, in Kasprzyk's "Classifying terminal weighted projective space". The dimension-three analogue of the dataset has only 34 examples: the paper recalls from "Toric Fano threefolds with terminal singularities" (2006) that there are 35 ℚ-Fano toric varieties of Picard rank two in dimension three, one of which has a quotient grading and is excluded.

**Keywords.** ℚ-Fano variety, terminal singularities, toric variety, Picard rank two, weight matrix, neural network classifier, regularized quantum period, Fano index
