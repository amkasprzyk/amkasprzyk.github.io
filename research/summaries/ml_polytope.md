# Polytopes and machine learning (2023)

Last updated: 2026-12-26.

These summaries were prepared with AI assistance and checked against the papers. The papers themselves are authoritative; consult the linked PDF for precise statements, hypotheses and proofs.

[Research summaries](https://kasprzyk.work/research/summaries/index.md) · [Glossary](https://kasprzyk.work/research/summaries/glossary.md) · [All summaries](https://kasprzyk.work/research/llms.txt)

- Authors: Jiakang Bao, Yang-Hui He, Edward Hirst, Johannes Hofscheier, Alexander M Kasprzyk and Suvajit Majumder
- Published: International Journal of Data Science in the Mathematical Sciences, 1 (2023), no. 2, 181-211.
- Links: [PDF](https://kasprzyk.work/research/pdf/ml_polytope.pdf) (38 pages) · [arXiv:2109.09602](https://arxiv.org/abs/2109.09602) · [doi:10.1142/S281093922350003X](https://doi.org/10.1142/S281093922350003X) · [MathSciNet MR4852465](https://mathscinet.ams.org/mathscinet-getitem?mr=4852465)

**Summary.** Uses supervised machine learning, mostly neural networks, to predict invariants of Fano polygons and of three-dimensional canonical Fano polytopes from their Plücker coordinates. Volume is learnt well, and for polygons better from Plücker coordinates than from vertices; dual volume is learnt less well, the Gorenstein index is not learnt, and reflexivity is classified with accuracy up to 0.813. The results are experimental; a relation between Plücker coordinates and volume is conjectured.

**Background.** The Plücker coordinates of a d-dimensional lattice polytope P with n vertices are the maximal minors of the integer kernel of the d × n matrix of vertices. They are GL(d, ℤ)-invariant, depend on the ordering of the vertices (at most n! choices), and determine P up to GL(d, ℤ) when the vertices generate ℤ^d, as assumed.

**Main results.**
- Datasets (§3): 26958 Fano polygons whose vertices generate ℤ^2, of Gorenstein index at most 30, with n = 3, 4, 5, 6 vertices (277, 7041, 16637, 3003 respectively), augmented to 80874 inputs by (at most) 3 randomly chosen distinct Plücker representations each; and the 674688 three-dimensional canonical Fano polytopes, augmented to 6744246 data points by (at most) 10 each, of which 800000 random samples are used.
- Polygon volume (Table 4.1): networks trained separately for each n predict the volume (range 511) from Plücker coordinates with mean absolute error (MAE) between 0.209 (triangles) and 3.359 (hexagons), against 4.941 to 14.947 from the flattened list of vertices; from Plücker coordinates the accuracy within ±0.05 × range is 1.000 for n ≤ 5 and 0.997 for n = 6.
- Other polygon invariants (Table 4.2): from Plücker coordinates the MAE is between 0.642 and 1.181 for the dual volume (range 15.16) and between 4.632 and 5.710 for the Gorenstein index (range 29). The paper concludes that dual volume is learnt well, the codimension (defined via the Hilbert basis of the cone over the dual polytope) with some success, and that the Gorenstein index could not be learnt.
- Inverse problem (Table 4.4): the same architecture predicts the final Plücker coordinate of a polygon (range 173) from the remaining coordinates and the volume, with MAE between 0.295 and 3.169 and accuracy within ±0.05 × range between 0.971 and 1.000.
- Three-dimensional volume (§4.3.1): with 800000 samples, 90% used for training, a multilayer perceptron predicts the volume V (4 ≤ V ≤ 72) with MAE 1.680 and accuracy 0.936 within ±4 (Table 4.5). On the 36487 samples with Plücker coordinates of length 10, training on 4500 gives MAE 0.305 and accuracy 1.000 within ±2 (Table 4.8); a model first trained on 12000 polygon data points and then on 4800 three-dimensional ones gives MAE 0.301 (Table 4.19).
- Three-dimensional dual volume (Table 4.11): with 720000 training samples and 4 ≤ V_{dual} ≤ 72, the MAE is 2.590 and the accuracy within ±5 is 0.890; fixing the input length to 10 does not improve the predictions.
- Reflexivity (Table 4.16): on a balanced set of the 42943 data points from the 4319 reflexive polytopes and 42943 from non-reflexive ones, 90% used for training, random forest, multilayer perceptron and convolutional network classifiers attain accuracy between 0.706 and 0.813, the highest from the convolutional network on one-hot encoded Plücker coordinates.
- Embedding (§4.4): in multi-dimensional scaling projections of the Plücker coordinates, polytopes of smaller volume lie closer to the centre. The paper conjectures a map f from the union of the Grassmannians G(n − d, n) to ℝ, p ↦ x, with V ∼ |x| + 1, where V is the volume of the polytope with Plücker coordinates p (Conjecture 4.1).

**Methods.** Polygons are handled by dense feed-forward networks with 4 dense layers of 64 neurons and 5-fold cross-validation; three-dimensional polytopes by a multilayer perceptron with one hidden layer of 100 perceptrons on zero-padded Plücker coordinates. Accuracy is the proportion of test predictions within the stated tolerance; range is the difference between the largest and smallest values in the dataset. Embeddings use scikit-learn and Yellowbrick.

**Data and code.** The data and Python scripts are at https://github.com/edhirst/PolytopeML.git; the three-dimensional polytopes come from the GRDB database (http://www.grdb.co.uk/forms/toricf3c).

**Context.** The three-dimensional dataset is the classification from "Canonical toric Fano threefolds".

**Keywords.** lattice polytopes, Plücker coordinates, machine learning, neural networks, Fano polygons, canonical Fano polytopes, dual volume, reflexive polytopes
