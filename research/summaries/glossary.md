# Research glossary

Last updated: 2026-12-26.

[Research summaries](https://kasprzyk.work/research/summaries/index.md)

Standard notions that recur in the summaries. Notions specific to one paper are explained in that paper's Background paragraph.

#### Varieties and singularities

- **Fano variety.** A normal projective variety X, here always over ℂ, whose anticanonical divisor −K_X is ℚ-Cartier and ample. A Fano manifold is a smooth Fano variety. Fano varieties of dimension two are called del Pezzo surfaces, and those of dimension three and four are often called Fano 3-folds (threefolds) and 4-folds. The degree of X is (−K_X)^n, where n = dim X.
- **Terminal, canonical and log terminal singularities.** Three classes of mild singularities from the minimal model program, each contained in the next. They are defined by the discrepancies of the exceptional divisors of a resolution: all positive (terminal), all non-negative (canonical), or all greater than −1 (log terminal). On a surface, terminal points are smooth, canonical singularities are the Du Val singularities, and log terminal singularities are the quotient singularities. A log del Pezzo surface is a del Pezzo surface with at worst log terminal singularities.
- **Gorenstein, ℚ-Gorenstein, ℚ-factorial.** For the varieties considered here, X is Gorenstein if K_X is Cartier, and ℚ-Gorenstein if some multiple of K_X is Cartier; the smallest positive r with rK_X Cartier is the Gorenstein index. X is ℚ-factorial if every Weil divisor has a positive multiple that is Cartier.
- **ℚ-Fano variety.** In most of these papers, a Fano variety with ℚ-factorial terminal singularities. Usage in the literature varies, and a summary says what is meant when it matters.
- **Picard rank.** The rank ρ of the Picard group; also called the Picard number.
- **Fano index.** For a Fano manifold, the largest integer r such that −K_X = rH for some divisor H. For singular varieties the papers say in which group of divisor classes the divisibility is taken.
- **Cyclic quotient singularity 1/r(a_1,…,a_n).** The quotient of ℂ^n by the group of r-th roots of unity, where ε acts by multiplying the i-th coordinate by ε^{a_i}.
- **Weighted projective space ℙ(a_0,…,a_n).** The quotient of ℂ^{n+1} minus the origin by ℂ^× acting with weights a_0,…,a_n. Repeated weights are abbreviated with exponents: ℙ(1^5,2) = ℙ(1,1,1,1,1,2). X_d ⊂ ℙ(a_0,…,a_n) denotes a hypersurface of weighted degree d, and X_{d_1,d_2} a complete intersection of two hypersurfaces of degrees d_1 and d_2.
- **Fake weighted projective space.** A ℚ-factorial toric variety of Picard rank one; equivalently, the quotient of a weighted projective space by a finite abelian group acting freely in codimension one. The order of the group is the multiplicity. In dimension two these are fake weighted projective planes.
- **ℚ-Gorenstein (qG) deformation.** A flat deformation in which the canonical divisor of the total space is ℚ-Cartier. A T-singularity is a quotient surface singularity that admits a qG-smoothing; a singularity is qG-rigid if it has no non-trivial qG-deformations.

#### Toric varieties and lattice polytopes

- **Toric variety.** A normal variety containing an algebraic torus (ℂ^×)^n as a dense open subset, such that the action of the torus on itself extends to the whole variety. It is described by a fan of cones in N_ℚ = N ⊗ ℚ, where N ≅ ℤ^n is a lattice; M = Hom(N, ℤ) is the dual lattice.
- **Lattice polytope.** The convex hull of finitely many points of a lattice. Lattice polytopes are considered up to unimodular equivalence, that is, up to the action of GL_n(ℤ), together with lattice translations when no point is distinguished. A rational polytope has vertices with rational coordinates.
- **Fano polytope.** A full-dimensional lattice polytope P ⊂ N_ℚ with the origin in its strict interior and with primitive vertices. The cones over the faces of P form a fan, the spanning fan, whose toric variety X_P is Fano; every toric Fano variety arises in this way, and Fano polytopes up to unimodular equivalence correspond to toric Fano varieties up to isomorphism. X_P has terminal singularities exactly when the only lattice points of P are its vertices and the origin (P is a terminal Fano polytope); canonical singularities exactly when the origin is the only interior lattice point (a canonical Fano polytope); it is Gorenstein exactly when P is reflexive; ℚ-factorial exactly when P is simplicial; and smooth exactly when the vertices of each facet form a basis of N (a smooth Fano polytope). X_P is a fake weighted projective space exactly when P is a simplex. A Fano polygon is a two-dimensional Fano polytope, also called an LDP-polygon; these correspond to the toric log del Pezzo surfaces.
- **Dual polytope, reflexive polytope.** The dual (polar) of a polytope P containing the origin in its interior is P* = {u ∈ M_ℚ : ⟨u, v⟩ ≥ −1 for all v ∈ P}, also written P^∨. A lattice polytope P is reflexive if P* is also a lattice polytope (Batyrev). There are 16 reflexive polygons, 4,319 reflexive polytopes of dimension three and 473,800,776 of dimension four, the last two classified by Kreuzer and Skarke.
- **Newton polytope.** For a Laurent polynomial f, the convex hull of the exponents of the monomials of f.

#### Ehrhart theory

- **Ehrhart polynomial.** For a lattice polytope P of dimension n, the number L_P(m) of lattice points in the dilation mP is a polynomial in m of degree n. For a rational polytope it is a quasi-polynomial: a polynomial whose coefficients are periodic functions of m.
- **Ehrhart series, δ-vector.** The generating function Σ_{m≥0} L_P(m) t^m of a lattice polytope equals (δ_0 + δ_1 t + … + δ_n t^n)/(1 − t)^{n+1}; the vector (δ_0,…,δ_n) is the δ-vector, also called the h*-vector. It is palindromic, meaning δ_i = δ_{n−i} for every i, exactly when P is, up to translation, reflexive (Hibi).

#### Mirror symmetry for Fano varieties

- **Quantum period.** For a Fano manifold X, a power series G_X(t) = 1 + Σ_{d≥2} c_d t^d whose coefficients are certain genus-zero Gromov–Witten invariants of X. The regularised quantum period is Ĝ_X(t) = 1 + Σ_{d≥2} d! c_d t^d; it satisfies a differential equation called the (regularised) quantum differential equation.
- **Classical period, period sequence.** For a Laurent polynomial f, the power series π_f(t) = Σ_{d≥0} c_d t^d in which c_d is the constant term of f^d; the sequence (c_d) is the period sequence of f.
- **Mirror.** In these papers a Laurent polynomial f is called a mirror to (or mirror partner of) a Fano variety X if the classical period of f equals the regularised quantum period of X.
- **Mutation.** A birational change of variables on the torus, of a special form related to cluster transformations, that takes a Laurent polynomial f to another Laurent polynomial; it preserves the classical period. There is a corresponding combinatorial operation on Fano polytopes. Laurent polynomials or polytopes joined by a sequence of mutations are mutation-equivalent. The definitions are in "Minkowski polynomials and mutations" (2012).
- **Toric degeneration.** A flat family whose general fibre is the variety in question and whose special fibre is a toric variety.

#### Graded rings

- **Graded ring, Hilbert series.** For a variety X with an ample divisor A, the graded ring R(X, A) = ⊕_{m≥0} H^0(X, mA) and its Hilbert series P(t) = Σ_{m≥0} h^0(X, mA) t^m. A set of generators of R(X, A) embeds X in a weighted projective space, and the codimension of X refers to such an embedding.
- **Basket.** The collection of quotient singularities of X that enters the orbifold Riemann–Roch formula; together with a small number of integer invariants it determines the Hilbert series.
- **Graded Ring Database (GRDB).** An online database at http://www.grdb.co.uk of graded rings in algebraic geometry and of classifications of toric varieties and lattice polytopes. Several papers refer to polytopes and Hilbert series by their ID in this database.

#### Software

- **Magma.** The computational algebra system used for many of the computations in these papers.
- **PALP.** Kreuzer and Skarke's software package for analysing lattice polytopes.
