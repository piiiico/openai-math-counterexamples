# Independent check: methods and judgement calls

Written from `TASK.md` and `../source/*.tex` only. Run it with
`uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py`.
A normal run takes about 5 s. Every verdict is exact. The script uses no
`assert`, so `python -O` gives the same output.

## Methods

- **Field.** `Q8` is a hand-written flat 8-dimensional representation of
  Q(i, sqrt2, sqrt3) over `Fraction`. Its basis is i^a sqrt2^b sqrt3^c, and
  multiplication uses XOR of index bits. The inverse is the product of the
  7 nontrivial Galois conjugates divided by the rational norm. Complex
  conjugation is the automorphism i -> -i.
- **Square roots.** `q8_sqrt` works down the tower Q(i)(sqrt2)(sqrt3). For
  x = p + q g with g^2 = d, it uses u^2 = (p +- sqrt(p^2 - d q^2))/2 and
  v = q/(2u), and it returns `None` if x is not a square in the field.
- **Signs.** The sign of a real element of Q(sqrt2, sqrt3) is decided by
  rational `isqrt` interval enclosures of sqrt2, sqrt3 and sqrt6, refined
  until the interval excludes 0. Exact zero is tested first.
- **No trigonometric input.** e^{i pi k/12} is not typed in. The script
  solves u^2 - u + 1 = 0, takes two square roots to get a primitive 24th
  root zeta, and checks that the 24 powers are distinct and zeta^24 = 1, so
  they are all the 24th roots of unity. It then sorts them by argument with
  exact half-plane and cross-product sign tests. So `a = e^{i pi/3}` is
  index 4, and e^{3i pi/4} is index 9.
- **Fixed points and nodes.** These come from the binary quadratic
  det[Mx, Nx] = 0, solved with `q8_sqrt`. The script does not use
  eigenvectors from the printed eigenvalues. lambda is read off from
  Nv = lambda Mv and then checked as a root of the characteristic
  polynomial of M^{-1}N. The multiplier is the quotient-rule derivative of
  the Möbius map in the affine chart that contains the point.
- **No common eigenline (M10).** Two methods: the 2x2 commutator criterion
  det(AB - BA) != 0, and a direct test that no fixed point of A is fixed
  by B (and the reverse).
- **Filtration (A03).** The script walks the residual (twist, r) through
  the two short exact sequences, using formal classes over the generators
  (L1~, L2~, D~). It compares the result with the printed list for
  n = 2..40, then checks the bidegree identity symbolically in j, n and m.
- **A07 certificate.** Each printed entry is a polynomial in m, n and j
  with bilinear terms mj and mn. The script substitutes one of two
  "charts" of nonnegative slack variables:
  - m = 1 + mu, j = iota, n = 2 iota + 2 + sigma, which encodes j < n/2;
  - m = 1 + mu, j = iota, n = 3m + offset + tau, which encodes the
    hypothesis.

  An entry is certified if, in some chart, every coefficient is
  nonnegative. This test is sufficient, not necessary. A grid check over
  m <= 12 and even n <= 80 is added.
- **A05.** The sum uses `sympy.summation`, with n = 2N symbolic.
- **F03 / F04.** A generic rank-2 metric jet
  h = I + (order-2 and order-3 Hermitian jets) is built in independent
  variables zeta and zetabar, with generic holomorphic s = s0 + s1 zeta +
  s2 zeta^2. The dual metric is (h^{-1})^T, computed by adjugate over det.
- **A09.** Pullback is substitution on bihomogeneous forms. deg f_m is the
  number of distinct roots of z^m - 2 times that of w^m - 3, each found as
  the degree of the square-free part.
- **F01.** For m | 24, the roots of y^m = x = c^m (c = 1 + 2i) are
  c * zeta over all zeta in the 24th roots of unity with zeta^m = 1. There
  are exactly m of them, which is all the roots. |x|^{2/m} = |c|^2 because
  |c|^2 > 0 and (|c|^2)^m = |x|^2.
- **O03.** sympy gives the density and the integral 1/2. The form factor
  i dz^dzbar = 2 dx^dy comes from i * det[[1, i], [1, -i]].

## Judgement calls

- **Ordering in L04, L05, L06.** The determinant sign depends on basis
  order. L04 and L06 use the column order e^r, e^{r-1}k, ..., k^r against
  e^r, e^{r-1}f, ..., f^r. L05 uses the columns (kf, ke) in the coordinates
  (ke, k^2), which gives +1/h. The paper does not fix an order. The
  reversed order gives -1/h, which is harmless because only "unit" matters.
- **F04.** "Opposite sign" is checked as v^* C_dual v = -(vbar)^* C (vbar).
  The dual quadratic at v equals minus the original quadratic at the
  conjugate vector. That is the precise meaning of the statement.
- **A08.** O_{P(V (x) P)}(1) = O_{P(V)}(1) (x) pi^*P is entered as the
  standard rule, not derived. Only the twist bookkeeping is computed.
- **Formal identities.** O02, L02's rank-one scalar identity, F02 and F05
  are identities of generic symbols, so they are close to tautological.
- **G01.** The per-form bidegree (1,1) is structural, because the form
  det[y, Mx] is bilinear. Only the vanishing on the graph, nondegeneracy
  and the count of graphs are computed.
- **Field artifact in the s-conjugate control.** With s replaced by its
  conjugate, A^{-1}B has trace 1 + sqrt2, and its fixed points need
  sqrt(2 sqrt2 - 1), which is not in Q8. So the failures of G02, G03, X01
  and X02 there come partly from the eigenlines leaving the field
  (`fixed_points` returns `None`), and not only from the mathematics. The
  control still fails through M01, M03, M04, M05, M06, M09 and B01, which
  are genuine.

## Weak items

The weak items are A08, O02, F02, F05, G01's bidegree, and the "order-3
permutation" part of O04. Each one checks bookkeeping or a generic
identity, not a computed property of the specific data.

## Paper statements

No checked statement was found false. The determinant signs above are
correct only for a stated basis order, which the paper leaves implicit.

## Update 1 (2026-11-29)

This update applies UPDATE 1 of `TASK.md`, which followed the AI review.
The normal-run hash did not change:
`4f395268c4716c0ed2200832a6a272f896e02c211ca60ed4201deb833a58aaff`.

- **B02, B03.** These now fail unless every pair of graphs contributes
  exactly two computed nodes (`all_pairs_complete`). Before, under
  `s-conjugate`, the pair (A, B) had no fixed points in Q8, so it was
  silently skipped and both items held. B02 also tests (M^{-1}N)^b = I for
  each pair, which covers both eigenvalues. B03 tests (N^{-1}M)^b = I.
- **`min_common_b`.** This is now the least b <= 199 with (M^{-1}N)^b = I
  for every pair, computed from matrix powers. It is `none` if no such b
  exists. It no longer depends on the computed node eigenvalues.
- **`node_lambda_orders`.** This now prints `incomplete` when some pair does
  not contribute two computed nodes.
- **A07.** The certificate and the grid now use the factors of W derived
  from the active configuration (b, the number of graphs, the twist).
  Before, they used the printed formulas. All coordinates are tested,
  including both coordinates of the last factor K^{n/2}.
- **X03.** This item already used the derived factors, so it is unchanged.

Effect on the controls: `s-conjugate` now also fails B02 and B03, and
prints `node_lambda_orders incomplete` and `min_common_b none`.
`drop-gamma-B` now prints `min_common_b 6`, from the single pair (I, A).
X02 still fails there because 6 != 24. The other controls' failed-item
lists are unchanged.
