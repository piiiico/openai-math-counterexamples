# Independent checker task: family 118, the bin-packing parameter chain

You are writing an independent verification program. Work only in this
directory. Read only the TeX files here (copies of `build/source/` of
"Additive hardness and unbounded configuration gaps in bin packing",
openai/math commit fd4aeeb: `instance.tex`, `trees.tex`, `soundness.tex`,
`consequences.tex`, `introduction.tex`, `completeness.tex`) and this file.
Do not look for, or read, any other checker or any file outside this
directory.

Write `independent_check.py` and `NOTES.md`. Run it with

    uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 python independent_check.py

Rules:

- Exact arithmetic only: integers, `fractions.Fraction`, `sympy.Rational`,
  exact symbolic identities that reduce to 0. Inequalities need an exact
  certificate (for example: after substituting x = lower_bound + y with
  y >= 0, a polynomial with nonnegative coefficients; or an explicit
  decomposition). No floating-point verdicts.
- No `assert` in verification logic (identical behaviour under `python -O`).
- Print the canonical summary below, then `summary_sha256 = <hex>` (SHA-256
  of the UTF-8 summary text, from the first line through `end` and its
  newline), then `# negative control: <name or None>`, then
  `RESULT: holds` (exit 0) or `RESULT: fails` (exit 1). Every item's
  verdict must equal the expected verdict listed below for `holds`.
- Support `--negative-control NAME` for the controls at the end. Under a
  control the affected items must get verdict `fails` (not a traceback),
  and the program must print `RESULT: fails` and exit 1.
- Keep the runtime under about 2 minutes.

## Method requirement (independence)

Write your own code from the TeX. Some suggestions that differ from the
obvious route: represent subclass coefficient vectors as a matrix you build
from the printed equations by parsing nothing (type them from the TeX by
hand), enumerate five-multisets by counting vectors (13 nonnegative integers
summing to 5) rather than `combinations_with_replacement`, build trees as
nested dicts or by explicit level counts, and prove symbolic inequalities by
your own certificates. Say in NOTES.md what you chose.

## Canonical summary format

    family118 canonical summary v1
    source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
    <ID> <verdict>          one line per item, in the order listed below
    value <key> <text>      one line per value key, keys sorted by Python's
                            sorted() on the key string
    end

Verdicts are `holds`, `fails` or `corrected`. Fractions print as `p/q`
(integers as `p`). Value texts are specified exactly below; do not add
spaces.

## Conventions

Line numbers refer to the TeX files. `P0 = 100^11`,
`K = 25(c+1)(1+5P0)` (instance.tex:34). Thirteen subclasses and roles
(instance.tex:156-180): X = {Tp, Tm, Srow}, A = {Zanc, Yanc},
U = {Up, Um, Waux}, D = {DM, DG}, F = {FT, FM, FG}. The ten count equations
and coefficients delta_0..delta_9 and the score p(i) = sum_j 100^j delta_j(i)
are as in instance.tex:290-307 (role equations first, in the order
X, A, U, D, F; then the five displayed subclass equations in order).
gamma, mu, nu as in eq. (item-size), instance.tex:316-323, with Q_v = 3^v.

"Toy grid": all 81 tuples (Ds, L, R, m) with each of Ds, L, R, m in
{1, 2, 3}. For a toy: both trees are complete Ds-ary trees of depth L
(root at depth 0); g = 1/(16(R+1)^m); lambda_ell = g/(100(Ds+1))^ell;
Delta = lambda_L/10; root cells [0,1] (plus) and [4,5] (minus); the j-th
child (j = 1..Ds) of a cell with left endpoint a at depth ell is
[a + 4j lambda_ell, a + (4j+1) lambda_ell]; positions (e, j) for
1 <= e <= m, 1 <= j <= R, all incident to the one label considered
(deg = m); H, theta, b_r, beta_e as in instance.tex:53-60; job cells
[b_r - Delta, b_r].

## Items (ID, location, what to verify; expected verdict `holds` unless stated)

- G01 instance.tex:34,309-311. P0 = 100^11 and |p(i)| <= 4 sum_{j=0}^{9}
  100^j < P0 for every subclass. value `primary_abs_bound` = 4 sum 100^j.
- G02 instance.tex:34 and the destination row text "K = 25(1+5P_0) ~
  1.25e24" at c = 0. Verify K(0) = 25(1+5P0) and 1.25e24 <= K(0) < 1.26e24,
  and K(c) = 25(c+1)(1+5P0) symbolically. value `K_c0` = K(0).
- G03 instance.tex:35 with rho = 1/8 (consequences.tex:10) and rho = 1/96
  (consequences.tex:78). The lower bound max{72K, 120K/rho} in units of K;
  also verify that 120K/rho >= 72K exactly when 0 < rho <= 5/3. value
  `d_min_over_K` = `rho=1/8:<a> rho=1/96:<b>`.
- G04 instance.tex:108-111. 4Ds+1 < 100(Ds+1) for all Ds >= 1, and
  (4Ds+1)/(100(Ds+1)) < 1/25, and g/25 < 1/10 (g <= 1/32).
- G05 instance.tex:118-125. Symbolic in R and X = (R+1)^(e-1): successive
  H steps within an edge and across the edge boundary both equal X =
  theta_e + 1; theta_{e+1} - theta_e = R X = H_{e,R} + 1.
- G06 instance.tex:99-103. Exhaustively for 1 <= R <= 5, 1 <= m <= 4: both
  bounds of eq. (coordinate-order) for all pairs, with equality of the
  second for f = e+1.
- G07 instance.tex:89,126. H_r <= R(R+1)^(m-1) - 1 < (R+1)^m symbolically
  (R >= 1, (R+1)^(m-1) >= 1), and b_r in [1/2, 9/16) for every position of
  every toy.
- G08 instance.tex:93-94,130-141. lambda_1 + 2(lambda_1/10) = (6/5)lambda_1
  <= 3g/500 < g for all Ds >= 1; and on every toy: Delta < g <= 1/16,
  Delta <= lambda_ell/10, lambda_ell + Delta <= (11/10)lambda_ell <
  3 lambda_ell, lambda_1 + Delta < g - Delta.
- G09 instance.tex:83-104. On every toy: every child cell inside its
  parent; every nonroot cell in the first tenth of its root cell; adjacent
  depth-ell cells across both trees (sorted) have gaps >= 3 lambda_ell and
  > lambda_ell + Delta; adjacent job cells have gaps >= g - Delta and
  > lambda_1 + Delta; the half-open test intervals (leaf cells of both trees
  and job cells) are pairwise disjoint. value `toy_cells` = `81 <N>`, N the
  total number of tree cells (both trees) summed over the grid.
- C01 instance.tex:196-263. Inventory counts for the graphs K4, P3 (path
  1-2-3), K3 plus an isolated vertex 4, and the star K_{1,4} (center 1),
  with symbolic d, R, |V(T+)|, |V(T-)|, P: t_v >= P + 2d, J_v = dR deg(v),
  t_v + J_v - P >= 2d + J_v, and for every integer 0 <= k <= n the
  length-one stocks fit (dk <= #Up, d(n-k) <= #Um), all under d, R, P >= 1
  and |V(T+)|, |V(T-)| >= 2.
- C02 instance.tex:264-271. For the same graphs: each role total equals
  B = sum_v (t_v + 2J_v); sum_v J_v = 2dmR; the labelled roles X, A, D have
  per-label totals t_v + 2J_v.
- C03 instance.tex:391. B = nt + 4dmR with t = d(|V(T+)|+|V(T-)|) + P.
- E01 instance.tex:303-311. Every coefficient |delta_j| <= 4. value
  `max_abs_coefficient`.
- E02 instance.tex:341-342. Over all five-multisets of subclasses: role
  totals lie in [-5, 20] and the other totals in [-5, 5]. value
  `total_ranges` = `role <min> <max> sub <min> <max>` (attained extremes).
- E03 instance.tex:342-347. Over all five-multisets: total p = 0 iff all
  ten totals are 0. value `five_multisets` = number of multisets.
- E04 instance.tex:332-333,349-356. The five-multisets with total p = 0 are
  exactly the four table patterns. value `zero_score_multisets`.
- E05 instance.tex:355-356. Each table pattern has one item per role and
  satisfies all ten equations.
- E06 instance.tex:358-364. gamma P0 + mu 2Q_n + nu 6 equals the printed
  1/1000 + 2/(10^6 P0) + 6/(10^9 P0 Q_n), which is < 1/30 for Q_n >= 3;
  1/5 -+ 1/30 = 1/6, 7/30.
- E07 instance.tex:365-371. (10 Q_n mu + 30 nu)/gamma = 1/100 +
  3/(100000 Q_n) < 1 for Q_n >= 3; 30 nu/mu = 3/100. value `scale_ratios`
  = 30 nu/mu.
- E08 instance.tex:337,378-384. For the C01 graphs, total primary score of
  the inventory is 0 and total secondary score is 0 (symbolically).
- E09 instance.tex:434-443. For 1 <= n <= 7 and all label triples:
  3^vX + 3^vD - 2*3^vA <= 0 implies vX <= vA and vD <= vA; equality iff all
  three are equal.
- N01 instance.tex:393-402. Symbolic: g D_geom, lambda_ell D_geom,
  Delta D_geom are the integers 10 W^L, 10 W^(L-ell), 1 (W = 100(Ds+1));
  gamma, mu, nu times D_size/D_geom are 10^6 3^n, 1000, 1.
- N02 instance.tex:399-402. On every toy: every coordinate value that
  occurs (tree cell endpoints and their negatives, baselines, lambda_ell,
  Delta, job cell endpoints and negatives, key coordinates -b_r - beta_e,
  beta_e and beta_e + Delta, 0, +-1) times D_geom is an integer; and for
  n = 1..5, every subclass and every q in {0, 3^v, -2*3^v} (1 <= v <= n),
  (1/5 + gamma p + mu q) D_size is an integer and nu D_size = D_geom.
- L01 instance.tex:420-431. 25c + 5(25c P0) = 25c(1+5P0) < K for all
  integers c >= 0.
- L02 instance.tex:445-457. Model: labels {1,2,3}, two A items and two
  role-r items per label; enumerate every set of disjoint (A item, r item)
  pairs whose r label is <= the A label. For every such set and every
  prefix S = {1..h}, 0 <= h <= 3: E_r(S) = O_A(S) - O_r(S) <= O_A(S).
  value `conservation_matchings` = number of such sets (including empty).
- F01 instance.tex:480-490,511-513. Kind M coordinate sum equals h - z,
  short and long rows; h <= b for nonnegative lengths and Delta.
- F02 instance.tex:488-490. #{h <= a} = #{b <= a} + #{h <= a < b}
  pointwise for h <= b, on a small grid of halves and quarters.
- F03 instance.tex:495-499,517-519. Kind G coordinate sum equals the left
  side of eq. (key-feasibility), all four short/nonpermit cases.
- F04 instance.tex:500-504,519-534. On every toy, for all key positions r,
  row positions r', edges f and both indicator values: r' > r or f > e
  implies sum >= g - Delta > 0; sum <= 0 implies r' <= r and f <= e; at
  r' = r, f = e feasibility iff short or permit; a feasible long row at its
  exact position uses a permit or an earlier edge. value `key_cases` =
  number of cases.
- T01 trees.tex:61-64,100-104. sum_{j=1}^{i} 2^(j-1) = 2^i - 1 symbolically
  and for 1 <= i <= 63.
- T02 trees.tex:74-76,110-116. For 1 <= i < N <= 39: the continuation count
  1 + sum_{j=i+1}^{N} 2^(j-1) equals 2^N - 2^i + 1 and exceeds the remaining
  budget.
- T03 trees.tex:56-89,124-130. Build the auxiliary tree of the lemma for
  d = 1 and d = 2 (2d-1 phases). Verify all leaves have depth L, each depth
  1..L gets one quota, and at each depth the red and blue counts both equal
  p_ell. value `aux_trees` =
  `d=1:L=<L>,V=<vertices>,leaves=<leaves>,Dmax=<max children> d=2:...`.
- T04 trees.tex:132-156. For d = 1, 2: every root-to-leaf path has exactly
  2d-1 coloured vertices; both path families are nonempty; after pruning,
  no vertex above depth L becomes a leaf, marks per depth are <= p_ell, and
  every retained path has >= d marks.
- T05 trees.tex:37-45, d = 1 only: exhaustively, no pair of markings within
  the combined quota hits both trees, and separate markings exist.
- S01 soundness.tex:59-90. (B+d-3K) - (B+3K) = d - 6K; 2dN' - (dN'-3K) =
  dN' + 3K.
- S02 soundness.tex:217-240. The xi-correction rearrangement and the chain
  d - 3K - xi - (d-u) = u - xi - 3K >= d - x - 9K.
- S03 soundness.tex:287-290. d - d/8 - 9K - 3d/4 = (d - 72K)/8.
- S04 soundness.tex:296-301. With R = 100(P+nK+1): both printed forms of
  the excess, and positivity for d >= 1, P, n, K >= 0.
- S05 soundness.tex:319. d >= 72K implies d - 6K > d/8 (K >= 1).
- S06 soundness.tex:333-348. 6Kn/(d/8) = 48Kn/d; dk/(d-6K) - k =
  6Kk/(d-6K) <= 12Kn/d for 0 <= k <= n, d >= 12K, K >= 1.
- S07 soundness.tex:308-310,349. 12Kn/d + 48Kn/d = 60Kn/d, and 60K/d <=
  rho at d = the G03 bound for rho = 1/8 and 1/96. value
  `chain_minimum_over_K` = `rho=1/8:<a> rho=1/96:<b>` where a, b are
  max{72, 60/rho}, the smallest d/K the soundness chain itself uses.
- K01 consequences.tex:10-16. Minimum vertex cover of K4 by exhaustion;
  k + rho n with k = 2, rho = 1/8, n = 4; it is < tau. value `K4` =
  `tau=<tau> k+rho*n=<value>`.
- K02 consequences.tex:10-13, instance.tex:35,44. R = 100(P+4K+1) for K4,
  and the minimal d at c = 0, rho = 1/8 equals 960 K(0). value
  `d_min_c0_rho_1_8` = that d.
- K03 consequences.tex:36-38,48-49,70-72,78. 7/8 + 1/16 = 1 - eta for
  eta = 1/16; 1/96 < eta/3; (2+eta)M = k + (eta/3)n for n = 3M, k = 2M.
- K04 consequences.tex:41-67. All formulas with M in {1,2} clauses, each
  clause three literal slots from {x1, -x1, x2, -x2} (ordered, repeats
  allowed): the slot graph (clause triangles plus complementary-literal
  edges) satisfies alpha = MAXSAT and tau = 3M - MAXSAT. value
  `clause_graphs` = number of formulas.
- X01, expected verdict `corrected`. Destination row 118 quotes
  "d >= 72K (instance.tex:33-37)". Compute the binding bound of
  instance.tex:35 at rho = 1/8; print `corrected` if it is larger than 72K,
  `holds` if equal. value `row_threshold` = `row=72K paper_binding=<x>K`.

## Negative controls

- `drop-Tm-Um-equation`: drop the fifth subclass equation N_Tm - N_Um = 0
  (nine equations). E04 must fail.
- `row-threshold-72K`: use d >= 72K as the whole lower bound. G03, S07,
  K02 must fail and X01 must change verdict.
- `K-without-c-plus-one`: K = 25c(1+5P0). G02 and L01 must fail.
- `mu-scale-ten`: mu = gamma/(10 Q_n). E06, E07, N01 must fail.
- `R-factor-one`: R = P + nK + 1. S04 and K02 must fail.

Other items may also fail under a control; report which in NOTES.md.
