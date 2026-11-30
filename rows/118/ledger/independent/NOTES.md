# Independent checker notes: family 118

Written from `TASK.md` and the six `.tex` files in this directory only. No
other file in the packet or repository was opened.

Run:

    uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 python independent_check.py

Result with no control: every item gets its expected verdict, and the run
prints `RESULT: holds` and exits 0.

    summary_sha256 = 2a63a0ade73da43209eade0901c24f576aec844c17c66da39cb86f55e46771a3

The same hash and result appear under `python -O`. The checker has no
`assert`. Every check goes through an `Item.check(cond, msg)` collector.

Runtime: about 4.2 s of checker time, and about 5.5 s wall time including
uv start-up. Most of it is spent building the d = 2 auxiliary tree, which has
1,629,083 vertices.

## Method choices

General rules:

- Arithmetic is exact. I use Python `int`, `fractions.Fraction` (toy grid,
  coordinates, sizes) and `sympy` (symbolic identities).
- An identity is accepted only if `simplify(expand(lhs - rhs)) == 0`. For
  N01 I also apply `powsimp(force=True)`.
- An inequality is accepted only with a certificate from `nonneg_poly`. The
  helper first shifts each variable to its lower bound (for example
  `d = 1 + y`, `Vp = 2 + x`, `Qn = 3 + y`, `d = 12K + y`). It then forms
  `together()` and splits the result into numerator and denominator. Both
  must have only nonnegative coefficients, and the denominator must have a
  positive constant term. For strict inequalities, the numerator must also
  have a positive constant term.
- No floating point is used anywhere.

Methods by group:

- **Coefficients (E, G01).** I typed the 10 x 13 matrix `DELTA_TYPED` by hand
  from instance.tex:293-300. Columns are in the order Tp, Tm, Srow, Zanc,
  Yanc, Up, Um, Waux, DM, DG, FT, FM, FG. E01 cross-checks the five typed
  role rows against the role membership (`5[s in r] - 1`). I also typed the
  table patterns by hand from instance.tex:171-174.
- **Five-multisets.** I enumerate them as count vectors: a recursive
  generator of 13 nonnegative integers summing to 5, which gives 6188.
- **Toy grid (G04 to G09, N02, F04).** Each tree is a nested dict built
  recursively, holding cells as `Fraction` pairs. Positions, H, theta, b_r,
  beta_e and job cells are dicts keyed by `(e, j)`. Gap checks sort the
  cells and compare neighbours. The disjointness test for half-open test
  intervals checks `right_i <= left_{i+1}` after sorting.
- **Symbolic position algebra (G05, G07).** I use the plain symbol
  X = (R+1)^(e-1) (or (R+1)^(m-1)), with X >= 1 shifted to 1 + x.
- **Inventory (C01, C02, C03, E08).** Each subclass count is built from the
  construction rules of instance.tex:190-257, per label, with symbols d, R,
  Vp = |V(T+)|, Vm = |V(T-)| and P. For example, |R_v| comes from iterating
  over the incident edges, and Zanc = |B_v| = t_v + d|R_v|. Role totals, B
  and the scores are then summed from these counts. Inequalities use the
  shift d, R, P >= 1 and Vp, Vm >= 2.
- **Auxiliary tree (T03, T04, T05).** Flat parent, depth and colour arrays
  are appended phase by phase, exactly as in trees.tex:56-84: spines first,
  then continuation chains. Quota assignment is checked for duplicates.
  Path colour counts are inherited down the array, which is in topological
  order. Pruning keeps the ancestors of chosen leaves. T05 enumerates every
  subset of the positive-depth vertices of both pruned d = 1 trees.
- **L02.** All matchings are enumerated recursively over the six A items,
  where an A item either stays unmatched or takes a free r item of label at
  most its own. E_r, O_A and O_r are recounted directly for every matching
  and every prefix h = 0..3.
- **K04.** Formulas are ordered lists of M clauses. Each clause is an
  ordered triple from {x1, -x1, x2, -x2}, which gives 64 + 64^2 = 4160
  formulas. alpha is found by bitmask search, tau by subset search (a
  separate routine), and MAXSAT by trying all four assignments.
- **Parameter chain (G03, S07, K02, X01).** All of these call one function,
  `d_lower_over_K(rho)`, which is the hypothesis the control changes.
  - G03 requires the bound to satisfy both constraints of instance.tex:35
    and to equal one of them.
  - S07 requires 60/lb <= rho and lb >= 72.
  - K02 requires d_min = lb * K(0) to be a positive integer equal to
    960 K(0).

## Ambiguities and the readings I took

- **Child cell width.** TASK says "the j-th child of a cell with left
  endpoint a at depth ell is [a+4j lambda_ell, ...]". I read ell as the
  depth of the child, as instance.tex:73-75 states ("its jth child at depth
  ell"). The parent sits at depth ell-1. With the other reading, the cells
  would not nest at depth L.
- **Line numbers.** Line numbers for soundness.tex and trees.tex are
  counted within each file. They match the cited content.
- **Formula count in K04.** "Number of formulas" is read as ordered clause
  lists, with repeated clauses allowed (64 for M = 1 and 4096 for M = 2).
- **Depth-ell gaps in G09.** These are checked for ell = 1..L. The two
  roots are checked separately to have gap exactly 3.
- **Integrality of sizes in N02.** (1/5 + gamma p + mu q) D_size is checked
  for every distinct D_geom of the toy grid. The coordinate part nu w D_size
  equals w D_geom, which is integral by the first half of N02.
- **K02 includes a check that d is a natural number.** I added the check
  d_min >= 1 and integral (instance.tex:35, "d in N"). This is why K02 also
  fails under `K-without-c-plus-one`.
- **chain_minimum_over_K.** This value is computed as max{72, 60/rho} from
  constants, so the controls do not change it.

## Negative controls

Each control was run under normal and `-O` mode. Every run exited 1 and
printed `RESULT: fails`, with no traceback.

| Control | Items that fail | Notes |
| --- | --- | --- |
| drop-Tm-Um-equation | E04 | The zero-score set has 7 multisets instead of 4. The extra ones are, for example, {Tm, Zanc, Up, DM, FT}, {Tp, Zanc, Um, DM, FT} and {Srow, Zanc, Um, DM, FM}. E03 still holds for nine equations. |
| row-threshold-72K | G03, S07, K02; X01 changes from `corrected` to `holds` | d_min becomes 72 K(0). |
| K-without-c-plus-one | G02, L01, K02 | K(0) = 0, so d_min = 0 is not in N. |
| mu-scale-ten | E06, E07, N01, N02 | In E07, 10 Q_n mu / gamma becomes 1, so the ratio exceeds 1. In N02, nu D_size is no longer equal to D_geom. |
| R-factor-one | S04, K02 | In S04, the identity with the 97d/2 form fails, and so does the positivity certificate of the excess. |

## Points in the TeX worth flagging (each checked exactly)

- **Threshold quoted in destination row 118 (X01).** The row quotes
  d >= 72K. At rho = 1/8, the bound of instance.tex:35 that actually binds
  is 120K/rho = 960K, so the verdict is `corrected`. For rho = 1/96 the
  binding bound is 11520K.
- **Slack in the threshold.** The soundness chain itself needs only
  d >= max{72K, 12K, 60K/rho}. This follows from soundness.tex:331-335,
  where 60Kn/d <= rho n. So 120K/rho is twice what the chain uses: 480K
  against 960K at rho = 1/8, and 5760K against 11520K at rho = 1/96. This
  is harmless slack, not an error.
- **Nothing found that is false.** Every printed identity and inequality in
  the listed items checked exactly:
  - the excess 97dP/2 + (50d-3)nK + 50d;
  - the bound (d-72K)/8;
  - the size bound 1/1000 + 2/(10^6 P0) + 6/(10^9 P0 Q_n) < 1/30;
  - the ratios 1/100 + 3/(10^5 Q_n) and 3/100;
  - the denominators 10 W^L, 10 W^(L-ell), 1, 10^6 3^n, 1000 and 1;
  - K(0) = 1250000000000000000000025, which lies in [1.25e24, 1.26e24).

## Recorded values

- The aux trees are d=1: L=1, V=3, leaves=2, Dmax=2, and d=2: L=13,
  V=1629083, leaves=699050, Dmax=1024.
- The other values are as printed in the summary. For example,
  conservation_matchings = 1657, key_cases = 18144 and
  toy_cells = 81 1638.
