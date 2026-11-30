# Family 050: exact ledger of the algebra behind the quadric-surface counterexample

Filed as a supplement under `rows/050/algebra/` following claim [#74](https://github.com/piiiico/openai-math-counterexamples/issues/74).

## Scope

The paper is "Ample rank-two bundles on the quadric surface without
Griffiths-positive metrics" (openai/math, 24 September 2026,
`preprints/ample-rank-two-bundles-on-the-quadric-surface-without-griffiths-positive-metrics-September-24-2026/build/sections/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). Theorem `thm:main`
(`01-introduction.tex:23-32`) gives a rank-two bundle G on
S = P1 x P1 such that every E_m = f_m^* G (x) O(1,1) is ample, while E_m
has no strictly Griffiths-positive metric for all m >= m_0. The proof has
two kinds of steps:

- **Explicit algebra.** The following steps are explicit computations:
  - the matrices A, B (`lem:matrix-data`);
  - the three graphs and their six nodes (`lem:graph-divisor`);
  - the exponent b = 24 that makes the gluing descend (`prop:construction`);
  - the local basis and the kf identity;
  - the bidegrees and the filtration of `prop:ampleness` (Prop 3.1), with
    its very-ampleness range n - 1 >= 3m;
  - the twist algebra;
  - several identities in Sections 4 and 5: the trace example, the
    polarization identities, the curvature sign, the Levi determinant, the
    mass 2 pi b and the order-three argument.
- **Analysis and scheme theory.** The rest of the proof uses descent,
  cohomology vanishing, closed immersions, the plurisubharmonic limit, the
  seminorm curvature measure and the measure-theoretic obstruction.

This packet checks the explicit algebra exactly. `identities.json` is the
ledger: 43 checked items, each with its file:line, the statement as printed,
the exact form checked, the method and the result. It also lists 10 items
that are not checked (N01 to N10), with the reason.

## Finding

- **All 43 checked items hold.** The 39 manuscript items hold as printed.
  A05 is a consistency check that the paper does not state, and X01 to X03
  are our observations, not manuscript claims. No statement needed a
  correction, and no typo or convention difference affects a checked item.
- **Matrix data** (Q(i, sqrt2, sqrt3), exact):
  - det A = det B = 1, tr A = tr B = 1, tr(A^{-1}B) = -sqrt2 and
    tr(AB) = 1 + sqrt2 (also by the Cayley-Hamilton route);
  - the orders of A, B and A^{-1}B are 6, 6 and 8, A^3 = B^3 = -I, and the
    projective orders are 3 and 3;
  - AB has discriminant 2 sqrt2 - 1 > 0 and trace > 2, so it has two
    distinct positive real reciprocal eigenvalues;
  - A and B have no common eigenline.
- **Graphs:** each pair of graphs meets at exactly the two fixed points of
  M^{-1}N, each with multiplier (the ratio of the eigenvalues) different
  from 1. The six points are distinct, and none lies on the third graph.
- **b = 24:** at each of the six nodes, N v = lambda M v with lambda^24 = 1.
  The node eigenvalues have orders {6, 6, 6, 6, 8, 8}. So 24 is the least b
  for which this gluing works (X02), and a smaller common choice such as 12
  fails at the A^{-1}B nodes.
- **Prop 3.1 (outside the Lean scope):**
  - K1 = (21m, -3m), K2 = (-3m, 21m), K = (18m, 18m) and
    O(D~) = (3m, 3m);
  - iterating the two exact sequences reproduces the printed list of
    n + 1 factors in order (n = 2..40);
  - their sum is n(n+1)/2 c1(V) for every even n;
  - the twisted bidegrees are as printed;
  - every entry is nonnegative for every m >= 1, every even n with
    n - 1 >= 3m and every j, by an exact certificate (PROOF.md section 2);
  - the range is exactly the nonnegativity range of this argument: at
    j = 0 one entry is n - 1 - 3m (X03).
- **Local algebra:**
  - k = de - hf and f generate the kernels;
  - (e, k) and (e^2, ke, k^2) are bases (determinants -h and -h^3);
  - kf = (d/h) ke - (1/h) k^2;
  - e^a k^(r-a) is a basis of Sym^r V with determinant (-h)^(r(r+1)/2),
    for r = 1..8.

## Method

Two implementations agree on one canonical summary (43 verdicts and 8
value lines) by SHA-256.

1. `check.py` (sympy 1.14.0; the ledger is written by
   `tools/make_ledger.py`) works as follows:
   - It does the matrix and node items in a hand-written field class for
     Q(i, sqrt2, sqrt3). Each element has 8 `Fraction` coordinates; the
     inverse is the product of the 7 nontrivial Galois conjugates over the
     rational norm.
   - Real signs are decided in Q(sqrt2) by squaring.
   - Eigenvalues are found among the 24th roots of unity, which all lie in
     the field.
   - Multipliers are Moebius derivatives in an affine chart.
   - Bidegrees are linear expressions in m, n and j over QQ, and the
     filtration is a recursion that follows eq. (symmetric-first) and
     eq. (symmetric-second).
   - Sections 4 and 5 use sympy with Wirtinger variables as independent
     symbols.
2. `independent/independent_check.py` was written by a separate Claude agent
   from the TeX and a specification (`independent/TASK.md`), without access
   to `check.py`. Its methods are in `independent/NOTES.md`.

Five negative controls each break one hypothesis. Each must exit 1 under
`python3` and `python3 -O`:

| control | change | items that fail in `check.py` |
| --- | --- | --- |
| `b-12` | b = 12 in place of 24 | B01, B02, B03 ((A^{-1}B)^12 = -I), A01, A02, A03, A05, A06, O03, X02 |
| `s-conjugate` | s replaced by its complex conjugate | M01, M03, M04, M05, M06, M09, G02, G03, B01, B02, B03, X01, X02 |
| `range-n-ge-3m` | Prop 3.1 range n >= 3m in place of n - 1 >= 3m | A07 (m = 2, n = 6, j = 0 gives the coordinate -1), X03 |
| `drop-gamma-B` | D = Gamma_I u Gamma_A | G01, G03, A01, A02, A03, A05, A06, X01, X02, X03 |
| `twist-P-n` | W = Sym^n V (x) P^n | A06, A08, X03 |

Under `s-conjugate`, tr(A^{-1}B) = 1 + sqrt2 and tr(AB) = -sqrt2. So
A^{-1}B becomes hyperbolic, and its two fixed points need
sqrt(2 sqrt2 - 1), which is not in Q(i, sqrt2, sqrt3). G02, G03 and X01
fail partly because those points are not computed. B01, B02, B03 and X02
fail for the mathematical reason: no power of A^{-1}B is I. The independent
implementation's failure lists are in `verification.json`. They differ
slightly, because its items are coded differently.

## Reproduce

```sh
JOBS=6 bash reproduce.sh     # needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python -m unittest -q test_check
```

`reproduce.sh` does the following:

- checks `source/SHA256SUMS` and the row's pin of `01-introduction.tex`;
- runs the unit tests in both modes;
- compares both outputs with `output.txt`, `independent/output.txt` and the
  summary hash pinned in `check.py`;
- runs all 20 control runs and compares each stdout with `logs/controls/`.

`check.py` takes about 28 s and the independent implementation about 23 s
(single runs on the recorded 12-thread machine, including uv start-up). The
final `JOBS=6` run of `reproduce.sh` took 281 s; the 23 unit tests, run
twice in the background, take most of it. The recorded interpreter is
CPython 3.13.15.

## Sources

`source/` holds the following, with `SHA256SUMS`:

- the six section files, `paper.tex` and `README.md` of the paper at
  `fd4aeeb`;
- openai/math `lean/docs/050.md`;
- the openai/math Apache-2.0 license.

`source/01-introduction.tex` is the destination row's pin: row 050's
`source_sha256` is `2bb9d1a0...aa68868`. Every file is byte-identical at
openai/math HEAD `3344da5` (same blobs, checked 2026-11-30).

## Prior work and what this adds

- **Lean.** openai/math formalizes the theorem: its comparator statement is
  `lean/ComparatorChallenges/QuadricBundles.lean`, and `lean/docs/050.md`
  describes the scope. mathcommunity's comparator replay
  (https://github.com/mathcommunity/oai-math-revised/blob/main/checks/comparator-2026-10-26/logs/QuadricBundles.log)
  records "Lean default kernel accepts the solution". That is a
  kernel-checked proof of the theorem as stated in Lean.

  The Lean statement is existential in G. So the comparator does not pin
  the printed matrices, b = 24 or the graph divisor. `lean/docs/050.md` also
  excludes the very-ampleness result for all admissible even exponents, so
  Prop 3.1's range n - 1 >= 3m is not formalized.

  This packet checks the printed data and that range exactly. It does not
  replay the Lean.
- **Other audits.** No executable or hand audit of row 050 was found:
  - JJardine919/openai-math-audit (https://github.com/JJardine919/openai-math-audit)
    skipped the papers with Lean;
  - neither kusasyu36/openai-math-audit nor acprk/openai-math-remarks has
    a 050 entry.

## Limitations

- This checks the algebra, not the theorem. The following are outside
  scope (ledger items N01 to N10):
  - descent at the nodes;
  - Hartshorne's framework;
  - H^1 vanishing and global generation;
  - the closed immersions;
  - all of Section 4's analysis and Section 5's measure theory;
  - the ineffective m_0;
  - the literature claims.
- A03 and A04 iterate the filtration for n <= 40. General n rests on the
  symbolic identities in A03, A05 and A06 and on the certificate in A07
  (PROOF.md).
- A08 is line-bundle bookkeeping in Pic P(V). The Veronese and Segre
  immersions themselves are N04.
- The two implementations share one statement specification
  (`independent/TASK.md`), so their agreement checks the computations, not
  the transcription. The transcription was compared with the TeX in the AI
  review (`REVIEW.md`).
- No novelty is claimed. AI review is not human review.

## Attribution

Alexander Richard Towell (`queelius`, ORCID 0000-0001-6443-9897), with
Anthropic Claude (Claude Code). One separate OpenAI Codex review is recorded
in `REVIEW.md`. The paper and its argument are by OpenAI.
