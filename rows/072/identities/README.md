# Family 072: exact ledger of the identities in the strict inverse-first-power bound

Filed as a supplement under `rows/072/identities/` following claim [#80](https://github.com/piiiico/openai-math-counterexamples/issues/80).

## Scope

The paper is "A strict inverse-first-power bound for univalent functions"
(openai/math, 24 September 2026,
`preprints/A-strict-inverse-first-power-bound-for-univalent-functions-September-24-2026/build/sections/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). Theorem `thm:main`
(`00-introduction.tex:44-52`) gives constants 0 < epsilon < 1/4 and C with
M_{-1}[f'](r) <= C(1-r)^(-1/4+epsilon) for every normalized univalent f and
every 1/2 <= r < 1. So B_b(-1) < 1/4, and Kraetzer's conjectured spectrum
fails at p = -1. The proof has two kinds of step:

- **Algebra.** The Mobius model and the affine group on the upper half-plane,
  the dyadic form of the operator L^n, the circle-arc geometry of
  `prop:disk`, the averaging identities of `prop:law`, the moments
  E a_F(i) = -beta and E|q_F(i)|^2 = beta(beta+1), the critical map G_F and
  its Jacobian with k^2 E J_F(i) = (4beta-1)(beta+2)/9, the Hessian of the
  potential, the rebasing identities, the transport weights and box
  integrals, and the harmonic barrier.
- **Analysis.** Compactness of the normalized family, the eigenmeasure and
  the affine law, escape and covering arguments, Sard and Borel
  measurability, the index count, the rank pairing, and the strict transport
  inequality.

This packet checks the algebra exactly. `identities.json` is the ledger: 47
items, each with its file:line, the statement as printed, the exact form
checked, the method and the result. It also lists 16 items that are not
checked (the analysis and the citations), with the reason.

## Finding

- **All 47 checked items hold as printed.** No statement needed a
  correction, and no typo or convention difference affects a checked item.
- Highlights:
  - eq:Jacobian: k^2 J_F = k(k-1) + (2k-1)a_F + |q_F|^2 from the derivative
    columns of G_F, and k^2 E J_F(i) = (4beta-1)(beta+2)/9, which is positive
    on (1/4, 1] and zero at 1/4 (exact Sturm count).
  - eq:hessian: the Hessian of log V at a critical point is
    (k/y^2)[[-(k+a), b], [b, k-1+a]], with determinant -(k^4/y^4) J_F and
    trace -k/y^2, for a generic cubic jet.
  - prop:disk: x and y of m^{-1}(r e^{i theta}), dx/dtheta, |x| <= 1,
    1/2 <= y/v <= 4 and dx/dtheta >= 1/16, by explicit nonnegativity
    certificates on r in [1/2, 1], -cos(theta) in [0, 1] (a box that
    contains the arc). The bound 1/16 is far from tight.
  - eq:dyadic: the 2^n affine products are exactly the grid u_j + i v, for
    n = 1..10, and for every n by induction (PROOF.md section 1).
  - G_F(i) = -i/k, the density dx dy/y with mass 2 log 2 on the base box,
    the box integrals 2S log Y and 2(S+NY)(log Y + 2 log N), and their
    iterated limit.
  - The equality barrier: at k = 3/4, J_F = 0 is the circle
    |q + 1/4|^2 = 1/4, b_eps is harmonic, and it lies below u on the box
    boundary.
  - Three small supporting steps: the squeeze n/log(1/(1-r)) -> 1/log 2
    (D02), the finite tail integral 2 pi/c (E07) and the closedness of the
    angle form used with Stokes (C04).
- **Two small observations (not paper claims).**
  - The strip estimate (`01-compact-model.tex:43-45`) holds with C = 64,
    from the lower Koebe bound (PROOF.md section 5). The paper gives no value.
  - The circle in B01 has radius 1/2 for every k. The equality case k = 3/4
    fixes only the centre -1/4 (PROOF.md section 6).

## Relation to the Lean formalization

openai/math `lean/docs/072.md` covers this paper and its companion. Its
comparator challenge `lean/ComparatorChallenges/StrictMeans.lean`
(blob `176d7298`, the same at the pin and at openai/math HEAD `3344da5`)
states `OAI.StrictInverseFirstPower.main`. The statement has three parts:
the uniform bound with 0 < epsilon < 1/4 for every normalized univalent f
and every 1/2 <= r < 1, `boundedSpectrum (-1) < 1/4`, and the failure of
Kraetzer's formula. The solution module is `OAI.Analysis.StrictMeans.Main`,
built from 94 files under `lean/OAI/Analysis/StrictMeans/`. The
mathcommunity comparator replay of 25-26 October 2026
(https://github.com/mathcommunity/oai-math-revised/tree/main/checks/comparator-2026-10-26,
`results.tsv` row `StrictMeans accepted`, `logs/StrictMeans.log`) reports
"Lean default kernel accepts the solution" with only `propext`,
`Quot.sound` and `Classical.choice`. We read the challenge statement against
`thm:main` and found that it matches: the same normalization, the mean over
[-pi, pi], the same r range and the same piecewise prediction. This is an AI
reading, not a proof.

So the theorem already has a kernel-checked proof. This ledger does not add
confidence in the theorem. It adds an executable check that the **printed
displays of the written paper** are correct as printed: a reader of the TeX
can trust each of the 47 identities without re-deriving it. The Lean
development proves the theorem by its own route, so it does not certify the
TeX displays. A typo in a printed formula would not break the Lean build,
but it would fail here. We did not compare the Lean intermediate lemmas with
the TeX.

## Method

Two implementations agree on one canonical summary (47 verdicts and 13
value lines) by SHA-256.

1. `check.py` (sympy 1.14.0; the ledger is generated by
   `tools/make_ledger.py`) works as follows:
   - holomorphic maps are undefined functions F0, F1 = F0', ... with
     declared derivatives, so the formal complex chain rule applies, and
     arguments are expanded before cancellation (PROOF.md section 3);
   - real-coordinate statements (gradients, Laplacians, Hessians) use
     generic cubic jets with symbolic real and imaginary parts (PROOF.md
     section 2);
   - trigonometric identities are reduced modulo cos^2 + sin^2 - 1;
   - inequalities use explicit nonnegativity certificates;
   - the dyadic items use exact Gaussian rationals (`Fraction` pairs).
2. `independent/independent_check.py` was written by a separate Claude agent
   from the TeX and a specification (`independent/TASK.md`), without access
   to `check.py`. It uses different methods (see `independent/NOTES.md`).

   - holomorphic maps are generic polynomials (a cubic jet for local
     identities, a global quartic for the rebasing identities) in real
     coordinates, with no sympy `Function`;
   - P02 and P04 use rigorous interval arithmetic (`mpmath.iv`) with an
     adaptive subdivision of the (r, theta) region, not certificates;
   - the dyadic items use `Fraction` pairs and its own multiset comparison.

   Its controls fail on exactly the same items as those of `check.py`.
   They are recorded in `logs/controls/` and in `verification.json`.

Six negative controls each break one hypothesis. Each must exit 1 under
`python3` and `python3 -O`:

| control | change | items that fail in `check.py` |
| --- | --- | --- |
| `k-unshifted` | k = (beta+1)/3 in place of (beta+2)/3 (02:102) | K02, E04, E06 (2k - 1 = -1/6 at beta = 1/4), J03, J04, C03, B01 |
| `moment-sign` | d|Q|/dy = -|Q| a/y (02:120) | K04, K05, J03, J04 |
| `r-from-zero` | r in [0, 1) in prop:disk | P04 (dx/dtheta = 0 at r = 0) |
| `G-plus` | G_F = F + iyF'/k (04:12) | J01, J02, J03, J04, C02, C03, H01, H02, T03, B01 |
| `cell-shift-one` | right translation by 1 + i in place of 2 + i (02:54) | L02 |
| `barrier-cos-pi` | cos(pi x) in place of cos(pi x/2) in b_eps (06:23) | B02, B03 (harmonicity and the printed side values; not a counterexample to b_eps <= u) |

## Reproduce

```sh
JOBS=6 bash reproduce.sh     # needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python -m unittest -q test_check
```

`reproduce.sh` does the following:

- checks `source/SHA256SUMS` and that `independent/` holds the same TeX;
- runs the unit tests in both modes;
- compares both outputs with `output.txt`, `independent/output.txt` and the
  summary hash pinned in `check.py`;
- runs all 24 control runs and compares each stdout with `logs/controls/`.

`check.py` takes about 7 to 11 s and the independent implementation about 18 to 29 s (single runs on the recorded 12-thread machine). The final `JOBS=6` run of `reproduce.sh` took about 106 s. The recorded interpreter is CPython 3.13.15.
Branch coverage of `check.py` under the unit tests is in `logs/coverage.txt`
(96%; the misses are failure branches).

## Sources

`source/` holds the paper's seven section files, `build/main.tex` and the
paper `README.md` at `fd4aeeb`, with `SHA256SUMS`, and the openai/math
Apache-2.0 license (`LICENSE-openai-math`).
`source/build/sections/00-introduction.tex` is the destination row's pin: row
072 `source_sha256` is `d3b4c9ea...29aed0`. Every pinned file has the same
blob at openai/math HEAD `3344da5` (checked 2026-11-30). `independent/` holds
copies of the section files, and `reproduce.sh` compares them.

## Prior work

- The kernel-checked Lean formalization and the mathcommunity comparator
  replay (above) cover the theorem.
- We found no other audit of this paper. JJardine919/openai-math-audit
  skipped the papers with Lean (its `reviews/rank_072.json` is a different
  paper, family 364). kusasyu36/openai-math-audit and
  acprk/openai-math-remarks have no entry for 072 (checked 2026-11-30).

## Limitations

- This checks the algebra, not the theorem. The analysis steps are ledger
  items N01 to N16.
- Some items are checked for generic jets or a finite range; PROOF.md gives
  the arguments that extend the dyadic, jet, Function-calculus and
  certificate items. L03 and E05 check their integral identities on finite
  families of test functions only. The independent implementation checks
  the rebasing identities for a generic quartic F, which is evidence for, not
  a proof of, the identity for every holomorphic F; `check.py` checks them
  in the formal holomorphic calculus.
- Some items record exponent bookkeeping or a definitional substitution
  (for example 2^-beta rho = 1 in L03, the quarter radius in E06, and the
  cube rearrangement in C03). The ledger says so in each `verified_form`.
- L01 checks the resolvent algebra of `prop:law` in two exact 2x2 positive
  models, not for the operator on C(K). That algebra uses only positivity
  and the series, so the models test the displayed relations, not the
  existence of the eigenmeasure.
- The two implementations share one statement specification
  (`independent/TASK.md` transcribes the formulas). So their agreement checks
  the computations, not the transcription. The transcription was compared
  item by item with the TeX in the AI review (`REVIEW.md`).
- No novelty is claimed. AI review is not human review.

## Attribution

Alexander Richard Towell (`queelius`, ORCID 0000-0001-6443-9897), with
Anthropic Claude (Claude Code). One separate OpenAI Codex review is recorded
in `REVIEW.md`. The paper and its argument are by OpenAI; the Lean
formalization is in openai/math, and its comparator replay is by
mathcommunity/oai-math-revised.
