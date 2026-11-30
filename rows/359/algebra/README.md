# Family 359: exact ledger of the metric, curvature and pinching algebra

Filed as a supplement under `rows/359/algebra/` following claim [#81](https://github.com/piiiico/openai-math-counterexamples/issues/81).

## Scope

The paper is "A negatively pinched Kahler threefold without bounded
holomorphic coordinates" (openai/math, 25 September 2026,
`preprints/A-negatively-pinched-Kahler-threefold-without-bounded-holomorphic-coordinates-September-25-2026/build/sections/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). The main theorem
(`01-introduction.tex:39-49`) gives a contractible domain M in C^3 with a
complete Kahler metric whose real sectional curvatures lie in [-B, -A],
A > 0, and with no bounded holomorphic coordinates. Sections 07-09 prove
the curvature bounds for the Hartogs metric of the potential
lam psi - log(1 - e^phi |w|^2):

- **Section 07** gives the smooth and logarithmic forms of the metric and
  the gradient bounds used for completeness.
- **Section 08** computes the full curvature tensor in a gauged frame
  (Proposition curv:tensor, eq. (curv:tensor-identity)) and reduces the
  sectional curvature of a real two-plane to Gram quantities a_P, b_P, m_P
  and the matrix Xi.
- **Section 09** proves the algebraic Lemma pinch:algebra, the uniform
  negativity for large lam (Lemma pinch:positivity), and both curvature
  bounds, with the limiting range [-2, -1/2] inside -3 <= K <= -1/4.

This packet checks the explicit algebra exactly. `identities.json` is the
ledger: 44 checked items, each with its file:line, the statement, the exact
form checked, the method and the result. It also lists 17 items that are
not checked (the analysis and the base construction), with the reason.

## Finding

- **All 44 checked items hold.** No statement needed a correction, and no
  typo or convention difference affects a checked item.
- **Metric (07).** The following hold for a generic weight phi:
  - the smooth form hatg = G + e^phi/(1-t)^2 theta (x) thetabar;
  - the log form with q = x(1+x) = t/(1-t)^2;
  - the axis form at w = 0;
  - |d[-log(1-t)]|^2 = t and |dpsi|^2 = |z|^2;
  - the gradient convention |grad f|_g^2 = 2|df|^2 for g = 2 Re hatg, on
    C^1, C^2 and C^3.
- **Curvature (08).** The following hold:
  - F' = x, F'' = q, F''' = q(1+2x) and F'''' = q(1+6x+6x^2) (08:111);
  - the third and fourth derivative tables (08:126-153), including the
    claimed vanishings;
  - -q(1+6x+6x^2) + q(1+2x)^2 = -2q^2;
  - the remaining blocks R_{i jbar 0 0bar} = -D and R_{0 0bar 0 0bar} = -2;
  - the T_4 and T_3 formulas;
  - eq. (curv:tensor-identity) for all 81 components, with generic jets of
    h through order four;
  - the D bounds (1+x)h <= D <= (1+2x)h for lam >= the eigenvalues of h,
    with the exact identities D - (1+x)h = x h G^{-1}(lam I - h) and
    (1+2x)h - D = q h G^{-1} h;
  - the G^{-1} bounds;
  - H_T = -(1/2) T Xi Xi for a generic Kahler-Hermitian tensor on C^3;
  - H_{S_P} = a_P + 3 b_P^2;
  - the Gram identities m_P = tr(adj(A) B) and a_V = b_V^2;
  - the Xi norms (with the printed sign + 2 b_I b_V);
  - eq. (curv:negative-numerator);
  - the zero-section tensor;
  - the disk normalization (real Gaussian curvature -2).
- **Pinching (09).** The following hold:
  - the model plane (4 + 4 + 4 - 12 = 0, Xi_mix = 0);
  - the identities in eq. (pinch:imaginary-bound) and (3/4)(1-tau)^2;
  - the norms 2(1 +- tau) and 4|b_E|;
  - the scaling of a, b and Xi under a real basis change;
  - the square-completion identities behind eq. (pinch:square) and 09:120
    (the inequalities of that chain are N11, not checked);
  - sufficiency of the equality configuration (u_H, sigma i u_H; y,
    -sigma i y): it gives P_h(2h) = 0 with b_E b_V = -2 h(u,u)^2 < 0 and
    vanishing mixed blocks, and the same orientation gives P_h(2h) > 0
    (the necessity direction that the proof uses is N12, not checked);
  - the absorption squares at 09:220;
  - the ratio E/h and (1+2x)/sqrt(q) = sqrt(4 + 1/q);
  - the two-case bound at 09:333-342;
  - the metric and D limits;
  - K = -(1/2)(1 + 3b^2/a) in [-2, -1/2], with both endpoints attained;
  - the interval containment [-2, -1/2] inside [-3, -1/4] with margins 1
    and 1/4 (the bound on K_g itself is N09).
- **Explicit constants (not named in the TeX).** The TeX only asserts that
  constants c1 > 0 and C1 < infinity exist (09:281). These values work:
  - C1 = 1/4 in sqrt(4 + 1/q) <= 2 + C1/x^2, for every x > 0;
  - c1 = min(c, 1) in sqrt(q) d/(lam + x d) >= c1 x/(lam + x).
- **Observation (not a paper claim, PROOF.md section 6).** The gauge
  condition s_ik = 0 (08:34) is needed for the derivative tables, not for
  the tensor identity. Pure second-order terms in the weight are a
  holomorphic coordinate change that is the identity to first order, so
  all 81 curvature components are unchanged. The `gauge-pure-second`
  control shows this: C03 and C04 fail, while C09 keeps holding.

## Relation to the Lean formalization

openai/math `lean/docs/359.md` and the comparator challenge
`lean/ComparatorChallenges/PinchedKahler.lean` (blob `8f554747`, the same at
the pin and at openai/math HEAD) state three theorems:

- `OAI.PinchedHartogs.main_theorem`;
- `OAI.PinchedHartogs.controlled_potential`;
- `OAI.PinchedHartogs.metric_transfer`.

They are proved in `OAI.Geometry.Kahler.Main`. `MetricTransfer` says that
for 0 < c <= C there is lam0 such that, for every phi with the chart
controls and every lam >= lam0, the Hartogs domain is contractible, the
metric is Kahler and complete, and there exist A, B with -B <= K <= -A < 0.
The challenge defines sectional curvature as
(Re T(u,u,v,v) - Re T(u,v,u,v)) / (2 realArea), which is
eq. (curv:sectional). It uses the curvature convention of
eq. (curv:coordinate-formula).

The comparator run of 25-26 October 2026 by mathcommunity/oai-math-revised
(`checks/comparator-2026-10-26/logs/PinchedKahler.log`, at their commit
`a6ec047`) accepted the challenge. That run checked the same challenge and
config blobs and allowed only `propext`, `Quot.sound` and
`Classical.choice`. So the curvature bounds are kernel-checked as an
existence statement, under the challenge's definitions.

What this ledger adds:

- an exact, line-by-line audit of the identities and inequalities as
  **printed in the TeX**, which a reader can compare with the paper (the
  public Lean statement names none of them);
- two independent executable implementations that agree by hash;
- the explicit constants C1 = 1/4 and c1 = min(c, 1);
- the gauge-invariance observation;
- negative controls that show which printed values are load-bearing.

It does not add to the certainty of the main theorem beyond the Lean
result. It does not check whether the Lean statement matches the paper.

## Method

Two implementations agree on one canonical summary (44 verdicts and 10
value lines) by SHA-256
(`1d1f07cd1ad0b218b58e338254ecb324aa0060243437f3be1df5ce0fe92e3061`).

1. `check.py` (sympy 1.14.0; the ledger is generated by
   `tools/make_ledger.py`) works as follows:
   - The tensor items use an exact degree-4 Taylor model of
     lam psi + F(s) at the gauged point, with Wirtinger symbols and generic
     jet symbols (no reality constraint). It uses F(s0 + delta) =
     sum F_k delta^k/k! with the printed F_k and reads the derivatives off
     as coefficients (PROOF.md section 1).
   - The curvature comes from eq. (curv:coordinate-formula), with the
     inverse convention of 08:67-70. The vertical normalization uses a
     symbol for sqrt(q).
   - The Gram, Xi and S-contraction items use complex sympy expressions in
     real symbols.
   - Each inequality is reduced to a quotient of polynomials with
     nonnegative coefficients, after an explicit positive substitution
     (PROOF.md section 4).
2. `independent/independent_check.py` was written by a separate Claude agent
   from the TeX and a specification (`independent/TASK.md`), without access
   to `check.py`. It uses different methods (see `independent/NOTES.md`):
   - it differentiates -log(1 - t0 e^{V + Vbar + phit}) directly, without
     the F_k table;
   - it computes the Gram and Xi items in real arithmetic, with Hermitian
     forms split as S + iW.

Six negative controls each break one hypothesis or printed value. Each must
exit 1 under `python3` and `python3 -O`:

| control | change | items that fail in `check.py` |
| --- | --- | --- |
| `fourth-derivative-5x` | F'''' = q(1+5x+6x^2) | C01, C05, C06 (R_{0 0bar 0 0bar} != -2), C09 |
| `gauge-pure-second` | weight with pure second-order terms (violates 08:34) | C03, C04 (C09 still holds, see the observation above) |
| `D-coefficient-x` | D = (1+2x)h - x hG^{-1}h | C06, C09, C10, P10, P16 |
| `E-equals-3h` | E = 3I in the model plane, E = 3h in the equality configuration | P01 (sum -4), P08 |
| `vertical-same-orientation` | vertical projections y, +sigma i y | P01, P08 |
| `S-contraction-2b` | H_{S_P} = a_P + 2b_P^2 in place of + 3b_P^2 | C13, C17, C18, P17 |

The independent implementation fails the same items, plus C04 under
`fourth-derivative-5x`, because it computes K_{vv vbar vbar} directly
instead of from the table. Its control outputs are in `logs/controls/`.

## Reproduce

```sh
JOBS=6 bash reproduce.sh     # needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python -m unittest -q test_check
```

`reproduce.sh` does the following:

- checks `source/SHA256SUMS`, and compares `independent/tex/` with
  `source/build/sections/`;
- runs the unit tests in both modes;
- compares both outputs with `output.txt`, `independent/output.txt` and the
  summary hash pinned in `check.py`;
- runs all 24 control runs and compares each stdout with `logs/controls/`.

Runtimes are in `verification.json`. The recorded interpreter is CPython
3.13.15.

## Sources

`source/` holds all of the paper's TeX files, `references.bib` and
`README.md` at `fd4aeeb`, with `SHA256SUMS`, and the openai/math Apache-2.0
license. `paper.pdf` is not copied. The row's pin is
`source/build/sections/01-introduction.tex`: row 359's `source_sha256`
`010d21cc...187f7bf9` equals its SHA-256. All 15 files of the preprint
directory have the same git blobs at openai/math HEAD `3344da5` (checked
2026-11-30). `independent/tex/` holds copies of sections 07-09.

## Prior work

- The Lean formalization and the mathcommunity/oai-math-revised comparator
  run are described above.
- JJardine919/openai-math-audit (`RESULTS.tsv`, audit 205) hand-reviewed the
  family 359 companion paper "One-sided negative sectional curvature and
  the holomorphic Liouville property" ("no gap found"), not this paper.
- No family 359 material was found in kusasyu36/openai-math-audit or
  acprk/openai-math-remarks (checked 2026-11-30).

## Limitations

- This checks the algebra, not the theorem. The following are outside
  scope (ledger items N01 to N17):
  - completeness and the exhaustion (Lemma metric:complete);
  - the component bounds on T_4 and T_3 and their constants;
  - Lemma curv:errors;
  - the general relation between the real and complex curvature
    (N04; only the normalization on the disk is checked);
  - the mixed Gram inequality m_P >= 2 sqrt(a_P a_V) and its equality
    case (N05; its identities are C15);
  - the zero-area case of Lemma pinch:algebra;
  - the sequence and compactness argument of Lemma pinch:positivity;
  - the Gram comparison c^2 a_I <= a_h <= C^2 a_I;
  - the inequalities of the chain in Lemma pinch:algebra and the
    necessity direction of its equality case (N11, N12);
  - the operator inequalities and rescaling steps listed in N13-N17;
  - the compactness and uniform convergence in the proof of Proposition
    metric:transfer;
  - sections 02-06 (the base potential and the obstruction).
- The tensor items are checked in the paper's dimensions (base C^2, total
  C^3). Generic symbols cover every Hermitian specialization (PROOF.md
  section 2).
- The two implementations share one statement specification
  (`independent/TASK.md` transcribes the formulas). So their agreement
  checks the computations, not the transcription. The transcription was
  compared with the TeX in the AI review (`REVIEW.md`).
- No novelty is claimed. AI review is not human review.

## Attribution

Alexander Richard Towell (`queelius`, ORCID 0000-0001-6443-9897), with
Anthropic Claude (Claude Code). One separate OpenAI Codex review is recorded
in `REVIEW.md`. The paper and its argument are by OpenAI. The potential
specializes Calabi's construction, which the paper cites.
