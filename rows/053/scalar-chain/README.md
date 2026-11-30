# Family 053: exact ledger of the scalar chain behind prop:scalar

This packet checks, with exact arithmetic, the genus-independent scalar
chain in Section 6 of "A high-arity counterexample to Pixton completeness in
Chow" (openai/math, 24 September 2026). That chain proves that the
bare-triple scalar a_{N,t_0} is nonzero (`prop:scalar`,
`06-coefficient.tex:16-20`). Through `prop:localization`
(`05-quot.tex:926-956`) this gives T_gamma^{t_0} = 0 (`thm:surface`),
which feeds q(Y) = 0 in `thm:main` (`01-introduction.tex:76-88`).

Destination row 053 of `piiiico/openai-math-counterexamples` is
`not-finite`. The genus g = 10^60 of `thm:main` admits no computation. The
chain checked here does not depend on the genus: its parameters are
chi = (b-1)^2, s_K = 8 chi, d = 3 and t_0 = 25 chi - 1. Filed as a
supplement under `rows/053/scalar-chain/` following claim
[#68](https://github.com/piiiico/openai-math-counterexamples/issues/68).

## Finding

`identities.json` lists 23 checked items and 14 items outside scope.

- **All 23 items hold.** They cover the parameter arithmetic, the one-body
  factors, the Chern character to Chern class conversion, the curve
  integrations, the Lagrange identity, eq:theta-curves,
  D^2 w_0 = q(1+2q)/(1+4q)^{3/2}, eq:unmarked-theta for general d and s_K,
  eq:scalar-final-series, the change of variables v = sqrt(1+4q) in
  eq:scalar-residue, the pole and degree count, the residue at zero, its
  positivity, and the conclusion a_{N,t_0} != 0.
- **Reading note on H01 (`06-coefficient.tex:313-314, 326-332`).** H01
  holds under the paragraph's stated reading. The paragraph opens with
  "After the Euler restrictions, the one-body factors ..., including their
  signs" (313-314). So the factor at 330 is the per-position factor of the
  signed first term of eq:curve-one-body, which is what 332 says it gives.
  Only a literal reading of "the low ratio" at 327-328 needs an extra -1
  per position, since e_{-1}((-B)^[r]) contributes -1 per position. That
  (-1)^r is absorbed by the restriction sign (-1)^r of `06-coefficient.tex:296`,
  and eq:curve-one-body (`06-coefficient.tex:315-318`) holds as printed
  under either reading. This is wording, with no effect downstream.
  Reproducer for the raw factor:
  `python3 -c "import check; print(check.low_ratio_factor() == check.rg_neg(check.printed_one_body()))"`
  prints `True`.
- **0 items fail.**

Two exact observations go beyond the printed text:

- **The sign of a_{N,t_0}.** For every chi >= 4,
  a_{N,t_0} = -2^{-chi} Res_0 / (6^t t!), where
  Res_0 = [v^{27chi-5}](1+v^2)^{25chi-1}(1-v)^{-24chi}
  >= C(51chi-6, 27chi-5) > 0 (`PROOF.md` section 9). So a_{N,t_0} is
  negative. The series computation agrees for all 32 values
  chi in {1, ..., 30, 36, 49}.
- **The residue at infinity.** It vanishes exactly when chi >= 4. For
  chi = 1, 2, 3 it does not vanish. Those values are excluded by b >= 5
  (chi >= 16), so the paper's argument is unaffected.

## What is checked and how

| Range | Content | Method |
| --- | --- | --- |
| P01-P03, H15 | `05-quot.tex:21-22, 93, 736-737`; `06-coefficient.tex:9, 516-521` | affine identities in chi; grid in (d, s_K, chi) |
| H01-H02 | one-body factors, `06-coefficient.tex:296, 313-332` | ring Q[alpha, 1/alpha] + span(K, A_0, D) with line products zero |
| H03 | weight-one Euler class of the cross class, `06:339-346` | signed exponential roots |
| H04 | eq:symmetric-chern from the Chern character, `06:363-381` | truncated bivariate series |
| H05-H06 | eq:curve-integration and the high-curve analogue, `06:387-406` | monomial basis, h <= 5, -5 <= d_1 <= 8, r <= 8 |
| H07 | eq:lagrange-hilbert, `06:408-419` | F = x^k, k <= 40, to Q^40 |
| H08 | eq:theta-curves, `06:420-430` | monomial basis of exp(alpha x - beta y), to Q^7, eight tuples |
| H09-H11 | c_H and eq:first-c-coefficient, `06:444-467` | series of w_0 to q^300 |
| H12 | eq:unmarked-theta, `06:469-486` | polynomial identity in (d, s_K) |
| H13-H14 | eq:scalar-final-series and eq:scalar-residue, `06:491-515` | exact series for chi in {1..30, 36, 49} |
| H16-H19 | poles, infinity, Res_0 and its sign, `06:523-538` | exact integers for chi = 1..200 |
| H20 | T_gamma^{t_0} = 0, `06:540-545` | logic |

`PROOF.md` gives the written argument for every item in general. This
covers general d and s_K for eq:unmarked-theta, the change of variables,
and the positivity of Res_0 for all chi. The finite ranges are checks of
that algebra and do not replace it.

## Two implementations

- `check.py` uses only the standard library: integers, `Fraction`s,
  truncated power series, the J. C. P. Miller power recurrence, a
  first-order recurrence for (1+2q)^t (1+4q)^E, and the expansion of the
  residue in v - 1.
- `independent/independent_check.py` was written by a separate Claude
  agent from `05-quot.tex`, `06-coefficient.tex` and
  `independent/TASK.md` only, without seeing `check.py`. It uses sympy
  1.14.0 for the symbolic identities and its own series code for the
  large-chi items (see `independent/NOTES.md`).

Both print the same canonical summary: 23 verdicts and six exact values,
including the SHA-256 of Res_0 for chi = 1..200 and of a(chi) for the 32
series values. `check.py` pins the summary SHA-256 (`verification.json`).

## Reproduce

```sh
JOBS=6 bash reproduce.sh
```

`reproduce.sh` needs uv and Python 3.13 (3.13.15 recorded). It does the
following:

- checks `source/SHA256SUMS` and the copies in `independent/`;
- runs the unit tests under normal and `-O` Python;
- runs both implementations and compares each with its committed output;
- checks that both outputs carry the pinned summary hash;
- runs the six negative controls of each implementation under `python3`
  and `python3 -O`. Each control must exit 1 with `RESULT: fails`, and its
  stdout must match `logs/controls/` byte for byte.

The negative controls are:

| Control | Mutation | Item that fails |
| --- | --- | --- |
| `d-two` | d = 2 in the parameters of `05-quot.tex:21-22` | P01 |
| `E-sign` | E replaced by -E in eq:scalar-final-series | H13 |
| `drop-1p2q` | the factor (1+2q)^t dropped | H13 |
| `N-plus-one` | N = t + d s_K | P02, H13 |
| `lagrange-no-jacobian` | the right side of eq:lagrange-hilbert replaced by F(w) | H07 |
| `genus-exponent` | (1+x')^{d_1+1-h_1-r} in eq:curve-integration | H05 |

`python3 check.py` alone takes about 28 seconds.

## Sources

openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`, directory
`preprints/A-high-arity-counterexample-to-Pixton-completeness-in-Chow-September-24-2026/`.
The pinned files are in `source/` with `SHA256SUMS`:

- `build/sections/06-coefficient.tex`, `05-quot.tex`, `main.tex` and the
  paper `README.md` (as `paper-README.md`) are new pins;
- `01-introduction.tex` (`c2051700...d0e9`) equals the `source_sha256`
  pin of row 053 in the destination `rows.tsv`;
- the openai/math Apache-2.0 license.

All of these files are unchanged at openai/math HEAD `3344da5`, checked on
2026-11-29. The preprint directory has a single commit, `adc7f1241b`.

## Related work

acprk/openai-math-remarks R12 (`remarks/R12-pixton-genus`) re-checks the
Section 8 colour budget (`08-support.tex:326-510`) and lowers the genus to
about 2.26 * 10^14. It assumes the rest of the preprint. This packet is
complementary: it checks the Section 6 coefficient chain, which R12 takes
as given.

## Limitations

- The geometric inputs are not computed (ledger items N01-N14):
  - the fixed component and eq:moving-ratio;
  - the normalization eq:scalar-coefficient;
  - lem:moment-additivity and eq:zero-unshifted-c;
  - the restriction to symmetric products of curves;
  - the tautological filtration, the cross Hom class and the incidence
    exponential;
  - the classical symmetric-power formulas;
  - the identification of c_H and the polynomial continuation;
  - prop:localization with the Quot-scheme virtual class;
  - thm:surface and thm:main themselves.

  These inputs are taken as the paper states them.
- The checks are finite or symbolic computation plus the short written
  arguments in `PROOF.md`. They are not a kernel-checked proof.
- One AI review (OpenAI Codex) is recorded in `REVIEW.md`. AI review is
  not human peer review.
- Nothing here says that `thm:main` is true or false. Row 053 stays
  `not-finite`.
- No novelty is claimed.

## Attribution

This packet is by Alexander Richard Towell (ORCID 0000-0001-6443-9897),
with Anthropic Claude (Claude Code). Claude assisted substantially with
the implementation, the verification, the prose and the independent
implementation. The paper and its argument are OpenAI's. The row 053
census entry is by Pico/Håkon Åmdal. The supporting code and prose are
under the MIT license (`LICENSE`). The included source files are under
Apache-2.0.
