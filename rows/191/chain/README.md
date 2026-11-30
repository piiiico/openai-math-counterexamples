# Family 191: exact ledger of the Heilbronn parameter and exponent chain

Filed as a supplement under `rows/191/chain/` following claim [#75](https://github.com/piiiico/openai-math-counterexamples/issues/75).

## Scope

The paper is "A power improvement in the Heilbronn triangle lower bound"
(openai/math, 25 September 2026,
`preprints/A-power-improvement-in-the-Heilbronn-triangle-lower-bound-September-25-2026/build/sections/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). Theorem `intro:main`
(`01-introduction.tex:42-48`) states that there are absolute eta, c_1 > 0
and n_0 >= 3 with Delta(n) >= c_1 n^(-2+eta) for every n >= n_0. The paper
gives eta = 2/(45435k + 16) with k = T^2 + 1, T = C(M, 3),
M = C(163, 41) (`08-alteration.tex:104-105`, `03-norm-digits.tex:14-15`).

The proof combines explicit arithmetic with analytic counting. This packet
checks the explicit parts exactly:

- the fixed parameters, the norm polynomial and its determinant
  decomposition (at small odd degree), and the digit encoding of Section 3;
- the cap and the allowed shifts of Section 5;
- the sampling identities of Section 6 that the alteration uses;
- the deletion, area and exponent chain of Section 8, including the
  every-n interpolation;
- the prime-interval appendix (Section 9), with its exact threshold.

`identities.json` is the ledger: 43 checked items, each with its file:line,
the statement as printed, the exact form checked, the method and the
result. It also lists 8 items that are not checked (the lattice, orbit,
weighted-count and zero-determinant estimates with implicit constants, the
alteration threshold r_0, the decomposition at d = 41 itself, finite-field
background and the literature claims), with the reason.

## Finding

- **All 43 checked items hold.** No statement needed a correction, and no
  typo affects a checked item.
- **Prime-interval appendix (09:34-40).** The log inequality
  (n/3) log 4 > sqrt(2n) log(2n) + log(2n+1) fails for every
  1 <= n <= 467 and holds for every n >= 468. The sign is decided by exact
  rational enclosures for n <= 1200, and PROOF.md section 2 extends it to
  all real x >= 468 (f' is increasing and f'(468) > 0, both enclosed
  rigorously). The paper says "for sufficiently large n", which is correct;
  468 is the exact first integer for the final displayed inequality. (The
  chain before its last loosening already gives the contradiction at
  n = 467; see PROOF.md section 2.) With a sieve for n <= 467,
  Lemma `norm:prime-interval` then holds for every n >= 1.
- **Explicit thresholds.** Every "sufficiently large" in the parameter chain
  except one becomes explicit (PROOF.md section 3):
  - B exists for every odd prime r (03:123-124), q for every h >= 2
    (05:15-16);
  - the moment bound E[D | labels] <= 2 (04:208-217) holds once
    r^6 >= 400 k^2 (written, not computed);
  - n_r >= a_r/2 holds for every r, not only eventually (08:74-75);
  - the cardinality bounds A_k r^alpha < n_r <= D_k r^alpha hold for every
    odd prime r, with A_k = (100k^2)^beta/sqrt2 and
    D_k = 2^15 sqrt3 (200k^2)^beta, so C_k = 2^(2 alpha + beta + 15) sqrt6.
  The constant c_1 is then explicit in k. The one threshold that stays
  inexplicit is r_0, the prime from which an
  outcome with Z < n_r exists (08:49-51). It depends on the implicit
  constants of Sections 2, 4, 6 and 7, which this packet does not compute.
- **The every-n step (08:117-133).** PROOF.md section 3 writes out the
  interpolation with n_0 = ceil(A_k r_0^alpha) and
  c_1 = c_* C_k^(-2+eta), c_* = 1/(64 D_k^eta). D10 emulates it exactly with
  integers. The openai/math Lean formalization covers only an unbounded
  sequence of n (`source/lean-docs-191.md`), so this is the step that Lean
  does not check.
- **Lean exponent (D11).** The Lean comparator statement uses the exponent
  1/(100000 k) (`source/lean/ComparatorChallenges-HeilbronnTriangle.lean:39-40`).
  It is smaller than the paper's eta = 2/(45435k + 16) by a factor of about
  4.40. So the Lean statement is weaker than the paper's in its exponent as
  well as in covering only a sequence of n, and it is consistent with it.
  (The pinned comparator file states the theorems with `sorry` bodies; the
  kernel acceptance of the completed proof is the mathcommunity replay's
  report, not re-run here.)
- **Small-degree norm decomposition (N03-N06).** At d = 3 over F_27 and
  F_125, the expanded norm polynomial has 179910 and 241122 monomials. It is
  alternating, and it equals the sum of 29985 and 40187 monomial
  determinants respectively, as Lemma `norm:decomposition` says. The
  `d-even` control shows that alternation fails at d = 2.

## Method

Two implementations agree on one canonical summary (43 verdicts and 19 value
lines) by SHA-256.

1. `check.py` (Python integers and `Fraction`, sympy 1.14.0 for exact
   symbolic cancellation):
   - finite fields by lookup tables, with the norm polynomial expanded as a
     dictionary polynomial in 27 variables;
   - exhaustive enumeration for the positions, matching, caps, shifts,
     affine counts and lifts;
   - logarithms enclosed by an atanh series with a bounded tail, rounded
     outward to 2^-240;
   - deterministic Miller-Rabin within its proven range for the primes B;
   - sympy on positive symbols for the exponent and area algebra.
2. `independent/independent_check.py` was written by a separate Claude agent
   from the TeX and a specification (`independent/TASK.md`), without access
   to `check.py`. Its methods are described in `independent/NOTES.md`.

Six negative controls each break one hypothesis. Each must exit 1 under
`python3` and `python3 -O`:

| control | change | items that fail in `check.py` |
| --- | --- | --- |
| `d-even` | d = 40 in the parameters, d = 2 in the norm check | N01, N04 (not alternating), N05, D04 (exponent -8) |
| `positions-shift` | ell_a = T^2 - T a | E03, E04, E07 |
| `base-10` | 10 k^2 L^3 < B <= 20 k^2 L^3 | E02, E08 (A0/(B-1) <= 3/5, so (3/5)(h-1) < h/2 fails) |
| `bertrand-467` | claimed threshold 467 | B03, B04 (f(467) < 0) |
| `q-exponent-99` | h^99 < q <= 2h^99 | D07, D08 (alpha = 44985k + 16), D09 (alpha eta != 2) |
| `cap-square` | nu = 1, a square | A02 (Q has a nontrivial zero) |

## Reproduce

```sh
JOBS=6 bash reproduce.sh     # needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python -m unittest -q test_check
```

`reproduce.sh` checks `source/SHA256SUMS` and the independent copies of the
sources, runs the unit tests in both modes, compares both outputs with
`output.txt`, `independent/output.txt` and the summary hash pinned in
`check.py`, and runs all 24 control runs, comparing each stdout with
`logs/controls/`. On the recorded 12-thread machine `check.py` takes about 45 s, the independent implementation about 18 s, and `JOBS=6 bash reproduce.sh` 219 s (`verification.json`). The recorded
interpreter is CPython 3.13.15.

## Sources

`source/` holds the paper's nine section files, `main.tex`,
`references.bib` and `README.md` at `fd4aeeb`, `lean/docs/191.md`, the Lean
comparator statement, the openai/math Apache-2.0 license and `SHA256SUMS`.
`source/build/sections/01-introduction.tex` is the destination row's pin:
row 191 `source_sha256` is `d1441934...ad70115fe`. Every pinned file has the
same blob at openai/math HEAD `3344da5` (checked 2026-11-30).

## Prior work

- JJardine919/openai-math-audit
  (https://github.com/JJardine919/openai-math-audit, commit `4defc76`,
  `reviews/rank_486.json` and `RESULTS.tsv`) records a hand read-through of
  family 191 with verdict "no gap found" and no minor notes. Its coverage
  note says it read every section (1-9) and checked each step by hand,
  including the Section 3 matching, |gamma_u| <= 6k^2L^3 and the S_C chain,
  the Section 5 cap and shift bound, the Section 8 exponents and the
  appendix. It publishes no executable check. This packet recomputes those
  explicit steps exactly, adds the small-degree norm decomposition, and
  makes the thresholds explicit (468 in the appendix, A_k, D_k, C_k and the
  every-n step).
- mathcommunity/oai-math-revised
  (https://github.com/mathcommunity/oai-math-revised/tree/main/checks/comparator-2026-10-26/logs)
  replays the Lean comparator for `HeilbronnTriangle`, and the kernel accepts
  it. That statement is for an unbounded sequence of n with exponent
  1/(100000k). This packet does not re-run Lean. It covers the every-n step
  and the paper's own exponent, which the Lean statement does not.
- The openai/math Lean development itself (`lean/OAI/Geometry/HeilbronnTriangle/`)
  formalizes the construction for that sequence. Many of the Section 3 and
  5 facts checked here at small cases are therefore also proved in general
  form there, for the Lean statement.

## Limitations

- This checks the explicit arithmetic, not the theorem. The analytic
  estimates of Sections 2, 4, 6 and 7 (ledger items X01 to X05) are not
  computed, and r_0 (hence n_0) stays inexplicit.
- Some items check only the explicit part of a printed step. For example,
  D07 carries the constants sqrt2 and 2^15 sqrt3 as their squares, D08
  checks the A_k, D_k normalizations but not the inequalities that feed
  them (those are PROOF.md section 3), and D10's emulation takes A_k = 1.
  `identities.json` says, item by item, what was computed.
- The norm decomposition is checked at d = 3 (and end to end at d = 1), not
  at d = 41 (X06). The printed argument does not depend on d.
- Several finite items are small instances of general statements
  (positions for T <= 60, matching for T <= 40, caps for q <= 7, the shift
  count at five moduli). Their general forms are the printed arguments or
  PROOF.md.
- E10 and part of N06 use seeded samples, not exhaustive enumeration.
- The two implementations share one statement specification
  (`independent/TASK.md` transcribes the items), so their agreement checks
  the computations, not the transcription. The AI review compared the
  ledger with the TeX (`REVIEW.md`).
- No novelty is claimed. AI review is not human review. The row's status
  stays `not-finite`.

## Attribution

Alexander Richard Towell (`queelius`, ORCID 0000-0001-6443-9897), with
Anthropic Claude (Claude Code). One separate OpenAI Codex review is recorded
in `REVIEW.md`. The paper and its argument are by OpenAI. The appendix
argument is Erdos's.
