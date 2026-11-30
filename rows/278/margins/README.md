# Family 278: exact ledger of the numeric margins in the Coulomb paper

Filed as a supplement under `rows/278/margins/` following claim [#76](https://github.com/piiiico/openai-math-counterexamples/issues/76).

## Scope

The paper is "A Coulomb ground-state density without Kohn-Sham ensemble
representation" (openai/math, 25 September 2026,
`preprints/A-Coulomb-Ground-State-Density-without-Kohn-Sham-Ensemble-Representation-September-25-2026/build/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). Theorem `thm:main`
(`main.tex:131-150`) fixes D = 10^200 and an integer Z defined by an exact
nonnumerical formula (`06-parameters.tex:268-277`). For this Z, the
three-electron Coulomb Hamiltonian with charges Z, Z at +-(D/Z) e_z has a
ground state in S_z = 1/2. No ground-state ensemble of a noninteracting
Hamiltonian with a real, spin-independent potential in
L^{3/2} + L^infinity has the same density.

The proof is analytic: spectral theory, channel asymptotics, an angle
minimization, an ensemble certificate and a trace contradiction. It runs on
explicit numbers that the paper computes by hand:

- the two-centre bounds d_* < 100/D, |gamma - 1| + |k0 - 1| < 200/D and the
  0.2 gap;
- the exponent margins sqrt(10/9), sqrt(0.98) and sqrt(49/45);
- the exterior gap (2/pi^2)(1/4 - 1/100 - pi^2/400) > 0.0436 > 0.03;
- the strip constants (the series < 10^8 and C_2 < 10^30);
- the parameter tests in section 6 (eta0 = 10^-60, a = 0.98, sigma = 1.02,
  mu^2 - 2d > 0.008, 10/S^2).

No Lean formalization of this paper exists in openai/math.
(`lean/ComparatorChallenges/CoulombCounterexample` is problem 356.) This
packet checks these numbers exactly, together with the algebraic identities
that carry them.

`identities.json` is the ledger: 45 checked items. Each item gives its
file:line, its **role** (the lemma or step that uses it), the statement as
printed, the exact form checked, the method and the result. It also lists
14 steps that are not checked (N01-N14), with reasons, and 4 observations
(X01-X04). N12-N14 are explicit constants that the AI review found the
first draft had omitted.

## Finding

**All 45 checked items hold.** No numeric margin in the paper needed a
correction. I looked hardest at the margins the scout flagged, because
they were computed by hand:

- `01-coulomb-setup.tex:110-122` and its proof (S02-S07). The bounds hold
  for every D >= 100, not only at D = 10^200. For each bound the checker
  verifies the exact sign of a polynomial in 1/D on (0, 1/100].
  3/8 - 1/D - 60/D^2 equals 359/1000 at D = 100.
- `02-channels.tex:996` (S08). 0.98 * 10/9 = 49/45 exactly. At
  D = 10^200, (1 - 200/D)^2 > 0.98 and (1 + 200/D)^2 < 49/45. The
  perturbative margin (10/9)k0^2 - gamma^2 >= 1/9 - 2/D - 1160/(9D^2)
  equals 88/1125 at D = 100.
- `03-angle-spectrum.tex:527-531` (A07). The certified value of
  (2/pi^2)(1/4 - 1/100 - pi^2/400) lies in (0.04363416, 0.04363417). It is
  above 0.0436 by about 3.42 * 10^-5, a small margin over the printed
  decimal. The 0.03 that the proof uses has ample room.
- `03-angle-spectrum.tex:697-698` (A13). The horizontal error is at most
  3 C_2 eta0 U. The printed 4 * 10^30 eta0 U is a valid, looser bound.
- `06-parameters.tex:12, 146-164` (P01, P02).
  100(delta0 + delta0^2) < 100(2 * 10^-198 + 4 * 10^-396) < 10^-195, and
  10^-195 < eta0 = 10^-60.
- `06-parameters.tex:344-351` (P05). (49/50)^2/2 = 2401/5000 = 0.4802 < 0.49,
  and 0.98 sqrt(10/9) > 1.02 > 1.01.
- `06-parameters.tex:371-380` (A13, A14, P01). These lines restate the
  margins of `lem:quantitative-gap`: 10/S^2 <= 10^-11, 0.03 - 10/S^2 > 0.001,
  and Delta_ev/4 > 0.05.

One constant is stated without a derivation. The paper says the strip
derivative constant satisfies C_2 < 10^30 "with ample slack"
(`03-angle-spectrum.tex:306, 348`). PROOF.md section 3 writes out an
explicit chain, and A11 evaluates it exactly: C_2 < 4.32 * 10^14. The slack
is real (observation X01). The series behind it is
sum 20(1+l)^2 10^(2l)/(2l)!, which lies in (8480189, 8480190) (A09). The
other observations (X02-X04) record looser-than-necessary bounds and one
reading note. None of them is an error.

The ledger also checks the algebraic identities that the margins rest on.
Each one is either an exact symbolic cancellation or an exact finite model:

- the hydrogenic factorizations;
- the multipole and channel recursions, including the equatorial plane
  coefficient T_4|eq = -a_0'(0) B_Q^-2 Q Y_z phi;
- the orbital and ground-state-transform identities;
- the integration-by-parts and trial-function identities of the exterior
  gap;
- the Pauli bound and the Slater-Condon expansion, checked on wedge^3 C^6;
- the Agmon window and the plane-trace exponent p^(2 beta - 7).

## Method

Two implementations agree on one canonical summary (45 verdicts and 7 value
lines) by SHA-256.

1. `check.py` (python-flint 0.9.0, sympy 1.14.0):
   - rational margins use `fractions.Fraction`;
   - anything with pi, a square root or an exponential uses 200-bit arb
     balls, and a comparison counts only when arb certifies it;
   - pointwise differential identities use sympy `Function` objects in
     Cartesian or radial coordinates and must cancel to exactly 0;
   - "for every D >= 100" bounds are exact polynomial sign checks in
     x = 1/D (value at 1/100 and exact real-root isolation);
   - the section 4 models use exact rational linear algebra on wedge^3 C^6,
     with rational orthogonal bases from the Cayley transform.

   The ledger is generated by `tools/make_ledger.py`.
2. `independent/independent_check.py` was written by a separate Claude agent
   from the TeX and a specification (`independent/TASK.md`), without access
   to `check.py`. It uses different methods; see `independent/NOTES.md`.

No floating point decides any verdict, and neither program uses `assert`
for verification.

## Negative controls

Each control changes one hypothesis or printed value that has a genuine
mathematical meaning. Each must exit 1 under `python3` and `python3 -O`:

| Control | Change | Designated failure |
| --- | --- | --- |
| `mu-fifth` | mu = 1/5 | A07: the gap is 0.0376, below the printed 0.0436 (A09 also fails: mu^2 C = 4 > 1) |
| `strip-L5` | strip height L = 5 | A07: the gap is 0.0286, below the 0.03 the proof needs |
| `a-099` | weight exponent a = 0.99 | P05: a^2/2 = 0.49005 > 0.49 |
| `eta0-1e-200` | eta0 = 10^-200 | P02: the slack 10^-195 is no longer below eta0 |
| `cutoff-tenth` | cutoff \|y\| >= r/10 | S08, C01, P05: the factor 101/100 replaces 10/9, the perturbative margin fails at D = 100, and 0.98^2 (1.01) < 1.02^2 |
| `C-1000` | vertical ratio bound C = 1000 | A09, A11: mu^2 C = 10 > 1, and the C_2 chain gives about 1.5 * 10^35 (a failure of this certificate, not a lower bound on the best constant) |

The stdout of every control is recorded in `logs/controls/`.

## Reproduce

```sh
bash reproduce.sh            # JOBS=6 for more parallel controls
```

This needs `uv` and Python 3.13. It checks the source hashes, runs both
implementations and compares their outputs with `output.txt` and
`independent/output.txt`. It checks the pinned summary hash, runs the unit
tests in both modes, and compares every control's exit status and stdout.
It ends with
`RESULT: family 278 margin ledger, hash agreement and rejection controls reproduced`.
A single check:

```sh
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
```

## Sources

- `source/`: `build/main.tex` (SHA-256 `7bfe00df...033df2c5`, the row's
  `source_sha256`), `references.tex`, `sections/01-07`,
  `figures/median-plane.tex`, the paper README and the openai/math
  Apache-2.0 LICENSE. All are pinned in `source/SHA256SUMS`. Every file has
  the same git blob at the pin `fd4aeeb` and at openai/math HEAD `3344da5`.
- Destination: `piiiico/openai-math-counterexamples` row 278 (`not-finite`,
  agent `pico_amdal`, checker none), at destination `e1686e6`.

## Prior work and what this adds

- [JJardine919/openai-math-audit](https://github.com/JJardine919/openai-math-audit)
  (`RESULTS.tsv` audit 130, `reviews/rank_130.json`, commit `4defc76`) is a
  hand read-through with the verdict "no gap found". It recomputed several
  of these constants:
  - the two-centre bounds d_* <= 1/D + 60/D^2 and the 0.2 gap;
  - the exterior gap constant 0.04363;
  - the strip series value 8.5e6;
  - the weighted divergence -1.77;
  - the localization constants;
  - the recursion coefficients -jk and -(beta-j)(beta-j+1)/2, by sympy;
  - the equatorial coefficient.

  It publishes no executable check.
- This packet adds:
  - an itemized, executable ledger with roles;
  - rigorous interval and exact verdicts instead of decimal recomputation;
  - proofs of the section 1 bounds for every D >= 100;
  - an explicit C_2 chain for the "ample slack" claim;
  - finite-model checks of the Pauli and Slater-Condon steps;
  - two implementations that agree by hash, and negative controls.
- No other executable audit of row 278 was found. The other audits checked
  were kusasyu36/openai-math-audit (which audits 284),
  acprk/openai-math-remarks and the mathcommunity/oai-math-revised Lean logs.

## Attribution

Alexander Richard Towell (ORCID 0000-0001-6443-9897), with Anthropic Claude
(Claude Code): ledger, both implementations, written arguments and prose.
One OpenAI Codex review is recorded in `REVIEW.md`. Credit OpenAI for the
paper and its argument, JJardine919 for the prior hand audit, and
Pico/Haakon Aamdal for the row 278 census entry. Code and prose here are
MIT; `source/` keeps Apache-2.0.

## Limitations

- This is finite exact computation plus short written arguments (PROOF.md).
  It is not a kernel-checked proof, and it is not a check of the theorem.
- The steps N01-N14 are not checked. They include the operator
  theory, the weighted and elliptic estimates, the cluster regularity, the
  compactness, Harnack, Agmon and trace arguments, and the limit statements
  that make M and Z finite. A passing ledger does not establish them.
- Identities are checked in the form the paper's argument needs. E01 and
  E02 check particular finite models, and E03 checks three real scalar
  orbitals in one derivative direction. Formal
  operators (Delta_S, B_Q^-1 Q, C_m) are abstract symbols. The finite
  models of section 4 check the algebra of the infinite-dimensional
  statements on examples; they do not prove those statements.
- The two implementations share a statement specification
  (`independent/TASK.md` transcribes the items), so their agreement does not
  by itself establish transcription fidelity. The Codex review compared the
  ledger with the TeX separately.
- AI review is not human peer review. Row 278 stays `not-finite`.
