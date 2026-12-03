# Row 374: exact ledger of the constants in sharp one-third Brenier stability

Filed as a supplement under `rows/374/constants/` following claim [#86](https://github.com/piiiico/openai-math-counterexamples/issues/86).

## Scope

The paper is "Sharp One-Third Stability of Brenier Maps" (openai/math,
25 September 2026,
`preprints/Sharp-One-Third-Stability-of-Brenier-Maps-September-25-2026/build/source/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). Theorem `main:stability`
(`introduction.tex:31-41`) states that for the uniform measure on a compact
convex body K in R^d, d >= 2, and targets in a compact set Y,
`||T_mu - T_nu||_{L^2(rho)} <= C(K,Y) W_2(mu,nu)^{1/3}`, and that the exponent
1/3 cannot be raised, even for K = Y = [-1,1]^d and three-atom targets.
Destination row 374 records this as `not-finite`.

The proof has two halves, and both carry explicit constants:

- **Sharpness** (`sharpness.tex:51-191`). A three-plane family on the cube
  with a tilt `b = a/2` has map distance squared `a(1+a^2)/4` and
  `W_2^2 = a^3/4`. A remark (`finite_stability.tex:166-198`) computes the
  potential distance squared `5a^3/64 = (5/16) W_2^2`.
- **Upper bound.** The moment estimate `A <= 5R^2 B` and the constant
  `C_0 = 162` (`moments.tex:139-256`), the potential bound
  `(1 + sqrt C_0) R W_2` (`finite_stability.tex:8-164`), the slice inequality
  with `12d` and `28 = 24 + 4` (`gradient.tex:10-97`), and the explicit
  constant `C_*` with `h = w^{2/3}` (`gradient.tex:99-125`).

This packet executes a selected set of exact checks on these constants and
closed forms. `identities.json` is the ledger: 43 checked items, each with
its file:line, the statement as printed, a printed fragment that `check.py`
finds in the cited lines of the pinned source (a source anchor, not a
fidelity proof), the exact form checked, the method, the result, a `kind`
and, where it applies, the `premises` taken from the source. The kinds are:

- **cube computation** (14 items): closed forms of the sharpness family and
  the potential remark, computed exactly from the definitions;
- **algebraic step** (21 items): the identity, certificate or coefficient
  arithmetic inside a printed inequality. The surrounding analytic premises
  (measure domination, convexity bounds, slice geometry, norm and
  Cauchy-Schwarz estimates) are taken from the source and named in the
  item's `premises` field;
- **consistency check (added)** (8 items): results the paper does not print
  in this form.

It also lists 10 steps that are not checked (N01 to N10), with the reason.
N10 names printed formulas that are not ledgered, such as the coupling
speed (`finite_stability.tex:39-43`) and the individual intercept speed
(`finite_stability.tex:141-146`). The ledger is not an audit of every
printed formula.

## Finding

- **All 43 checked items hold.** For the 35 manuscript items, each executed
  check agrees with the paper as printed: the cube closed forms hold
  outright, and each algebraic step holds given the source premises named
  in its row. No checked statement needed a correction, and no typo or
  convention difference affects a checked item. The 8 added consistency
  checks are not printed in this form.
- **Sharpness family, as exact functions of a** (S01 to S10). With
  `0 < a < 1/2` and `b = a/2`:
  - the tilted central cell stays in `a/2 <= a + b x_2 <= 3a/2 < 1`;
  - the cell masses are `a` and `(1-a)/2` for both targets;
  - `W_2^2 = ab^2` (the matching cost equals the second-coordinate lower
    bound) and `W_1 = ab = a^2/2`;
  - `rho(A delta B) = b/2`, and `|T_mu - T_nu|^2 = 1_{A delta B} + b^2 1_B`
    holds on all 8 region and sign cases;
  - direct piecewise integration gives `||T_mu - T_nu||^2 = b/2 + ab^2 =
    a(1+a^2)/4` without using the formula;
  - the ratio is `2^(alpha-1) sqrt(1+a^2) a^((1-3alpha)/2)` for symbolic
    alpha, and it tends to infinity exactly when alpha > 1/3.
- **The family attains the exponent 1/3 exactly** (S11, added). At
  alpha = 1/3, `(||T_mu - T_nu|| / W_2^(1/3))^6 = (1+a^2)^3/16`. This is
  increasing in a; on 0 < a < 1/2 its infimum is 1/16 and its supremum
  125/1024. For alpha < 1/3
  the ratio tends to 0. So on this family the ratio stays bounded and
  bounded away from 0 exactly at alpha = 1/3.
- **Potential distance** (P01 to P04). Both potentials have weighted
  intercept mean `a^2`. The tilted path keeps the masses for every s in
  [0,1]. `E[f^2 | x_2 = t]` is `aq^2 + q^3/3` for t >= 0 and `aq^2 - 2q^3/3`
  for t < 0 (q = b|t|). The average is `ab^2/3 - b^3/24 = 5a^3/64 =
  (5/16) W_2^2`.
- **Moment estimate** (M01 to M10). The midpoint identity for
  `Phi = R^2 - |x|^2`, the subtraction identity, `(alpha+beta)/2 - gamma =
  delta^2/(2(sqrt alpha + sqrt beta)^2) <= delta^2/(8 gamma)` (with an exact
  certificate), the Cauchy-Schwarz step (Lagrange identity), the AM-GM step
  (sum of squares) and the rearrangement to `A <= 5R^2 B` hold as algebra.
  The coefficient chain gives `2 + 2*8*5*2 = 162`. The comparisons
  `alpha^2/M <= 8 gamma` and `B <= 2E` hold; with `gamma = sqrt(alpha beta)`
  the first has slack 2 (`alpha^2/M <= 4 gamma`).
- **The constant 5 has slack** (M07, added). Solving the quadratic
  inequality `A/4 <= R^2 B/8 + (R/2) sqrt(AB)` directly gives
  `A <= (5/2 + sqrt 6) R^2 B`, about 4.95 R^2 B. The printed 5 is valid;
  the same chain would then give `C_0 = 82 + 32 sqrt 6`, about 160.4. This
  is an observation, not an error.
- **Duality and cell calculus** (P06 to P10, E01, E02). The interior-site
  expansion, the swap identity (cost change per unit swapped mass), the
  generic symmetry identity behind
  `sum r_i DM_i[q,0] = -sum v_i . DB_i[q,0]` (the zero right side comes from
  the source's fixed-mass constraints) and `q.Gq` hold for generic
  symmetric coefficients. On the cube family the face coefficients are
  `g = 1/2`, `b = (1/2)(+-a) e_1`, and the exact cell masses and moments at
  `c -+ sq` reproduce `-DM_i[q,0]` and `-DB_i[q,0]` in the limit. The best
  constant of the moment lemma on that configuration is `a` (generalized
  eigenvalues `a` and `a^3`), far below `162 R^2`.
- **Gradient interpolation and C_*** (G01 to G07, C01, C02). The
  telescoping identity, `delta^2 <= 2L delta`, the constants 4, 4/h^2, 12,
  `24 + 4 = 28`, and the sum over j hold, given the slice geometry and the
  convexity bounds of the source. For w > 0 and `h = w^{2/3}` the bound is
  exactly `C_*^2 w^{2/3}` (the w = 0 case is the source's separate
  argument). On the cube `C_*^2 = d^2 (1970 + 216 sqrt 2)`.
  `h = w^theta` gives order `w^min(2-2theta, theta)`, which is best exactly
  at theta = 2/3. On the cube family both sides of the slice bound have
  order a, so the family saturates its scaling.

## Method

- `check.py` (sympy 1.14.0). The cube family is integrated exactly by
  pieces on the (x1, x2) square. The active piece of each maximum is read
  off from the breakpoint order, which S01 proves (PROOF.md section 3). The
  algebraic steps are exact identities (expansion to 0) or sum-of-squares
  certificates. Constants are exact rationals or elements of Q(sqrt 2) and
  Q(sqrt 6). It also checks that each ledger item's printed fragment occurs
  in the cited lines of the pinned source.
- `independent/independent_check.py` was written by a separate Claude agent
  from the TeX and a task specification (`independent/TASK.md`), without
  seeing `check.py`. Its methods are in `independent/NOTES.md`.
- Both print the same canonical summary (43 verdicts and 15 value lines).
  Its SHA-256 is
  `40ae32877c663c494fd9e18b7393ca881358648fe4f32e269f202523b0658090`, and
  both programs pin it. The two share one statement specification, so their
  agreement corroborates the computations; fidelity to the TeX rests on the
  source fragments and the AI review.
- Five negative controls per implementation each change one hypothesis or
  one stated comparison value. Each must exit 1 under `python3` and
  `python3 -O`, and must produce its intended rejection (`CONTROL_TARGETS`
  in `check.py`, enforced by `reproduce.sh`):
  - `b-equals-a` (tilt b = a): S01 fails, since `a + b x_2` reaches 0 at
    x_2 = -1 and the central cell degenerates;
  - `lebesgue-slice` (density 1 instead of 1/2): S02 fails, since rho is
    no longer a probability;
  - `C0-160` (comparison value 160 in place of 162): M10 fails, since the
    chain gives 162;
  - `slice-24` (comparison value 24 in place of 28): G05 fails, since the
    excluded strip adds 4;
  - `h-exponent-half` (h = w^{1/2}): C01 fails, since the bound is no
    longer `C_*^2 w^{2/3}`.

  Other items may also fail under a control. In the independent
  implementation, an item whose prerequisite value was not recorded is
  reported as `skipped`, not `fails`.
- PROOF.md gives the written arguments that extend the finite checks
  (fixed dimension, N = 4 sites, rational samples) to the full statements.

## Reproduce

```sh
JOBS=6 bash reproduce.sh     # needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python -m unittest -q test_check
```

`reproduce.sh` checks `source/SHA256SUMS`, runs the unit tests in both
modes, compares both outputs with `output.txt`, `independent/output.txt`
and the pinned summary hash, and runs all 20 control runs, comparing each
stdout with `logs/controls/`. Runtimes and hashes are in
`verification.json`. The recorded interpreter is CPython 3.13.15.

## Sources

`source/` holds the six section files, `main.tex` and the paper README at
`fd4aeeb`, with `SHA256SUMS`, and the openai/math Apache-2.0 license.
`source/introduction.tex` is the destination row's pin: row 374
`source_sha256` is `73d98e5f...b8c60`. Every pinned file is byte-identical
at openai/math HEAD `3344da5` (same blobs, checked 2026-11-30); the
preprint directory has only its initial commit `adc7f12`. `independent/`
holds copies of the five section files it reads, and `reproduce.sh`
compares them with `source/`.

## Prior work

- **Kernel-checked Lean.** openai/math `lean/docs/374.md` and
  `lean/ComparatorChallenges/Brenier.lean` (blob `73aa94c7`) state both
  halves: `one_third_stability` with an existential constant, and
  `one_third_exponent_is_sharp` for three-atom targets on the cube. The
  comparator replay by mathcommunity/oai-math-revised
  (https://github.com/mathcommunity/oai-math-revised/blob/a6ec047dee309f5e1348a0815e3249617edf8870/checks/comparator-2026-10-26/logs/Brenier.log)
  reports that the Lean kernel accepts both. Inside the formalization
  (`lean/OAI/Analysis/Brenier/`, the same blobs at `fd4aeeb` and `3344da5`):
  - `MomentAlgebra.lean` and `Flux.lean` prove `A <= 5 R^2 B` and the 162
    bound, `CellEnergy.lean` the fixed-mass intercept energy with 162, and
    `SupportingInterpolation.lean` and `UniformInterpolation.lean` the
    12 and 28 slice bound;
  - the final constant in `UniformInterpolation.lean` is
    `sqrt(12 d P^2 + |K|^{-1} B)` with B an existential constant from
    `exists_integral_interpolation_constant`, so the projection form
    `28 L^2 P_K/|K|` of `C_*` is not stated there;
  - for sharpness, `SharpTargets.lean` proves `W_2 = sqrt(a b^2)` exactly and
    `Cube.lean` proves `rho(A delta B) = b/2`. The theorem used by the
    comparator (`one_third_exponent_is_sharp_via_rectangle`,
    `Sharpness.lean`) uses the lower bound `sqrt(b/16)` from a rectangle of
    disagreement (`SharpRectangle.lean`), "not the exact L^2 formula". I did
    not find a Lean statement of `b/2 + ab^2` as the map distance, of the
    remark's `5a^3/64`, or of the ratio at alpha = 1/3.
- **Hand review.** JJardine919/openai-math-audit
  (https://github.com/JJardine919/openai-math-audit/blob/4defc76aeba6702353d62949d240b6cc395c9cf3/reviews/rank_367.json)
  read all six sections by hand and found no gap. It rechecked the cell
  masses, `b/2`, the pointwise identity, `W_2^2 = ab^2`, the exponent
  `(1-3alpha)/2`, `5a^3/64`, `(alpha+beta)/2 - gamma <= delta^2/(8 gamma)`,
  `A <= 5R^2 B`, `2 + 16*5*2 = 162`, the duality, `12d`, `24 + 4 = 28` and
  `C_*`. It ran no code ("Python was not needed beyond hand-checking
  constants").
- No audit of this row was found in kusasyu36/openai-math-audit,
  acprk/openai-math-remarks, maximusrufus/openai-math-replays or
  ukbiwin-oss/openai-math-verification (repository trees listed 2026-11-30).

**What this ledger adds.** Executable, exact checks in two
implementations of the main constants and closed forms (the sharpness
closed forms, `5a^3/64`, `5`, `162`, `12d`, `28`, `C_*`), each tied to its
source lines and with its source premises named; the exact map distance
computed by direct integration (the Lean comparator path uses a coarse
bound); the remark's `5a^3/64`, which has a hand check but no formal or
executable check before this; and four consistency results that
the paper does not print: the family attains exponent 1/3 exactly (S11),
the constant 5 could be `5/2 + sqrt 6` (M07), the moment lemma's best
constant on the family is `a` (E02), and the family saturates the scaling
of the slice bound (G07).

## Limitations

- This checks constants and closed forms, not the theorem. The analytic
  steps are outside scope (ledger items N01 to N10, which also name printed
  formulas that are not ledgered): optimality of finite
  affine maxima, the cell calculus and prescribed masses, the midpoint
  coupling, the measure domination, the time-derivative and endpoint
  arguments, the convexity bounds, the approximation of general targets.
  The theorem itself rests on the paper's proof and on the Lean.
- Standard inequalities (Cauchy-Schwarz, Jensen, the triangle inequality)
  are used as stated; only their algebraic forms and constants are checked.
  Some items (G03, G04, M04) are constant arithmetic only and say so.
- Vector identities are computed in R^3 and pairwise identities for N = 4.
  The extensions are the written arguments in PROOF.md.
- The two implementations share one statement specification
  (`independent/TASK.md`). Their agreement checks the computations, not the
  transcription. The source-fragment check and the AI review compare the
  ledger with the TeX.
- The row status stays `not-finite`. No novelty is claimed. AI review is
  not human review.

## Attribution

Alexander Richard Towell (`queelius`, ORCID 0000-0001-6443-9897), with
Anthropic Claude (Claude Code). One separate OpenAI Codex review is recorded
in `REVIEW.md`. The paper and its argument are by OpenAI. The Lean
formalization is in openai/math; the hand review is JJardine919's.
