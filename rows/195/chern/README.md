# Row 195: exact ledger of the Chern numbers and the obstruction algebra

Filed as a supplement under `rows/195/chern/` following claim [#90](https://github.com/piiiico/openai-math-counterexamples/issues/90).

## Scope

The paper is "A Complete Local Domain without a Small Cohen-Macaulay
Module" (openai/math, 23 September 2026,
`preprints/A-Complete-Local-Domain-Without-a-Small-Cohen-Macaulay-Module-September-23-2026/build/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). Theorem `thm:main`
(`paper.tex:54-58`) states that there is a three-dimensional complete
Noetherian normal local domain R containing C, with residue field C, such
that no nonzero finitely generated R-module has depth three. Destination
row 195 records this as `not-finite`.

The proof has two numerical parts:

- the obstruction (Theorem `thm:obstruction`, `paper.tex:119-126`): if the
  completed section ring R(X, H) of a smooth projective surface X with an
  ample globally generated H has a small Cohen-Macaulay module, then
  K_X^2 - 2c_2(X) <= 6H^2. Its numerical core is a Chern-character
  inequality on P^2 (`paper.tex:453-540`), a Riemann-Roch comparison with
  Bogomolov and Hodge index (`paper.tex:542-603`) and a variance bound
  (`paper.tex:605-627`);
- the surface (Proposition `prop:surface`, `surface.tex:12-18`): the
  Hirzebruch-Kummer cover of exponent n of P^2 blown up at four points,
  branched along the complete quadrangle and the exceptional curves, with
  `H^2 = 5n^3` and `K_X^2 - 2c_2(X) = n^3(n^2 - 10)`. At n = 7,
  `H^2 = 1715` and `K_X^2 - 2c_2(X) = 13377 > 10290 = 6H^2`
  (`paper.tex:633-637`).

`identities.json` is the ledger: 34 checked items, each with its file:line,
the statement as printed, printed fragments that `check.py` finds in the
cited lines of the pinned source (a source anchor, not a fidelity proof),
the form checked, the method, the result, a `kind`, what is `executed`, and
the `premises` taken from the source. The kinds are:

- **exact lattice computation** (10 items: B01 to B06, K02, H01 to H03):
  computed in the Picard lattice of B from the intersection form and the
  incidences of the complete quadrangle, or in explicit coordinates. The
  description of Pic(B) and of the strict transforms is the input;
- **Chern number from the stated formulas** (9 items: K01, C01 to C05, H04,
  P01, P02): computed symbolically in n from the lattice data. The
  ramification formula for K_X, the projection formula and the additivity
  and multiplicativity of e_c are premises, named in each item;
- **algebraic step** (10 items: O01 to O10): the identity, inequality or
  rearrangement inside a printed step of the obstruction. Riemann-Roch,
  Bogomolov's inequality, the Hodge index theorem, Noether's formula and the
  Grothendieck-group identity are premises, named and not computed;
- **consistency check (added)** (5 items: A01 to A05): results that the
  paper does not print in this form.

It also lists 13 steps that are not checked (N01 to N13), with the reason.
N12 names printed formulas that are not ledgered. The ledger checks the
numbers and the algebra. It does not check the Kummer-cover lemma, the
ramification and Euler-characteristic formulas themselves, ampleness, the
cone construction, the slope-balancing lemma, Riemann-Roch, Bogomolov or the
Hodge index theorem.

## Finding

- **All 34 checked items hold.** For the 29 manuscript items, each executed
  check agrees with the paper as printed, given the source premises named in
  its row. Where a printed statement says more than the executed check (for
  example the geometric half of C01, C04, H01 and K01), the row's `scope`
  field says which part is executed. Each row's `depends_on` field lists the
  ledger items whose results it uses. No checked statement needed a
  correction, and no typo affects a checked item. The 5 added checks are not
  printed in this form in the paper.
- **The base surface** (B01 to B06). K_B^2 = 5. The strict transforms have
  classes l - e_i - e_j, so T_a ~ l; each point is on three lines and there
  are three opposite pairs. All 45 intersection numbers of the ten branch
  components are as stated: each component is rational and meets the
  others in three points, and there are 15 nodes (12 e-L and 3 L-L). The
  figure, transcribed from its TikZ code, is exactly this meeting graph
  (the Petersen graph drawn as a pentagon and a pentagram). In coordinates
  p_4 = (1:1:1), the diagonal points are (1:1:0), (1:0:1), (0:1:1), pairwise
  distinct and off the p_i, and no point lies on all six lines.
  Delta ~ 6l - 2 sum e_i = -2K_B.
- **The cover** (K01, K02). The valuation matrix along L_1..L_5 is I_5. The
  valuation vectors computed from the incidences equal epsilon_a and w_i as
  printed, and at all 15 nodes the two vectors have 2 x 2 minors with gcd 1.
  So they are independent over F_n for every prime n, for all 720 numberings
  of the lines (PROOF.md section 2).
- **The Chern numbers** (C01 to C05, H01 to H04). Symbolically in n:
  K_B + (1 - 1/n) Delta = (1 - 2/n)(-K_B), `K_X^2 = 5d(1 - 2/n)^2`;
  e_c(B minus Delta) = 7 - (-10) - 15 = 2, `c_2 = d(2 - 10/n + 15/n^2)`;
  `K_X^2 - 2c_2 = d(1 - 10/n^2)`. The divisor identities for R_a, F_i, J_a
  and E hold as formal sums, nH ~ 3l - sum e_i = -K_B, and
  `H^2 = 5d/n^2 = 5n^3`, `K_X^2 - 2c_2 = n^3(n^2 - 10)` with d = n^5.
- **The counterexample** (P01, P02). At n = 7: H^2 = 1715, K_X^2 = 42875,
  c_2 = 14749, K_X^2 - 2c_2 = 13377 = 39 * 7^3 > 10290 = 6H^2, and
  K_X ~_Q (n - 2)H with H the divisor 3J - E of H01, so K_X ~_Q 5H at
  n = 7, which gives the printed numerical equivalence K_X == 5H.
- **The obstruction** (O01 to O10). The variance reading of v(F) and its
  twist invariance; the layer computation `c_1(F) = sum n_j`,
  `2ch_2(F) = sum (2c_1(Q_j) + n_j)` and the elementary identity; the slope
  shifts; both Riemann-Roch polynomials exactly as printed, the formula for
  m and eq:RR-variance; the identities that reduce the Bogomolov and Hodge
  index step to those two inequalities; the Noether step; the mixture
  identity; the variance bound 1/4; and the final rearrangement to
  `K_X^2 - 2c_2 <= 6H^2`.
- **Consistency** (A01 to A05, added). Noether's formula on B gives
  c_2(B) = 12 - 5 = 7 = e(B). The Euler characteristic of P^2 minus the six
  lines, computed in P^2 (4 triple and 3 double points), is 2, as for
  B minus Delta. chi(O_X) = n^3(7n^2 - 30n + 35)/12 and
  tau = n^3(n^2 - 10)/3 are integers (4802 and 4459 at n = 7), and
  H^2 - H.K_X is even; this is executed for odd n < 200 and proved for every
  positive integer n in PROOF.md section 5. The numbers satisfy
  Miyaoka-Yau: `3c_2 - K_X^2 = d(1 - 5/n)^2 = n^3(n - 5)^2 >= 0`, with
  equality only at n = 5 (already noted in the mathvis.net exposition).
- **The threshold n >= 7** (A05, a re-derivation of a known observation,
  not a correction). `K_X^2 - 2c_2 - 6H^2 = n^3(n^2 - 40)`, which is
  positive exactly for n >= 7. So in this family the strict inequality that
  the obstruction needs holds exactly from n = 7 on, and 7 is the least
  such prime; for n < 7 this criterion decides nothing. The margin at n = 7
  is 3087 = 9 * 7^3. This threshold is already stated by Anghel
  (arXiv:2610.30027, Table 4 and the proof of Corollary 9.3: "for the
  quadrangle, n^2 - 10 > 30 if and only if n >= 7"), by the "AI Proved
  What?" episode ("7 is the smallest exponent in this family that works")
  and by the mathvis.net article. A05 confirms it as an exact identity in n.
- **Bounds.** No checked printed number is wrong. The printed bounds are
  valid, and the two uniform constants are sharp: the variance bound 1/4 of
  O09 is attained (two endpoints with weights 1/2), and the elementary
  inequality of O02 is attained (for example by full layers). Both have
  parameter-dependent refinements that the paper does not need: for slopes
  in [A, B] the weighted variance is at most (B - mbar)(mbar - A)
  (Bhatia-Davis), and for sum n_j = aN + b with 0 <= b < N the O02
  expression is at least b(N - b). Neither improves the constant 6 of the
  obstruction uniformly. (Both were pointed out in the AI review, finding
  12; the O02 one is checked by the greedy argument in PROOF.md section 4.)

No printed item failed.

## Method

- `check.py` (sympy 1.14.0). Pic(B) is Z^5 with the form
  diag(1, -1, -1, -1, -1). Divisors on B are formal sums over the ten
  branch components with coefficients in Q(n); their classes come from the
  strict-transform classes. The valuation vectors are computed from the
  incidences for each of the 720 numberings, and the gcd of the 2 x 2
  minors is taken at each node. The Chern numbers are sympy rational
  functions of n: the ramification coefficient 1 - 1/n, the strata of the
  stratification by ramification index with degrees d/n^s, and
  d = n^5 for the substitution. Riemann-Roch is a graded model: Chern
  characters and Todd classes are truncated polynomials in h on P^2, and
  on X they live on a symbolic Gram matrix of c_1(G), K_X and H. The
  inequalities are reduced to exact identities whose remaining terms are
  the named premises. The configuration in P^2 uses integer coordinates
  and cross products. The incidence figure is transcribed from the TikZ
  code. The check also confirms that each ledger item's printed fragments
  occur in the cited lines of the pinned source.
- `independent/independent_check.py` was written by a separate Claude agent
  from the TeX and a task specification (`independent/TASK.md`), without
  seeing `check.py`. The TeX copies in `independent/` were its inputs while
  it was written; at run time it compares with targets transcribed into the
  code. It uses only the standard library: its own Laurent polynomials in n
  over Fraction, its own multivariate polynomials and rational functions,
  its own truncated Chow ring with a symbolic Gram matrix, and its own
  integer lattice code. It derives K_B by adjunction and td(P^2) from the
  power series of x/(1 - e^-x). Its methods are in `independent/NOTES.md`.
- Both print the same canonical summary (34 verdicts and 28 value lines).
  Its SHA-256 is
  `cf3fb197b7e5f67275ae190210fbcd850710a4c662a87acd07b968fce3fc87bb`, and
  both programs pin it. The two share one statement specification and its
  comparison values and output contract, so their agreement corroborates
  the computations; fidelity to the TeX rests on the source fragments (which
  only `check.py` checks at run time) and the AI review. Separate-agent
  authorship is reported provenance (`independent/NOTES.md`).
- Seven negative controls per implementation each change one hypothesis or
  one stated comparison value. Each must exit 1 under `python3` and
  `python3 -O`, print `RESULT: fails` and reject its intended item:
  - `collinear-triple` (p_4 = (1:1:0), on the line p_1 p_2): B05;
  - `no-exceptional-branch` (Delta = L_1 + ... + L_6): B06, since the class
    becomes 6l - 3 sum e_i;
  - `full-ramification` (the branch coefficient in the canonical formula set
    to 1 in place of 1 - 1/n; the cover is not changed): C01, since
    K_B + Delta = -K_B;
  - `stratum-degree` (nodes covered with degree d/n): C04, since c_2/d
    becomes 2 + 5/n;
  - `todd-P2` (td(P^2) = 1 + h + h^2): O04, since the printed left side has
    the coefficients 3/2;
  - `interval-two` (slopes in an interval of length 2): O09, since the
    variance reaches 1;
  - `exponent-five` (n = 5): P01, since H^2 = 625 and
    K_X^2 - 2c_2 = 1875 <= 3750 = 6H^2 (both programs report this
    inequality).

  Their stdout is recorded in `logs/controls/`, and the items each control
  also makes fail are listed in `verification.json`.

## Reproduce

```sh
JOBS=4 bash reproduce.sh     # needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python -m unittest -q test_check
```

`reproduce.sh` checks `source/SHA256SUMS`, runs the unit tests in both
modes, compares both outputs (in both modes) with `output.txt`,
`independent/output.txt` and the pinned summary hash, checks that the two
canonical blocks are byte-identical, and runs all 28 control runs,
comparing each stdout with `logs/controls/`. Runtimes and hashes are in
`verification.json`. The recorded interpreter is CPython 3.13.15.

## Sources

`source/` holds `paper.tex`, `surface.tex`, `references.bib` and the paper
README at `fd4aeeb`, with `SHA256SUMS`, and the openai/math Apache-2.0
license. `source/paper.tex` is the destination row's pin: row 195
`source_sha256` is `76d8de92...5d94dea0`. The preprint directory has the
same tree (`655e0ab` for `build/`) at openai/math HEAD `231fff3` (checked
2026-12-05); its only commit is `adc7f12`. `independent/` holds copies of
the two TeX files it reads, and `reproduce.sh` compares them with `source/`.

## Prior work

- **Lean scope note.** openai/math `lean/docs/195.md` (blob `79d15cf` at
  `fd4aeeb`) says the linked formalization "verifies only the
  ring-theoretic candidate": a three-dimensional complete Noetherian
  integrally closed local domain over C with residue field C. The comparator
  statement `OAI.SmallCM.candidate_ring_properties`
  (`lean/ComparatorChallenges/SurfaceConeCandidateSupport.lean`, a statement
  with a placeholder proof) lists only ring properties; its configuration
  `SurfaceConeCandidateSupport.json` (blob `760584b` at `fd4aeeb`) names
  `OAI.AlgebraicGeometry.SurfaceCones.CandidateRing` as the solution module.
  The note was revised at HEAD `231fff3` (blob `991b9b5`,
  commit `42907c9`, 26 October 2026) to add that the module conclusion, "the
  numerical obstruction used to prove it, and the counterexample
  essentially of finite type are outside this comparison."
- **Lean supporting files.** The tree
  `lean/OAI/AlgebraicGeometry/SurfaceCones/` also contains `Arithmetic.lean`
  (blob `10f34ac`, the same at `fd4aeeb` and `231fff3`). It proves
  `exponent_seven` (`5 * 7^3 = 1715`, `7^3 (7^2 - 10) = 13377`,
  `6 * 1715 < 13377`), the finite-layer inequality of Lemma `lem:lattice`
  (`layer_square_le`, `layer_determinant_numerator_nonneg`), the weighted
  variance bound (`weighted_variance_le_quarter`) and the mixture identity
  (`mixture_identity`). These are the scalar steps behind P01, O02, O08 and
  O09, stated for given numbers. `exponent_seven` is a closed integer
  computation with no surface invariants among its premises; nothing in
  these files derives H^2 or K_X^2 - 2c_2(X) from the surface. `ModuleDepth.lean` states the module claim as a `Prop`
  (`MainClaim`). We read these files at both commits; we did not build the
  Lean project, and the scope note does not list them.
- **Collected context.** mathcommunity/oai-math-revised
  `preprints/.../AGENT_NOTES.md` (commit `ab08755`, collected by Claude
  Opus 5.5 and GPT-6 Astra on 2026-10-30) lists the follow-up survey by
  Anghel, google-deepmind/formal-conjectures issue
  #6912 and PR #7214 (both open on 2026-12-05; the PR adds only a reference
  note), and the expositions below.
- **Anghel's survey.** C. Anghel, arXiv:2610.30027v1 (21 October 2026),
  restates Proposition `prop:surface` (his Proposition 8.6) and the n = 7
  numbers, and gives in his Section 10 a written proof of the obstruction
  theorem in every dimension m >= 2 (Theorem 10.3, with Theorem 8.2 the case
  m = 2). His Table 4 and the proof of Corollary 9.3 give the threshold
  n >= 7 for the quadrangle family ("n^2 - 10 > 30 if and only if n >= 7").
  He discloses that ChatGPT and Claude were used, "including drafting of the
  proofs in Sections 9 and 10". It is a written proof, not an executable
  check, and we read only the passages cited here.
- **Expositions.** "AI Proved What?" episode 195
  (aiprovedwhat.com; the site says it is made with Claude) reports 1715,
  13377 and 10290, its own arithmetic -0.150 for the upper end of the
  variance window, and "By our arithmetic, 7 is the smallest exponent in
  this family that works"; it says it has seen no expert review. The Open
  Mathematics Courses unit on small Cohen-Macaulay modules (openmaths.org)
  says it was "Written and self-checked by Claude Opus 5.5" and that
  self-checking is not independent review. The mathvis.net article
  (Japanese) restates `H^2 = 5n^3`, `K_X^2 - 2c_2 = n^3(n^2 - 10)` and the
  step `7 - (-10) - 15 = 2`, notes that the bound holds at n = 3, 5 and
  first fails at n = 7 and that n = 5 gives K^2 = 3c_2, and reports that
  its exact arithmetic and the incidence figure were computed and checked
  while it was written; its author says the paper's proofs were not
  verified. We found no published executable ledger of these calculations
  in these sources (pages read 2026-12-05).
- **No audit found** of this paper in kusasyu36/openai-math-audit,
  acprk/openai-math-remarks, maximusrufus/openai-math-replays or
  ukbiwin-oss/openai-math-verification (repository trees listed
  2026-12-05). JJardine919/openai-math-audit (`4defc76`) has no family 195
  entry in its `RESULTS.tsv`; its `reviews/rank_195.json` is the 195th
  ranked paper, family 117. At the destination, row 195's `claim_checked`
  holds only the claim, and the two issue and PR search hits for "195"
  (#76, #79) contain the number 10^-195 only.

**What this adds** (once published). An executable, exact ledger in two
implementations, each item tied to its source lines with its premises
named: the derivation of K_X^2, c_2(X), H^2 and their gap symbolically in n
from the Picard lattice of B and the incidences of the complete quadrangle
(which the Lean files do not contain); the incidence figure; the
independence of the valuation vectors at every node for every prime n and
every numbering of the lines; the Riemann-Roch, Noether and mixture algebra
of the obstruction as exact identities; and five consistency checks the
paper does not print, two of which (the n = 5 equality and the n >= 7
threshold) re-derive observations already made in the sources above. The
n = 7 arithmetic and three scalar lemmas are proved in OpenAI's Lean files
as closed statements; this packet supplies, for the corresponding paper
steps, the derivation of the geometric numbers that those statements take
as given.

## Limitations

- This checks numbers and identities, not the theorem. The geometric and
  homological steps are outside scope (ledger items N01 to N13): the
  Kummer-cover lemma, the ramification, projection and Euler-characteristic
  formulas, ampleness and global generation of H, the completed cone and
  its regular model, the slope-balancing lemma, the Grothendieck-group
  identity, Riemann-Roch, Bogomolov's inequality, the Hodge index theorem
  and Noether's formula. The theorem rests on the paper's proofs.
- The Chern numbers are derived from the lattice data and the formulas as
  the paper states them. If a formula were wrong, the ledger would
  reproduce the paper's numbers anyway. A01 to A04 test the numbers only
  against necessary conditions (Noether on B, an Euler characteristic
  computed in P^2, integrality, Miyaoka-Yau).
- The symbolic identities hold for every n (PROOF.md section 3). The added
  integer checks run n < 200, with the general argument in PROOF.md
  sections 5 and 6.
- The two implementations share one statement specification
  (`independent/TASK.md`). Their agreement checks the computations, not the
  transcription. The source-fragment check and the AI review compare the
  ledger with the TeX.
- The row status stays `not-finite`. No novelty is claimed. AI review is
  not human review.

## Attribution

Alexander Richard Towell (`queelius`, ORCID 0000-0001-6443-9897), with
Anthropic Claude (Claude Code). One separate OpenAI Codex review is recorded
in `REVIEW.md`. The paper and its argument are by OpenAI. The Lean files
cited under prior work are OpenAI's.
