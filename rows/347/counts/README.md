# Row 347: exact ledger of the integral counts below the stable Morse number

Filed as a supplement under `rows/347/counts/` following claim [#88](https://github.com/piiiico/openai-math-counterexamples/issues/88).

## Scope

The paper is "Hamiltonian Fixed Points Below the Stable Morse Number in
Dimension Twenty-Two" (openai/math, 5 October 2026,
`preprints/Hamiltonian-Fixed-Points-Below-the-Stable-Morse-Number-in-Dimension-Twenty-Two-October-5-2026/build/`,
commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). Theorem `thm:main`
(`introduction.tex:37-53`) states that for every m >= 1 there is a simply
connected closed Kahler 22-manifold M_m = X_m x Y with
`SM(M_m) = 80 + 1968m` and a Hamiltonian diffeomorphism with exactly
`80 + 1952m` nondegenerate fixed points, so the fixed-point count is at most
`(1 - 1/128) SM(M_m)`. Destination row 347 records this as `not-finite`.

The numbers come from a chain of integral homology counts:

- the bielliptic surfaces S_2, S_3 with torsion (Z/2)^2 and Z/3, from the
  Smith normal forms of zeta_p - 1 (`geometry.tex:41-142`);
- X_m, CP^9 blown up along m copies of S_2 and of S_3 x CP^1 x CP^1, with
  `b(X_m) = 10 + 176m` and the torsion profiles a = (2^6),
  q = (1,3,4,4,3,1) (`geometry.tex:357-383`, `counts.tex:15-44`);
- the products C_m = X_m x CP^1 and M_m = X_m x Y, the table of primary
  multiplicities and their degreewise maxima, `lambda(C_m) = 20 + 488m`,
  `lambda(M_m) = 80 + 1968m` and the gap `16m` (`counts.tex:46-110`);
- the deficit `m/(5 + 123m) >= 1/128` and the choice of m for a given R
  (`counts.tex:112-141`), and the field and cyclic Floer comparisons
  (`counts.tex:143-175`);
- the counting and dimension steps in `morse.tex`, `dynamics.tex` and the
  handle appendix.

`identities.json` is the ledger: 41 checked items, each with its file:line,
the statement as printed, printed fragments that `check.py` finds in the
cited lines of the pinned source (a source anchor, not a fidelity proof),
the form checked, the method, the result, a `kind`, what is `executed`, and
the `premises` taken from the source where they apply. The kinds are:

- **exact lattice computation** (4 items: S01, S02, S03, Y01): computed from
  the definitions, such as the matrix of zeta_p on Lambda_p, the deck
  transformations as affine maps, and the circle weights in charts;
- **count from building blocks** (18 items): computed symbolically in m from
  the stated building blocks H_*(S_p), H_*(CP^n) and H_*(Y), with the
  integral blow-up formula and the Kunneth formula (all Tor terms
  computed). The groups are built again with integer multiplicities at
  m = 1..5 and compared; there every generator count is the number of
  nonunit invariant factors of the degree's diagonal relation matrix (each
  item's `executed` field says which comparison it makes). The blow-up
  formula, the Kunneth theorem and the surface ranks are premises;
- **algebraic step** (14 items): the identity, inequality or integer
  arithmetic inside a printed step. The analytic and topological premises
  (Sard, duality, Smale's theorem, the Morse attachment, the Lipschitz
  bounds) are named in the item and not computed;
- **consistency check (added)** (5 items: S05, X04, Y03, T07, T08): results
  that the paper does not print in this form.

It also lists 13 steps that are not checked (N01 to N13), with the reason.
N12 names printed formulas that are not ledgered. The ledger checks the
counts that follow from the stated building blocks. It does not check the
blow-up proposition, Smale's theorem, the stable lower bound or the
Hamiltonian construction.

## Finding

- **All 41 checked items hold.** For the 36 manuscript items, each executed
  check agrees with the paper as printed, given the source premises named in
  its row. No checked statement needed a correction, and no typo affects a
  checked item. The 5 added checks are not printed in this form.
- **Surfaces** (S01 to S07). Z_3 - I = [[-1,-1],[1,-2]] as printed, with
  determinant 3 and Smith normal form diag(1,3); Z_2 - I = -2I with
  diag(2,2). The deck transformations, written as exact affine maps,
  satisfy a^p = translation by 1, ad = da and the two conjugation rules,
  and the abelianized presentation gives H_1 = Z^2 + T_p. The Euler
  characteristic step gives rank H_2 = 2.
- **The surface homology by a second route** (S05, added). S_p is the
  mapping torus of zeta_p on E_p times a circle. Its cellular chain
  complex gives H_* = Z, Z^2 + T_p, Z^2 + T_p, Z^2, Z for both p by Smith
  normal form, without duality.
- **X_m** (B01, B02, X01 to X03). The duality reindexing gives the shifts
  i - 2j, the codimensions are 7 and 5 with 6 and 4 shifts,
  `b(X_m) = 10 + 176m`, and the torsion of X_m is exactly (Z/2)^{m a_j} +
  (Z/3)^{m q_j} in degrees 1+2j and 2+2j. The generating polynomial
  `(u+u^2+u^3+u^4)(1+2u+u^2)` is the computed shift polynomial times the
  computed 3-torsion polynomial of S_3 x CP^1 x CP^1.
- **The table** (K01 to K08). The full Kunneth formula produces no Tor
  terms. All six rows of Table `tab:profiles` hold in both degree lists,
  with sums 24, 32, 34, 96, 128, 140. At m = 1..5 the generator rows
  agree, in every degree, with the invariant factors of the degree's
  diagonal relation matrix. Then
  `sum t_i = 68m, 280m`, `lambda(C_m) = 20 + 488m`,
  `lambda(M_m) = 80 + 1968m` and `lambda(M_m) - 4 lambda(C_m) = 16m`.
- **The theorem's numbers** (T01 to T06). The index counts
  `r_i + t_i + t_{i-1}` of C_m sum to `20 + 488m`, four fixed components
  give `80 + 1952m`, the deficit is `m/(5 + 123m)`, and
  `m/(5 + 123m) - 1/128 = 5(m - 1)/(128(5 + 123m))`, so the bound holds
  exactly for m >= 1. The choice `m = max{1, ceil((R-80)/1968)}` gives
  `SM >= R`.
- **delta = 1/128 is attained at m = 1** (T07, added). The deficit ratio
  increases from 1/128 at m = 1 toward 1/123 and never reaches it. So
  1/128 is the largest constant that holds for every m >= 1. The
  theorem's conclusion asks only that some member with SM >= R satisfy the
  bound, and for that the same counts give every delta < 1/123: take m
  also at least ceil(5 delta/(1 - 123 delta)). The value 1/123 itself is
  not attained. This is an observation about this family, not a
  correction, and it says nothing about other examples.
- **Remarks** (R01, R02). The field Betti numbers are `80 + 1792m`,
  `80 + 1920m` and `80 + 1408m`. The minimal Chern number is 1, each
  parity has multiplicities 96m and 128m and 128m generators, and the
  cyclic bound is `80 + 1920m`, 32m below the fixed-point count.
- **Consistency** (X04, Y03, T08, added). For X_m, C_m and M_m the computed
  groups have H_0 = Z and H_1 = 0, and they satisfy the Poincare-duality
  symmetries of rank and torsion. The Euler characteristics are 10, 20,
  80. chi(Y) = 8 equals chi of the four fixed lines. Four times the
  alternating sum of the T02 index counts equals chi(M_m) = 80, as the
  Lefschetz theorem requires of the signed fixed-point count, given the
  fixed-point correspondence and the local index argument (PROOF.md
  section 5).
- **Morse and handle steps** (M01 to M03, H01, H02, D01). The summed chain
  bound and the excess identity hold for symbolic sequences. The chain
  bound also holds on the S05 complexes. On the side boundary the
  Lagrange system gives only u = 0 or v = 0, with values +-T^2. The cutoff
  constant composes as printed. The dimension conditions hold for every
  D >= 9. The short-period inequality forces m = 0.
- **Valid but loose** (observations, not corrections):
  - the delta observation above;
  - in the short-period lemma (`dynamics.tex:52-66`), periodicity gives
    `|y(t) - y(t_0)| <= m min(|t - t_0|, T - |t - t_0|)`, whose average
    over a period is `Tm/4`. So the printed `m <= LTm` could read
    `m <= LTm/4`, and `tau = min(eta, 4/L)` would do. The lemma needs only
    some tau > 0 (D01 checks the integral `T^2/4`);
  - the handle-dimension inequalities checked in H02
    (`handles.tex:56, 62-63, 181`) already hold for D >= 7; only the stated
    margin "D - 1 >= 8" (`handles.tex:184`) uses D >= 9. This concerns the
    checked arithmetic only; whether the handle argument itself needs
    D >= 9 is not examined. The independent implementation noted this
    first (`independent/NOTES.md`).

No printed item failed. No printed homology group, count or deficit
formula needed a correction.

## Method

- `check.py` (sympy 1.14.0). Graded groups are tables of free ranks and
  cyclic multiplicities, affine in a symbol m. The blow-up formula and the
  full Kunneth formula (Tor terms included) build X_m, C_m and M_m.
  Generator counts are taken degree by degree. Symbolically, a count is the
  dominating p-rank. At m = 1..5 it is the number of nonunit invariant
  factors of the diagonal relation matrix (gcd/lcm reduction, which K01
  cross-checks against sympy's Smith normal form). Lattice and surface
  computations use sympy's Smith normal form. It also checks that each
  ledger item's printed fragments occur in the cited lines of the pinned
  source.
- `independent/independent_check.py` was written by a separate Claude agent
  from the TeX and a task specification (`independent/TASK.md`), without
  seeing `check.py`. The TeX copies in `independent/` were its inputs while
  it was written; at run time it compares with targets transcribed into
  the code. It uses its own sparse integer Smith normal form for every
  invariant factor (including the per-degree groups at m = 1..5, built by
  applying the blow-up formula 2m times), its own affine-in-m arithmetic,
  and 3 x 3 and 4 x 4 triangulated tori for the surface homology. sympy
  appears only as a Groebner-basis cross-check in M02. Its methods are in
  `independent/NOTES.md`. After the AI review, the coordinating agent
  changed one line of its driver (see `REVIEW.md`, finding 12).
- Both print the same canonical summary (41 verdicts and 32 value lines).
  Its SHA-256 is
  `21c26c03eca07911f2a248cb84b0032e39a3193daa990c4fd96e69d6355fe10b`, and
  both programs pin it. The two share one statement specification, so their
  agreement corroborates the computations; fidelity to the TeX rests on the
  source fragments and the AI review.
- Six negative controls per implementation each change one hypothesis, one
  counting rule or one stated comparison value. Each must exit 1 under `python3` and
  `python3 -O`, and must produce its intended rejection (`CONTROL_TARGETS`
  in `check.py`, enforced by `reproduce.sh`):
  - `zeta6-action` (zeta_6 = 1 + zeta_3 in place of zeta_3): S02 fails,
    since zeta_6 - 1 is a unit and its Smith normal form is diag(1,1). The
    mutated action on E x E_3 has order six and its cube has fixed points,
    so the mutated quotient is not a bielliptic surface; the torsion-free
    groups the controls report are those of the mutated mapping torus;
  - `blowup-c-shifts` (shifts j = 1..c instead of 1..c-1): X01 fails,
    since b(X_m) becomes 10 + 216m;
  - `drop-P1xP1` (Z_3 = S_3): X02 fails, since the 3-torsion polynomial is
    u + u^2 + ... + u^6;
  - `sum-primes` (counting rule changed: generators = number of
    prime-power summands, no Chinese-remainder merging): K08 fails, since
    the gap becomes 0;
  - `mod2-grading` (counting rule changed: generator counts of the parity
    aggregates instead of degree by degree): K05 fails, since the totals
    become 64m and 256m;
  - `delta-127` (comparison value 1/127): T04 fails, since
    m/(5 + 123m) < 1/127 at m = 1.

  Other items may also fail under a control. In the independent
  implementation an item whose prerequisite was not recorded is reported
  as `skipped` and its verdict is `fails`; no item is skipped under the six
  controls, and a skipped or erroring intended item does not count as its
  intended rejection.
- `PROOF.md` gives the written arguments that extend the finite checks:
  the mapping-torus model, the generator count for distinct primes, why
  the affine forms hold for every m >= 1, the choice of m for every R, the
  Lefschetz index argument, the linear inequalities for every dimension,
  the general forms of the Morse, handle and short-period algebra, and the
  deficit ratio.

## Reproduce

```sh
JOBS=6 bash reproduce.sh     # needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
uv run --no-project --python 3.13 --with-requirements requirements.txt python -m unittest -q test_check
```

`reproduce.sh` checks `source/SHA256SUMS`, runs the unit tests in both
modes, compares both outputs (in both modes) with `output.txt`,
`independent/output.txt` and the pinned summary hash, checks that the two
canonical blocks are byte-identical, and runs all 24 control runs,
comparing each stdout with `logs/controls/`. Runtimes and hashes are in
`verification.json`. The recorded interpreter is CPython 3.13.15.

## Sources

`source/` holds the five section files, the handle appendix, `main.tex`,
`references.tex` and the paper README at `fd4aeeb`, with `SHA256SUMS`, and
the openai/math Apache-2.0 license. `source/introduction.tex` is the
destination row's pin: row 347 `source_sha256` is `fbd2ecb7...6cc8d71`.
The preprint directory has the same tree (`fd0bb6a`) at openai/math HEAD
`231fff3` (checked 2026-12-05); its only commit is `adc7f12`.
`independent/` holds copies of the six TeX files it reads, and
`reproduce.sh` compares them with `source/`.

## Prior work

- **Lean.** openai/math `lean/docs/347.md` (blob `befa6c4`, the same at
  `fd4aeeb` and `231fff3`) covers only "Three fixed points on the symplectic
  quadric threefold", a degenerate counterexample to the critical-number
  bound (`ArnoldCounterexample.lean`). It says the nondegenerate
  Morse-number construction is not included. Nothing in this paper is
  formalized.
- **Latent Seminar note**
  (https://lowrank.github.io/latent-seminar/OpenAI-Math/347-arnold-fixed-point-bounds,
  7 October 2026) covers all five family-347 manuscripts. It restates the
  profiles, the totals 34 and 140, `b(X_m) = 10 + 176m`,
  `lambda(M_m) = 80 + 1968m`, the deficit 16m and 1/128 in prose, with no
  code. It says it "is not an independent verification of the complete
  proofs". It does not treat the Smith normal forms or the surface
  homology.
- **Review record.** JJardine919/openai-math-audit `reviews/rank_460.json`
  (commit `4defc76`; the repository README says Lattice24's audit used
  Claude review agents) read every section and the first ~120 lines of the
  handle appendix, and found no gap. It lists the Smith normal form
  diag(1,3), the projection dimensions, the codimensions and the circle
  weights among the steps checked. It says the profiles a and q, their
  convolutions and the degreewise maxima were "Recomputed in Python", with
  the totals 34 and 140, both lambda values, the gap and the ratio as
  results, and it cross-checks the field Betti numbers and the Bai-Xu bound
  80 + 1920m. No script is in the repository.
- No audit of this paper was found in kusasyu36/openai-math-audit,
  acprk/openai-math-remarks, maximusrufus/openai-math-replays,
  ukbiwin-oss/openai-math-verification or mathcommunity/oai-math-revised
  (repository trees listed 2026-12-05).

**What this ledger adds.** A published, executable, exact ledger in two
implementations, each item tied to its source lines with its premises
named; the counts computed symbolically in m from the building blocks with
the Kunneth Tor terms computed, and every generator count confirmed by
Smith normal form at m = 1..5; the surface homology computed twice, once
from the deck-group presentation and once from a cellular mapping-torus
model without duality; and five consistency checks the paper does not
print: the second surface computation, the duality symmetries and
H_1 = 0, the Euler characteristics with the Lefschetz identity
4 chi(C_m) = chi(M_m), and the monotone deficit ratio with limit 1/123.
Much of the table arithmetic was already recomputed in that review
record; this packet makes it reproducible.

## Limitations

- This checks counts and identities, not the theorem. The topological and
  analytic steps are outside scope (ledger items N01 to N13): projectivity
  of S_p, the deck-group description, the projection lemma, the integral
  blow-up formula, the Kunneth theorem, the stable lower bound, Smale's
  theorem and the handle argument, the involution perturbation, the circle
  action on Y and the Bai-Xu theorem. The theorem rests on the paper's
  proofs.
- The counts are derived from the building blocks as the paper states them.
  If a building block or a formula were wrong, the ledger would reproduce
  the paper's numbers anyway. S05 and X04 test the building blocks only
  for internal consistency.
- Standard theorems (duality, universal coefficients, Riemann-Roch,
  Lefschetz) are used as stated; only their arithmetic is checked.
- The symbolic identities hold for every m (PROOF.md section 3). The
  explicit Smith normal forms are computed at m = 1..5 only.
- The two implementations share one statement specification
  (`independent/TASK.md`). Their agreement checks the computations, not the
  transcription. The source-fragment check and the AI review compare the
  ledger with the TeX.
- The row status stays `not-finite`. No novelty is claimed. AI review is
  not human review.

## Attribution

Alexander Richard Towell (`queelius`, ORCID 0000-0001-6443-9897), with
Anthropic Claude (Claude Code). One separate OpenAI Codex review is recorded
in `REVIEW.md`. The paper and its argument are by OpenAI. The review record
rank_460 is JJardine919's (Lattice24). The Latent Seminar note is cited by its URL.
