# Family 197: exact type table and word-decay certificate (torsion-free paper)

**Status.** Finite computation done, with two independent implementations that
agree by hash. Written arguments are in [PROOF.md](PROOF.md); they were
AI-reviewed, not human-reviewed. Filed as a supplement under `rows/197/design/`
following claim [#55](https://github.com/piiiico/openai-math-counterexamples/issues/55).

## Background

Row 197 of `piiiico/openai-math-counterexamples` covers four OpenAI papers,
and its census status is `not-explicit`. This packet checks one of them:
*A Torsion-Free Group Algebra That Is Not Directly Finite* (4 October 2026).
The source is openai/math commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`,
directory
`preprints/A-Torsion-Free-Group-Algebra-That-Is-Not-Directly-Finite-October-4-2026/build/sections`.
This is the row's primary paper (`assembly.tex:3-10`), and it is the only one
of the four without a Lean formalization (`lean/docs/197.md` lists the other
three).

The paper takes the group from a random outcome. Before choosing any edges,
though, Section `sec:random` fixes a deterministic finite structure, in
`random.tex:14-221`. That structure has these parts:

- the alphabet PG(2,128) plus seven extra letters;
- the Fano-complement family 𝒟;
- the counts a_m and b_m (`eq:extra-counts`);
- an assignment of label sets S_x;
- `prop:types`;
- the turn weights and counts (`eq:turn-weights`, `eq:turn-count`);
- the row bounds of `lem:word-decay`.

`prop:types` is used in `prop:parity` (`algebra.tex:56-118`) and in the assembly
at `assembly.tex:19-22`. `lem:word-decay` drives the bounded-path estimates
in `patterns.tex`.

## Finding

Every finite statement checked holds exactly as written. No correction is
needed. The paper leaves several objects implicit, and the packet makes them
explicit:

1. **The plane.** PG(2,128) is built as the Singer difference set
   D0 = {i mod 16513 : Tr(α^i) = 0}, where α is a root of x^21+x^2+1 and Tr
   is the trace from F_{2^21} to F_{2^7}. The checks show that α has order
   2^21-1 and that every nonzero residue is a difference of D0 exactly once.
   Lemma 1 in PROOF.md gives all the incidence axioms from this.
2. **The Fano complements.** Exhaustively, each member has 4 elements, two
   members meet in 2, each letter lies in 4 members and each pair in 2.
3. **The counts.** a_m and b_m are integers exactly when m ≡ 1 (mod 4). The
   paper's sufficient demand bound (`random.tex:66-73`) first holds at
   **m = 13**. It holds for every m ≡ 1 (mod 4) with m ≥ 13 (Lemma 3), but it
   is not necessary:
   the explicit table below also fits at m = 5, 9 and 17.
4. **An explicit type table** at m = 13, which makes "Fix one such
   assignment" (line 74) concrete. Here a_13 = 419 and b_13 = 387. Each D_k
   occupies consecutive line classes, and no class holds two nonempty extra
   parts. For this table `prop:types` holds over all 214,669 + 198,156
   vertices:
   - the label balance holds for all 16,520 letters (1677 occurrences in A,
     1548 in B);
   - the sizes are exactly {129, 133, 136};
   - the parity holds for every ordered pair. The histogram of |S_x ∩ S_x'|
     over all (214669)^2 pairs in A × A has one even entry, the pair
     (x_A, x_A). Every value in A × B is odd.
5. **Explicit constants for `eq:turn-count`.** The paper writes O(1). PROOF.md
   Lemma 4 shows that the error is at most 4(q+1) + (q+1)p = 8537349/16513
   < 517.01 for every m ≡ 1 (mod 4) and every assignment that follows the
   paper's rule. For the m = 13 table, the exact error ranges over all reduced
   turns are [-166794/16513, 179979/16513] in A and [-129/2, 163466/16513]
   in B.
6. **Explicit `lem:word-decay` data.**
   - Over all 16,520 rows, (Mf)(t) takes three values. Both of the paper's
     row bounds hold and both are attained.
   - The certificate constant is λ = 71589573988/72026254783 ≈ 0.993937.
   - With the paper's δ = -(1/4) log λ ≈ 1.5203 · 10^-3, the proof gives
     `eq:word-decay` for every **h ≥ h0 = 3653**. This threshold is exact and
     least for the proof's inequality 4|T|λ^(h-1) ≤ λ^(h/2).
   - The Perron root of M is the Perron root of an equitable 3 × 3 quotient.
     A Sturm sequence encloses it: floor(10^12 ρ) = 993316764030. This is
     context only; the lemma does not use it.

No novelty is claimed. Everything here is elementary. The value lies in an
exact, reproducible confirmation and in explicit objects and constants where
the paper says "fix one", "O(1)" or "sufficiently large".

## Scope and limitations

- **Finite computation:** items 1 to 6, all in exact integer and rational
  arithmetic, exhaustively over the finite structures named.
- **Written proof:** in PROOF.md. It covers:
  - the difference-set-to-plane lemma and that the plane is Desarguesian;
  - the reduction of pair parities to a type-class count;
  - the demand bound for all m ≥ 13;
  - the uniform turn-count constant;
  - the equitable quotient and the Perron argument.

  None of it is kernel-checked.
- **Not covered:**
  - the random matchings, conditioning on girth (`random.tex:223` onward) and
    the bounded-path estimates;
  - the choice of a good outcome (`assembly.tex`), and hence any explicit
    group or explicit a, b;
  - the other three papers of row 197.

  Row 197's `not-explicit` status is unchanged.
- The type table is one valid choice at m = 13. The rest of the paper needs
  m much larger. At those m the same rule still follows the paper's rule,
  checked at m = 77, but a line class can then hold several extra parts.
- **AI review:** `REVIEW.md` records one separate OpenAI Codex review and its follow-up pass on the fixes. It is
  not human peer review.

## Reproduce

Python 3.13.15, standard library only. From this directory:

```sh
bash reproduce.sh
```

The script does the following:

- verifies the source hashes;
- runs the unit and integration tests under `python3` and `python3 -O`;
- checks that both implementations reproduce their committed `output.txt`
  byte for byte;
- checks that both print the pinned summary hash;
- runs each implementation's five negative controls under `python3` and
  `python3 -O`. Each must exit 1 with `RESULT: fails`.

Expected final line:
`RESULT: family 197 design checks, hash agreement and rejection controls reproduced`.
`check.py` takes about 1.5 s.

```sh
python3 check.py                                       # RESULT: holds, exit 0
python3 -O check.py --negative-control f-one           # RESULT: fails, exit 1
python3 check.py --summary-json summary.json           # the hashed canonical JSON
python3 independent/independent_check.py               # second implementation
```

| Control | Mutation | `check.py` checks that fail | independent checks that fail |
| --- | --- | --- | --- |
| `six-extras-root` | x_A gets six extras | label balance in A, size set, root parity, AA and AB parity, both-extra counts | label balance, root parity, AA and AB parity |
| `fano-lines` | Fano lines in place of their complements | the four design numbers, label balance in A and B, size set, AA and AB parity, both-extra counts | the four design numbers, label balance, AA and AB parity |
| `m-3-mod-4` | m = 15 | integrality of a_m (the table is then skipped) | integrality, demand bound at m (the table is then skipped) |
| `f-one` | f = 1 everywhere | the row bound (rows with tbar extra give 6/4 + vp^2 > 1), λ < 1, λ equal to the paper bound | the row bound, λ < 1, h0 |
| `perturbed-singer` | one element of D0 moved | the perfect-difference check (plane-dependent checks are then skipped) | both difference checks, line and point incidence, AA and AB parity, both-ordinary counts |

The exact stdout of every control run of both implementations is committed in
`logs/controls/`. `reproduce.sh` requires each run, under both `python3` and
`python3 -O`, to match its record byte for byte and to contain no internal
error. So a control cannot pass by failing for an unrelated reason. A unit test
also pins `check.py`'s failing checks, and another feeds `check.py` a table
with one D_0 vertex moved to a neighbouring class. That table rejects only on
the spread check.

## Two implementations

- `check.py` (Claude) uses the following methods:
  - bit-spreading squares in F_{2^21};
  - a difference-count array for D0;
  - per-class sums for the rows of M;
  - a Sturm sequence for the Perron root.
- `independent/independent_check.py` was written by a separate Claude agent.
  The agent had only `source/random.tex` and a task specification, which
  listed the fixed data, the checks, the canonical-summary format and the
  controls. It never saw `check.py`. It computes the trace by F_2-linearity
  and checks the plane with Python-int bitsets.

Both emit the same canonical JSON summary (`json.dumps`, sorted keys,
fractions as strings) with SHA-256
`1dbf3f357c734da667bd050da1534363d35c7af0bd9c2cf51629c90fa47e5318`, and `check.py` pins that value as its last check.

## Sources and attribution

- `source/random.tex`, `source/assembly.tex` and `source/introduction.tex` are
  copied from openai/math at the commit above, under the Apache-2.0 license
  (`source/LICENSE-Apache-2.0.txt`). `sha256sum -c source/SHA256SUMS` checks
  them.
- The hashes of `introduction.tex` (`36fe03e6...`) and `assembly.tex`
  (`3987e23e...`) equal the first two `source_sha256` values of row 197 in
  `rows.tsv`. `random.tex` (`bb172b92...`) is not among the row's pins.
- The file is unchanged at openai/math HEAD `3344da59991e` (2026-11-25).
- The construction and the arguments are OpenAI's. Pico (Håkon Åmdal)
  wrote the row 197 census entry.
- acprk's R14 audits the analogous design of family 196 (three extras), and
  acprk's R3 re-parametrizes the odd-characteristic paper. Neither covers
  this paper's design, and nor do kusasyu36/openai-math-audit, the Latent
  Seminar index, or `rows/197`. All were checked on 2026-11-29.

Contribution by Alexander Richard Towell, with Anthropic Claude (Claude Code)
assistance in the implementation, the verification, the prose and the
independent implementation. OpenAI Codex provided the review.
