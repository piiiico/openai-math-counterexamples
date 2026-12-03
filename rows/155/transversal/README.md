# Family 155: explicit rigid residue transversals (dimension-three tile)

**Status.** Finite computation done, with two independent implementations that
agree by hash. Written arguments are in [PROOF.md](PROOF.md); they were
AI-reviewed, not human-reviewed. Filed as a supplement under
`rows/155/transversal/` following claim
[#62](https://github.com/piiiico/openai-math-counterexamples/issues/62).

## Background

Row 155 of `piiiico/openai-math-counterexamples` is *A translational tile with
no fully periodic tiling in dimension three* (23 September 2026). Its census
status is `not-finite`: the claim is about all tilings, and the tile T is
selected by terminating searches with no practical size bound
(`07-three-dimensions.tex:390-400`). The source is openai/math commit
`fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`, file
`preprints/A-translational-tile-with-no-fully-periodic-tiling-in-dimension-three-September-23-2026/build/sections/07-three-dimensions.tex`.

One finite gadget of T is Lemma `geom:random-representatives` (lines 33-92).
It asks for lifts t(v) ≡ v (mod m) of the residues v in (Z/m)^3 such that,
with T_* = T_0 minus {t(0)},

T_* - T_* ⊇ R_m = {d in Z^3 : |d|_inf <= m, d not in mZ^3}

(`eq:geom:difference-property`, line 45). This is the only property of T_0
that Lemma `geom:grid` (lines 201-260) uses; with periodicity and a volume
count, that lemma puts the centres of a periodic assembly on a grid
c_0 + mZ^3. The paper proves existence "for a sufficiently
large m" by a random choice of offsets in {-2, ..., 2}^3 and the union bound
(2m+1)^3 (1 - 27/15625)^(floor(m^3/3) - 1) < 1. Its closing remark
(line 396) says that an exhaustive search "then selects one", but no
transversal is written down. OpenAI's Lean formalization fixes m = 64 and
defines `rigidAssignment64 := Classical.choose exists_rigid_assignment64`
(`lean/OAI/Geometry/PeriodicTiling/ResidueTransversal.lean:165-166`), so the
Lean object is not explicit either.

## Finding

1. **Explicit transversals.** For every m in 4..27 and for m = 64 there is an
   explicit lift assignment with offsets in {0, 1}^3 that has the difference
   property:
   - `transversals/m4.json` and `transversals/m5.json` (found by a seeded local
     search);
   - for 6 <= m <= 27 and m = 64, the **SHA-256 rule**: h(v)_i is bit i of the
     first byte of SHA-256(`"m,v1,v2,v3"`), and h(0) = 0;
   - `transversals/m64.json` is that rule at m = 64, stored in the exact
     encoding of Lean's `LiftAssignment 64` (Fin 5 digits).
2. **Lean predicate.** `transversals/m64.json` satisfies the predicate of
   `exists_rigid_assignment64` exactly (PROOF.md, Lemma 1), so it is an
   explicit witness for that statement. This is checked by Python, not by the
   Lean kernel; a Lean proof for this ω would have to check all 2,146,662
   requested vectors, which I did not attempt. The Lean predicate differs from the paper's
   lemma in one way that matters: Lean restricts offsets to {-2, ..., 2},
   while the paper's statement allows any lift. All our objects are in the
   smaller Lean alphabet, so they satisfy both.
3. **Smallest m.** m = 2 is impossible for lifts of any size: 42 differences
   against 98 requested vectors (Lemma 3). m = 4 is possible. m = 3 is
   **not decided** (see below).
4. **Union-bound threshold.** The paper's bound first drops below 1 at
   **m = 28** (f(27) ≈ 1.97, f(28) ≈ 0.59), and stays below 1 for every
   m >= 28 (Lemma 4, exact). So the paper's own proof covers exactly m >= 28.
   The same argument with fair bits gives offsets in {0,1}^3 there too, so
   with item 1 a transversal with offsets in {0,1}^3 exists for every m >= 4.
5. **Lean's numbers.** 129^3 (15598/15625)^32000 < 1 and 32000 <= 87380 are
   rechecked exactly (they are already kernel-checked in Lean).

No novelty is claimed. Item 1 replaces "sufficiently large m" and "exhaustive
search then selects one" by explicit, checked objects at small m and at
Lean's m = 64.

## m = 3

Counting does not rule m = 3 out: 26·25 = 650 ordered differences against
316 requested vectors. I encoded "a lift assignment with offsets in [lo, hi]^3
has the difference property at m = 3" as CNF (`m3/gen_cnf.py`, standard
library) and ran CaDiCaL 2.1.3 on the Lean alphabet [-2, 2], on [-1, 1] and on
[0, 1]. See `m3/README.md` for the instances, their hashes and the runs. None
of these runs finished, so there is no certificate either way. (Only the tiny
sub-cases "all of T_* in [0,3]^3" and "[0,4]^3" came back UNSAT, without kept
certificates.) Seeded local search on m = 3 never got below 14 uncovered
vectors, which suggests (but does not show) that no transversal exists.

What is left is finite but unsolved:

- A model for any bounded alphabet would settle m = 3 for both the paper and
  Lean (positively).
- An UNSAT certificate for the Lean alphabet would settle Lean's predicate at
  m = 3 but not the paper's, which allows lifts of any size.
- For the paper's version, translating each component of the "useful pair"
  graph by a vector in 3Z^3 keeps every realized request, so every instance
  reduces to one with T_* in [0, 77]^3 (offsets in [0, 25]^3). That instance
  is much larger than anything run here.

## Scope and limitations

- **Finite computation:** items 1, 3 (m = 2), 4 (m <= 40 exactly) and 5, in
  exact integer arithmetic, exhaustively over all requested vectors.
- **Written proof:** PROOF.md. It covers the Lean-encoding match, the
  one-pair-one-vector lemma, the m = 2 count, the monotonicity of the union
  bound for m >= 28, and the existence statement for every m >= 4. None of it
  is kernel-checked.
- **Not covered:** the set U (a lift of the cyclic tile F of
  `stack:cyclic`, which is itself found by search), the full tile T, and any
  tiling.
  So row 155's `not-finite` status is unchanged: the row's claim is about all
  infinite translation sets, not about this gadget.
- The m = 64 object is pseudo-random. It is explicit and checkable, but it has
  no structure and no proof beyond the exhaustive check.
- **AI review:** `REVIEW.md` records one separate OpenAI Codex review. It is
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
  byte for byte, and that both print the pinned summary hash;
- runs each implementation's five negative controls under `python3` and
  `python3 -O` (in parallel, `JOBS=4` by default). Each must exit 1 with
  `RESULT: fails`, and its stdout must equal the record in `logs/controls/`.

Expected final line:
`RESULT: family 155 transversal checks, hash agreement and rejection controls reproduced`.
`check.py` takes about 30 s.

```sh
python3 check.py                                       # RESULT: holds, exit 0
python3 -O check.py --negative-control moved-lift      # RESULT: fails, exit 1
python3 check.py --summary-json summary.json           # the hashed canonical JSON
python3 independent/independent_check.py               # second implementation
python3 make_transversals.py --out-dir /tmp/t          # regenerates the three files
```

| Control | Mutation | What fails |
| --- | --- | --- |
| `moved-lift` | m = 4: residue (0,0,1) gets digits 000 | four requested vectors (±(4,-4,2), ±(2,-4,2)) lose every witness, in the search and in the enumeration |
| `wrong-residue` | m = 4: t((1,2,3))_1 increased by 1 | the point no longer represents its residue |
| `lean-alphabet` | m = 4: t((1,2,3))_1 set to 1 + 3m | offset 3 is outside Lean's {-2..2} |
| `m2` | also test the all-zero lift at m = 2 | the property fails, as Lemma 3 forces |
| `union-27` | claim the union bound at m = 27 | f(27) >= 1 |

## Two implementations

- `check.py` (Claude) decodes the Fin 5 digits, checks the residue bijection
  from the points, searches each requested vector's least witness in nested
  index loops, re-verifies every witness, and for m <= 8 enumerates
  T_* - T_* in full.
- `independent/independent_check.py` was written by a separate Claude agent
  that had only the paper section and a task specification
  (`independent/TASK.md`), never `check.py`.

Both emit the same canonical JSON summary (`json.dumps`, sorted keys) with
SHA-256 `b77381ffefde01889abc5cad99b44caa60dcfe558b5354fc6611a003c425521a`, and `check.py` pins that value as its last check. The
summary includes, for each m, the SHA-256 of the canonical least-witness
table, so the two implementations agree witness by witness, not only on the
verdict.

## Sources and attribution

- `source/07-three-dimensions.tex` and the Lean files
  `source/{ResidueCoordinates,ResidueLiftPairs,ResidueCountBound,ResidueTransversal,MarkedTile}.lean`
  are copied from openai/math at the commit above, under the Apache-2.0
  license (`source/LICENSE-Apache-2.0.txt`). `sha256sum -c source/SHA256SUMS`
  checks them.
- The hash of `07-three-dimensions.tex` (`392bafc7...`) equals the second
  `source_sha256` of row 155 in `rows.tsv`. The tex file and
  `ResidueTransversal.lean` are unchanged at openai/math HEAD `3344da59991e`
  (2026-11-25).
- The construction and the arguments are OpenAI's. Pico (Håkon Åmdal)
  wrote the row 155 census entry.
- Overlap checked on 2026-11-29: no `rows/155`, no issue or PR on the
  destination mentions row 155 or this paper, the Latent Seminar note
  `155-translational-aperiodicity` computes nothing, and a GitHub code search
  finds only mirrors and translations of the paper and of the Lean file.

Contribution by Alexander Richard Towell, with Anthropic Claude (Claude Code)
assistance in the implementation, the verification, the prose and the
independent implementation. OpenAI Codex provided the review.

## Correction, 2026-11-30

In "m = 3", the bullet "A model for any bounded alphabet would settle m = 3 for
both the paper and Lean (positively)" overstates the Lean half. A model
settles Lean's predicate directly when, in each coordinate, its offsets on the
nonzero residues span at most 4 (five consecutive values): shifting one
coordinate's offsets by a constant keeps every difference, and then lands them
in Lean's alphabet {-2, ..., 2}. A wider model settles the paper's version, and
Lean's only if translating components of its useful-pair graph by vectors in
3Z^3 (see the third bullet) brings it within that span. The
original sentence is left above as submitted. Nothing else in this supplement
changes: no checker, hash or row text depends on that sentence.
