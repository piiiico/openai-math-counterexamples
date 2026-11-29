# Written arguments: explicit rigid residue transversals (row 155)

Source: openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`,
`preprints/A-translational-tile-with-no-fully-periodic-tiling-in-dimension-three-September-23-2026/build/sections/07-three-dimensions.tex`
(pinned as `source/07-three-dimensions.tex`), and the Lean files
`lean/OAI/Geometry/PeriodicTiling/{ResidueCoordinates,ResidueLiftPairs,ResidueCountBound,ResidueTransversal}.lean`
at the same commit (pinned in `source/`).

These arguments were written with Anthropic Claude (Claude Code) and reviewed
by a separate AI model (see `REVIEW.md`). They are not human-reviewed and not
kernel-checked.

## Notation

Fix m >= 2. A residue is v in {0, ..., m-1}^3 (its canonical representative).
A lift assignment gives each residue an offset h(v) in Z^3 and the point
t(v) = v + m h(v). T_0 = {t(v)} and T_* = T_0 minus {t(0)}. The requested set is

R_m = {d in Z^3 : |d|_inf <= m and d not in mZ^3},

and the difference property (paper `eq:geom:difference-property`, line 45) is
R_m ⊆ T_* - T_*. Write P(m) for "some lift assignment has the difference
property" and P_L(m) for the same with every offset in {-2, ..., 2}.

## Lemma 1 (the data format is Lean's `LiftAssignment`)

In `ResidueCoordinates.lean`, `LiftAssignment m = Residue3 m -> LiftAlphabet`
with `LiftAlphabet = Fin 3 -> Fin 5` (lines 13-14), and
`representative m ω v i = can v i + m * signed (ω v) i`, where
`can v i = (v i).val` in [0, m-1] and `signed h i = (h i).val - 2`
(lines 18-24). A file in `transversals/` stores, for each residue, the three
digits (ω v i).val in {0, ..., 4}, and the checkers decode
t(v)_i = v_i + m (digit - 2). So a file is exactly a Lean `LiftAssignment m`,
and the decoded points are exactly `representative m ω`.

`Requested m d` is `(∀ i, |d i| ≤ m) ∧ ¬ ∀ i, m ∣ d i` (lines 58-59), which is
d in R_m. The Lean predicate of `exists_rigid_assignment64`
(`ResidueTransversal.lean` lines 158-163) is

∀ d, Requested 64 d → ∃ u v : Residue3 64, u ≠ 0 ∧ v ≠ 0 ∧
representative 64 ω v - representative 64 ω u = d.

This is the difference property for T_*, since T_* is the image of the nonzero
residues (`representative_injective`, line 37, so t(u) = t(v) only when u = v).
Hence `transversals/m64.json` satisfies the Lean predicate exactly when
check.py's m = 64 search finds a witness for every requested d.

**Differences between the Lean predicate and the paper.** At the level of
the statements there are two:

1. The paper's lemma (lines 33-46) allows any lift t(v) ≡ v (mod m). Lean
   restricts offsets to {-2, ..., 2}, which is the sample space of the paper's
   proof (line 51). P_L(m) implies P(m), not conversely a priori.
2. The paper takes "m >= 2 for which [the bound] is less than one" (line 88).
   Lean fixes m = 64.

The proofs also differ: Lean's union bound uses 32000 disjoint pairs
(`exists_residue_pairs`, lines 23-30) where the paper's argument has
k_64 = floor(64^3/3) - 1 = 87380. Both use the request bound
(2·64+1)^3 = 129^3. Lemma 5 checks these numbers. Finally, Lean's T_0 also
contains t(0) = `representative 64 ω 0`; our files choose ω(0) = (2,2,2), so
t(0) = 0. The difference property does not involve t(0).

## Lemma 2 (one pair, one requested vector)

Let d be in R_m and u a residue, and put v = (u + d) mod m. Then t(v) - t(u) = d
if and only if h(v) - h(u) = δ, where δ_i = (d_i - (v_i - u_i))/m. Each δ_i is
in {-1, 0, 1}.

*Proof.* t(v) - t(u) = (v - u) + m(h(v) - h(u)), and v - u ≡ d (mod m)
coordinatewise, so δ is an integer vector. Since |d_i| <= m and
|v_i - u_i| <= m - 1, |m δ_i| <= 2m - 1, so |δ_i| <= 1. (This is Lean's
`liftDifference_bounds`.) ∎

A fixed ordered pair of points realizes exactly one difference, so each
ordered pair of distinct points of T_* realizes at most one d in R_m. (The
residue difference alone does not determine d: at m = 4 the requests
(1,0,0) and (-3,0,0) have the same residue.)

## Lemma 3 (m = 2 is impossible for every lift)

|R_2| = 5^3 - 3^3 = 98, while |T_*| = 7 gives at most 7·6 = 42 differences
x - y with x ≠ y in T_*. Hence P(2) fails, for lifts of any size. ∎

## Lemma 4 (the exact threshold of the paper's union bound)

Let c = 27/15625, k_m = floor(m^3/3) - 1 and f(m) = (2m+1)^3 (1-c)^(k_m)
(the bound at line 87). Then f(m) >= 1 for 2 <= m <= 27, and f(m) < 1 for
every m >= 28.

*Proof.* For 2 <= m <= 40, check.py decides f(m) < 1 exactly, as the integer
inequality (2m+1)^3 · 15598^(k_m) < 15625^(k_m). It fails for m <= 27 and
holds at m = 28 (f(27) ≈ 1.967 and f(28) ≈ 0.592; the decimals are only for
orientation).

For m >= 28 we show f(m+1) < f(m). First,
(m+1)^3/3 - m^3/3 = m^2 + m + 1/3. For reals x, y, floor(x) - floor(y) >
(x - y) - 1. So k_{m+1} - k_m > m^2 + m - 2/3, and since it is an integer,
k_{m+1} - k_m >= m^2 + m >= 812. Second, (2m+3)/(2m+1) = 1 + 2/(2m+1)
decreases in m, so it is at most 59/57 for m >= 28. Hence

f(m+1)/f(m) <= (59/57)^3 (15598/15625)^812 < 1,

where the last inequality is the exact integer check
59^3 · 15598^812 < 57^3 · 15625^812. Induction from f(28) < 1 gives f(m) < 1
for every m >= 28. ∎

So the paper's proof applies exactly when m >= 28. For those m the paper's
random argument shows P_L(m) (its sample space is {-2, ..., 2}^3). This part is
the paper's argument with its constant made explicit, not new mathematics.

## Lemma 5 (Lean's numbers at m = 64)

check.py checks exactly that 129^3 (15598/15625)^32000 < 1
(`residue_union_bound_32000`) and that 32000 <= 87380
(`residue_matching_budget_64`). These two are already kernel-checked in Lean,
so the recheck only tests the transcription. It also computes the exact count
|R_64| = 129^3 - 27 = 2146662; Lean proves only the upper bound
|R_64| <= 129^3 (`card_requestedVectors_le`).

## Theorem (existence for every m >= 4)

For every m >= 4 some lift assignment with offsets in {0, 1}^3 has the
difference property. In particular P_L(m) and P(m) hold for every m >= 4.

*Proof.* For m = 4 and m = 5 the files `transversals/m4.json` and
`transversals/m5.json` are explicit lift assignments. For 6 <= m <= 27 and for
m = 64 the **SHA-256 rule** is explicit: h(0) = 0, and for v ≠ 0,
h(v)_i = (b >> i) & 1 (i = 0, 1, 2), where b is the first byte of
SHA-256(`"m,v1,v2,v3"`). `transversals/m64.json` is this rule at m = 64. For
each of these m, check.py finds, for every d in R_m, a witness pair of nonzero
residues by exhaustive search, and re-verifies each witness directly. For
4 <= m <= 8 it also enumerates T_* - T_* completely. (Finite computation.)
For m >= 28 we rerun the paper's argument with independent fair bits in
place of its five-valued offsets. Choose each h(v)_i uniformly in {0, 1},
independently. For a pair (u, v) with required difference δ (Lemma 2, so
δ_i in {-1, 0, 1}), P(h(v)_i - h(u)_i = δ_i) is 1/2 for δ_i = 0 and 1/4 for
δ_i = ±1. So the pair succeeds with probability at least
(1/4)^3 = 1/64 > 27/15625, independently over disjoint pairs. The paper's
count of k_m disjoint pairs avoiding residue 0 is unchanged, so the failure
probability is at most (2m+1)^3 (1 - 1/64)^(k_m) <= f(m) < 1 by Lemma 4.
(Reviewer's repair, see REVIEW.md.) ∎

So there are explicit objects for every m in [4, 27] and for m = 64, and
(non-explicit) existence for every m >= 28.

## The case m = 3

See README.md, section "m = 3". The status recorded there is the one that the
logs support; this file makes no claim about m = 3 beyond Lemma 2.
