# Family 132: substituting t = h + 2 into the separation proof

Status: written proof by Anthropic Claude (Claude Code), with exact finite
checks in `check.py` and `independent/independent_check.py`. It has a separate
AI review (`REVIEW.md`, OpenAI Codex). No human has reviewed it.

Source: openai/math commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`,
directory
`preprints/A-superquadratic-separation-between-sensitivity-and-block-sensitivity-September-25-2026/build/`.
The five files are pinned in `source/SHA256SUMS`. A reference such as
`02:76` means `source/02-recurrences.tex`, line 76.

Predecessors. The labelling and Lemma A are from
`rows/132/explicit_labelling/` (PR #46, corrected in PR #48). Pico's
`rows/132/pico_lemma_a/` (PR #47) checks Lemma A for every tournament with
`k <= 24`. `rows/132/lean/` (PR #51) kernel-checks Lemma A for every
tournament and every size. This note uses Lemma A as proved there and does
not re-prove it.

## 0. Notation

Fix integers `d >= 1` and `M >= 9^(d+1)` (`03:12`, `03:106`). As in
`01:11`, `L = d + 2` and `k = 2M^2 + 1`. Put

    h = ceil(log2 k) = bit_length(2M^2),    t = h + 2.

The two expressions for `h` agree because `k` is odd and `k >= 3`, so `k`
is not a power of two. This `h` is not the block index `h` of `01:182-191`.

The explicit labelling is `a(i,j) = bit_length((i-1) XOR (j-1))`, with
values in `[h]`. The value `h` is attained, by the pair of vertices `1` and `k`.

Two rules for `r` are considered:

- **Rule A** (the manuscript, `01:11`): `r = ceil(sqrt M)`.
- **Rule B**: `r = max(ceil(sqrt M), h)`.

A set `I` of vertices is *bad* if there are `m_j` with `a(i,j) = m_j` for
every edge `i -> j` inside `I`. **Lemma A**: for every tournament on `[k]`,
every bad set of this labelling has at most `h + 1` elements. Lemma A puts no
condition on the values `m_j`.

## 1. Every place where t and r enter

The manuscript was searched for every occurrence of `t`, `r`, `epsilon`,
`16`, `104`, `a(i,j)`, "label" and "admissible". The interface table in
`README.md` lists the result, and `check.py` confirms that each cited line
range still contains the text it quotes. The steps are these.

**(S1) The labelling lemma** (`01:27-34`). It says that labels lie in `[r]`
and no bad set has size `t`. A subset of a bad set is bad, so this is the
same as "every bad set has fewer than `t` elements". Under the substitution
this is Lemma A with `t = h + 2`, together with the label-range condition
`h <= r`. The random proof (`01:35-46`) is dropped. That proof is the only
place that uses `r >= sqrt M` and `k <= 3M^2`. It is one of the two places
that use the value `16` (`k^16 r^-104`). The other is `03:56`, step (S6).

**(S2) Label range** (`01:28`, `01:82`, `02:72`). The gate condition reads
child `x_{j,a(i,j)}` of row `j`. Row `j` has `r` children, so this child
exists only if `a(i,j)` is in `[r]`. This needs `h <= r`. The distinct-child
argument (`01:90-93`, `02:25-27`) does not depend on the labels.

**(S3) The list T** (`02:60-80`). Fix `q` and an input with `P_{l,q} = 0`.
Let `T` be the clauses that fail exactly one target and no gate. For `j` in
`T`, let `m_j` be the position of the failed target. Take `i, j` in `T` with
`i -> j`. Clause `i` fails no gate, so `P_{l-1,Q-q}(x_{j,a(i,j)}) = 0`.
Nesting gives `P_{l-1,Q}(x_{j,a(i,j)}) = 0`. In row `j`, only the target at
position `m_j` fails, so `a(i,j) = m_j`. Hence `T` is bad, and Lemma A gives
`|T| <= h + 1 < t`. No other property of the labelling is used. The step
needs less than the lemma gives. The proof bounds the contribution of `T` by
`|T| S'_0 <= t S'_0`, so `|T| <= t` would be enough, and the manuscript's
`|T| < t` is one stronger. Section 3 uses this. The joint
case (`02:115-143`) forms the same list for the weaker index `q`
(`02:117-118`) and reuses the bound `t S'_0` (`02:127-128`). So it needs
nothing more.

**(S4) Coefficients** (`02:12-17`, `02:113`, `02:143`). The contribution of
`T` is at most `|T| S'_0 <= t S'_0`. In the rest of Proposition
`prop:recurrences`, `t` is only a symbol, and every other step is
independent of `t`.

**(S5) Normalisation** (`03:20-52`). Put `epsilon = max(r,t)/M` (`03:27`).
Suppose `S_{l-1,b} <= u M^(l-1+b)` and `J_{l-1,b} <= v M^(l-1+b)`. Then

    S_{l,1}/M^(l+1) <= (M^2 u M^(l-1) + r u M^l)/M^(l+1) = (1 + r/M) u,
    J_{l,1}/M^(l+1) <= v + (r/M) u,
    S_{l,0}/M^l     <= (t/M) u + u + 3v,
    J_{l,0}/M^l     <= (t/M) u + 3v,

and so `u_l <= (1+epsilon)u + 3v` and `v_l <= epsilon u + 3v`. This is
algebra and holds for all positive `r` and `t`.

**(S6) The only numeric use of t** (`03:55-56`). The text says: since
`M >= 81`, `r = ceil(sqrt M) <= 2 sqrt M` and `t = 16 <= 2 sqrt M`.
Together with `M >= 9^(d+1)`, this gives `epsilon <= 2/sqrt M <= 2/3^(d+1)`
(`03:58-61`). After the substitution this step needs

    (H3)  r^2 <= 4M  and  t^2 <= 4M.

The second inequality in `03:60` uses only `M >= 9^(d+1)`.

**(S7) The comparison induction** (`03:63-102`). It uses only
`epsilon <= 2/3^(d+1)`. The steps are:

- `V_l <= 2 epsilon L + 3 epsilon L (3^(l-1) - 1) = epsilon L (3^l - 1)`;
- `U_l = L + sum_{j<l} (epsilon U_j + 3 V_j) <= L + epsilon L (3/2 (3^l - 1) - l)`;
- `epsilon (3/2 (3^l - 1) - l) <= (3^(l+1) - 3 - 2l)/3^(d+1) < 1` for `l <= d`.

Each step was re-derived. `check.py` also runs the recursion in exact
rationals with `epsilon = 2/3^(d+1)` for `d = 1..30`. The two
implementations agree on `U_d` and `V_d`.

**(S8) The theorem and the corollary** (`03:105-155`, `03:231-274`).
`s(f) <= max(M S_{d,0}, S_{d,1}) <= 2L M^(d+1)` and `bs(f,0) >= M^2 k^d` do
not depend on `t` or `r`. Neither does the ratio
`(k/M^2)^d/(4L^2) >= 2^d/(4(d+2)^2)`. Lemma `lem:blocks` (`01:167-193`) does
not read the labels. It needs only a defined construction, which is (S2).
The sentences that invoke the lemma (`01:49`, `03:107`, `03:151-152`,
`03:232-233`) now fix the explicit labelling. The value of `r` also enters
`N_l = LM(kr)^l`, the block size `L r^l` and the dimension `n = LM^2(kr)^d`
(`03:111-114`). These numbers change under Rule B, but no inequality uses
them.

So the substitution needs exactly three conditions:

- **(H1)** every bad set has fewer than `t` elements, as `lem:labelling`
  states (step (S3) needs only "at most `t`");
- **(H2)** `h <= r`;
- **(H3)** `max(r,t)^2 <= 4M`.

The hypotheses `d >= 1` and `M >= 9^(d+1)` stay as they were. A weaker
condition, `max(r,t) <= 2M/3^(d+1)`, would also suffice for (S7).

## 2. The three conditions hold

**(H1).** Lemma A gives `|I| <= h + 1 = t - 1` for every bad set `I`.

**Lemma 1.** For every integer `M >= 57`, `(h + 2)^2 <= 4M`.

*Proof.* Write `2^m <= M < 2^(m+1)`. Then `2M^2 < 2^(2m+3)`, so
`h = bit_length(2M^2) <= 2m + 3` and `h + 2 <= 2m + 5`. Also
`4M >= 2^(m+2)`. We show that `(2m+5)^2 <= 2^(m+2)` for every `m >= 7`. At
`m = 7` it reads `361 <= 512`. For the step,
`2(2m+5)^2 - (2m+7)^2 = 4m^2 + 12m + 1 >= 0`. So `(2m+5)^2 <= 2^(m+2)`
implies `(2m+7)^2 <= 2^(m+3)`. This covers every `M >= 128`. The finite
scan in `check.py` covers `57 <= M <= 127`. In fact it scans up to 65536,
and the largest failure is `M = 56`. QED.

**Lemma 2.** For `M >= 81`, `h <= ceil(sqrt M)` holds if and only if
`M >= 290`.

*Proof.* For an integer `c >= 1`, `c <= ceil(sqrt M)` holds exactly when
`(c-1)^2 < M`. Take `M >= 512`, so `m >= 9`. Then
`(h-1)^2 <= (2m+2)^2`, and `(2m+2)^2 < 2^m <= M`. The base case is
`400 < 512` at `m = 9`. The step is
`2(2m+2)^2 - (2m+4)^2 = 4m^2 - 8 >= 0` for `m >= 2`. For
`81 <= M <= 511`, the scan finds that the condition fails exactly for
`81 <= M <= 289` (209 values). For example, `M = 289` has `h = 18` and
`ceil(sqrt M) = 17`. QED.

**(H2).** Under Rule B it holds by definition. Under Rule A it holds if and
only if `M >= 290`, by Lemma 2. When `d >= 2`, `M >= 9^3 = 729`, so Rule A
works for every admissible `M`. When `d = 1`, Rule A works only for
`M >= 290`.

**(H3).** `t^2 <= 4M` is Lemma 1, since `M >= 81`. Let
`c = ceil(sqrt M)`. Then `(c-1)^2 < M`, so `c < sqrt M + 1 <= 2 sqrt M`.
This settles Rule A. Under Rule B, `r` is `c` or `h`, and `h < t`, so
`r^2 <= 4M` again. (`check.py` scans `max(r,t)^2 <= 4M` for Rule B for all
`81 <= M <= 65536`, with no failure.)

So `epsilon <= 2/sqrt M <= 2/3^(d+1)`, and every step from `03:58` onward
holds unchanged.

**Proposition (the substitution).** Let `d >= 1` and `M >= 9^(d+1)`. Take
any tournament on `[k]` with every outdegree `M^2`, the labelling
`a(i,j) = bit_length((i-1) XOR (j-1))`, `t = h + 2`, and `r` from Rule B.
Rule A may be used instead whenever `M >= 290`. Then the manuscript's proof
of Theorem `thm:main` goes through with no other change. It gives a
nonconstant total `f` with `bs(f)/s(f)^2 >= 2^d/(4(d+2)^2)`. The corollary
(`d = 9`, `M >= 9^10`) goes through with Rule A, with the same `A` and `B`.
Both statements still depend on the parts of the manuscript that are not
re-verified here (section 7).

## 3. First failing step for nearby variants

- **Keep `t = 16` with the explicit labelling.** For `81 <= M <= 90`,
  `h = 14` and `16 = h + 2`, so the literal lemma holds. For
  `91 <= M <= 127`, `h = 15`. Lemma A no longer gives the strict statement
  of `01:28-32`, but it still gives `|T| <= 16 = t`, and that is all that
  the coefficient `t S'_0` at `02:77-80` (and its reuse at `02:127-128`)
  needs. For `M >= 128`, `h >= 16`, and Lemma A gives only
  `|T| <= h + 1`, where `h + 1 >= 17`. The first unsupported step is then
  the bound `t S'_0` at `02:77-80`. "Unsupported" means that the proof no
  longer covers the step. It does not mean that the recurrence is false. The bound `h + 1` is attained in some
  tournaments: the transitive ones, in the predecessor packet. Here
  `check.py` also gives a bad set of size `h + 1 = 7` in the cyclic
  tournament with `M = 5`. Repair: use `t = h + 2`.
- **Use `t = h + 1`.** Lemma A does not give the literal lemma
  `lem:labelling` at this `t`, because its bound `h + 1` can be attained.
  The `t-h-plus-1` control shows this with the cyclic tournament for
  `M = 5`, which has a bad set of size `h + 1 = t`. `M = 5` is outside the
  theorem's range `M >= 81`, so the witness shows sharpness of Lemma A in
  a cyclic tournament, not a failure at an admissible `M`. The
  recurrence itself survives, because `|T| <= h + 1 = t` still bounds the
  contribution by `t S'_0`. So `t = h + 1` works too, if `02:76-77` is
  reworded to cite Lemma A directly ("`|T| <= h + 1`") rather than
  `lem:labelling`. Condition (H3) only gets easier. The control rejects the
  literal lemma. It does not show that the recurrence fails.
- **Keep Rule A when `d = 1` and `81 <= M <= 289`.** The first failing step
  is `01:82`, together with `01:28`. A label `a(i,j) = h > r` names a child
  that does not exist, so the predicates are not defined. Repair: use Rule
  B, or choose `M >= 290`. The theorem allows either choice.
- **Drop to `M = 9^d`.** Under either rule `r >= ceil(sqrt M) = 3^d`, so
  `epsilon >= 3^d/9^d = 1/3^d > 2/3^(d+1)`, and `03:60` fails at every
  depth. At `d = 1` (`M = 9`, `h = 8`, `t = 10`) an earlier step already
  fails: `03:55-56`, since `t^2 = 100 > 36 = 4M`. This is the `M-9-pow-d`
  control.

## 4. Explicitness

These are all the choices in the construction, with the deterministic
resolution of each.

| Choice | Source | Resolution |
| --- | --- | --- |
| depth `d` | `03:106` | input |
| `M >= 9^(d+1)` | `03:106`, `03:151` | `M = 9^(d+1)` |
| `L, k, H_l, N_l` | `01:11`, `01:52` | determined |
| `r` | `01:11` | Rule A if `M >= 290`, otherwise Rule B |
| `t` | `01:12` | `h + 2` |
| regular tournament | `01:18-20` | cyclic: `i -> j` iff `(j - i) mod k` is in `[1, M^2]` |
| edge labels | `01:27-49` | `bit_length((i-1) XOR (j-1))` |
| blocks `E_1, ..., E_M` of `[LM]` | `01:63-64` | consecutive blocks of size `L` (unspecified in the source) |
| layout of the `kr` children | `01:74-76` | child `(j,c)` at offset `((j-1) r + c - 1) N_(l-1)` |
| `M` disjoint copies in the OR | `03:109-110` | copy `m` at offset `m N_d` |

The last three are coordinate layouts. Any two choices differ by a
permutation of coordinates, which preserves `s` and `bs`. The only existence
argument in the manuscript was the random proof `01:35-46`. With the table
above, each `d` gives one fixed Boolean function. `check.py` contains an
evaluator for it on sparse inputs (class `Construction`). It computes
`P_{l,q}(0)` from the definitions and evaluates `f` from the clause
definitions. Empty copies use the computed value `P_{d,1}(0)`, and a
coordinate outside the `n` input bits is rejected. On the toy instances
`(d, M) = (1, 3)` and `(2, 3)` with `r = 5`, it checks that `f(0) = 0` and
that all `M^2 k^d` blocks of Lemma `lem:blocks` have the stated size, lie
inside the input, are disjoint and flip `f`. These toy instances are outside
the theorem's range `M >= 9^(d+1)`. At the smallest admissible instance, it
checks `f(0) = 0` and 16 sampled blocks. It also checks two gate edges whose
labels were worked out by hand. These are `a(1,5) = 3` at `M = 3` and
`a(1,4097) = 13` at `M = 81`. Filling the labelled child of the
out-neighbour row with `z_1` undoes the row-1 block, and filling another
child of the same row does not. A test confirms that replacing the
labelling by a constant makes this check fail.

## 5. The smallest explicit instance

The smallest admissible instance is `d = 1`, `M = 81`. Then `L = 3`,
`k = 13123`, `h = 14` and `t = 16`, which equals the manuscript's value. Rule
A would give `r = 9 < h`, which is not allowed, so Rule B gives `r = 14`.
Then `epsilon = 16/81 <= 2/9`, and

    n = L M^2 (k r) = 3 * 6561 * 183722 = 3,616,200,126 bits.

The theorem gives `s(f) <= 2 L M^2 = 39366` and
`bs(f,0) >= M^2 k = 86,100,003`, so the ratio is at least
`2/(4*9) = 1/18`. The integer recurrence of `prop:recurrences`, started from
`lem:base`, gives `s(f) <= max(81 * 291, 23085) = 23571` and
`bs(f)/s(f)^2 >= 13123/84681 > 0.1549`. This bound is conditional on those
two results. Both lower bounds are below 1. So these estimates do not show
that this instance separates the measures. Its actual ratio is not known.

The exact values of `s(f)` and `bs(f)` are not computed. The input has 3.6
billion bits, and `s(f)` is a maximum over `2^n` inputs. Even the smallest
toy instance (`d = 1`, `M = 3`) has `n = 2565`.

The smallest depth whose theorem bound exceeds 1 is `d = 9`
(`2^9/484 = 128/121`), at `M = 9^10`. There `h = 65`, `t = 67`, Rule A
gives `r = 59049`, and `n` has 238 decimal digits. The integer recurrence
gives a certified ratio above 1 already at `d = 7`, `M = 9^8`, among the
instances `M = 9^(d+1)` (1.5526, `n`
with 152 digits). It gives 0.9494 at `d = 6`. Both values are conditional
on `prop:recurrences` and `lem:base`.

## 6. Two implementations

`check.py` uses `int.bit_length`, `math.isqrt` and step-by-step recursion.
`independent/independent_check.py` was written by a separate Claude agent
from `independent/SPEC.md` and the source files, without seeing `check.py`.
It computes `ceil(log2)` and `ceil(sqrt)` with its own integer loops, and it
cross-checks the comparison sequences. Both serialise the same canonical
summary. `reproduce.sh` checks that their SHA-256 hashes agree with each
other and with the hash pinned in `check.py`.

## 7. What this does not show

- The parts of the manuscript that `t` does not enter are taken as given:
  Proposition `prop:recurrences` apart from step (S3), Lemma `lem:base`,
  Lemma `lem:blocks` (checked only on toy instances and a sample), Lemma
  `lem:composition`, and the final estimates. This note checks the
  parameter interface, not the whole separation theorem.
- Lemma A is the predecessors' result (written proof, a finite check for
  `k <= 24`, and a Lean proof). It is not re-proved here.
- No exact `s(f)` or `bs(f)` is computed for any instance.
- Whether some explicit labelling allows a constant `t` with
  `r = ceil(sqrt M)` is not addressed.
- The review is an AI review, not a human review. No upstream acceptance is
  claimed.
