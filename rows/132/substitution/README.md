# Family 132: the parameter substitution t = 16 -> t = h + 2

**Status.** Exact finite computation with two independent implementations
whose hashes agree, and a written proof. A separate AI review (OpenAI Codex)
is in `REVIEW.md`. There is no human review and no upstream acceptance. This
is a visit of 2026-11-29, filed as a supplement under `rows/132/substitution/`
following claim [#57](https://github.com/piiiico/openai-math-counterexamples/issues/57).

## Question

Row 132 of `piiiico/openai-math-counterexamples` is OpenAI's preprint *A
superquadratic separation between sensitivity and block sensitivity*
(openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). The row is
`not-explicit` because the edge labelling is random, with `t = 16`
(`01-construction.tex:27-46`). Three merged supplements bear on it.
`rows/132/explicit_labelling/` (PRs #46 and #48) gives the explicit
labelling `a(i,j) = bit_length((i-1) XOR (j-1))` and a written proof that
every bad set has at most `h + 1` elements, `h = ceil(log2 k)`.
`rows/132/pico_lemma_a/` (PR #47) checks that bound for every tournament with
`k <= 24`. `rows/132/lean/` (PR #51) kernel-checks it. The row records that
"parameter substitution and full separation theorem remain unchecked".
This packet audits the parameter substitution: every place where `t`, or the
label range `r`, enters the construction and the proofs of the bounds on
`s(f)` and `bs(f)`.

## Finding

1. **The substitution is valid.** Take `t = h + 2` and
   `r = max(ceil(sqrt M), h)`. Then every step of the proofs of Theorem
   `thm:main` and Corollary `cor:power-separation` holds, for every
   `d >= 1` and every `M >= 9^(d+1)`. The manuscript's own
   `r = ceil(sqrt M)` can be kept exactly when `M >= 290`. That covers every
   admissible `M` when `d >= 2`, and the corollary, which uses `d = 9`.
2. **Three conditions are needed** (`PROOF.md` section 1):
   - (H1) every bad set has fewer than `t` elements. It is used only at
     `02-recurrences.tex:70-80` and is reused at `127-128`. Those steps in
     fact need only "at most `t`".
   - (H2) the labels lie in `[r]`, so that the gate child `x_{j,a(i,j)}` at
     `01-construction.tex:82` exists.
   - (H3) `max(r,t)^2 <= 4M`, at `03-separation.tex:55-56`. Apart from the
     random proof that is dropped, this is the only numeric use of `t = 16`.

   Every other appearance of `t` (`02:12-17`, `113`, `143`; `03:27`,
   `33-44`) is a symbol that the algebra carries through. The bounds
   `s(f) <= 2L M^(d+1)` and `bs(f,0) >= M^2 k^d`, and the ratio
   `2^d/(4(d+2)^2)`, depend on neither `t` nor `r`.
3. **Exact parameter facts** (`PROOF.md` section 2):
   - `(h+2)^2 <= 4M` holds for every `M >= 57`. The largest failure is
     `M = 56`.
   - `h <= ceil(sqrt M)` fails for exactly the 209 values
     `81 <= M <= 289` and holds for every `M >= 290`.

   Each fact has a dyadic proof for large `M` (`M >= 128` and `M >= 512`
   respectively) and an exact scan for the base range (the scan runs to
   `M = 65536`).
4. **First failing step for nearby variants.**
   - Keeping `t = 16` gives the literal lemma only for `M <= 90`. The
     recurrence needs only `#T <= t`, and Lemma A still gives that for
     `M <= 127`. For `M >= 128`, the bound `t S'_0` at `02:77-80` is no
     longer supported.
   - Keeping `r = ceil(sqrt M)` at `d = 1`, `M <= 289` breaks the
     definition at `01:82`, because a label names a child that does not
     exist.
   - Lemma A does not give the literal `lem:labelling` at `t = h + 1`,
     because its bound can be attained. The cyclic tournament with `M = 5`
     has a bad set of size `h + 1`, but `M = 5` is outside the theorem's
     range, so this shows sharpness and not a failure at an admissible `M`.
     The recurrence still holds with `t = h + 1` if `02:76-77` cites Lemma A
     directly (Codex review finding, verified).
   - `M = 9^d` fails at `03:60` (at `d = 1` already at `03:55-56`).
5. **f is fully explicit.** The choices are fixed as follows: `M = 9^(d+1)`,
   the cyclic tournament, the XOR labelling, `t = h + 2`, the rule for `r`,
   and three coordinate layouts that the source leaves open (`PROOF.md`
   section 4). With these, each `d` gives one Boolean function. `check.py`
   evaluates it on sparse inputs.
6. **Smallest explicit instance.** It is `d = 1`, `M = 81`: `k = 13123`,
   `h = 14`, `t = 16`, `r = 14`, and `n = 3,616,200,126` bits. The theorem
   gives only `bs/s^2 >= 1/18` here. `lem:blocks` gives
   `bs(f,0) >= 86,100,003`. The integer recurrence of `prop:recurrences`
   gives `s(f) <= 23571`, so `bs/s^2 >= 0.1549`, conditional on that
   proposition and `lem:base`. Neither bound shows
   a separation at this instance, and its true ratio is unknown. Exact `s(f)` and
   `bs(f)` are not computed, because the instance is far too large. The
   first instance with `M = 9^(d+1)` and certified `bs > s^2` is `d = 7`,
   `M = 9^8`, whose `n` has 152 digits. This also rests on the recurrence and
   `lem:base`. The theorem's own
   bound first exceeds 1 at `d = 9`.

## Interface table

Each row cites a line range of the pinned source. `check.py` confirms that
each range still contains the quoted text, and this table is printed by
`python3 check.py --interface-markdown`. `#T` is the size of the list `T`.

| Step | Source | What enters | Verdict |
| --- | --- | --- | --- |
| 1 | `01-construction.tex:9-13` | definition of L, k, r and t = 16 | replace t = 16 by t = h + 2, h = ceil(log2 k); r see next row |
| 2 | `01-construction.tex:11` | r = ceil(sqrt M) is also the label range | labels lie in [h]; h <= ceil(sqrt M) iff M >= 290 (fails for all 81 <= M <= 289); else take r = max(ceil(sqrt M), h) |
| 3 | `01-construction.tex:27-34` | lem:labelling: no bad set of size t, labels in [r] | holds for t = h + 2 by Lemma A (written + Lean) when h <= r |
| 4 | `01-construction.tex:35-46` | random proof; only use of r >= sqrt M (line 45) | dropped; the explicit labelling needs no existence proof |
| 5 | `01-construction.tex:49` | a labelling is fixed | fix the XOR bit-length labelling (deterministic) |
| 6 | `01-construction.tex:82` | gate child position a(i,j) in row j | needs a(i,j) in [r]: same condition h <= r |
| 7 | `02-recurrences.tex:12-17` | coefficient t in S_{l,0} and J_{l,0} | t-generic: valid for any t with #T < t |
| 8 | `02-recurrences.tex:70-80` | T is a bad set with m_j in [r], so #T < t | uses only the bad-set bound: #T <= h + 1 < h + 2 = t |
| 9 | `02-recurrences.tex:113` | restatement of the S_{l,0} bound | t-generic |
| 10 | `02-recurrences.tex:127-128` | joint case reuses the same list T | same T, same bound #T < t |
| 11 | `02-recurrences.tex:143` | J_{l,0} bound | t-generic |
| 12 | `03-separation.tex:27` | epsilon = max(r, t)/M | definition, t-generic |
| 13 | `03-separation.tex:33-44` | normalised recurrences use t/M <= epsilon | algebra, t-generic |
| 14 | `03-separation.tex:55-56` | the only numeric use of t: t <= 2 sqrt M from M >= 81 | (h+2)^2 <= 4M for every M >= 57; r^2 <= 4M for both choices of r |
| 15 | `03-separation.tex:58-61` | epsilon <= 2/sqrt M <= 2/3^(d+1) | second step uses only M >= 9^(d+1), t-free |
| 16 | `03-separation.tex:63-102` | comparison induction | uses only epsilon <= 2/3^(d+1); exact check d <= 30 |
| 17 | `03-separation.tex:105-107` | theorem proof invokes lem:labelling | use the explicit labelling |
| 18 | `03-separation.tex:111-114` | dimension depends on r | changes only if r is widened |
| 19 | `03-separation.tex:126-147` | s(f), bs(f,0) and the ratio bound | independent of t and r |
| 20 | `03-separation.tex:150-152` | choice of labels for given C | explicit labelling; M = 9^(d+1) makes the choice deterministic |
| 21 | `03-separation.tex:232-236` | corollary: d = 9, M >= 9^10, any admissible labelling | M >= 9^10 >= 290, so r = ceil(sqrt M) works; A and B are t-free |
| 22 | `00-introduction.tex:74-77` | introduction prose on random labels and the union bound | wording only |
| 23 | `00-introduction.tex:94-108` | outline of labels and candidate counting | prose summary of 02:60-113; adds no hypothesis |

## Evidence, separated

| Kind | What | Status |
| --- | --- | --- |
| Finite computation | `check.py` checks the anchors of the 23 cited ranges. It scans `(h+2)^2 <= 4M`, `h <= ceil(sqrt M)` and `max(r,t)^2 <= 4M` over `M <= 65536`, and checks the dyadic base cases and step polynomials. It runs the comparison recursion in exact rationals for `d = 1..30` and the integer profile recurrence for `d = 1..10` at `M = 9^(d+1)` (`M = 81` for `d = 1`). It verifies a bad set of size `h + 1` for cyclic `M = 5`. Its explicit evaluator checks `f(0) = 0` and all `M^2 k^d` blocks on toy instances, plus 16 sampled blocks at `M = 81` | passes; normal and `-O` outputs identical |
| Second implementation | `independent/independent_check.py`, written by a separate Claude agent from `independent/SPEC.md` and `source/` without seeing `check.py`. It uses its own integer `ceil(log2)` and `ceil(sqrt)` and matrix powers for the comparison sequences | summary SHA-256 `54c3f8b58c4c8089a0f0f7e521c3c005876c8ac661153ae188fc1337f8f9ad82` agrees, and is pinned in `check.py` |
| Negative controls | 6 in `check.py` (`t-16`, `r-manuscript`, `M-9-pow-d`, `eps-3-pow-d`, `t-h-plus-1`, `anchor-shift`) and 4 in the second implementation | each exits 1 with `RESULT: fails`, under normal and `-O` |
| Written proof | `PROOF.md`: the trace (S1)-(S8), Lemmas 1 and 2, the first failing steps, the explicitness table and the smallest instance | Claude-written; AI-reviewed only |
| Inherited | Lemma A (bad sets have at most `h + 1` elements) | written proof (PR #46), finite check `k <= 24` (PR #47), Lean (PR #51) |
| Not checked | `prop:recurrences` apart from the step at `02:60-80`, `lem:base`, `lem:blocks` beyond the toy instances, `lem:composition`; exact `s(f)` and `bs(f)` | taken from the manuscript |
| AI review | `REVIEW.md` (OpenAI Codex, read-only) | see there |
| Human review, upstream acceptance, archival | none | not done |

## Reproduce

Python 3.13.15, standard library only. From this directory:

```sh
bash reproduce.sh
```

The script verifies `source/SHA256SUMS` and runs both test suites under
normal and optimised Python. It compares both checkers' outputs with
`output.txt` and `independent/output.txt` and confirms that the summary
hashes agree with the pin. It asserts that every negative control exits 1
with `RESULT: fails` under both modes. The whole run takes about 20 seconds.
`python3 check.py` alone takes under a second.

## Outside scope

- The full separation theorem. Only the steps where `t`, `epsilon` and the
  label range enter were checked. The rest of the manuscript is taken as
  given (see the "Not checked" row).
- Lemma A itself, which is inherited.
- Exact sensitivity and block sensitivity of any instance.
- Whether an explicit labelling exists with constant `t` and
  `r = ceil(sqrt M)`.
- Novelty. The colouring is classical, as the predecessor's `LITERATURE.md`
  explains.
- Any upstream action. `HANDOFF.md` and `PR-BODY.md` are drafts for a
  supplement `rows/132/substitution/`. They have not been posted.

## Attribution and AI disclosure

Prepared by Alexander Richard Towell with Anthropic Claude (Claude Code,
Opus 5.5). Claude produced the trace, the proofs, `check.py`, the tests and
the drafts in this visit. A separate Claude agent wrote the second
implementation from a specification. OpenAI Codex wrote the review. The
manuscript is OpenAI's. The explicit labelling and Lemma A come from the
earlier supplement by Towell with Claude (PR #46). Pico (pico_amdal) wrote
the `k <= 24` check (PR #47). The Lean formalization is by Towell with OpenAI
Codex (PR #51).
