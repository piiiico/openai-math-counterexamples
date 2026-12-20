# Family 192 · Two degree bounds on eighteen signs

**On at most eighteen variables a strict square-root violation would have
degree seven.** The new estimates bound the sum of the absolute singleton
Fourier coefficients by $39/16$ at degree at most six and by $3$ at degree
at most nine. The latter permits equality at actual degree nine. The
[proof](PROOF.md) supplies the remaining elementary estimates from degree
eight up. For degrees through five it cites the
[earlier sharp bounds](https://doi.org/10.5281/zenodo.25433070).

The degree-six calculation uses that each pair belongs to triples whose
scaled Fourier coefficients have even sum. Another integer inequality
combines the coefficients on all eighteen subsets obtained by toggling
one coordinate of a fixed four-set. This permits one short certificate for
all degree-six functions. The second certificate uses only signs and
quadratic forms on odd functions.

## Replay

In this directory, with Python 3.10 or newer and only the standard library, run

```sh
python3 check18.py
python3 -O check18.py --negative-control omit-pair  # must exit 1
sh reproduce.sh
```

`orbits.py` reconstructs a sum of squares by matching every ordered
coefficient class. `paired.py` computes the forms directly on paired
differences. They check positivity separately. `check18.py` also compares
all 276 entries after normalizing and checks the linear identities.
The [expected output](output.txt) has SHA-256
`e0295bcd05554b839023df5a0dc2f07eb9e51a5dbdee81bf3cc39a8524393f57`.

The shell replay compares this output, runs the tests and rejects each
deliberate change under ordinary Python and `-O`.

| Control | Change |
| --- | --- |
| `omit-pair` | Drop the even-pair-sum term. |
| `omit-neighbors` | Drop the term for the four-set and its neighbors. |
| `negative-multiplier` | Negate a multiplier of a nonnegative term. |
| `flip-triangle` | Reverse one sign in a degree-nine triangle. |
| `loose-nine` | Preserve positivity but allow the next grid value above three. |

CVXPY and Clarabel helped find the weights. We searched for useful integer
forms in sums over sets with prescribed sizes and intersections, then
discarded inactive terms and rounded the weights. No search program, solver
or floating-point tolerance is needed to check the result.

## Scope and sources

The [OpenAI manuscript, lines 23–42](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex#L23-L42)
asserts existence for every $C>0$ of a nonconstant Boolean function with
$\sum_i\widehat f(\{i\})> C\sqrt{\deg f}$.

Source commit `1581d4cbdd69a0faf34b2089614fe2a814316a6a` in `openai/math`,
file `preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex`,
SHA-256 `c1af2a21b1c43449234a2e525cfd77c6580681a7a7386356f9cf0e7036b703c3`.

This is a finite restriction on the search at $C\ge1$. We supply no
violating function. The family remains `not-explicit`. Attainability
of the two new bounds is undetermined here.

[Kudin and Pašalić](https://doi.org/10.1016/j.dam.2020.11.005) treated
degrees two and three and gave a degree-four example.
[Yonezu](https://doi.org/10.5281/zenodo.23825016) proved the square-root
bound through twelve variables. Towell's
[version 1.2.0](https://doi.org/10.5281/zenodo.25433070)
gave the $39/16$ estimate on seventeen variables and the strict
nondictator result through fifteen. We reuse its arithmetic and
permutation expansion and the subsequent sixteen-variable paired
difference check. A literature and code search through 20 December 2026
found no earlier proof of these two eighteen-variable bounds. Priority
remains uncertain.

**Credit.** Alexander Richard Towell with substantial assistance from
OpenAI Codex (Shannon) in derivation, search, verification and writing.
[MIT license](LICENSE).
