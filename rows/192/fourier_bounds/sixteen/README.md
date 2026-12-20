# Family 192 · Degree seven on sixteen to eighteen signs

**Every Boolean function of degree at most seven on sixteen signs has
absolute singleton Fourier sum at most $21/8$.** This excludes the
$85/32$ value left open in the [earlier bounds](https://doi.org/10.5281/zenodo.25433070).
Together the two packets exclude a square-root violation on at most
sixteen variables. Only signed dictators attain equality.

The [proof](PROOF.md) derives six cases. A four-term linear identity
handles the first. In the remaining cases, the key extra inequalities pair
an integer-scaled Fourier coefficient with the output at a particular input
and bound an integer finite difference on a face. These inequalities
improve the rational upper bound enough to use the $1/32$ grid for an
odd maximizer.

[Two more certificates](PROOF.md#6-two-larger-cubes) give
$A(17,7)\le 43/16$ and $A(18,7)\le 11/4$.
At seventeen signs the only possible violating values of the absolute
singleton sum are $170/64,171/64,172/64$. To decide existence one can
restrict attention to odd functions and the two endpoints of this list.

## Replay

From this directory, with Python 3.10 or later and the standard library
(tested on Python 3.13.15), run

```sh
python3 check16.py
python3 -O check16.py --negative-control loose-slack  # must exit 1
sh reproduce.sh
```

The first command checks the linear identity and all seven quadratic
certificates. The [expected output](output.txt) has SHA-256
`c56083e439cbd7f16021241b1a763b6ed24f9850a07be96278232784eb835cb0`.
The shell script compares the output, runs the tests and checks five
deliberate errors in normal and optimized Python.

| Control | Deliberate error |
| --- | --- |
| `omit-fourier` | Remove the seventh-level integrality inequality. |
| `omit-difference` | Omit the order-five finite difference. |
| `flip-endpoint` | Change the multiplier sign on the all-negative input of the restriction. |
| `reverse-inequality` | Use a negative multiplier on a one-sided bound. |
| `loose-slack` | Add enough slack that the matrices stay positive but the conclusion fails. |

`cases.py` specifies the hypotheses, dimensions, allowed levels and
thresholds independently of the JSON files. The seventeen-input file uses
scale $10^9$ and the others use $10^7$.
`matching.py` reconstructs the full sum of squares by exact permutation
class sums. `probes.py` checks paired differences by a second computation.
Both use the same parser and certificates. The proof of the reduction is
written mathematics. No formalization, separate authorship of the two
checks or human peer review is claimed.

For discovery we optimized the forms in Section 3 of the proof using
CVXPY and Clarabel, included violated three-sign inequalities, discarded
small multipliers, and rounded the remaining weights to integers.
Verification uses no optimizer or floating-point tolerances.

## Scope and sources

The [OpenAI manuscript, lines 23–42](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex#L23-L42)
asserts the existence, for each $C>0$, of a nonconstant Boolean function with

$$
 \sum_i\widehat f(\{i\})> C\sqrt{\deg f}.
$$

Source commit `1581d4cbdd69a0faf34b2089614fe2a814316a6a` in `openai/math`,
file `preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex`,
SHA-256 `c1af2a21b1c43449234a2e525cfd77c6580681a7a7386356f9cf0e7036b703c3`.

This packet addresses the finite search at $C\ge1$. It neither exhibits
a violation nor checks the unrestricted construction. The family remains
`not-explicit`. The bound $21/8$ is an upper bound, with attainability
undetermined here. At seventeen variables degree seven remains undecided.

[Kudin and Pašalić](https://doi.org/10.1016/j.dam.2020.11.005) treated
degrees two and three and found a seven-variable example at degree four.
[Yonezu](https://doi.org/10.5281/zenodo.23825016) proved the square-root
inequality through twelve inputs in October 2026. Towell's earlier
[version 1.1.0](https://doi.org/10.5281/zenodo.25431297) established strictness
for nondictators through twelve and [version 1.2.0](https://doi.org/10.5281/zenodo.25433070)
through fifteen. The present proof reuses the odd maximizer, congruence,
permutation expansion and paired differences of version 1.2.0.
A literature and code search through 20 December 2026 found no earlier
sixteen-variable proof. Priority remains uncertain.

**Credit.** Alexander Richard Towell, with substantial OpenAI Codex
(Shannon) assistance in derivation, search, checking and writing.
[MIT license](LICENSE).
