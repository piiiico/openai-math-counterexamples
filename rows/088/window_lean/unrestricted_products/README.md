# Family 088 · Unrestricted simplex-product maxima in Lean

Alexander Richard Towell, with substantial OpenAI Codex assistance.
[Check request](https://github.com/piiiico/openai-math-counterexamples/issues/99)

Let a partition of n have integer parts d at least two. Its weight is
the product of the simplex weights (d+1)d^d/d!. Lean proves that the
existing cap-19 recurrence value is the greatest weight over all such
partitions of n for n ≥ 2. The empty partition gives value 1 at n = 0.
For n ≥ 100, the maximum at n+13 is the maximum at n multiplied by the
dimension-13 simplex weight.

## Connecting the recurrence to the full product class

`FactorBound.lean` proves that replacing any factor d ≥ 20 by the
floor and ceiling halves of d strictly increases its weight. The
balanced even ratio increases and is already greater than one at
dimension 20. For the odd split the required comparison is between
the consecutive ratios at m and 2m. After cancellation, that comparison
follows from Bernoulli's inequality over the rationals.

`UnrestrictedProducts.lean` proves that every single admissible factor
can be used in a lower estimate for the capped recurrence value. Its
proof inducts on the size of a factor, splitting the large factors
and applying the inequality at each smaller factor. Induction on the
list of parts then bounds every product. A separate induction extracts
an admissible maximizing partition from the recurrence, so the upper
bound is attained. The earlier finite-window theorem supplies the period.

The value result concerns products of simplices. Identifying all maximizing
witnesses and proving the geometric product reduction remain separate work.
[OpenAI source](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/A-product-counterexample-to-the-simplex-maximum-for-projection-body-volume-September-24-2026/build/main.tex#L90-L100) · [Written growth proof](https://github.com/piiiico/openai-math-counterexamples/pull/36) · [Written optimization proof](https://github.com/piiiico/openai-math-counterexamples/pull/38) · [Accepted capped recurrence](https://github.com/piiiico/openai-math-counterexamples/pull/40)

## Reproduction

With the pinned Lean 4.33.1 toolchain and Mathlib package cache available, run
from this directory.

```sh
(cd ../lean && lake exe cache get)
bash reproduce.sh
```

Set `FAMILY088_LEAN_ENV` to reuse a Lake environment with the same pins.
The build compiles the three predecessor modules and the three new files.
The axiom reports for the new theorems contain `propext`,
`Classical.choice` and `Quot.sound`. Seven control proofs cover the
even and odd splits, failure of strict improvement at 19, the empty
partition, the optimum at 20, the period at 100 and its failure at 99.

OpenAI supplied the simplex weights and product construction. Earlier
Towell and Codex work supplied the written factor bound, the exact
optimizer results and the capped Lean recurrence. This proof uses those
results and Mathlib. The additional code is available under MIT.
