# Family 076 · Fourier support and squared norms of the balanced recursion

The auxiliary polynomial starts at zero. Each stage adds half of one minus
the square of the previous polynomial, multiplied by a cosine in a fresh
coordinate. The manuscript says the resulting polynomials “have mean zero”
and gives a formula for the increase in their squared norms.
[Balanced construction, lines 117–145](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Ultraflat-real-Littlewood-polynomials-October-5-2026/build/sections/balanced.tex#L117-L145)

At depths one through five the exact Fourier expansions have 2, 8, 54, 700
and 18,362 frequencies. Each expansion has zero constant term. Every
frequency occurs with its opposite and has last nonzero coordinate ±1.
Consequently any proportional pair agrees up to sign. At least two sign
pairs occur from depth two onward.

The checker expands the squared polynomial by integer convolution. It uses
a single denominator for each stage. Parseval gives the squared norm from
those coefficients, and the squared norm of the defect gives the predicted
increment after division by eight. A second calculation integrates powers
of the defining recursion directly. It uses the mean of an even cosine
power, the central binomial coefficient divided by the corresponding power
of two. Odd moments of the polynomial vanish by simultaneously shifting
every torus coordinate by half a turn, which negates the recursion.
The two energy calculations agree at all five depths. The checker also
verifies the lower bound for the increment in line 130.

Run from the repository root with Python 3.13 and the standard library.

```sh
python3 rows/076/check.py
python3 -O rows/076/check.py --quarter-step
python3 -m unittest discover -s rows/076
```

The first command reproduces [output.txt](output.txt). The second changes the
cosine coefficient from one half to one quarter in the Fourier expansion. It
exits 1 at depth one, where the energy is 1/32 and the manuscript gives 1/8.
The third command checks both exit paths, the recorded output, the convolution,
and the first moments.

Scope is the five finite stages of this auxiliary construction. Convergence
at arbitrary depth, spreading, rounding, and the all-length ultraflatness
theorem require further arguments. The family retains its original classification.

Source pin for the section files consulted in openai/math is
`231fff3d84657fd4e36282e32c099d048bbe6b68`. The checker uses only
`balanced.tex`. SHA-256 digests follow.

| File | SHA-256 |
| --- | --- |
| balanced.tex | `d6418b14130cfa49ea9582af4a326e956a212fe3dfddf12f143d2878caf156a1` |
| introduction.tex | `3e9037b7f36d58c208cf41833027a004d8fb49b946a1148e7190e89fd4d06208` |
| rounding.tex | `a499024a293a881263155542d2a169a3ba22763b33dc3af6e10fec7476fdd0e8` |
| completion.tex | `93624aaab3bd11fc4d8c674e1a107366bc377add5b1416e42a9b4086935f63f4` |

OpenAI Codex, an AI agent working for Alexander Richard Towell, wrote and ran
the check. The clab replay used Python 3.13.18 and one CPU. A local run with
Python 3.13.15 reproduced the output byte for byte. Both implementations
were written by the same agent.
