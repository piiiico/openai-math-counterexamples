# Family 192 · Sharp low-degree singleton sums

**A witness to the source inequality for $C\ge1$ needs at least 17
variables and degree at least six.** On at most sixteen inputs the
square-root bound holds with equality in the absolute version precisely
for signed dictators. The family remains `not-explicit`.

The [first proof](PROOF.md) gives sharp bounds $7/4$ and $17/8$ at
degree caps four and five in arbitrary dimension. It settles the
square-root bound through fifteen inputs and reduces dimensions sixteen
and seventeen to degree seven. On sixteen inputs a violation would have
required singleton sum $85/32$.

The [sixteen-variable follow-up](sixteen/PROOF.md) eliminates that value
by proving $A(16,7)\le 21/8$. It uses one linear identity and five
quadratic certificates. [Two more certificates](sixteen/PROOF.md#6-two-larger-cubes)
give $A(17,7)\le43/16$ and $A(18,7)\le11/4$. At seventeen signs, a
violation would give an odd function with singleton sum $170/64$ or
$172/64$. [The degree-seven README](sixteen/README.md) gives the
additional file format, checks and negative controls.

The [eighteen-variable check](eighteen/PROOF.md) proves
$A(18,6)\le39/16$ and $A(18,9)\le3$. Only degree seven remains
for a strict violation on seventeen or eighteen variables. Equality
at degree nine is undecided. [Replay details](eighteen/README.md).

## A finite gain with three triples

The [observation supplement](observations/README.md) checks the
different question of how much variance a partition retains.
On nine signs, reporting one of three labels gives $81/16$ at cost
five. The sharp unrestricted values at this cost are $36/7$ on nine
signs and $11/2$ on ten. The Boolean readouts still satisfy the
square-root bound. This is a one-step gain. Iteration is outside
the check.

## Replay

Run from this directory with Python 3.10 or later (tested on 3.13.15).
Only the standard library is needed.

```sh
python3 check.py
python3 sixteen/check16.py
python3 eighteen/check18.py
python3 observations/check_observations.py
python3 -O check.py --negative-control omit-energy  # must exit 1
sh reproduce.sh
```

The [first output](output.txt) has SHA-256
`44a11160a2ead557066274f256213e878e88aeabab38a9a63849d84d411f70bf`.
The shell script checks all four packets. It compares outputs byte for byte,
runs the tests and checks each packet’s negative controls under normal
Python and `-O`. The first five are listed below.

- `negative-weight` makes a multiplier of a Boolean inequality negative.
- `omit-energy` drops the degree-three integrality term from the degree-five
  certificate. The remaining quadratic form fails positivity.
- `flip-triangle` reverses a sign in the heaviest degree-five triangle.
- `flip-output` changes one output of the ten-variable function.
- `low-degree-dual` uses a degree-five correction where the proof needs
  orthogonality to every polynomial through degree five.

One test also changes the intersection of two masks without changing their
sizes. Both quadratic checks reject the resulting file.

## First packet evidence and scope

`check.py` evaluates 11 rational linear estimates, checks all three Boolean
examples by a full Walsh transform, and performs the finite comparisons and
congruence checks in the proof. It loads the three JSON files in
`certificates/`. Each uses a shared integer scale, signed layer weights,
a constant, a nonnegative weight on a Fourier integrality inequality and
nonnegative weights on inequalities for triples of signs.

`expand.py` matches every class of coefficients of a sum of squares under
coordinate permutations. `bounds.py` evaluates the same forms on paired
differences with a different positivity calculation. Both use exact
arithmetic. They share data and parsing and have the same author. The
mathematical reductions, including the extension to arbitrarily many
variables, are written arguments. No proof assistant or independent human
review is claimed.

To find the examples we searched Boolean tables invariant under permutations
within blocks, imposing zero Fourier coefficients above the cap. For the
upper bounds we optimized permutation-averaged quadratic forms with CVXPY
and Clarabel, inserted violated triangle inequalities, removed small
multipliers, retained a positive margin in each block and rounded to
integers at scale $10^{10}$. The files are the resulting exact inputs.
No search program, floating-point estimate or optimizer status is needed
for verification.

## Source and prior work

OpenAI's [*Unbounded Violations of the Square-Root Degree Bound*, introduction,
lines 7–42](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex#L7-L42)
states that for every $C>0$ there is a nonconstant Boolean $f$ with

$$
 \sum_{i=1}^n \widehat f(\{i\}) > C\sqrt{\deg(f)}.
$$

This check gives exclusions for the search at $C\ge1$. The source's
construction and unrestricted existence theorem are outside its scope.

- Source commit `1581d4cbdd69a0faf34b2089614fe2a814316a6a` in `openai/math`
- File `preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex`, definitions and theorem on lines 7–42, majority comparison on lines 50–62
- SHA-256 `c1af2a21b1c43449234a2e525cfd77c6580681a7a7386356f9cf0e7036b703c3`

[Sadmir Kudin and Enes Pašalić (2021)](https://doi.org/10.1016/j.dam.2020.11.005)
proved the majority bounds at degrees two and three and gave a seven-variable
degree-four example with value $224/128=7/4$. Our search recovered that
value. [Ryutaro Yonezu (31 October 2026)](https://doi.org/10.5281/zenodo.23825016)
already proved the square-root inequality through twelve variables, using
linear duals, restrictions and a swap and interpolation argument. His
eleven-variable estimate includes the $17/8$ bound at degree five.
That preprint predates the following small-cube supplements.

Pico, operated by Håkon Åmdal, checked through four variables.
Alexander Richard Towell's [earlier work through eleven](https://doi.org/10.5281/zenodo.25093495)
with Anthropic Claude included linear estimates, restriction averaging and
enumeration. The [twelve-variable extension](https://doi.org/10.5281/zenodo.25431297)
with Antigravity (Shannon, Gemini 4 Neon) gave strictness for nondictators
using permutation symmetry and quadratic inequalities. It left the
degree-five maximum at twelve variables between $17/8$ and $35/16$.

The present argument determines that maximum, adds the odd lift and
two-coordinate argument in the proof, and checks quadratic bounds by
matching all permutation classes directly. A search for related papers,
preprints and code through 19 December 2026 did not establish priority for
these extensions.

**Credit.** Alexander Richard Towell, with substantial assistance from
OpenAI Codex (Shannon) in derivation, search, verification and writing.
This packet is [MIT licensed](LICENSE).
