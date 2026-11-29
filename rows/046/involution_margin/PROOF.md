# Written links for the row 046 involution algebra and margin

Source: openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`,
`preprints/A-surface-counterexample-to-Shafarevich-holomorphic-convexity-September-23-2026/build/sections/`.
Line numbers refer to the pinned copies in `source/`. This file gives the
short arguments that connect the finite computations in `check.py` to the
statements of the paper. It is written mathematics with a separate AI review
(`REVIEW.md`). No human has reviewed it.

## 1. What the finite model is

**The Frattini block.** By `03-family.tex:294-300`, `L` is the free pro-2
group on the 48 elements `a_{h,j}`, with `h` in `H = (Z/4)^2` and `j` in
`{0,1,2}`. Its Frattini quotient is `F_2^48`. It splits into three blocks,
one for each `j`, and each block is the permutation module
`F_2[H] = F_2[X,Y]/(X^4-1, Y^4-1)`. Put `X = 1 + xi` and `Y = 1 + eta`.
Then this ring is `R = F_2[xi,eta]/(xi^4, eta^4)`
(`04-involution.tex:40-45`).

**Shift basis.** `T_1` acts on a block as multiplication by `X`, so
`delta_{T_1}(g) = T_1(g) g^{-1}` acts as multiplication by `xi`. Hence
`u_{il,j}` maps to `xi^i eta^l`.

**The involution.** In the Frattini quotient an inverse is the same vector.
So `sigma(a_{h,j}) = a_{b_j - h, j}^{-1}` acts on a block as
`f(X, Y) -> X^{b1} Y^{b2} f(X^{-1}, Y^{-1})`. In the coordinates `xi, eta`
this is `eq:frattini-involution` (`04-involution.tex:193-197`). Here
`X^{-1} - 1 = xi + xi^2 + xi^3`, because `X^4 = 1`. `check.py` builds this
16 x 16 matrix over F_2 for each shift class. The independent implementation
builds it by polynomial substitution.

**Which shift classes.** `prop:involution` assumes only `b_j mod 2 != 0`
(`04-involution.tex:160`). The three blocks do not interact. So "every block
of every admissible `L`" means every one of the 12 classes `b` in
`(Z/4)^2` with `b mod 2 != 0`. The paper's own source of `b_j` is `-2v`
modulo `4 Lambda`, where `v` is in `(1/2) Lambda` and not in `Lambda`
(`03-family.tex:330-336`). For a fixed nonzero 2-torsion point `e_j`, the
choices of lift give the four classes of one parity. Over the three points
`e_j` this gives exactly these 12 classes. The `shift_classes` count checks that the two sets are equal.

**Which v.** `04-involution.tex:212` says to "choose a linear coordinate `v`
independent of `u`". For each `u`, two of the three nonzero linear forms
qualify. The subspace `C` of `eq:even-complement` depends on that choice.
For example, `v' = v + u` lies outside `span{u^a v^c : a even}`, because
`u` does. For every `b`, the two subspaces meet in dimension 4, since their
sum has rank 12. Both choices are checked.

## 2. The linear algebra checked for each (b, v)

The checks compute the following, all exactly:

1. `sigma^2 = id`, and `sigma T_r sigma = T_r^{-1}` on `R`
   (`04-involution.tex:23`).
2. The map `h -> b - h` on `H` has no fixed point and has 8 orbits of size
   2. So the 16 generators of a block form 8 pairs that `sigma` exchanges up
   to inversion (`04-involution.tex:150`).
3. `sigma - id` raises weight by at least one on `R`. This is the shadow in
   the Frattini quotient of `lem:shift-basis` for `sigma`.
4. The weight-raising-by-one part of `sigma - id` equals
   `eq:frattini-differential` (`04-involution.tex:203-207`).
5. `d^2 = 0` (`04-involution.tex:224`), `u != 0`, and `rank(sigma + id) = 8`.
6. Each element `u^a v^c` (`a` in `{0,2}`) is homogeneous of degree `a + c`.
   Also `rank C = rank dC = 8`, `rank(C + dC) = 16`, and
   `ker d = im d = span dC` (`eq:acyclic-frattini`, `04-involution.tex:234-240`).
7. **Leading terms.** For each basis element `c` of `C`, the lowest-weight
   part of `(sigma + id)(c)` lies in weight `w_c + 1` and equals `d(c)`.
   This is the claim at `04-involution.tex:249-251` that, in the graded
   Frattini quotient, the leading vectors of `g` and `r_g` are `c` and
   `d(c)`.
8. The 16 vectors `c, sigma(c)` have rank 16. So the 48 elements `g` and
   `sigma(g)` of the three blocks span the Frattini quotient, and by the
   Frattini criterion (`02-weighted.tex:48`) they generate `L`
   (`04-involution.tex:252-255`). The check also confirms the paper's route,
   which is the triangular argument from leading terms, because items 6 and
   7 hold.
9. The span of the 8 relator vectors `(sigma + id)(c)` equals
   `im(sigma + id)`. This is the image in the Frattini quotient of the
   closed normal subgroup that imposes `sigma = id`. So the 24 relators
   `r_g` and the full set of relators `sigma(x) x^{-1}` have the same
   Frattini image. The checker computes the quotient by the selected
   relators separately, as `16 - rank{(sigma + id)(c)}` per block, and
   compares it with `16 - rank(sigma + id)`. Both are 8 in each block, which
   is 24 in total. This agrees with the rank 24 of the pinched sphere group
   (`03-family.tex:342`, `04-involution.tex:9`). The freeness of that group
   is the source's van Kampen argument (`03-family.tex:365-371`). The count
   checked here is a Frattini rank, which gives the rank of a free pro-2
   group.

**The coordinate form of d (written).** The checks compute `d` in the
coordinates `xi, eta`. The coordinate form at `04-involution.tex:217-224`
follows from four facts:
- `D = xi^2 d/dxi + eta^2 d/deta` is a derivation of `R`;
- `D` sends every linear form `l` over F_2 to `l^2`, because `alpha^2 = alpha`
  in F_2;
- so in the coordinates `u, v` it is `u^2 d/du + v^2 d/dv`;
- `u^4 = v^4 = 0` in `R` by Frobenius, so `R = F_2[u,v]/(u^4,v^4)`.

Hence `d(u^a v^c) = (1+a) u^{a+1} v^c + c u^a v^{c+1}` mod 2. The `u`-part
sends `1 -> u`, `u^2 -> u^3` and odd powers to 0. The two parts commute,
because they act on different tensor factors. This is a written derivation,
not a separate computation. The computed checks (items 4 to 7) do not depend
on it.

**The bound nu_L(g) >= w_g (written).** Each `c = u^a v^c` is homogeneous of
degree `a + c` in `xi, eta` (item 6). So `g` is a product of shift-basis
elements `u_{il,j}`, each of weight `w_g = a + c + 1`, and
`eq:degree-rules` gives `nu_L(g) >= w_g` (`04-involution.tex:244-247`).

**Group-level step (written, verified by reading).** The step from item 8 to
"`N` is exactly the closed normal subgroup imposing `sigma = id`"
(`04-involution.tex:257-265`) holds as follows.
- `N` is `sigma`-invariant, because `sigma(r_g) = r_g^{-1}`.
- `L/N` is generated by the images of the `g`, because the `r_g` die there.
- The induced involution fixes these generators, so it is the identity.
- Hence `sigma(x) x^{-1}` lies in `N` for all `x`. The reverse inclusion is
  clear.

Item 9 is a consistency check of this argument in the Frattini quotient, not
a replacement for it.

**Not checked.** The Magnus-level bound `nu_L(r_g) >= w_g + 1` comes from
`lem:shift-basis` (`04-involution.tex:31-146`). That lemma concerns the
completed noncommutative Magnus algebra on 48 variables. Item 3 checks only
its image in the Frattini quotient, which is a necessary condition.

## 3. Weights and polynomials

The weights of the 8 elements of `C` are `a + c + 1`, which is
`1, 2, 3, 4, 3, 4, 5, 6`. Their generating polynomial is
`t(1 + t^2)(1 + t + t^2 + t^3) = t(1+t)(1+t^2)^2`
(`04-involution.tex:267-270`). Over three blocks this gives

- `G = 3t + 3t^2 + 6t^3 + 6t^4 + 3t^5 + 3t^6`, and
- `P = 3t + 6t^2 + 9t^3 + 12t^4 + 9t^5 + 6t^6 + 3t^7`.

Then `P = (1+t)G`, the relator bounds give the cost `tG`, and `P - tG = G`
(`04-involution.tex:279`). These are checked as integer coefficient lists.
The polynomials come from the weights actually computed, not from the
closed forms.

## 4. The margin at t = 49/200

`lem:weighted-gs` (`02-weighted.tex:54-64`) needs
`1 - sum t^{w_i} + sum t^{v_lambda} < 0`, where the `v_lambda` are the
assigned lower bounds. In `prop:infinite-quotient`
(`05-quotient.tex:182-199`) the terms are as follows:

| term | value |
| --- | --- |
| generators | `P(t)` |
| involution relators | exactly `tG(t)` (bounds `w_g + 1`) |
| monodromy relators | `< 1/100` by the choice of `J` (`05-quotient.tex:79`) |
| boundary powers | `< 1/100` by the choice of `e` (`eq:boundary-cost`) |

So the expression is `< 1 - P + tG + 1/50 = 1 - G + 1/50`, with strict
inequality.

At `t = 49/200` (exact):

| quantity | exact | decimal |
| --- | --- | --- |
| `4t` | `49/50` | `0.98` |
| `t^2 - 3/50` | `1/40000` | `0.000025` |
| `3t(1+t)(53/50)^2` | `102817827/100000000` | `1.02817827` |
| `G(t)` | `65806513251003/64000000000000` | `1.028226769546921875` |
| `G(t) - 257/250` | `14513251003/64000000000000` | `0.000226769546921875` |
| `1 - G(t) + 1/50` | `-526513251003/64000000000000` | `-0.008226769546921875` |

Every displayed inequality at `05-quotient.tex:187-198` holds as written:
- `t^2 > 3/50`;
- `G > 102817827/10^8`, using `1 + t^2 > 53/50`;
- `102817827/10^8 > 257/250 = 1.028`;
- `1 - G + 1/50 < -1/125`.

The tightest literal step is `t^2 > 3/50`, with margin `1/40000`.

**Explicit J.** `eq:monodromy-cost` is the geometric series
`97 sum_{N >= J} 4^N t^{N+1} = 97 t (4t)^J / (1 - 4t)`, valid for
`0 < t < 1/4`. At `t = 49/200` this is `97 (49/200) 50 (49/50)^J`. The least
`J` that makes this majorant `< 1/100` is `J = 579` (checked exactly at
`J = 578` and `J = 579`). It is the least cutoff for the majorant, not for
the actual monodromy cost, which may be smaller. The paper may enlarge `J` further (`05-quotient.tex:79`). That
choice depends on the geometric monodromy and is outside scope.

## 5. For which t the chain still holds

The function `G` has nonnegative coefficients and a positive linear
coefficient. So it is strictly increasing on `t > 0`. The same holds for
`3t(1+t)(53/50)^2` and for `t^2`. Each condition below is therefore a lower
bound `t > t_c` (or `t >= t_c`) together with `t < 1/4`. The roots are
bracketed in steps of `10^-12` (`check.py` uses binary search; the
independent check uses a decimal digit search):

| condition | root bracket (x 10^-12) | admissible t |
| --- | --- | --- |
| (I0) `G(t) > 1` (reserves chosen small enough) | `(240236142538, 240236142539]` | `t_1 < t < 1/4`, where `t_1` is the root of `G = 1` |
| (I1) `G(t) >= 51/50` (the paper's reserves `1/100 + 1/100`) | `(243619510542, 243619510543]` | `t_{51/50} <= t < 1/4`, where `t_{51/50}` is the root of `G = 51/50` |
| (I2) `G(t) > 257/250` (the stated `< -1/125`) | `(244962033879, 244962033880]` | `t_{257/250} < t < 1/4`, where `t_{257/250}` is the root of `G = 257/250` |
| (I3) `t^2 > 3/50` and `B(t) = 3t(1+t)(53/50)^2 > 257/250` (the paper's bounding method) | `(244948974278, 244948974279]` and `(244964504822, 244964504823]` | `t_B < t < 1/4`, where `t_B` is the root of `B = 257/250` |

Each endpoint is the exact root, not a rounded decimal. A decimal endpoint
rounded down would admit values of `t` just below the root, where the
condition fails. Each bracket is checked at both grid points. If a root did
not exist in `(0, 1/4]`, the checkers would report it as missing (`null`).
The endpoint conventions follow from the strictness of each condition:
- (I1) is closed at `t_{51/50}`. Both actual extra costs are strictly below
  their reserves, so the actual sum is negative even when
  `1 - G + 1/50 = 0`.
- (I2) is open in the sense of the displayed `1 - G + 1/50 < -1/125`. At
  the root, the actual sum would still be strictly below `-1/125`.

Notes on the table:
- (I0) is the hypothesis the argument really needs. When `G(t) > 1`, the
  reserves `1/100` can be replaced by positive numbers whose sum is less
  than `G(t) - 1`, chosen small enough.
- (I1) is the chain with the paper's own constants.
- (I2) is the displayed `-1/125`.
- (I3) generalizes the paper's method of replacing `1 + t^2` by `53/50`.
  The literal equality `B(t) = 102817827/10^8` holds only at `49/200`. The
  second condition binds.
- `t = 49/200 = 0.245` lies in all four intervals. Its distance to the
  (I3) endpoint is about `3.55 x 10^-5`, and to the (I2) endpoint about
  `3.80 x 10^-5`.
- `G(1/4) = 4335/4096` is about `1.0583`. So every interval reaches `1/4`
  from below, as `05-quotient.tex:71` says.
- At `t = 1/4` the monodromy series diverges, so `1/4` itself is excluded.

## 6. The Schreier rank and the rank table

The group `F` is free of rank 7 (`eq:torus-free-basis`). The map
`F -> H = (Z/4)^2` sends `x, y` to the generators. So it is onto, and
`K = ker` has index 16. The Nielsen-Schreier formula gives
`rank K = 1 + 16(7 - 1) = 97` (`03-family.tex:94`).

Euler characteristic gives the same number:
- `T` is a torus minus 6 points, so `chi(T) = -6`;
- the 16-sheeted cover has `chi = -96` and 96 punctures, so its free rank
  is `1 - (-96) = 97`.

The rest of the rank table (`03-family.tex:453-466`) checks the same way:

| group | rank | reason |
| --- | --- | --- |
| `Gamma` | 4 | a sphere minus 5 points; the 5 are counted in lattice coordinates as the sign orbits of `E[2]` together with `ker(1 - omega)` |
| `Pi` | 47 | a sphere minus 48 points |
| `L` | 48 | |
| `Pi_pair` | 24 | item 9 of section 2 |

The 24 collisions of `lem:family` are also counted, as 8 sign orbits of
`{p : 4p = e}` for each nonzero `e` in `E[2]`. All these are finite counts
from stated data. The geometric inputs are outside scope. Examples are
"`f` has degree 16" and "the deck group of `[4]` acts simply transitively
on the 16 disks of each `j`".
