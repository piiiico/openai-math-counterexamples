# Family 046: the Frattini involution algebra and the exact Golod-Shafarevich margin

**Status.** This packet is an exact finite computation with two independent
implementations whose hashes agree, plus written links in `PROOF.md`. A
separate AI review (OpenAI Codex) is in `REVIEW.md`. There is no human
review and no upstream acceptance. This is a visit of 2026-11-29, filed as a
supplement under `rows/046/involution_margin/` following claim
[#59](https://github.com/piiiico/openai-math-counterexamples/issues/59).

## Question

Row 046 of `piiiico/openai-math-counterexamples` is OpenAI's preprint *A
surface counterexample to Shafarevich holomorphic convexity* (openai/math
`fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). The row is `not-finite`. Its
claim is that the image of `pi_1(Z_0)` in `pi_1(X)` is infinite, and no
finite computation decides that.

The infinitude comes from `prop:infinite-quotient` (`05-quotient.tex:173`).
That proposition puts the relator count and weights of `prop:involution`
(`04-involution.tex:157-274`) into the weighted Golod-Shafarevich criterion
`lem:weighted-gs` (`02-weighted.tex:54-64`) at `t = 49/200`.

This packet checks every finite step of that path, exactly:
- the F_2 algebra on each 16-dimensional Frattini block;
- the relator count and weights;
- the polynomial identities;
- the margin at `t = 49/200`;
- the Schreier rank 97 that the monodromy relators use.

## Finding

1. **Every finite statement holds as written.** No step fails.
2. **The algebra holds for all 12 shift classes.** The odd classes `b` in
   `(Z/4)^2` are the only ones `prop:involution` allows. Across the three
   points `e_j` and the choices of lift, the paper's `b_j = -2v` produces
   exactly them. Both admissible choices of the
   coordinate `v` were checked, since `C` depends on that choice. For each
   pair `(b, v)`:
   - `sigma^2 = id`;
   - the weight-one part of `sigma - id` is exactly `d`;
   - `d^2 = 0`;
   - `R = C + dC` and `ker d = im d = dC`;
   - in the graded Frattini quotient, the leading term of each `r_g` is
     `d(c)`;
   - the 16 vectors `g, sigma(g)` span `R`.

   `L` modulo the 24 relators has the same Frattini quotient as `L` modulo
   all `sigma(x) x^{-1}`, of rank 24. This matches the rank of the pinched
   sphere group, whose freeness the source proves by van Kampen
   (`03-family.tex:365-371`).
3. **The polynomials are confirmed.** The 24 computed weights `w_g` give
   `G = 3t(1+t)(1+t^2)^2`, and the 48 generators give
   `P = 3t(1+t+t^2+t^3)^2 = (1+t)G`. The relators themselves have the
   bounds `w_g + 1`, so their cost is `tG`.
4. **The exact margin at t = 49/200** is
   `G = 65806513251003/64000000000000 = 1.028226769546921875`. So
   `G - 257/250 = 14513251003/64000000000000`, which is about `2.27 x 10^-4`,
   and the full expression is strictly below
   `1 - G + 1/50 = -0.008226769546921875 < -1/125`. The thinnest displayed
   step is `t^2 > 3/50`, with margin `1/40000`. The least `J` for which the
   geometric-series majorant `eq:monodromy-cost` is `< 1/100` is `J = 579`.
   The paper may enlarge `J` further for a separate geometric condition.
5. **Admissible t.** `G` is increasing, so each condition holds exactly for
   `t` between a root `t_c` and `1/4` (`PROOF.md` section 5). Each root is
   bracketed in a cell of width `10^-12`, given below as `(k, k+1]` in
   units of `10^-12`.
   - The argument itself needs `G(t) > 1`, because sufficiently small
     positive reserves can then be chosen: `t_1 < t < 1/4`, with `t_1` in
     `(240236142538, 240236142539]`.
   - With the paper's reserves `1/100 + 1/100`, it needs
     `G(t) >= 51/50`: `t_{51/50} <= t < 1/4`, with `t_{51/50}` in
     `(243619510542, 243619510543]`.
   - The displayed `< -1/125` needs `G(t) > 257/250`:
     `t_{257/250} < t < 1/4`, with `t_{257/250}` in
     `(244962033879, 244962033880]`.
   - The paper's bounding method (replace `1 + t^2` by `53/50`, then compare
     with `257/250`) needs both `t^2 > 3/50` and
     `B(t) = 3t(1+t)(53/50)^2 > 257/250`. The second binds:
     `t_B < t < 1/4`, with `t_B` in `(244964504822, 244964504823]`. The
     displayed number `102817827/10^8` is `B(49/200)` and holds only there.

   The paper's `t = 0.245` clears `t_B` by about `3.5 x 10^-5`.
6. **The Schreier rank is confirmed.** It is `1 + 16(7-1) = 97`, and the
   Euler characteristic gives the same value. The rest of the rank table
   also checks: 4, 7, 97, 47, 48, 24.

## Claim table

| # | Claim (source) | Kind | Verdict |
| --- | --- | --- | --- |
| 1 | 12 odd shift classes; `b_j = -2v mod 4Lambda` is odd (`03-family.tex:330-337`) | finite count | holds; every odd class occurs |
| 2 | `sigma(a_{h,j}) = a_{b_j-h,j}^{-1}`, `sigma T_r sigma = T_r^{-1}` (`04-involution.tex:19-23`) | Frattini check | holds for all 12 classes |
| 3 | 24 pairs exchanged by sign (`04-involution.tex:150`) | finite count | holds (8 free pairs per block) |
| 4 | Frattini action `eq:frattini-involution` (`04-involution.tex:192-197`) | written derivation | holds (`PROOF.md` section 1) |
| 5 | `sigma - id` raises weight on `R`, and its weight-one part is `d` (`eq:frattini-differential`, `04-involution.tex:199-208`) | exact | holds for all 12 classes |
| 6a | coordinate form `d = u + u^2 d/du + v^2 d/dv` and its `u`-, `v`-parts (`04-involution.tex:211-224`) | written | holds (`PROOF.md` section 2); not computed in these coordinates |
| 6b | `d^2 = 0` (`04-involution.tex:224`) | exact | holds for all 12 classes, computed in `xi, eta` |
| 7 | `R = C + dC`, `ker d = im d = dC` (`eq:even-complement`, `eq:acyclic-frattini`, `04-involution.tex:226-240`) | exact | holds for all 12 classes and both `v` |
| 8a | `nu_L(g) >= w_g` (`04-involution.tex:244-247`) | written | holds: `g` is a product of shift-basis elements of weight `w_g`, since each `c` is homogeneous (checked) |
| 8b | in the graded Frattini quotient the leading vectors of `g, r_g` are `c, d(c)`; `g, sigma(g)` give a Frattini basis (`04-involution.tex:248-255`) | exact | holds (rank 16 per block, 48 in all) |
| 9 | `N` is the closed normal subgroup imposing `sigma = id` (`04-involution.tex:257-265`) | written | holds; in the Frattini quotient, `L` modulo the selected relators and `L` modulo all `sigma(x) x^{-1}` both have rank 24 |
| 10 | block polynomial `t(1+t^2)(1+t+t^2+t^3) = t(1+t)(1+t^2)^2` and `eq:weight-polynomials` (`04-involution.tex:172-181, 267-273`) | exact | holds |
| 11 | `P = (1+t)G`, cost `tG`, `G = P - tG` (`04-involution.tex:180-181, 279`) | exact | holds |
| 12 | `nu_L(r_g) >= w_g + 1` (`04-involution.tex:248`, via `lem:shift-basis`) | Magnus algebra | **not checked** beyond its Frattini shadow (row 5: `sigma - id` raises weight on `R`) |
| 13 | `4t < 1` and `G(t) > 1` near `1/4` (`05-quotient.tex:68-76`) | exact | holds; `G(1/4) = 4335/4096` |
| 14 | `eq:monodromy-cost` sum (`05-quotient.tex:40-43`) | written | holds; at `t = 49/200` the least `J` with majorant `< 1/100` is 579 |
| 15 | `t^2 > 3/50` and `G > 102817827/10^8 > 257/250` (`05-quotient.tex:187-193`) | exact | holds, margins `1/40000` and `17827/10^8` |
| 16 | `1 - P + tG + 1/100 + 1/100 = 1 - G + 1/50 < -1/125 < 0` (`05-quotient.tex:194-199`) | exact | holds; the value is `-526513251003/64000000000000` |
| 17 | the hypotheses of `lem:weighted-gs` (`02-weighted.tex:54-64`) as used at `05-quotient.tex:200` | written | the finite parts hold (weights, bounds `>= 1`, strict sum); finiteness in each bounded degree holds because each `M_N` has at most `4^N` elements (`05-quotient.tex:18`) |
| 18 | `K` free of rank `1 + 16(7-1) = 97` (`03-family.tex:94`) | finite count | holds; the Euler characteristic gives 97 too |
| 19 | rank table 4, 7, 97, 47, 48, 24 (`03-family.tex:453-466`) | finite count | holds (5 excluded points, 24 collisions, 48 markings). The freeness of `Pi_pair` is the source's van Kampen argument (`03-family.tex:365-371`); the count 24 is checked as a Frattini rank |

## Reproduce

Python 3.13.15, standard library only:

```sh
cd research/family046_involution_margin
bash reproduce.sh                                       # everything below
python3 check.py                                        # RESULT: holds, exit 0
python3 independent/independent_check.py                # second implementation
python3 check.py --negative-control even-shift          # RESULT: fails, exit 1
python3 -m unittest discover -s . -p 'test_*.py'
```

`reproduce.sh` does the following:
- it checks `source/SHA256SUMS` from inside `source/`;
- it runs both test suites under normal and `-O` Python;
- it compares both outputs with their committed records;
- it checks that both outputs carry the summary hash pinned in `check.py`;
- it runs every control with both scripts in both modes, and compares each
  control's stdout byte for byte with `logs/controls/<script>-<control>.txt`.

Both scripts run in well under a second.

## Negative controls

Each control changes one input, and each must exit 1 with `RESULT: fails`.

| Control | Mutation | What fails |
| --- | --- | --- |
| `even-shift` | append `b = (2,0)` to the classes | `b = (2,0)`: `u = 0`, 4 fixed points, `d|C` not injective; global rank `< 48` |
| `odd-complement` | `C` from `a` in `{1,3}` | `R != C + dC` for every class; the weights shift, so `G` and `P = (1+t)G` fail, and with them the reduction to `1 - G + 1/50`. The directly computed sum `1 - P + cost + 1/50` is still `< -1/125` |
| `d-no-shift` | drop the multiplication term of `d` | the formula no longer matches `sigma - id`; `d(1) = 0`, so the rank checks fail |
| `t-quarter` | `t = 1/4` | `4t < 1` fails; no `J` exists |
| `t-6-25` | `t = 6/25` | `t^2 > 3/50`, `G > 257/250` and the final inequality fail |
| `drop-block` | relators in 2 of 3 blocks | 16 relators, `g, sigma(g)` span only 32 dimensions, the quotient rank is 32 not 24, `P != (1+t)G`, no `G`-root below `1/4`. The Golod-Shafarevich sum itself becomes more negative; the failure is that `sigma = id` is not imposed. The margin lines fail only because they are stated through `G` |

## Scope and limitations

- **Checked here.** These are finite computations and short written links:
  - the Frattini-quotient linear algebra of `prop:involution`;
  - the polynomial and margin arithmetic of `prop:infinite-quotient`;
  - the counts behind the rank table.
- **Not checked.** `lem:shift-basis` concerns Magnus valuations in the
  completed algebra on 48 variables. This packet checks only its Frattini
  shadow.
- **Not checked.** `lem:weighted-gs` itself is a cited and filtered
  Golod-Shafarevich argument.
- **Not checked.** The geometry is outside scope: the family, the based
  monodromy, the transfer of `lem:transfer`, the compactification and the
  surface. So is the choice of `J` beyond the bound 579 and of `e`.
- **The row claim stays not finite.** A passing check does not show that
  `Q` is infinite. It shows that the finite inputs to the criterion are
  right and have the stated margins.
- **Novelty.** None is claimed. The paper states the inequalities, the
  rational bound `102817827/10^8` and the existence of a suitable `J`. The
  packet computes the following:
  - the exact value of `G(49/200)` and the exact margins;
  - the least `J = 579` for the majorant;
  - the four admissible intervals for `t`;
  - the observation that `C` depends on the choice of `v`, and that every
    choice works.
- **Overlap.** At the visit (2026-11-29) the destination had no
  `rows/046/`. No issue or PR mentioned 046. The overlap sources in
  `research/discovery/2026-11-29/family-survey.md` section 2 showed none.

## Files

- `check.py`: primary checker (bit-mask F_2 matrices, `Fraction`).
- `independent/independent_check.py`: second implementation, written by a
  separate Claude agent from `source/` and `independent/TASK.md` only. It
  uses truncated polynomials, list elimination and decimal root brackets.
- `test_check.py`, `independent/test_independent.py`: unit tests.
- `PROOF.md`: written links. `REVIEW.md`: the Codex review and its
  dispositions.
- `output.txt`, `independent/output.txt`, `verification.json`, `logs/`:
  receipts. `logs/controls/`: the records of the control outputs.
- `source/`: the pinned section files, `SHA256SUMS` and the openai/math
  Apache-2.0 license.
- The visit record (`LOG.md`, `visit.json`) and the submission drafts stay in
  the contributor's workspace.

## Attribution and license

Alexander Richard Towell, with Anthropic Claude (Claude Code). The second
implementation was written by a separate Claude agent, and OpenAI Codex
provided the review. The mathematics checked here is OpenAI's preprint
(openai/math, Apache-2.0; see `source/LICENSE-Apache-2.0.txt`). Pico
(piiiico) maintains the destination row. Our code and prose are under the
MIT license (`LICENSE`).
