# Task for the independent implementation (family 046 involution and margin)

Write `independent_check.py` and `test_independent.py` in this directory. The
script is a standalone Python 3.13 program that uses the standard library
only. Use exact arithmetic only: `int`, `fractions.Fraction`, and F_2
coefficients. Do not use floating point, `math.sqrt` or `math.isqrt`. Do not
use `assert` for verification logic, because the script must behave the same
under `python3 -O`.

Read the manuscript excerpts in `../source/` for context, mainly
`04-involution.tex` (lines 14-274), `05-quotient.tex` (lines 27-77 and
173-201), `02-weighted.tex` (lines 54-64) and `03-family.tex` (lines 10-110
and 285-337). Do NOT read `../check.py`, `../test_check.py`, `../output.txt`,
`../logs/` or any other file of the parent packet except `../source/` and this
file.

**Method requirement.** Model the ring R = F_2[xi,eta]/(xi^4,eta^4) as
truncated polynomials (for example a set or dict of exponent pairs (i, l)),
and compute the involution by polynomial substitution and multiplication in
R. Do not represent the operators as bit-packed integers or by a matrix
built from bit operations. For ranks, use your own Gaussian elimination over
F_2 on lists or tuples of 0/1 entries. For the root brackets in section 5,
use a decimal digit-by-digit search (twelve decimal digits, each found by
trying 0..9), not binary bisection.

## 0. Conventions

- Monomial xi^i eta^l (0 <= i, l < 4) has index k = 4*i + l and weight
  i + l + 1. Its degree is i + l.
- An element of R is encoded in the summary as the integer
  sum over its monomials of 2^k (a 16-bit mask). This is only the output
  encoding.
- Linear forms: xi has mask 2^4 = 16, eta has mask 2^1 = 2, xi + eta has
  mask 18.
- A rational number is written as the string "p/q" in lowest terms with
  q > 0, always including "/q" (so 1 is "1/1", -1/125 is "-1/125").
- A polynomial with integer coefficients is a list of its coefficients from
  degree 0 upward, with trailing zeros removed (the zero polynomial is []).
- H = (Z/4)^2. A class b = (b1, b2) has entries in {0,1,2,3}. The odd
  classes are the 12 classes with (b1 mod 2, b2 mod 2) != (0, 0). Their
  order is b1 major, then b2, both increasing:
  (0,1),(0,3),(1,0),(1,1),(1,2),(1,3),(2,1),(2,3),(3,0),(3,1),(3,2),(3,3).

## 1. Per shift class

For each class b in the class list (the 12 odd classes; see the controls for
the only change), with X = 1 + xi and Y = 1 + eta in R:

- sigma is the F_2-linear map f(xi, eta) -> X^b1 Y^b2 f(X^(-1) - 1,
  Y^(-1) - 1) (`04-involution.tex:193-197`). Here X^(-1) = 1 + xi + xi^2 +
  xi^3 in R.
- "sigma": list of 16 masks, entry k = sigma(monomial k).
- "sigma_involution": true iff sigma(sigma(m)) = m for all 16 monomials.
- "reverses_shifts": true iff, for every monomial m, sigma(X*sigma(m)) =
  X^(-1)*m and sigma(Y*sigma(m)) = Y^(-1)*m (the identity sigma T sigma =
  T^(-1) of `04-involution.tex:23` on R).
- "fixed_points": the number of h in H with b - h = h (mod 4 in each
  coordinate). "free_pairs": the number of 2-element orbits of h -> b - h.
- "raises_weight": true iff for every monomial m of weight w, every monomial
  of (sigma + id)(m) has weight >= w + 1.
- "d": list of 16 masks, entry k = the weight-(w+1) part of
  (sigma + id)(monomial k), where w is the weight of monomial k.
- "d_formula": true iff "d" equals, monomial by monomial, the formula
  `eq:frattini-differential`: d(f) = (b1 mod 2) xi f + (b2 mod 2) eta f +
  xi^2 df/dxi + eta^2 df/deta, computed in R.
- "d_squared_zero": true iff d(d(m)) = 0 for all monomials (with d the
  operator given by the list "d").
- "u": the mask of (b1 mod 2) xi + (b2 mod 2) eta.
- "rank_sigma_plus_id": the rank over F_2 of sigma + id.
  "quotient_dim": 16 minus that rank.
- "complements": one entry for each linear form v in the order xi, eta,
  xi + eta, skipping v when v = u (so two entries for an odd class). Each
  entry has:
  - "v": the mask of v.
  - "C": list of the 8 masks of u^a v^c for (a, c) in the order
    (0,0),(0,1),(0,2),(0,3),(2,0),(2,1),(2,2),(2,3) (`eq:even-complement`).
    Powers are computed in R, with u^0 = v^0 = 1.
  - "weights": list of a + c + 1 in the same order.
  - "homogeneous": true iff every element of "C" is nonzero and all its
    monomials have degree a + c.
  - "dC": list of the 8 masks d(C_k), with d from "d".
  - "rank_C", "rank_dC", "rank_C_dC": ranks of C, of dC and of their union.
  - "ker_d_eq_im_d": true iff ker d = im d = span(dC) (compare dimensions
    and containments; ker d is the null space of d on all of R).
  - "leading_ok": true iff for each k, the lowest weight that occurs in
    (sigma + id)(C_k) is weights[k] + 1 and the part of (sigma + id)(C_k) of
    that weight equals dC[k]. (False if (sigma + id)(C_k) = 0.)
  - "rank_g_sigma_g": rank of the 16 vectors C_k and sigma(C_k).
  - "relators_span_imposing": true iff the span of the 8 vectors
    (sigma + id)(C_k) equals the image of sigma + id on all of R.

A class passes iff sigma_involution, reverses_shifts, raises_weight,
d_formula and d_squared_zero are true, fixed_points = 0, free_pairs = 8,
u != 0, rank_sigma_plus_id = 8, and every complement entry has homogeneous,
ker_d_eq_im_d, leading_ok and relators_span_imposing true, rank_C = 8,
rank_dC = 8, rank_C_dC = 16 and rank_g_sigma_g = 16.

## 2. Assembly (`04-involution.tex:242-271`)

L has three blocks j = 0, 1, 2, each a copy of R, so 48 generators. The
active blocks are [0, 1, 2] (see the controls). Each active block
contributes 8 relators with the weights of "C" (the list (a + c + 1) in the
order above).

"assembly" = {"generators": 48, "active_blocks": [...], "relators": 8 times
the number of active blocks, "relator_weights": the sorted list of all
relator weights, "global_rank": sum over the three blocks of (the minimum of
rank_g_sigma_g over all classes and complement entries, for an active
block; 0 for an inactive block), "quotient_rank": sum over the three blocks
of (the minimum of quotient_dim over all classes)}.

It passes iff relators = 24, global_rank = 48 and quotient_rank = 24.

## 3. Polynomials (`eq:weight-polynomials`, `04-involution.tex:172-181, 267-271, 279`)

"polynomials" = {
- "P": sum over the 48 generators (3 blocks, 0 <= i, l < 4) of t^(i+l+1);
- "P_closed": the expansion of 3t(1+t+t^2+t^3)^2;
- "G": sum over the relators of t^(weight);
- "G_closed": the expansion of 3t(1+t)(1+t^2)^2;
- "relator_cost": sum over the relators of t^(weight+1);
- "block_identity": true iff t(1+t^2)(1+t+t^2+t^3) = t(1+t)(1+t^2)^2;
- "P_eq_1_plus_t_G": true iff P = (1+t)G (with "P" and "G" as computed);
- "net_eq_G": true iff P - relator_cost = G }.

It passes iff P = P_closed, G = G_closed and the three booleans are true.

## 4. Margin at t (`05-quotient.tex:68-77, 182-199`)

t = 49/200 (see the controls). Evaluate the polynomials "P", "G" and
"relator_cost" from section 3 at t.

"margin" = {
- "t";
- "four_t_lt_1": 4t < 1;
- "t_sq": t^2; "t_sq_gt_3_50": t^2 > 3/50;
- "G": G(t);
- "lower_bound": 3t(1+t)(1+3/50)^2;
- "lower_bound_below_G": lower_bound < G(t);
- "paper_lower_bound": lower_bound = 102817827/100000000;
- "lower_bound_gt_257_250": lower_bound > 257/250;
- "G_gt_257_250": G(t) > 257/250;
- "expression": 1 - P(t) + relator_cost(t) + 1/100 + 1/100;
- "expression_eq_1_minus_G_plus_1_50": expression = 1 - G(t) + 1/50;
- "expression_lt_minus_1_125": expression < -1/125;
- "margin_G_minus_257_250": G(t) - 257/250;
- "margin_G_minus_51_50": G(t) - 51/50;
- "margin_lower_bound_minus_257_250": lower_bound - 257/250;
- "margin_t_sq_minus_3_50": t^2 - 3/50;
- "monodromy_J_min": if 4t < 1, the least integer J >= 1 with
  97 t (4t)^J / (1 - 4t) < 1/100 (`eq:monodromy-cost`); otherwise null
  (JSON null) }.

All rational values are "p/q" strings. It passes iff the eight booleans are
true and monodromy_J_min is not null.

## 5. Thresholds in t

Scale s = 10^12. For an increasing function f on [0, 1/4] and a value c with
f(0) < c <= f(1/4), the bracket of the root of f = c is the largest integer
k with 0 <= k < s/4 and f(k/s) < c. Find it by the decimal digit-by-digit
search (k/s = 0.d1 d2 ... d12 in decimal).

"thresholds" = {
- "scale": 10^12 (an integer);
- "G_quarter": G(1/4) as "p/q";
- "G_increasing": true iff every coefficient of "G" is >= 0 and the
  coefficient of t is > 0;
- "G_eq_1": bracket for f = G, c = 1;
- "G_eq_51_50": bracket for f = G, c = 51/50;
- "G_eq_257_250": bracket for f = G, c = 257/250;
- "bound_route": bracket for f(t) = 3t(1+t)(53/50)^2, c = 257/250;
- "t_sq_eq_3_50": bracket for f(t) = t^2, c = 3/50;
- "paper_t_inside": true iff 49/200 > (k+1)/s for each of the five brackets
  k above }.

It passes iff G_increasing and paper_t_inside are true.

## 6. Counts (`03-family.tex:73-106, 323-337, 453-466`)

Use lattice coordinates: a point of E = C/(Z + Z omega) in (1/n)Lambda is a
pair (x, y) mod n meaning (x + y omega)/n. Multiplication by omega acts by
(x, y) -> (-y, x - y), and negation by (x, y) -> (-x, -y).

"counts" = {
- "rank_F": 7; "index_K": 16 (= |H|);
- "schreier_rank_K": 1 + index_K (rank_F - 1);
- "euler_T": the Euler characteristic of the torus minus 6 points;
- "punctures_cover": 16 * 6; "euler_cover": 16 * euler_T;
- "rank_from_euler": 1 - euler_cover;
- "markings": 3 * 16; "rank_Pi": markings - 1;
- "rank_L": 3 * 16;
- "rank_Pi_pair": the assembly's quotient_rank;
- "excluded_points": the number of negation orbits of the union of E[2] and
  ker(1 - omega), computed in (1/6)Lambda (ker(1 - omega) lies in
  (1/3)Lambda because (1 - omega)(1 - omega^2) = 3);
- "rank_Gamma": excluded_points - 1;
- "collisions": the sum over the three nonzero 2-torsion points e of the
  number of negation orbits of {p in (1/8)Lambda : 4p = e};
- "shift_classes": the sorted list of [b1, b2] = the coordinates mod 4 of
  -2v, over all v in (1/2)Lambda (taken mod 2 Lambda, so v = (x, y)/2 with
  x, y mod 4) with v not in Lambda (`03-family.tex:330-336`) }.

It passes iff schreier_rank_K = rank_from_euler = 97, rank_Pi = 47,
rank_Pi_pair = 24, excluded_points = 5, rank_Gamma = 4, collisions = 24 and
shift_classes equals the 12 odd classes.

## 7. Summary and output

summary = {"schema": "family046-involution-margin/1", "classes": [the
per-class dicts in class-list order, each with the key "b": [b1, b2] and
the keys of section 1], "assembly": ..., "polynomials": ..., "margin": ...,
"thresholds": ..., "counts": ...}.

Serialize with `json.dumps(summary, sort_keys=True,
separators=(",", ":")).encode()`. Print one line per check in the form
`ok: <text>` or `FAIL: <text>`, then the line
`summary_sha256 = <hex SHA-256 of the serialized bytes>`, then a final line
`RESULT: holds` (exit status 0) if every check passes, or `RESULT: fails`
(exit status 1) otherwise. Support `--summary-json PATH` to also write the
serialized bytes. Any unexpected exception must make the script exit with a
status other than 0 and 1 (for example, let it propagate, status 2 via a
wrapper) and must never print `RESULT: holds` or `RESULT: fails`.

## 8. Negative controls

`--negative-control NAME` changes exactly one input. Each must give
`RESULT: fails` and exit status 1, also under `python3 -O`.

- `even-shift`: append the class (2, 0) to the end of the class list.
- `odd-complement`: use (a, c) with a in {1, 3} in place of {0, 2} for C
  (order (1,0),(1,1),(1,2),(1,3),(3,0),...,(3,3); weights a + c + 1).
- `d-no-shift`: drop the multiplication term from the formula in
  "d_formula", and use that formula operator in place of the list "d"
  everywhere d is applied ("d_squared_zero", "dC", "ker_d_eq_im_d",
  "leading_ok"). Record the formula operator's 16 masks as "d".
- `t-quarter`: use t = 1/4 in section 4.
- `t-6-25`: use t = 6/25 in section 4.
- `drop-block`: active blocks [0, 1].

Write `test_independent.py` (unittest) with a few tests: the summary hash is
the same over two runs, each control exits 1 with `RESULT: fails`, and a few
spot values that you derive by hand, such as G(49/200) and the polynomial G.
Run both files, then delete any `__pycache__`. Reply with the hash, the
number of checks and any point of this task you found ambiguous.

## Revision 2 (after the Codex review)

These changes replace the corresponding rules above. Everything else stays
as written.

1. **Per complement entry**, add the key `"rank_relators"`: the rank of the
   8 vectors (sigma + id)(C_k).
2. **Per-class pass rule**: also require that the list of `"v"` values of
   the complement entries equals the linear forms in the order xi, eta,
   xi + eta with u removed, and that this list has exactly 2 entries.
3. **Assembly**:
   - `"quotient_rank"` becomes the Frattini rank of L modulo the relators
     actually selected. It is the sum over the three blocks of
     16 - r_j. Here r_j is the minimum of `rank_relators` over all classes
     and complement entries when block j is active, and 0 when it is
     inactive.
   - Add `"involution_quotient_rank"`: the sum over the three blocks of the
     minimum of `quotient_dim` over all classes (all blocks, active or not).
   - Pass iff relators = 24, global_rank = 48, and quotient_rank =
     involution_quotient_rank = 24.
4. **Counts**: `"rank_Pi_pair"` is the new assembly `quotient_rank`.
5. **Thresholds**:
   - Use the computed polynomial `"G"` of section 3 everywhere, including
     `"G_quarter"`.
   - A bracket exists only when f(0) < c <= f(1/4). When it does not exist,
     its value is JSON null.
   - When it exists, verify inside the script that f(k/s) < c <= f((k+1)/s).
   - `"paper_t_inside"` is false if any bracket is null.
   - Pass iff G_increasing is true, all five brackets are non-null, and
     paper_t_inside is true.

## Revision 3 (after the second Codex pass)

These changes leave the pinned summary bytes unchanged in the default run.

1. **Assembly**:
   - `"involution_quotient_rank"` becomes the sum over the three blocks of
     the **maximum** of `quotient_dim` over all classes. It is the worst
     case, like `"quotient_rank"`, which is the worst case of the selected
     quotient.
   - Add to the assembly pass rule: for every class and every complement
     entry, `rank_relators` equals that class's `rank_sigma_plus_id`. This
     makes the selected and full quotients agree choice by choice, so the
     two worst cases describe the same assembly.
   - Label this check as a comparison for each (b, v) choice.
2. **Class coverage**: add a check that the list of `"b"` values of the
   per-class records, in order, equals the 12 odd classes in the
   conventional order. Generate that list independently of the class list
   used to build the records. Also check that, as a set, it equals the
   lattice `"shift_classes"` of section 6. (Under `even-shift` this check
   fails, which is expected.)
3. **Labels only**: in the counts check, call the value the Frattini rank of
   L modulo the selected relators, compared with the geometric rank 24 of
   `Pi_pair`. Do not call it the rank of `Pi_pair`.
