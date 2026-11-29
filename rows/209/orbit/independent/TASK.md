# Task: an independent implementation for the family 209 orbit packet

You write `independent/independent_check.py`, a second implementation that must
reproduce a canonical JSON summary byte for byte. The main implementation
(`check.py`) exists, but you must not open `check.py`, `test_check.py`,
`output.txt` or any other file of this packet except this `TASK.md` and the
pinned sources in `source/`. The point is that two different programs agree.

## The mathematics

Read `source/geometry.tex` lines 1-235 and `source/main-proof.tex` lines 99-131
(the paper "An Integral Counterexample to Gersten's Conjecture", openai/math
commit fd4aeeb). Do not trust this summary over the paper:

- D: X^4 + Y^4 = Z^4 (projective), E: the smooth projective model of
  w^2 = s^4 + 1, both over F_5. k_0 = F_{5^4}, k = F_{5^8}.
- h: D -> E, s = X/Y, w = Z^2/Y^2. g_a(X:Y:Z) = (aX : aY : Z), a in F_5^x.
- E has two points at infinity over every extension of F_5, with q = 1/s and
  r = w/s^2 satisfying r^2 = 1 + q^4; they are q = 0, r = +1 and r = -1.
- The origin of the group law is the branch point o = (sigma, 0) fixed below.
- Lemma lem:orbit: Q in E(k_0), Q not in 5E(k), P in D(k), h(P) = Q,
  Z(P) != 0, and sum_{a in F_5^x} a^2 h(g_a P) = 4Q != 0 in E(k)/5E(k).

## Fixed conventions (shared, so that the outputs can agree)

- k_0 = F_5[alpha]/(m4(alpha)), m4 = alpha^4 + 4 alpha^2 + 4 alpha + 2
  (the Conway polynomial; galois's default GF(5^4) uses it). An element of
  k_0 is encoded as `[c0, c1, c2, c3]` (ints 0..4) for
  c0 + c1 alpha + c2 alpha^2 + c3 alpha^3.
- sigma = alpha^78 = `[0, 4, 4, 4]`; o = (sigma, 0).
- Q = (alpha, 2 - alpha), that is s = `[0, 1, 0, 0]`, w = `[2, 4, 0, 0]`.
- P = (alpha : 1 : beta) with beta in k, beta^2 = 2 - alpha (either square
  root; the outputs below do not depend on the choice).
- For k use galois `GF(5**8)` with its default (Conway) modulus, and embed k_0
  by sending alpha to gamma^626, where gamma is the generator `x` of that
  presentation (Conway compatibility; check m4(gamma^626) = 0). Do not build k
  as F_5[z]/(m4(z^2)) or as F_5[z]/(m4(4 z^2 + 2)).
- Group law: do NOT use the Weierstrass model y^2 = x^3 + a2 x^2 + a4 x + a6
  obtained from x = A/(s - sigma). Use a different model, for example the
  cubic obtained from s = sigma + 1/t, w = Y/t^2, which is
  Y^2 = c3 t^3 + c2 t^2 + c1 t + 1 with c_i the Taylor coefficients of s^4 + 1
  at sigma (origin o at t = infinity), with your own addition formulas, or the
  group law on the quartic itself. Verify your model map (every point of
  E(k_0) maps to a point of the model, bijectively, and w -> -w is negation).
- An E-point is encoded as `{"s": elem, "w": elem}` if affine and
  `{"inf": 1}` or `{"inf": -1}` (the sign of r) at infinity. All reported
  points here lie in E(k_0), so the k_0 encoding suffices.
- A polynomial over F_5 is a list of ints, lowest degree first, with the
  leading 1 included.

## Canonical summary

Build exactly this dict (all keys required; values computed, never typed in),
serialize with `json.dumps(summary, sort_keys=True, separators=(",", ":"))`,
encode as ASCII, and hash with SHA-256 (no trailing newline in the hashed
bytes). Print `summary_sha256 = <hex>` and, if every boolean check of the
lemma holds, `RESULT: holds` and exit 0; otherwise `RESULT: fails` and exit 1.
`--summary-json PATH` writes the hashed bytes to PATH.

```
schema                         "family209-orbit-summary/1"
k0_modulus                     [2,4,4,0,1]
k0_modulus_irreducible         bool
alpha_order                    multiplicative order of alpha (int)
origin                         point o
frobenius_traces               [a_0, ..., a_8] from a_0 = 2, a_1 = 5 + 1 - #E(F_5),
                               a_m = a_1 a_{m-1} - 5 a_{m-2}
point_counts_enumerated        {"1": #E(F_5), "2": #E(F_25), "4": #E(k_0), "8": #E(k)}
                               by direct enumeration, points at infinity included
point_counts_recursion         same keys, 5^m + 1 - a_m
branch_points                  the 4 points with w = 0, sorted by (s) as lists
branch_points_two_torsion      bool (each satisfies 2B = O, B != O except o)
D_k0_count                     #D(k_0), projective points
h_maps_D_k0_into_E_k0          bool, h extended to Y = 0 via q = Y/X, r = Z^2/X^2
h_Z0_to_branch                 bool: the points of D(k_0) with Z = 0 map exactly
                               onto the 4 branch points
Q                              point Q
Q_order                        order of Q in E(k_0)
E_k0_five_torsion_count        #{R in E(k_0): 5R = O}
E_k0_5E_size                   #{5R : R in E(k_0)} (direct enumeration)
Q_in_5E_k0_direct              bool, Q in that set
Q_times_128                    point [128]Q  (#E(k_0)/5 = 128)
Q_times_78336                  point [78336]Q (#E(k)/5 = 78336)
Q_in_5E_k_criterion            bool, [78336]Q == O
P_X_over_Y                     elem (alpha)
P_Z_over_Y_squared             elem (2 - alpha)
P_Z_over_Y_minpoly             minimal polynomial of beta over F_5
P_Z_over_Y_in_k0               bool
P_on_D                         bool
P_Z_nonzero                    bool
h_P_equals_Q                   bool
fibre_over_Q_k0_count          number of points of D(k_0) mapping to Q
fibre_over_Q_k_count           number of points of D(k) mapping to Q
orbit                          list over a = 1,2,3,4 of {"a": a, "image": h(g_a P),
                               "sign": 1 if image == Q, -1 if image == -Q}
four_Q                         point [4]Q
weighted_sum_integer_lifts     sum of a^2 h(g_a P) with integer weights 1,4,9,16
weighted_sum_reduced_weights   same with weights 1,4,4,1 (a^2 reduced mod 5)
weighted_sum_equals_four_Q     bool (integer-lift sum == [4]Q)
reduced_minus_four_Q_in_5E_k   bool ([78336](reduced sum - 4Q) == O)
four_Q_in_5E_k                 bool ([78336](4Q) == O)
weight_a_sum                   point: sum of a h(g_a P), integer weights 1,2,3,4
weight_a_sum_in_5E_k           bool
scalar_sum_mod5                (1+4+4+1) mod 5
local                          dict:
  cyclotomic_shift             coefficients of ((u+1)^5 - 1)/u in Z[u], low first
  eisenstein                   bool (Eisenstein at 5)
  unit                         [e0,e1,e2,e3] with u^4 = -5 e(u) in Z[u]/(that poly)
  unit_identity                bool: u^4 + 5 e(u) equals the cyclotomic poly in Z[u]
  precision                    6
  rho                          [r0..r3] mod 5^6: the unique rho in
                               (Z/5^6)[u]/(cyclotomic_shift) with rho^4 e = 1 and
                               rho = 1 mod u (that is r0 = 1 mod 5)
  t                            [t0..t3] mod 5^6: t = u rho reduced
  t4_equals_minus5             bool, t^4 = -5 in that ring
  teichmuller                  [omega(1), ..., omega(4)] mod 5^6, omega(c)^4 = 1,
                               omega(c) = c mod 5
  galois_ratio_holds           bool: for c = 1..4, delta_c(t) = omega(c) t,
                               where delta_c(u) = (1+u)^c - 1
lift                           dict, V = W(k) mod 5^6, i.e. the Galois ring
                               (Z/5^6)[x]/(any monic lift of the modulus of k):
  precision                    6
  Y0_trace, Y0_norm            Tr and N from V to Z/5^6 of Y_0, the Teichmuller
                               lift of 1/beta (Y_0^(5^8) = Y_0)
  X0_trace, X0_norm            same for X_0, the unique root of X^4 = 1 - Y_0^4
                               reducing to alpha/beta
  fermat_holds                 bool: X_0^4 + Y_0^4 = 1 mod 5^6
  reduces_to_P                 bool: (X_0, Y_0) mod 5 = (alpha/beta, 1/beta)
  split_points_reduce_to_orbit bool: for c = 1..4, (omega(c) X_0, omega(c) Y_0)
                               satisfies the Fermat equation and reduces to the
                               Z = 1 chart coordinates of g_c P
```

Trace and norm are invariant under the choice of beta and of the embedding
(both only conjugate X_0, Y_0), so they are canonical. Compute them as the
trace and determinant of the multiplication matrix over Z/5^6.

## How to run, constraints

- Run with `uv run --no-project --with galois==0.4.6 --with numpy==2.2.6 python
  independent/independent_check.py` from the packet directory. Use galois for
  the finite-field arithmetic of k_0 and k; hand-roll only what galois lacks
  (the Galois ring, the Z[u] ring, the group law). Exact arithmetic only.
- No `assert` for verification logic (the program must behave the same under
  `python -O`). Runtime under about two minutes.
- Write `independent/NOTES.md` (short: model used, how each quantity is
  computed, anything in the paper you found unclear or wrong). Write the
  program's stdout to `independent/output.txt`.
- Do not modify anything outside `independent/` (other than reading
  `source/` and this file). Do not commit. Do not use the network.
- Report back: the summary hash, the RESULT line, runtime, and any disagreement
  with the paper or with this task's conventions.
