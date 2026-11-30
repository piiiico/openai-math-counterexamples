# Specification for the independent implementation (family 132 parameter substitution)

Write `independent_check.py` in this directory: a standalone Python 3.13
script, standard library only, exact integer and `fractions.Fraction`
arithmetic only (no floating point anywhere, no `math.log`, no `math.sqrt`,
no `math.isqrt`, no `int.bit_length`; compute these yourself with integer
loops, so that the arithmetic differs from the primary checker). Do not use
`assert` for verification logic (it must behave the same under `python -O`).

Read the manuscript in `../source/01-construction.tex`,
`../source/02-recurrences.tex` and `../source/03-separation.tex` for context.
Do NOT read `../check.py`, `../test_check.py` or any other file in the
parent packet except `../source/`.

## Parameters

For integers d >= 1 and M >= 1:

- L = d + 2, k = 2 M^2 + 1.
- h(M) = the least integer h >= 0 with 2^h >= k  (= ceil(log2 k)).
- t(M) = h(M) + 2.
- csqrt(M) = the least integer c >= 0 with c^2 >= M (= ceil(sqrt M)).
- r_manuscript = csqrt(M); r = max(csqrt(M), h(M)).
- eps = max(r, t) / M as a Fraction.

## Quantities to compute

1. scan_limit = 65536.
2. t_sq_gt_4M_max: the largest M in [1, 65536] with t(M)^2 > 4M.
3. label_range_exceptions: [min, max, count] over M in [81, 65536] with
   h(M) > csqrt(M).
4. widened_r_failures: the number of M in [81, 65536] for which
   max(r, t)^2 > 4M, where r = max(csqrt(M), h(M)).
5. dyadic_t: {"base_m": 7, "base_lhs": (2*7+5)^2, "base_rhs": 2^(7+2),
   "step_poly": coefficients [c0, c1, c2] (low degree first) of the
   polynomial 2(2m+5)^2 - (2m+7)^2 in m}. Compute the coefficients by
   expanding the polynomials with integer coefficient lists, not by hard-coding.
6. dyadic_r: {"base_m": 9, "base_lhs": (2*9+2)^2, "base_rhs": 2^9,
   "step_poly": coefficients of 2(2m+2)^2 - (2m+4)^2}.
7. comparison: for each d in 1..30, with eps_d = Fraction(2, 3^(d+1)), define
   U_0 = 1, V_0 = 0 and for l >= 1
   U_l = (1 + eps_d) U_{l-1} + 3 V_{l-1},  V_l = eps_d U_{l-1} + 3 V_{l-1}
   (these are the manuscript's comparison sequences at 03-separation.tex:63-68
   divided by L). Emit [d, "U_d", "V_d", all_ok] where "U_d", "V_d" are the
   fractions at l = d formatted as "p/q" (reduced, always with "/q", even
   when q = 1) and all_ok is true iff for every 0 <= l <= d:
   U_l < 2 and V_l <= eps_d (3^l - 1).
   Compute U_l, V_l by a method different from step-by-step iteration if you
   can (for example, the closed form or 2x2 matrix powers with Fractions), and
   cross-check against the iteration inside your script.
8. instances: a list, first the pair (d=1, M=81), then (d, M=9^(d+1)) for
   d = 2..10. For each, with h, t, r as above, compute the integer recurrence
   of Proposition prop:recurrences (02-recurrences.tex:12-17) from the base
   bounds of Lemma lem:base (01-construction.tex:144-147):
   S0 = L, S1 = L*M, J0 = 0, J1 = 0 at level 0; for l = 1..d, with primes
   denoting level l-1:
   S1 = M^2 S0' + r S1';  J1 = M^2 J0' + r S1';
   S0 = t S0' + S1' + 3 J1';  J0 = t S0' + 3 J1'.
   Emit a dict with keys (all integers unless stated):
   "d", "M", "L", "k", "h", "t", "r_manuscript", "r",
   "manuscript_r_ok" (bool: h <= r_manuscript),
   "eps" ("p/q" string as above),
   "S_d0", "S_d1" (level-d values of S0, S1),
   "s_bound" = max(M * S_d0, S_d1),
   "bs_bound" = M^2 * k^d,
   "ratio_lower" ("p/q" string of bs_bound / s_bound^2),
   "theorem_ratio" ("p/q" string of 2^d / (4 (d+2)^2)),
   "n" = L * M^2 * (k*r)^d,
   "profile_ok" (bool: for every 0 <= l <= d, S0_l <= 2 L M^l and
   S1_l <= 2 L M^(l+1), and eps <= 2/3^(d+1), and t^2 <= 4M, and r^2 <= 4M,
   and t >= h + 2, and h <= r, and ratio_lower >= theorem_ratio).

## Output

Build `summary` as a dict with exactly these keys: "t_rule" (the string
"h+2"), "scan_limit", "t_sq_gt_4M_max", "label_range_exceptions",
"widened_r_failures", "dyadic_t", "dyadic_r", "comparison", "instances".
Serialize with `json.dumps(summary, sort_keys=True, separators=(",", ":"))`.
Print exactly two lines on stdout:

    summary = <the JSON string>
    sha256(summary) = <hex SHA-256 of the UTF-8 JSON string>

then a third line `RESULT: holds` if every check passes (all_ok true for all
d, profile_ok true for all instances, widened_r_failures == 0,
t_sq_gt_4M_max < 81, the dyadic base_lhs <= base_rhs (t) / < base_rhs (r)
and every step_poly coefficient is >= 0 apart from the constant term of
dyadic_r, which must be >= -4*2^2 so the polynomial is >= 0 for m >= 2),
otherwise `RESULT: fails` and exit status 1. Exit 0 on holds.

## Negative controls

`--negative-control NAME` mutates one hypothesis; each must make the script
print `RESULT: fails` and exit 1 (also under `python3 -O`). The summary lines
may then differ.

- `t-16`: use the manuscript's constant t = 16 instead of h + 2 everywhere
  (the check t >= h + 2 must then fail for some instance).
- `r-manuscript`: use r = csqrt(M) instead of max(csqrt(M), h) in the
  instances (h <= r then fails at d = 1, M = 81).
- `M-9-pow-d`: use M = 9^d instead of 9^(d+1) for the instances with d >= 2
  and M = 9 for the first instance.
- `eps-3-pow-d`: use eps_d = 2/3^d instead of 2/3^(d+1) in item 7.

Write also `test_independent.py` (unittest) with a few tests: the summary
hash is stable across two runs, each control exits 1, the known values
h(81) = 14, csqrt(81) = 9, csqrt(82) = 10, h(729) = 21.
