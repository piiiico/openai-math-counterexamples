#!/usr/bin/env python3
"""Independent second checker for the family 132 parameter substitution.

This script follows SPEC.md in this directory. It was written without
reading the primary checker. It uses the Python standard library only and
exact arithmetic only (int and fractions.Fraction). It uses no floating
point, no math.log, no math.sqrt, no math.isqrt and no int.bit_length.
The ceiling of log2 and the ceiling of the square root come from integer
loops (doubling, and doubling followed by bisection). Verification logic
does not use assert, so the script behaves the same under python -O.

Usage:
    python3 independent_check.py
    python3 independent_check.py --negative-control NAME

On stdout it prints the summary line, the sha256(summary) line and a
RESULT line. It exits 0 when every check holds and 1 otherwise.
"""

import argparse
import hashlib
import json
import sys
from fractions import Fraction

SCAN_LIMIT = 65536
SCAN_FLOOR = 81
COMPARISON_DEPTHS = tuple(range(1, 31))
INSTANCE_DEPTHS = tuple(range(1, 11))
CONTROLS = ("t-16", "r-manuscript", "M-9-pow-d", "eps-3-pow-d")
MANUSCRIPT_T = 16


# ---------------------------------------------------------------------------
# Exact integer helpers
# ---------------------------------------------------------------------------

def pow_int(base, exponent):
    """Return base**exponent for an integer exponent >= 0 by binary powering."""
    if exponent < 0:
        raise ValueError("negative exponent")
    result = 1
    square = base
    e = exponent
    while e > 0:
        if e % 2 == 1:
            result *= square
        square *= square
        e //= 2
    return result


def ceil_log2(k):
    """Least integer h >= 0 with 2**h >= k (doubling loop)."""
    h = 0
    power = 1
    while power < k:
        power *= 2
        h += 1
    return h


def ceil_sqrt(m):
    """Least integer c >= 0 with c*c >= m (doubling, then bisection)."""
    if m <= 0:
        return 0
    if m == 1:
        return 1
    # Invariant after the doubling stage: lo*lo < m <= hi*hi.
    lo = 1
    hi = 2
    while hi * hi < m:
        lo = hi
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid * mid >= m:
            hi = mid
        else:
            lo = mid
    return hi


def h_of(m):
    """h(M) = ceil(log2(2 M^2 + 1))."""
    return ceil_log2(2 * m * m + 1)


def fmt_fraction(x):
    """Format a Fraction as reduced "p/q", always with the "/q" part."""
    x = Fraction(x)
    return "%d/%d" % (x.numerator, x.denominator)


# ---------------------------------------------------------------------------
# Items 2, 3, 4: the scan over M in [1, SCAN_LIMIT]
# ---------------------------------------------------------------------------

def scan(control):
    """Scan M = 1..SCAN_LIMIT with exact incremental h and csqrt.

    h and csqrt are updated incrementally as M grows. At every M each value
    is certified by its defining inequalities (2^h >= k > 2^(h-1) and
    c^2 >= M > (c-1)^2). At a sample of M values they are also compared with
    the standalone ceil_log2 and ceil_sqrt routines.
    """
    problems = []
    h = 0
    power = 1  # always 2**h, built by doubling
    c = 0
    t_sq_gt_4m_max = None
    exc_min = None
    exc_max = None
    exc_count = 0
    widened_failures = 0
    for m in range(1, SCAN_LIMIT + 1):
        k = 2 * m * m + 1
        while power < k:
            power *= 2
            h += 1
        while c * c < m:
            c += 1
        if not (power >= k and (h == 0 or power // 2 < k)):
            problems.append("scan: h certificate failed at M=%d" % m)
        if not (c * c >= m and (c == 0 or (c - 1) * (c - 1) < m)):
            problems.append("scan: csqrt certificate failed at M=%d" % m)
        if m <= 400 or m % 997 == 0 or m == SCAN_LIMIT:
            if ceil_log2(k) != h or ceil_sqrt(m) != c:
                problems.append("scan: standalone mismatch at M=%d" % m)
        t = MANUSCRIPT_T if control == "t-16" else h + 2
        if t * t > 4 * m:
            t_sq_gt_4m_max = m
        if m >= SCAN_FLOOR:
            if h > c:
                exc_count += 1
                if exc_min is None:
                    exc_min = m
                exc_max = m
            r = c if c >= h else h
            w = r if r >= t else t
            if w * w > 4 * m:
                widened_failures += 1
    if power != pow_int(2, h):
        problems.append("scan: doubling power is not 2^h")
    return {
        "t_sq_gt_4M_max": t_sq_gt_4m_max,
        "label_range_exceptions": [exc_min, exc_max, exc_count],
        "widened_r_failures": widened_failures,
    }, problems


# ---------------------------------------------------------------------------
# Items 5, 6: dyadic base cases and step polynomials
# ---------------------------------------------------------------------------

def poly_add(p, q):
    n = len(p) if len(p) >= len(q) else len(q)
    out = []
    for i in range(n):
        a = p[i] if i < len(p) else 0
        b = q[i] if i < len(q) else 0
        out.append(a + b)
    return out


def poly_scale(p, s):
    return [s * a for a in p]


def poly_mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def step_poly(inner_small, inner_large):
    """Coefficients of 2 (2m + a)^2 - (2m + b)^2, low degree first.

    inner_small = a and inner_large = b, the constant terms of the two
    linear factors.
    """
    small = [inner_small, 2]
    large = [inner_large, 2]
    twice_small_sq = poly_scale(poly_mul(small, small), 2)
    large_sq = poly_mul(large, large)
    return poly_trim(poly_add(twice_small_sq, poly_scale(large_sq, -1)))


def dyadic_items():
    m_t = 7
    dyadic_t = {
        "base_m": m_t,
        "base_lhs": (2 * m_t + 5) * (2 * m_t + 5),
        "base_rhs": pow_int(2, m_t + 2),
        "step_poly": step_poly(5, 7),
    }
    m_r = 9
    dyadic_r = {
        "base_m": m_r,
        "base_lhs": (2 * m_r + 2) * (2 * m_r + 2),
        "base_rhs": pow_int(2, m_r),
        "step_poly": step_poly(2, 4),
    }
    problems = []
    if not dyadic_t["base_lhs"] <= dyadic_t["base_rhs"]:
        problems.append("dyadic_t: base case fails")
    if not dyadic_r["base_lhs"] < dyadic_r["base_rhs"]:
        problems.append("dyadic_r: base case fails")
    for i, coeff in enumerate(dyadic_t["step_poly"]):
        if coeff < 0:
            problems.append("dyadic_t: step coefficient %d is negative" % i)
    for i, coeff in enumerate(dyadic_r["step_poly"]):
        if i == 0:
            if coeff < -4 * pow_int(2, 2):
                problems.append("dyadic_r: constant term below -16")
        elif coeff < 0:
            problems.append("dyadic_r: step coefficient %d is negative" % i)
    return dyadic_t, dyadic_r, problems


# ---------------------------------------------------------------------------
# Item 7: comparison sequences by 2x2 matrix powers, cross-checked
# ---------------------------------------------------------------------------

def mat_mul(a, b):
    return (
        (a[0][0] * b[0][0] + a[0][1] * b[1][0],
         a[0][0] * b[0][1] + a[0][1] * b[1][1]),
        (a[1][0] * b[0][0] + a[1][1] * b[1][0],
         a[1][0] * b[0][1] + a[1][1] * b[1][1]),
    )


def mat_pow(a, n):
    one = Fraction(1)
    zero = Fraction(0)
    result = ((one, zero), (zero, one))
    square = a
    e = n
    while e > 0:
        if e % 2 == 1:
            result = mat_mul(result, square)
        square = mat_mul(square, square)
        e //= 2
    return result


def comparison_eps(d, control):
    if control == "eps-3-pow-d":
        return Fraction(2, pow_int(3, d))
    return Fraction(2, pow_int(3, d + 1))


def comparison_row(d, control):
    eps = comparison_eps(d, control)
    three = Fraction(3)
    step = ((1 + eps, three), (eps, three))
    # (U_l, V_l)^T = step^l (U_0, V_0)^T with U_0 = 1, V_0 = 0, so U_l and
    # V_l are the first column of step^l.
    by_matrix = []
    for level in range(d + 1):
        power = mat_pow(step, level)
        by_matrix.append((power[0][0], power[1][0]))
    # Step-by-step iteration, used only as a cross-check.
    u = Fraction(1)
    v = Fraction(0)
    by_iteration = [(u, v)]
    for _ in range(d):
        u, v = (1 + eps) * u + 3 * v, eps * u + 3 * v
        by_iteration.append((u, v))
    problems = []
    if by_matrix != by_iteration:
        problems.append("comparison: matrix and iteration disagree at d=%d" % d)
    all_ok = True
    for level, (u_l, v_l) in enumerate(by_matrix):
        if not (u_l < 2 and v_l <= eps * (pow_int(3, level) - 1)):
            all_ok = False
    u_d, v_d = by_matrix[d]
    if not all_ok:
        problems.append("comparison: bounds fail at d=%d" % d)
    return [d, fmt_fraction(u_d), fmt_fraction(v_d), all_ok], problems


# ---------------------------------------------------------------------------
# Item 8: integer recurrence instances
# ---------------------------------------------------------------------------

def instance_pairs(control):
    if control == "M-9-pow-d":
        pairs = [(1, 9)]
        pairs.extend((d, pow_int(9, d)) for d in INSTANCE_DEPTHS if d >= 2)
    else:
        pairs = [(1, 81)]
        pairs.extend((d, pow_int(9, d + 1)) for d in INSTANCE_DEPTHS if d >= 2)
    return pairs


def instance(d, m, control):
    big_l = d + 2
    k = 2 * m * m + 1
    h = ceil_log2(k)
    t = MANUSCRIPT_T if control == "t-16" else h + 2
    r_manuscript = ceil_sqrt(m)
    if control == "r-manuscript":
        r = r_manuscript
    else:
        r = r_manuscript if r_manuscript >= h else h
    eps = Fraction(r if r >= t else t, m)

    m_sq = m * m
    s0, s1, j0, j1 = big_l, big_l * m, 0, 0
    levels = [(s0, s1)]
    for _ in range(d):
        s1_new = m_sq * s0 + r * s1
        j1_new = m_sq * j0 + r * s1
        s0_new = t * s0 + s1 + 3 * j1
        j0_new = t * s0 + 3 * j1
        s0, s1, j0, j1 = s0_new, s1_new, j0_new, j1_new
        levels.append((s0, s1))

    s_bound = m * s0 if m * s0 >= s1 else s1
    bs_bound = m_sq * pow_int(k, d)
    ratio_lower = Fraction(bs_bound, s_bound * s_bound)
    theorem_ratio = Fraction(pow_int(2, d), 4 * (d + 2) * (d + 2))
    n = big_l * m_sq * pow_int(k * r, d)

    failed = []
    for level, (s0_l, s1_l) in enumerate(levels):
        if not s0_l <= 2 * big_l * pow_int(m, level):
            failed.append("S0 at level %d" % level)
        if not s1_l <= 2 * big_l * pow_int(m, level + 1):
            failed.append("S1 at level %d" % level)
    if not eps <= Fraction(2, pow_int(3, d + 1)):
        failed.append("eps <= 2/3^(d+1)")
    if not t * t <= 4 * m:
        failed.append("t^2 <= 4M")
    if not r * r <= 4 * m:
        failed.append("r^2 <= 4M")
    if not t >= h + 2:
        failed.append("t >= h+2")
    if not h <= r:
        failed.append("h <= r")
    if not ratio_lower >= theorem_ratio:
        failed.append("ratio_lower >= theorem_ratio")

    record = {
        "d": d,
        "M": m,
        "L": big_l,
        "k": k,
        "h": h,
        "t": t,
        "r_manuscript": r_manuscript,
        "r": r,
        "manuscript_r_ok": h <= r_manuscript,
        "eps": fmt_fraction(eps),
        "S_d0": s0,
        "S_d1": s1,
        "s_bound": s_bound,
        "bs_bound": bs_bound,
        "ratio_lower": fmt_fraction(ratio_lower),
        "theorem_ratio": fmt_fraction(theorem_ratio),
        "n": n,
        "profile_ok": not failed,
    }
    problems = ["instance d=%d M=%d: %s" % (d, m, f) for f in failed]
    return record, problems


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

def build_summary(control=None):
    """Return (summary dict, list of failed-check descriptions)."""
    if control is not None and control not in CONTROLS:
        raise ValueError("unknown control %r" % (control,))
    problems = []

    scan_result, scan_problems = scan(control)
    problems.extend(scan_problems)
    if scan_result["widened_r_failures"] != 0:
        problems.append("widened_r_failures is %d"
                        % scan_result["widened_r_failures"])
    t_max = scan_result["t_sq_gt_4M_max"]
    if t_max is not None and not t_max < SCAN_FLOOR:
        problems.append("t_sq_gt_4M_max is %d, not below %d"
                        % (t_max, SCAN_FLOOR))

    dyadic_t, dyadic_r, dyadic_problems = dyadic_items()
    problems.extend(dyadic_problems)

    comparison = []
    for d in COMPARISON_DEPTHS:
        row, row_problems = comparison_row(d, control)
        comparison.append(row)
        problems.extend(row_problems)

    instances = []
    for d, m in instance_pairs(control):
        record, record_problems = instance(d, m, control)
        instances.append(record)
        problems.extend(record_problems)

    summary = {
        "t_rule": "16" if control == "t-16" else "h+2",
        "scan_limit": SCAN_LIMIT,
        "t_sq_gt_4M_max": t_max,
        "label_range_exceptions": scan_result["label_range_exceptions"],
        "widened_r_failures": scan_result["widened_r_failures"],
        "dyadic_t": dyadic_t,
        "dyadic_r": dyadic_r,
        "comparison": comparison,
        "instances": instances,
    }
    return summary, problems


def serialize(summary):
    return json.dumps(summary, sort_keys=True, separators=(",", ":"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = parser.parse_args(argv)

    summary, problems = build_summary(args.negative_control)
    text = serialize(summary)
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    sys.stdout.write("summary = %s\n" % text)
    sys.stdout.write("sha256(summary) = %s\n" % digest)
    if problems:
        for problem in problems:
            sys.stderr.write("FAILED: %s\n" % problem)
        sys.stdout.write("RESULT: fails\n")
        return 1
    sys.stdout.write("RESULT: holds\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
