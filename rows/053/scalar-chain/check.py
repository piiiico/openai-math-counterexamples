#!/usr/bin/env python3
"""Exact ledger check of the scalar chain behind prop:scalar (family 053).

Source: openai/math fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb,
preprints/A-high-arity-counterexample-to-Pixton-completeness-in-Chow-
September-24-2026/build/sections/
  06-coefficient.tex  sha256 b27f68fd32c623a49d1581e825f08ce333ff6192ed7128ac9e6e078cf96af38e
  05-quot.tex         sha256 f28582343689fdac296d2c8b80a6fd035a8f44286794973f5e1a955645c203c4
  01-introduction.tex sha256 c20517004f3a96ab331bb22428986f28851792319a601f842f66a8b9bee4d0e9
(the last is the row 053 pin in rows.tsv).

Claim checked (06-coefficient.tex:16-20, prop:scalar): the bare-triple
scalar a_{N,t0} is nonzero.  The script checks, exactly, every algebraic
step of 06-coefficient.tex:287-545 that turns the theta series into a
residue with a definite sign, and the parameter arithmetic of
05-quot.tex:21-22 and 05-quot.tex:736-737.  identities.json is the ledger;
the items outside its "checked" list (the moving ratio, localization, the
virtual class, moment additivity, the curve restriction and the classical
symmetric-power inputs) are proof steps this script does not compute.

Standard library only: Python integers, fractions.Fraction and truncated
power series.  No floating point.  No assert in verification logic.

Usage: python3 check.py [--negative-control NAME]
"""

import argparse
import hashlib
import sys
from fractions import Fraction
from math import comb, factorial

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
PINNED_SUMMARY_SHA256 = (
    "47ca3043380e0142f1b91d723a51ed6dc734fd8163db75b8403ef7b9f3378db4")

CONTROLS = (
    "d-two",
    "E-sign",
    "drop-1p2q",
    "N-plus-one",
    "lagrange-no-jacobian",
    "genus-exponent",
)

SERIES_CHI = tuple(range(1, 31)) + (36, 49)
SIGN_CHI = tuple(range(1, 201))

ITEM_IDS = (
    "P01", "P02", "P03",
    "H01", "H02", "H03", "H04", "H05", "H06", "H07", "H08", "H09", "H10",
    "H11", "H12", "H13", "H14", "H15", "H16", "H17", "H18", "H19", "H20",
)

# The verdict each item must receive for RESULT: holds.  H01 is read as
# the paragraph states it (06-coefficient.tex:313-314, "After the Euler
# restrictions ... including their signs"); see its reading note.
EXPECTED = {item: "holds" for item in ITEM_IDS}

CONTROL = None


# ---------------------------------------------------------------------------
# Exact helpers
# ---------------------------------------------------------------------------

def gbinom(upper, k):
    """Generalized binomial coefficient C(upper, k), upper int or Fraction."""
    if k < 0:
        return 0
    if isinstance(upper, int):
        if upper >= 0:
            return comb(upper, k) if k <= upper else 0
        return (-1) ** k * comb(k - upper - 1, k)
    value = Fraction(1)
    for i in range(k):
        value = value * (upper - i) / (i + 1)
    return value


def binom_row(upper, count):
    """[C(upper, j) for j = 0..count] for an integer upper, by recurrence."""
    row = [1]
    current = 1
    for j in range(count):
        current = current * (upper - j) // (j + 1)
        row.append(current)
    return row


def exact_div(value, k):
    quotient, remainder = divmod(value, k)
    if remainder:
        return Fraction(value, k)
    return quotient


def ser_mul(a, b, n):
    """Product of two series truncated after the q^n term."""
    out = [0] * (n + 1)
    for i, ai in enumerate(a[:n + 1]):
        if ai:
            for j in range(n + 1 - i):
                bj = b[j] if j < len(b) else 0
                if bj:
                    out[i + j] += ai * bj
    return out


def ser_pow(h, alpha, n):
    """h^alpha for h[0] == 1 and rational alpha (J. C. P. Miller recurrence)."""
    if h[0] != 1:
        raise ValueError("ser_pow needs constant term 1")
    g = [1] + [0] * n
    support = [j for j in range(1, min(n, len(h) - 1) + 1) if h[j]]
    for k in range(1, n + 1):
        total = 0
        for j in support:
            if j > k:
                break
            total += ((alpha + 1) * j - k) * h[j] * g[k - j]
        if isinstance(total, int):
            g[k] = exact_div(total, k)
        else:
            g[k] = total / k
    return g


def ser_inv(h, n):
    return ser_pow(h, -1, n)


def binomial_series(c, alpha, n):
    """(1 + c q)^alpha up to q^n."""
    return [gbinom(alpha, k) * c ** k for k in range(n + 1)]


_W0_CACHE = [0, 1]


def w0_series(n):
    """w0 with w0(1+w0) = q, w0(0) = 0, by w = q - w^2 (no closed form)."""
    w = _W0_CACHE
    while len(w) <= n:
        m = len(w)
        total = 0
        for i in range(1, m):
            total += w[i] * w[m - i]
        w.append(-total)
    return w[:n + 1]


# Bivariate series as dicts {(i, j): coefficient}, truncated by a box.

def bi_mul(a, b, mx, my):
    out = {}
    for (i, j), u in a.items():
        for (k, l), v in b.items():
            if i + k <= mx and j + l <= my:
                key = (i + k, j + l)
                out[key] = out.get(key, 0) + u * v
    return {key: val for key, val in out.items() if val}


def bi_from_x(series):
    return {(i, 0): c for i, c in enumerate(series) if c}


def bi_from_y(series):
    return {(0, j): c for j, c in enumerate(series) if c}


def bi_pow(a, e, mx, my):
    out = {(0, 0): 1}
    for _ in range(e):
        out = bi_mul(out, a, mx, my)
    return out


# Polynomials in (x, theta) truncated by total degree: dict {(i, j): c}.

def tot_mul(a, b, deg):
    out = {}
    for (i, j), u in a.items():
        for (k, l), v in b.items():
            if i + j + k + l <= deg:
                key = (i + k, j + l)
                out[key] = out.get(key, 0) + u * v
    return {key: val for key, val in out.items() if val}


def tot_exp(a, deg):
    """exp(a) for a without constant term, truncated by total degree."""
    if a.get((0, 0), 0):
        raise ValueError("tot_exp needs zero constant term")
    out = {(0, 0): Fraction(1)}
    term = {(0, 0): Fraction(1)}
    for m in range(1, deg + 1):
        term = tot_mul(term, a, deg)
        term = {key: val / m for key, val in term.items()}
        for key, val in term.items():
            out[key] = out.get(key, 0) + val
    return {key: val for key, val in out.items() if val}


def poly_equal(a, b):
    keys = set(a) | set(b)
    return all(a.get(key, 0) == b.get(key, 0) for key in keys)


# ---------------------------------------------------------------------------
# Parameters (05-quot.tex:21-22, 05-quot.tex:93, 05-quot.tex:736-737, 06:9-11)
# ---------------------------------------------------------------------------

def params(chi):
    d = 2 if CONTROL == "d-two" else 3
    s_k = 8 * chi
    t0 = chi + Fraction(d * (d - 1), 2) * s_k - 1
    nu = t0 - 1
    n_big = nu + d * s_k
    if CONTROL == "N-plus-one":
        n_big = t0 + d * s_k
    e_exp = Fraction(d * (d + 1), 4) * s_k - Fraction(3, 2) * t0
    if CONTROL == "E-sign":
        e_exp = -e_exp
    return {
        "d": d, "s_K": s_k, "t": int(t0), "nu": int(nu), "N": int(n_big),
        "E": e_exp, "ds_K": d * s_k,
        "unmarked2": Fraction(d * (d + 1), 2) * s_k,
    }


# ---------------------------------------------------------------------------
# Items
# ---------------------------------------------------------------------------

def item_p01(ctx):
    """t0 = chi + d(d-1)s_K/2 - 1 = 25 chi - 1 (05-quot.tex:21-22)."""
    for chi in range(0, 12):
        if params(chi)["t"] != 25 * chi - 1:
            return "fails"
    return "holds"


def item_p02(ctx):
    """N = nu + d s_K = t - 1 + d s_K and N - t = d s_K - 1."""
    for chi in range(0, 12):
        p = params(chi)
        if p["N"] != p["t"] - 1 + p["ds_K"] or p["N"] - p["t"] != p["ds_K"] - 1:
            return "fails"
    return "holds"


def item_p03(ctx):
    """chi + D(D-K)/2 - 1 = chi + d(d-1)s_K/2 - 1 for D = dK (05-quot:737)."""
    # Divisors as multiples of K with (aK).(bK) = ab s_K; Riemann-Roch
    # chi(O(D)) = chi + D.(D-K)/2.  Affine in chi and s_K, quadratic in d:
    # the 6 x 4 x 4 grid determines the identity.
    def pairing(a, b, s_k):
        return a * b * s_k

    for d in range(0, 6):
        for s_k in range(0, 4):
            for chi in range(0, 4):
                rr = chi + Fraction(pairing(d, d - 1, s_k), 2) - 1
                printed = chi + Fraction(d * (d - 1), 2) * s_k - 1
                if rr != printed:
                    return "fails"
    for chi in range(0, 12):
        p = params(chi)
        rr = chi + Fraction(pairing(p["d"], p["d"] - 1, p["s_K"]), 2) - 1
        if rr != p["t"]:
            return "fails"
    return "holds"


# Ring Q[alpha, 1/alpha] (+) span(K, A0, D) with all products of two line
# classes zero; alpha = 1 + delta_i.  Elements: (laurent, {line: laurent}),
# laurent = {exponent: Fraction}.

LINES = ("K", "A0", "D")


def lp_add(a, b, sign=1):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0) + sign * c
    return {e: c for e, c in out.items() if c}


def lp_mul(a, b):
    out = {}
    for e, c in a.items():
        for f, g in b.items():
            out[e + f] = out.get(e + f, 0) + c * g
    return {e: c for e, c in out.items() if c}


def rg_mul(u, v):
    scalar = lp_mul(u[0], v[0])
    lines = {}
    for name in LINES:
        part = lp_add(lp_mul(u[0], v[1].get(name, {})),
                      lp_mul(v[0], u[1].get(name, {})))
        if part:
            lines[name] = part
    return (scalar, lines)


def rg_inv(u):
    scalar = u[0]
    if len(scalar) != 1:
        raise ValueError("rg_inv needs a monomial scalar part")
    (e, c), = scalar.items()
    inv0 = {-e: Fraction(1) / c}
    inv0_sq = lp_mul(inv0, inv0)
    lines = {}
    for name, part in u[1].items():
        lines[name] = {k: -v for k, v in lp_mul(inv0_sq, part).items()}
    return (inv0, lines)


def rg_linear(scalar_sign, coefficients):
    """scalar_sign * alpha + sum coefficients[name] * name."""
    lines = {name: {0: Fraction(c)} for name, c in coefficients.items() if c}
    return ({1: Fraction(scalar_sign)}, lines)


def rg_equal(u, v):
    if u[0] != v[0]:
        return False
    for name in LINES:
        if u[1].get(name, {}) != v[1].get(name, {}):
            return False
    return True


def rg_neg(u):
    return ({e: -c for e, c in u[0].items()},
            {n: {e: -c for e, c in p.items()} for n, p in u[1].items()})


def low_ratio_factor():
    """Position-i factor of the x = 0 low ratio of eq:moving-ratio.

    Line classes as coefficient vectors over (K, A0, D); B = -A0 - D.
    Tautological roots M_i - delta_i; e_a(E) = prod(root + a); a dual
    negates roots.  So
      e_1((M^[r])^v)   -> 1 + delta - M = alpha - M,
      e_{-1}(M^[r])    -> M - delta - 1 = -(alpha - M).
    """
    k_cls = {"K": 1}
    a0 = {"A0": 1}
    b_cls = {"A0": -1, "D": -1}

    def add(*vectors, signs=None):
        out = {}
        for idx, vec in enumerate(vectors):
            s = 1 if signs is None else signs[idx]
            for name, c in vec.items():
                out[name] = out.get(name, 0) + s * c
        return out

    def alpha_minus(m):
        return rg_linear(1, {n: -c for n, c in m.items()})

    numerator = alpha_minus(add(k_cls, a0))                 # e_1(((K+A0)^[r])^v)
    den1 = alpha_minus(add(k_cls, b_cls, signs=[1, -1]))    # e_1(((K-B)^[r])^v)
    minus_b = {n: -c for n, c in b_cls.items()}
    den2 = rg_neg(alpha_minus(minus_b))                     # e_{-1}((-B)^[r])
    return rg_mul(numerator, rg_inv(rg_mul(den1, den2)))


def printed_one_body():
    """1/(1 + delta - (A0 + 2D)), as printed at 06-coefficient.tex:330."""
    return rg_inv(rg_linear(1, {"A0": -1, "D": -2}))


def item_h01(ctx):
    """06:330 under the paragraph's stated reading (06:313-314): after the
    Euler restrictions, each low position carries one factor -1 of the
    restriction sign (-1)^r of 06:296.  Reading note: the raw factor of the
    low ratio of eq:moving-ratio alone is -1/(1+delta_i-(A0+2D)_i)."""
    raw = low_ratio_factor()
    printed = printed_one_body()
    if not rg_equal(rg_neg(raw), printed):
        return "fails"
    if not rg_equal(raw, rg_neg(printed)):
        return "fails"
    ctx["comments"].append(
        "# H01 reading note: with the restriction sign of 06:296 the factor is as printed;"
        " the raw low-ratio factor is -1/(1+delta_i-(A0+2D)_i)")
    return "holds"


def item_h02(ctx):
    """Restriction sign (-1) per position times the factor = c_{-1}^{-1} term."""
    factor = rg_neg(low_ratio_factor())
    # c_{-1}((A0+2D)^[r]) has position-i factor 1 - ((A0+2D)_i - delta_i).
    c_minus = rg_linear(1, {"A0": -1, "D": -2})
    if not rg_equal(factor, rg_inv(c_minus)):
        return "fails"
    # s side: e_1(B^[s]) = prod(1 + root) = c_{+1}(B^[s]) by definition;
    # check the two root expansions agree on generic roots.
    for roots in ((Fraction(1, 3), Fraction(-2, 7)), (Fraction(5), Fraction(0), Fraction(-1, 2))):
        e1 = Fraction(1)
        for root in roots:
            e1 *= 1 + root
        elementary = [Fraction(1)]
        for root in roots:
            elementary = [a + b for a, b in zip(elementary + [0], [0] + [root * c for c in elementary])]
        if e1 != sum(elementary):
            return "fails"
    return "holds"


def item_h03(ctx):
    """Weight-one Euler class of e^{x}(1-e^{-x})(1-e^{-y})."""
    # K-class as {root (cx, cy): multiplicity}; e^a * e^b = e^{a+b}.
    def kmul(a, b):
        out = {}
        for r1, m1 in a.items():
            for r2, m2 in b.items():
                key = (r1[0] + r2[0], r1[1] + r2[1])
                out[key] = out.get(key, 0) + m1 * m2
        return {k: v for k, v in out.items() if v}

    cls = kmul(kmul({(1, 0): 1}, {(0, 0): 1, (-1, 0): -1}), {(0, 0): 1, (0, -1): -1})
    euler = {root: mult for root, mult in cls.items() if root != (0, 0)}
    # Printed: (1+x)(1-y)/(1+x-y): roots x, -y with +1 and x-y with -1.
    printed = {(1, 0): 1, (0, -1): 1, (1, -1): -1}
    rank = sum(cls.values())
    if euler != printed or rank != 0:
        return "fails"
    return "holds"


def item_h04(ctx):
    """ch = d1+1-h+(n+theta)e^{-x}, n = r-d1-1+h, gives c = (1-x)^n e^{theta/(1-x)}."""
    deg = 7
    for n in range(-4, 9):
        log_c = {}
        for k in range(1, deg + 1):
            coefficient = Fraction((-1) ** (k - 1) * factorial(k - 1))
            # ch_k = n (-x)^k / k! + theta (-x)^(k-1) / (k-1)!
            log_c[(k, 0)] = log_c.get((k, 0), 0) + coefficient * n * Fraction((-1) ** k, factorial(k))
            log_c[(k - 1, 1)] = log_c.get((k - 1, 1), 0) + coefficient * Fraction((-1) ** (k - 1), factorial(k - 1))
        log_c = {key: val for key, val in log_c.items() if val}
        from_ch = tot_exp(log_c, deg)
        power = {(i, 0): gbinom(n, i) * (-1) ** i for i in range(deg + 1)}
        geometric = {(i, 0): Fraction(1) for i in range(deg + 1)}   # 1/(1-x)
        arg = tot_mul({(0, 1): Fraction(1)}, geometric, deg)       # theta/(1-x)
        printed = tot_mul(power, tot_exp(arg, deg), deg)
        if not poly_equal(from_ch, printed):
            return "fails"
    for d1 in range(-3, 4):
        for h in range(0, 4):
            for r in range(0, 6):
                if d1 + 1 - h + (r - d1 - 1 + h) != r:
                    return "fails"
    return "holds"


def curve_integral(kind, k, r, d1, h):
    """Integrate x^k c_{-1}(line^[r])^{-1} (kind 'low') or y^k (-1)^r
    c_{+1}(line^[r])^{-1} (kind 'high') over the r-th symmetric power of a
    genus-h curve, line of degree d1, using int x^{r-j} theta^j/j! = C(h,j).

    c_{-1} = (1+x)^n exp(-theta/(1+x)) and c_{+1} = (1-y)^n exp(theta/(1-y)),
    n = r-d1-1+h (eq:symmetric-chern with a = -1, +1).  The theta^j part of
    the inverse is (+-1)^j/j! (1 -+ x)^(-n-j).
    """
    n = r - d1 - 1 + h
    total = 0
    sign_x = 1 if kind == "low" else -1
    for j in range(0, min(h, r) + 1):
        needed = r - j - k
        if needed < 0:
            continue
        # [x^needed] (1 + sign_x * x)^(-n-j)
        coeff = gbinom(-n - j, needed) * sign_x ** needed
        theta_sign = 1 if kind == "low" else (-1) ** j
        total += theta_sign * comb(h, j) * coeff
    if kind == "high":
        total *= (-1) ** r
    return total


def printed_curve_integration(k, r, d1, h, kind):
    two_h = h if CONTROL == "genus-exponent" else 2 * h
    exponent = d1 + 1 - two_h - r
    if k > r:
        return 0
    base = binomial_series(1, exponent, r - k)
    second = binomial_series(2, h, r - k)
    value = sum(base[i] * second[r - k - i] for i in range(r - k + 1))
    if kind == "high":
        value *= (-1) ** k     # g(-y) with g = y^k
    return value


def item_h05(ctx):
    for h in range(0, 6):
        for d1 in range(-5, 9):
            for r in range(0, 9):
                for k in range(0, r + 2):
                    if curve_integral("low", k, r, d1, h) != printed_curve_integration(k, r, d1, h, "low"):
                        return "fails"
    return "holds"


def item_h06(ctx):
    for h in range(0, 6):
        for d2 in range(-5, 9):
            for s in range(0, 9):
                for k in range(0, s + 2):
                    lhs = curve_integral("high", k, s, d2, h)
                    if lhs != printed_curve_integration(k, s, d2, h, "high"):
                        return "fails"
    # y -> -y turns (1+x)(1-y)/(1+x-y) into (1+x)(1+y)/(1+x+y) and
    # ZL x + ZH y into ZL x - ZH y: substitution on root vectors.
    roots = {(1, 0): 1, (0, -1): 1, (1, -1): -1}
    flipped = {(a, -b): m for (a, b), m in roots.items()}
    if flipped != {(1, 0): 1, (0, 1): 1, (1, 1): -1}:
        return "fails"
    # Incidence exponential exp(p u (r+s) + p tau (ZL x + ZH y)): the
    # substitution y -> -y acts on the linear form in (x, y) and leaves
    # the constant part p u (r+s) alone (06:405-406).
    incidence = {"x": ("ZL", 1), "y": ("ZH", 1)}
    substituted = {var: (name, coeff * (-1 if var == "y" else 1))
                   for var, (name, coeff) in incidence.items()}
    if substituted != {"x": ("ZL", 1), "y": ("ZH", -1)}:
        return "fails"
    ctx["incidence_y_sign"] = substituted["y"][1]
    return "holds"


def item_h07(ctx):
    """sum_r Q^r [x^r] F(x)(1+x)^(-r) = F(w)(1+w)/(1+2w), F = x^k basis."""
    order = 40
    w = w0_series(order)
    one_plus_w = [1] + w[1:]
    one_plus_2w = [1] + [2 * c for c in w[1:]]
    jac = ser_mul(one_plus_w, ser_inv(one_plus_2w, order), order)
    if CONTROL == "lagrange-no-jacobian":
        jac = [1] + [0] * order
    w_power = [1] + [0] * order
    for k in range(0, order + 1):
        rhs = ser_mul(w_power, jac, order)
        lhs = [gbinom(-r, r - k) if r >= k else 0 for r in range(order + 1)]
        if lhs != rhs:
            return "fails"
        w_power = ser_mul(w_power, w, order)
    # The small root of x(1+x) = Q is w: w(1+w) - Q = 0 as a series.
    check = ser_mul(w, one_plus_w, order)
    if check != [0, 1] + [0] * (order - 1):
        return "fails"
    return "holds"


def item_h08(ctx):
    """eq:theta-curves on the monomial basis of exp(alpha x - beta y)."""
    order = 7
    combos = [
        (0, 0, 0, 0, 0), (1, -2, 1, 0, 1), (3, 1, 2, 1, 2), (-2, 4, 0, 2, 1),
        (5, -1, 3, 2, 0), (2, 2, 1, 1, 3), (-3, -3, 2, 0, 2), (4, 0, 0, 3, 1),
    ]
    w = w0_series(order)
    one_plus_w = [1] + w[1:]
    one_plus_2w = [1] + [2 * c for c in w[1:]]
    inv_rows = {r: binomial_series(1, -r, order) for r in range(order + 1)}
    w_powers = [[1] + [0] * order]
    for _ in range(order):
        w_powers.append(ser_mul(w_powers[-1], w, order))
    for d1, d2, h1, h2, cross in combos:
        gx = ser_mul(binomial_series(1, d1 + 1 - 2 * h1, order), binomial_series(2, h1, order), order)
        gy = ser_mul(binomial_series(1, d2 + 1 - 2 * h2, order), binomial_series(2, h2, order), order)
        g0 = bi_mul(bi_from_x(gx), bi_from_y(gy), order, order)
        inv_xy = {(i, j): (-1) ** (i + j) * comb(i + j, i)
                  for i in range(order + 1) for j in range(order + 1)}
        one_x = bi_from_x([1, 1])
        one_y = bi_from_y([1, 1])
        cross_factor = bi_mul(bi_mul(one_x, one_y, order, order), inv_xy, order, order)
        g0 = bi_mul(g0, bi_pow(cross_factor, 2 * cross, order, order), order, order)
        h_rs = {}
        for r in range(order + 1):
            for s in range(order + 1 - r):
                h_rs[(r, s)] = bi_mul(bi_mul(g0, bi_from_x(inv_rows[r]), order, order),
                                      bi_from_y(inv_rows[s]), order, order)
        e1 = d1 + d2 + 4 - 2 * h1 - 2 * h2 + 4 * cross
        e2 = h1 + h2 - 2 - 2 * cross
        base = ser_mul(ser_pow(one_plus_w, e1, order), ser_pow(one_plus_2w, e2, order), order)
        y_sign = ctx.get("incidence_y_sign", -1)
        for a in range(order + 1):
            for b in range(order + 1 - a):
                # [alpha^a beta^b] exp(alpha x + y_sign beta y) = x^a (y_sign y)^b/(a! b!).
                weight_lhs = Fraction(y_sign ** b, factorial(a) * factorial(b))
                lhs = [0] * (order + 1)
                for (r, s), poly in h_rs.items():
                    if r >= a and s >= b:
                        lhs[r + s] += weight_lhs * poly.get((r - a, s - b), 0)
                # [alpha^a beta^b] exp((alpha - beta) w) = C(a+b, a)(-1)^b w^(a+b)/(a+b)!.
                weight_rhs = Fraction(comb(a + b, a) * (-1) ** b, factorial(a + b))
                rhs = [weight_rhs * c for c in ser_mul(w_powers[a + b], base, order)]
                if lhs != rhs:
                    return "fails"
    return "holds"


def item_h09(ctx):
    """[u^2 tau] int_X (u + tau Z)^3 H = 3 ZH: degree-one part of z^3."""
    # Expand z^3 in Q[u, tau, Z] (keys: exponents of u, tau, Z).  Z has
    # cohomological degree one and u, tau degree zero; int_X (.) H keeps
    # the Z-degree-one part, with int_X Z H = ZH.
    z = {(1, 0, 0): 1, (0, 1, 1): 1}
    cube = {(0, 0, 0): 1}
    for _ in range(3):
        nxt = {}
        for (a, b, c), u in cube.items():
            for (d, e, f), v in z.items():
                key = (a + d, b + e, c + f)
                nxt[key] = nxt.get(key, 0) + u * v
        cube = nxt
    degree_one = {key: val for key, val in cube.items() if key[2] == 1}
    if degree_one != {(2, 1, 1): 3}:
        return "fails"
    return "holds"


def item_h10(ctx):
    """[p^3 u^2 tau ZH] of p tau (ZL - ZH) w(q e^{pu}) = -D^2 w0 / 2; c_H = -D^2 w0."""
    order = 12
    w = w0_series(order)
    # Compose w(Q) with Q = q e^s as bivariate series (q-degree <= order,
    # s-degree <= 3), then read off [s^2].
    big_q = {(1, k): Fraction(1, factorial(k)) for k in range(4)}
    composed = {}
    power = {(0, 0): Fraction(1)}
    for n in range(1, order + 1):
        power = bi_mul(power, big_q, order, 3)
        for key, val in power.items():
            composed[key] = composed.get(key, 0) + w[n] * val
    from_composition = [composed.get((n, 2), 0) for n in range(order + 1)]
    # D^2 w0 by applying q d/dq twice to the coefficient list.
    d_once = [n * w[n] for n in range(order + 1)]
    d2w = [n * d_once[n] for n in range(order + 1)]
    target = [-Fraction(c, 2) for c in d2w]
    # p tau (-ZH) times s^2/2 coefficient (s = pu) gives p^3 u^2 tau ZH.
    coefficient = [-c for c in from_composition]
    if coefficient != target:
        return "fails"
    # c_H M3(H) p^3/3! with [u^2 tau] M3(H) = 3 ZH: c_H * 3/6 = -D^2w0/2.
    c_h = [Fraction(c) / (Fraction(3) / factorial(3)) for c in target]
    if c_h != [-c for c in d2w]:
        return "fails"
    return "holds"


def item_h11(ctx):
    """D^2 w0 = q(1+2q)/(1+4q)^(3/2), and [x]c = -c_H."""
    order = 300
    w = w0_series(order)
    d2w = [n ** 2 * w[n] for n in range(order + 1)]
    closed = ser_mul([0, 1, 2], binomial_series(4, Fraction(-3, 2), order), order)
    if d2w != closed:
        return "fails"
    # [x] c(q,x,x) = [x_e] c(q,x_e,0) + [x_m] c(q,0,x_m) = -c_H + 0.
    c_h = [-c for c in d2w]
    if [-c for c in c_h] != closed:
        return "fails"
    return "holds"


def unmarked_exponents(d, s_k):
    """Exponents of eq:theta-curves at p = 0, L = K, H = K - D (06:387-390)."""
    # Divisors as multiples of K; (aK)(bK) = ab s_K.
    a0, dd, kk = 1, d, 1
    b = -a0 - dd
    line_l, line_h = kk, kk - dd

    def inter(x, y):
        return x * y * s_k

    d1 = inter(a0 + 2 * dd, line_l)
    d2 = inter(b, line_h)
    h1 = Fraction(inter(line_l, line_l + kk), 2) + 1
    h2 = Fraction(inter(line_h, line_h + kk), 2) + 1
    cross = inter(line_l, line_h)
    e1 = d1 + d2 + 4 - 2 * h1 - 2 * h2 + 4 * cross
    e2 = h1 + h2 - 2 - 2 * cross
    return e1, e2


def item_h12(ctx):
    # Degree <= 2 in d and <= 1 in s_K: a 7 x 5 grid determines the identity.
    for d in range(-1, 6):
        for s_k in range(0, 5):
            e1, e2 = unmarked_exponents(d, s_k)
            if e1 != d * s_k or e2 != Fraction(d * (d + 1) * s_k, 2):
                return "fails"
    return "holds"


def pre_change_coefficient(chi, p):
    """6^t t! a(chi) = [q^(N-t)] (D^2 w0/q)^t (1+w0)^(ds_K) (1+2w0)^(d(d+1)s_K/2)."""
    index = p["N"] - p["t"]
    n = max(index, 0)
    w = w0_series(n + 1)
    h = [(k + 1) ** 2 * w[k + 1] for k in range(n + 1)]
    part_a = ser_pow(h, p["t"], n)
    part_b = ser_pow([1] + w[1:n + 1], p["ds_K"], n)
    unmarked2 = p["unmarked2"]
    if unmarked2.denominator != 1:
        raise ValueError("non-integral exponent")
    part_c = ser_pow([1] + [2 * c for c in w[1:n + 1]], int(unmarked2), n)
    bc = ser_mul(part_b, part_c, n)
    return sum(part_a[i] * bc[index - i] for i in range(index + 1)), part_b


def final_series_coefficient(chi, p, part_b):
    """[q^(ds_K-1)] (1+w0)^(ds_K) (1+2q)^t (1+4q)^E."""
    index = p["ds_K"] - 1
    t_eff = 0 if CONTROL == "drop-1p2q" else p["t"]
    e_exp = p["E"]
    # f = (1+2q)^t (1+4q)^E: (1+6q+8q^2) f' = ((2t+4E) + (8t+8E) q) f.
    f = [Fraction(1)]
    prev = Fraction(0)
    for k in range(index):
        nxt = ((2 * t_eff + 4 * e_exp - 6 * k) * f[k] + (8 * t_eff + 8 * e_exp - 8 * k + 8) * prev) / (k + 1)
        prev = f[k]
        f.append(nxt)
    if len(part_b) < index + 1:
        part_b = ser_pow([1] + w0_series(index)[1:], p["ds_K"], index)
    return sum(part_b[i] * f[index - i] for i in range(index + 1))


def residue_at_one(t, two_e_plus_one, m):
    """Res_{v=1} (1+v^2)^t v^(2E+1) (v-1)^(-m) dv = [eps^(m-1)] (2+2eps+eps^2)^t (1+eps)^(2E+1)."""
    index = m - 1
    if index < 0:
        return 0
    g = [2 ** t]
    for k in range(1, index + 1):
        total = 2 * (t + 1 - k) * g[k - 1]
        if k >= 2:
            total += (2 * (t + 1) - k) * g[k - 2]
        g.append(exact_div(total, 2 * k))
    row = binom_row(two_e_plus_one, index)
    return sum(g[k] * row[index - k] for k in range(index + 1))


def residue_at_zero(t, exponent, m, sign):
    """[v^exponent] (1+v^2)^t (sign) (1-v)^(-m)."""
    if exponent < 0:
        return 0
    tail = [1]
    for j in range(1, exponent + 1):
        tail.append(tail[-1] * (m - 1 + j) // j)
    binoms = binom_row(t, min(t, exponent // 2)) if t >= 0 else None
    total = 0
    for k in range(0, exponent // 2 + 1):
        ck = binoms[k] if k < len(binoms) else 0
        if ck:
            total += ck * tail[exponent - 2 * k]
    return sign * total


def residue_at_zero_direct(t, two_e_plus_one, m):
    """Res_{v=0} (1+v^2)^t v^(2E+1) (v-1)^(-m) dv from the Laurent expansion:
    (1+v^2)^t by the power recurrence, (v-1)^(-m) = (-1+v)^(-m) by the
    generalized binomial theorem, coefficient of v^(-2E-2)."""
    index = -two_e_plus_one - 1
    if index < 0:
        return 0
    square = ser_pow([1, 0, 1], t, index)
    sign = (-1) ** m          # (-1)^(-m) for the integer m
    negative_row = binom_row(-m, index)     # C(-m, j) by the ratio recurrence
    total = 0
    for j in range(index + 1):
        if square[index - j]:
            total += square[index - j] * negative_row[j] * sign * (-1) ** j
    return total


def residue_at_infinity(t, two_e_plus_one, m):
    """Res_{v=inf} = -Res_{u=0} R(1/u) u^(-2) du for R = (1+v^2)^t v^(2E+1) (v-1)^(-m).

    R(1/u) u^(-2) = u^(m-2t-(2E+1)-2) (1+u^2)^t (1-u)^(-m), so the residue is
    -[u^(2t+(2E+1)+1-m)] (1+u^2)^t (1-u)^(-m)."""
    index = 2 * t + two_e_plus_one + 1 - m
    return -residue_at_zero(t, index, m, 1)


def item_h13(ctx):
    # [p^(3t)] exp(c p^3/3!) = c^t/(6^t t!) and [x^t] c^t G = c1^t G(0),
    # on exact toy data (c, G rational; the general case is PROOF.md 6).
    c_val = Fraction(7, 5)
    top = 8
    # g = exp(f), f = c p^3/3!: g' = f' g, so n g_n = sum_k k f_k g_(n-k).
    f_ser = [Fraction(0)] * (3 * top + 1)
    f_ser[3] = c_val / factorial(3)
    exp_series = [Fraction(1)] + [Fraction(0)] * (3 * top)
    for n in range(1, 3 * top + 1):
        exp_series[n] = sum(k * f_ser[k] * exp_series[n - k] for k in range(1, n + 1)) / n
    for t in range(top + 1):
        if exp_series[3 * t] != c_val ** t / (6 ** t * factorial(t)):
            return "fails"
    c_ser = [0, 2, 3, 5, -1]
    g_ser = [7, 11, 13, -4, 2]
    for t in range(1, 5):
        power = [1]
        for _ in range(t):
            power = ser_mul(power, c_ser, t + 4)
        if ser_mul(power, g_ser, t)[t] != 2 ** t * 7:
            return "fails"
    # Main identity, exact for chi in SERIES_CHI.
    values = {}
    for chi in SERIES_CHI:
        p = params(chi)
        lhs, part_b = pre_change_coefficient(chi, p)
        rhs = final_series_coefficient(chi, p, part_b)
        if lhs != rhs:
            return "fails"
        values[chi] = Fraction(lhs) / (6 ** p["t"] * factorial(p["t"]))
        ctx.setdefault("final_coefficient", {})[chi] = rhs
    ctx["a_values"] = values
    return "holds"


def item_h14(ctx):
    coefficients = ctx.get("final_coefficient")
    if coefficients is None:
        coefficients = {}
        for chi in SERIES_CHI:
            p = params(chi)
            coefficients[chi] = final_series_coefficient(chi, p, [])
    for chi in SERIES_CHI:
        p = params(chi)
        two_e1 = 2 * p["E"] + 1
        if two_e1.denominator != 1:
            return "fails"
        res1 = residue_at_one(p["t"], int(two_e1), p["ds_K"])
        prefactor = Fraction(2) ** (p["ds_K"] - p["t"] - 1)
        if coefficients[chi] != prefactor * res1:
            return "fails"
    return "holds"


def item_h15(ctx):
    for chi in range(0, 12):
        p = params(chi)
        if p["ds_K"] != 24 * chi or p["t"] != 25 * chi - 1 or p["E"] != Fraction(3 - 27 * chi, 2):
            return "fails"
    for b in range(5, 40):
        if (b - 1) ** 2 < 16:
            return "fails"
    if (4 - 1) ** 2 >= 16:
        return "fails"
    return "holds"


def sign_data(ctx):
    if "sign" in ctx:
        return ctx["sign"]
    data = {}
    for chi in SIGN_CHI:
        p = params(chi)
        two_e1 = 2 * p["E"] + 1
        t, m = p["t"], p["ds_K"]
        res1 = residue_at_one(t, int(two_e1), m)
        direct0 = residue_at_zero_direct(t, int(two_e1), m)
        printed0 = residue_at_zero(25 * chi - 1, 27 * chi - 5, 24 * chi, 1)
        res_inf = residue_at_infinity(t, int(two_e1), m)
        data[chi] = {
            "res1": res1, "direct0": direct0, "printed0": printed0, "res_inf": res_inf,
            "degree": 2 * t + int(two_e1) - m, "two_e1": int(two_e1), "m": m, "t": t,
        }
    ctx["sign"] = data
    return data


def item_h16(ctx):
    data = sign_data(ctx)
    nonzero = []
    for chi, row in data.items():
        # Residue theorem on P^1: the three residues sum to zero.
        if row["direct0"] + row["res1"] + row["res_inf"] != 0:
            return "fails"
        if row["res_inf"] != 0:
            nonzero.append(chi)
        if (row["res_inf"] == 0) != (row["degree"] <= -2):
            return "fails"
        if chi >= 16:
            # finite poles: v = 0 of order -(2E+1) > 0; v = 1 of order m;
            # (1+v^2)^t does not vanish at 0 or 1.
            if row["two_e1"] >= 0 or row["m"] <= 0:
                return "fails"
            if row["degree"] != 2 - chi or row["degree"] > -14:
                return "fails"
            if row["res_inf"] != 0:
                return "fails"
    ctx["res_inf_nonzero"] = nonzero
    return "holds"


def item_h17(ctx):
    data = sign_data(ctx)
    for chi, row in data.items():
        if row["direct0"] != row["printed0"]:
            return "fails"
        if -row["two_e1"] - 1 != 27 * chi - 5:
            return "fails"
    return "holds"


def item_h18(ctx):
    data = sign_data(ctx)
    for chi, row in data.items():
        if row["printed0"] <= 0:
            return "fails"
        # Lower bound used in PROOF.md: the k = 0 term C(51chi-6, 27chi-5).
        if row["printed0"] < comb(51 * chi - 6, 27 * chi - 5):
            return "fails"
    return "holds"


def item_h19(ctx):
    data = sign_data(ctx)
    values = ctx.get("a_values", {})
    if not values:
        return "fails"
    for chi in SERIES_CHI:
        if chi < 16:
            continue
        p = params(chi)
        row = data[chi]
        if row["res1"] != -row["printed0"] or row["res1"] == 0:
            return "fails"
        prefactor = Fraction(1, 6 ** p["t"] * factorial(p["t"])) * Fraction(2) ** (p["ds_K"] - p["t"] - 1)
        if prefactor == 0 or values[chi] != prefactor * row["res1"] or values[chi] == 0:
            return "fails"
        if p["ds_K"] - p["t"] - 1 != -chi:
            return "fails"
    return "holds"


def item_h20(ctx):
    """a T^t0 = 0 with a nonzero rational: multiply by 1/a (logic only)."""
    values = ctx.get("a_values", {})
    if not values or any(v == 0 for chi, v in values.items() if chi >= 16):
        return "fails"
    return "holds"


ITEMS = {
    "P01": item_p01, "P02": item_p02, "P03": item_p03,
    "H01": item_h01, "H02": item_h02, "H03": item_h03, "H04": item_h04,
    "H05": item_h05, "H06": item_h06, "H07": item_h07, "H08": item_h08,
    "H09": item_h09, "H10": item_h10, "H11": item_h11, "H12": item_h12,
    "H13": item_h13, "H14": item_h14, "H15": item_h15, "H16": item_h16,
    "H17": item_h17, "H18": item_h18, "H19": item_h19, "H20": item_h20,
}


def final_result(ok, control, digest):
    """'holds' if every verdict is as expected (and, without a control, the
    summary hash is the pinned one); 'hash' for a hash mismatch alone.

    A control therefore exits 1 only because some item rejected it."""
    if not ok:
        return "fails"
    if control is None and digest != PINNED_SUMMARY_SHA256:
        return "hash"
    return "holds"


def fraction_text(value):
    value = Fraction(value)
    return f"{value.numerator}/{value.denominator}"


def main(argv=None):
    global CONTROL
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--negative-control", choices=CONTROLS)
    args = parser.parse_args(argv)
    CONTROL = args.negative_control

    ctx = {"comments": []}
    lines = ["family053 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    ok = True
    for item in ITEM_IDS:
        try:
            verdict = ITEMS[item](ctx)
        except (ValueError, ZeroDivisionError, KeyError, IndexError) as error:
            ctx["comments"].append(f"# {item} error: {type(error).__name__}")
            verdict = "fails"
        lines.append(f"{item} {verdict}")
        if verdict != EXPECTED[item]:
            ok = False

    sign = ctx.get("sign") or sign_data(ctx)
    res0_text = "".join(f"{sign[chi]['printed0']}\n" for chi in SIGN_CHI)
    res0_sha = hashlib.sha256(res0_text.encode()).hexdigest()
    a_values = ctx.get("a_values", {})
    a_text = "".join(f"{chi} {fraction_text(a_values[chi])}\n" for chi in SERIES_CHI if chi in a_values)
    a_sha = hashlib.sha256(a_text.encode()).hexdigest()
    nonzero = ctx.get("res_inf_nonzero")
    nonzero_text = ",".join(str(c) for c in nonzero) if nonzero else "none"
    negative = sum(1 for v in a_values.values() if v < 0)
    positive = sum(1 for v in a_values.values() if v > 0)
    p16 = params(16)
    lines += [
        f"value res0_sha256 {res0_sha}",
        f"value a_sha256 {a_sha}",
        f"value res_inf_nonzero_chi {nonzero_text}",
        f"value a_negative_count {negative}",
        f"value a_positive_count {positive}",
        f"value two_power_exponent_chi16 {p16['ds_K'] - p16['t'] - 1}",
        "end",
    ]
    canonical = "".join(line + "\n" for line in lines)
    digest = hashlib.sha256(canonical.encode()).hexdigest()
    for comment in ctx["comments"]:
        print(comment)
    sys.stdout.write(canonical)
    print(f"summary_sha256 = {digest}")
    verdict = final_result(ok, CONTROL, digest)
    if verdict == "hash":
        print("# summary differs from PINNED_SUMMARY_SHA256")
        verdict = "fails"
    print(f"RESULT: {verdict}")
    return 0 if verdict == "holds" else 1


if __name__ == "__main__":
    sys.exit(main())
