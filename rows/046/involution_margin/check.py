#!/usr/bin/env python3
"""Exact checks for the finite algebra of row 046 (Shafarevich surface paper).

Target: *A surface counterexample to Shafarevich holomorphic convexity*
(openai/math at fd4aeeb2ee4f, 23 September 2026), build/sections/:

  (a) 04-involution.tex:157-274, prop:involution: on each Frattini block
      R = F_2[xi,eta]/(xi^4,eta^4) the involution eq:frattini-involution, its
      weight-one part d (eq:frattini-differential), d^2 = 0, R = C + dC and
      ker d = im d = dC (eq:acyclic-frattini), the 24 relators and their
      weights, and P = (1+t)G (eq:weight-polynomials), for every odd shift
      class b in (Z/4)^2 and both choices of the coordinate v;
  (b) 05-quotient.tex:66-77 and 173-199: the margin at t = 49/200 that
      feeds lem:weighted-gs (02-weighted.tex:54-64), and the brackets of the
      thresholds in t;
  (c) 03-family.tex:94 and the rank table at 453-466: the Schreier rank 97
      and the counts it depends on.

Elements of R are 16-bit masks (bit 4*i+l is the coefficient of
xi^i eta^l); linear maps are lists of 16 column masks.  All decisions use
int and Fraction arithmetic.  Standard library only.

Usage:
    python3 check.py                                  # RESULT: holds, exit 0
    python3 check.py --negative-control NAME          # RESULT: fails, exit 1
    python3 check.py --summary-json PATH              # also write the hashed bytes
"""

import argparse
import hashlib
import json
import sys
from fractions import Fraction

SCHEMA = "family046-involution-margin/1"
DIM = 16
ONE = 1                       # the monomial 1 (k = 0)
XI = 1 << 4                   # xi   (i = 1, l = 0)
ETA = 1 << 1                  # eta  (i = 0, l = 1)
LINEAR_FORMS = (XI, ETA, XI ^ ETA)
PAPER_T = Fraction(49, 200)
SCALE = 10 ** 12
EVEN_EXPONENTS = (0, 2)
ODD_EXPONENTS = (1, 3)
ODD_CLASSES = tuple((b1, b2) for b1 in range(4) for b2 in range(4)
                    if (b1 % 2, b2 % 2) != (0, 0))

CONTROLS = ("even-shift", "odd-complement", "d-no-shift", "t-quarter",
            "t-6-25", "drop-block")

# Canonical summary hash; the independent implementation reproduces it.
EXPECTED_SUMMARY_SHA256 = (
    "226d8bc94755ec72b199652f30dc9d6fc3d49faa5ce858f0961b0b52e43b9013")


# --------------------------------------------------------------------------
# Reporting


class Report:
    def __init__(self):
        self.lines = []
        self.failed = 0

    def check(self, text, condition):
        condition = bool(condition)
        self.lines.append(("ok: " if condition else "FAIL: ") + text)
        if not condition:
            self.failed += 1
        return condition


def frac_str(x):
    x = Fraction(x)
    return f"{x.numerator}/{x.denominator}"


# --------------------------------------------------------------------------
# The ring R = F_2[xi,eta]/(xi^4,eta^4) as 16-bit masks


def exps(k):
    return k >> 2, k & 3


def weight(k):
    i, l = exps(k)
    return i + l + 1


WEIGHT_MASK = {}
for _k in range(DIM):
    WEIGHT_MASK[weight(_k)] = WEIGHT_MASK.get(weight(_k), 0) | (1 << _k)


def bits(x):
    return [k for k in range(DIM) if (x >> k) & 1]


def mul(a, b):
    out = 0
    for ka in bits(a):
        ia, la = exps(ka)
        for kb in bits(b):
            ib, lb = exps(kb)
            i, l = ia + ib, la + lb
            if i < 4 and l < 4:
                out ^= 1 << (4 * i + l)
    return out


def power(a, n):
    out = ONE
    for _ in range(n):
        out = mul(out, a)
    return out


def apply(op, x):
    out = 0
    for k in bits(x):
        out ^= op[k]
    return out


def compose(f, g):
    """Columns of f o g."""
    return [apply(f, g[k]) for k in range(DIM)]


def identity():
    return [1 << k for k in range(DIM)]


def add(f, g):
    return [f[k] ^ g[k] for k in range(DIM)]


def multiplication(a):
    return [mul(a, 1 << k) for k in range(DIM)]


def rank(vectors):
    basis = {}
    for v in vectors:
        while v:
            top = v.bit_length() - 1
            if top in basis:
                v ^= basis[top]
            else:
                basis[top] = v
                break
    return len(basis)


def same_span(a, b):
    ra, rb = rank(a), rank(b)
    return ra == rb == rank(list(a) + list(b))


def kernel(op):
    """A basis of the null space of op (columns op[k])."""
    pivots = {}                       # top bit -> (vector, combination)
    out = []
    for k in range(DIM):
        v, comb = op[k], 1 << k
        while v:
            top = v.bit_length() - 1
            if top in pivots:
                pv, pc = pivots[top]
                v ^= pv
                comb ^= pc
            else:
                pivots[top] = (v, comb)
                break
        if not v:
            out.append(comb)
    return out


def homogeneous_of_degree(x, degree):
    return x != 0 and x & ~WEIGHT_MASK[degree + 1] == 0


def lowest_part(x):
    """(lowest weight, component of that weight) of a nonzero x."""
    w = min(weight(k) for k in bits(x))
    return w, x & WEIGHT_MASK[w]


X = ONE ^ XI                          # T_1 = 1 + xi
Y = ONE ^ ETA                         # T_2 = 1 + eta
X_INV = power(X, 3)                   # X^4 = 1
Y_INV = power(Y, 3)
XS = X_INV ^ ONE                      # (1+xi)^(-1) - 1 = xi + xi^2 + xi^3
YS = Y_INV ^ ONE


def sigma_matrix(b):
    b1, b2 = b
    front = mul(power(X, b1), power(Y, b2))
    return [mul(front, mul(power(XS, exps(k)[0]), power(YS, exps(k)[1])))
            for k in range(DIM)]


def derivation_part():
    """xi^2 d/dxi + eta^2 d/deta on monomials."""
    cols = []
    for k in range(DIM):
        i, l = exps(k)
        out = 0
        if i % 2 and i + 1 < 4:
            out ^= 1 << (4 * (i + 1) + l)
        if l % 2 and l + 1 < 4:
            out ^= 1 << (4 * i + l + 1)
        cols.append(out)
    return cols


def formula_d(b, with_shift=True):
    u = (b[0] % 2) * XI ^ (b[1] % 2) * ETA
    op = derivation_part()
    if with_shift:
        op = add(op, multiplication(u))
    return op


def weight_one_part(op_minus_id):
    return [op_minus_id[k] & WEIGHT_MASK.get(weight(k) + 1, 0)
            for k in range(DIM)]


# --------------------------------------------------------------------------
# (a) one shift class


def class_data(b, control, report):
    sigma = sigma_matrix(b)
    ident = identity()
    s_plus = add(sigma, ident)
    u = (b[0] % 2) * XI ^ (b[1] % 2) * ETA
    involution = compose(sigma, sigma) == ident
    reverses = (compose(compose(sigma, multiplication(X)), sigma)
                == multiplication(X_INV)
                and compose(compose(sigma, multiplication(Y)), sigma)
                == multiplication(Y_INV))
    fixed = sum(1 for h1 in range(4) for h2 in range(4)
                if ((b[0] - h1) % 4, (b[1] - h2) % 4) == (h1, h2))
    pairs = (16 - fixed) // 2
    raises = all(s_plus[k] & ~sum(WEIGHT_MASK[w] for w in WEIGHT_MASK
                                  if w > weight(k)) == 0
                 for k in range(DIM))
    extracted = weight_one_part(s_plus)
    formula = formula_d(b, with_shift=(control != "d-no-shift"))
    d_formula = extracted == formula
    d = formula if control == "d-no-shift" else extracted
    d_sq = compose(d, d) == [0] * DIM
    rank_s = rank(s_plus)
    image_s = list(s_plus)
    exponents = ODD_EXPONENTS if control == "odd-complement" else EVEN_EXPONENTS
    pairs_ac = [(a, c) for a in exponents for c in range(4)]
    complements = []
    for v in LINEAR_FORMS:
        if v == u:
            continue
        cbasis = [mul(power(u, a), power(v, c)) for a, c in pairs_ac]
        weights = [a + c + 1 for a, c in pairs_ac]
        homog = all(homogeneous_of_degree(x, a + c)
                    for x, (a, c) in zip(cbasis, pairs_ac))
        dc = [apply(d, x) for x in cbasis]
        ker = kernel(d)
        ker_eq_im = same_span(ker, d) and same_span(dc, d)
        leading = True
        for x, w, dx in zip(cbasis, weights, dc):
            r = apply(s_plus, x)
            if r == 0 or lowest_part(r) != (w + 1, dx):
                leading = False
        relator_vectors = [apply(s_plus, x) for x in cbasis]
        complements.append({
            "v": v,
            "C": cbasis,
            "weights": weights,
            "homogeneous": homog,
            "dC": dc,
            "rank_C": rank(cbasis),
            "rank_dC": rank(dc),
            "rank_C_dC": rank(cbasis + dc),
            "ker_d_eq_im_d": ker_eq_im,
            "leading_ok": leading,
            "rank_g_sigma_g": rank(cbasis + [apply(sigma, x) for x in cbasis]),
            "relators_span_imposing": same_span(relator_vectors, image_s),
            "rank_relators": rank(relator_vectors),
        })
    entry = {
        "b": list(b),
        "sigma": sigma,
        "sigma_involution": involution,
        "reverses_shifts": reverses,
        "fixed_points": fixed,
        "free_pairs": pairs,
        "raises_weight": raises,
        "d": d,
        "d_formula": d_formula,
        "d_squared_zero": d_sq,
        "u": u,
        "rank_sigma_plus_id": rank_s,
        "quotient_dim": DIM - rank_s,
        "complements": complements,
    }
    sigma_ok = (involution and reverses and raises and fixed == 0
                and pairs == 8)
    d_ok = d_formula and d_sq and u != 0 and rank_s == 8
    expected_v = [v for v in LINEAR_FORMS if v != u]
    comp_ok = len(expected_v) == 2 and [c["v"] for c in complements] \
        == expected_v and all(c["homogeneous"] and c["ker_d_eq_im_d"]
                  and c["leading_ok"] and c["relators_span_imposing"]
                  and c["rank_C"] == 8 and c["rank_dC"] == 8
                  and c["rank_C_dC"] == 16 and c["rank_g_sigma_g"] == 16
                  for c in complements)
    tag = f"b = {tuple(b)}"
    report.check(f"{tag}: sigma^2 = id, sigma T_r sigma = T_r^-1, h -> b-h "
                 f"has 8 free pairs, sigma - id raises weight", sigma_ok)
    report.check(f"{tag}: weight-one part of sigma - id is "
                 f"eq:frattini-differential, d^2 = 0, u != 0, "
                 f"rank(sigma + id) = 8", d_ok)
    report.check(f"{tag}: for exactly the 2 forms v != u, C homogeneous, "
                 f"R = C + dC, "
                 f"ker d = im d = dC, leading terms d(c), "
                 f"rank(g, sigma g) = 16, relators span im(sigma + id)",
                 comp_ok)
    ok = sigma_ok and d_ok and comp_ok
    return entry, ok


# --------------------------------------------------------------------------
# Polynomials (lists of int coefficients, low degree first)


def poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_mul(p, q):
    if not p or not q:
        return []
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, c in enumerate(q):
            out[i + j] += a * c
    return poly_trim(out)


def poly_add(p, q):
    n = max(len(p), len(q))
    return poly_trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                      for i in range(n)])


def poly_scale(p, c):
    return poly_trim([c * a for a in p])


def poly_from_exponents(exponents):
    out = [0] * (max(exponents) + 1 if exponents else 0)
    for e in exponents:
        out[e] += 1
    return poly_trim(out)


def poly_eval(p, t):
    out = Fraction(0)
    for a in reversed(p):
        out = out * t + a
    return out


T1 = [0, 1]
ONE_PLUS_T = [1, 1]
ONE_PLUS_T2 = [1, 0, 1]
GEOM4 = [1, 1, 1, 1]


# --------------------------------------------------------------------------
# (b) margin and thresholds


def margin_data(t, polys, report):
    P, G, cost = polys["P"], polys["G"], polys["relator_cost"]
    g = poly_eval(G, t)
    lower = 3 * t * (1 + t) * (1 + Fraction(3, 50)) ** 2
    expr = 1 - poly_eval(P, t) + poly_eval(cost, t) + Fraction(1, 100) \
        + Fraction(1, 100)
    four_t_ok = 4 * t < 1
    j_min = None
    if four_t_ok:
        j = 1
        while 97 * t * (4 * t) ** j / (1 - 4 * t) >= Fraction(1, 100):
            j += 1
        j_min = j
    data = {
        "t": frac_str(t),
        "four_t_lt_1": four_t_ok,
        "t_sq": frac_str(t * t),
        "t_sq_gt_3_50": t * t > Fraction(3, 50),
        "G": frac_str(g),
        "lower_bound": frac_str(lower),
        "lower_bound_below_G": lower < g,
        "paper_lower_bound": lower == Fraction(102817827, 100000000),
        "lower_bound_gt_257_250": lower > Fraction(257, 250),
        "G_gt_257_250": g > Fraction(257, 250),
        "expression": frac_str(expr),
        "expression_eq_1_minus_G_plus_1_50": expr == 1 - g + Fraction(1, 50),
        "expression_lt_minus_1_125": expr < Fraction(-1, 125),
        "margin_G_minus_257_250": frac_str(g - Fraction(257, 250)),
        "margin_G_minus_51_50": frac_str(g - Fraction(51, 50)),
        "margin_lower_bound_minus_257_250": frac_str(lower - Fraction(257, 250)),
        "margin_t_sq_minus_3_50": frac_str(t * t - Fraction(3, 50)),
        "monodromy_J_min": j_min,
    }
    report.check(f"4t < 1 at t = {frac_str(t)} (eq:monodromy-cost converges)",
                 four_t_ok)
    report.check("t^2 > 3/50", data["t_sq_gt_3_50"])
    report.check("3t(1+t)(53/50)^2 < G(t)", data["lower_bound_below_G"])
    report.check("3t(1+t)(53/50)^2 = 102817827/10^8 (the paper's value, "
                 "specific to t = 49/200)", data["paper_lower_bound"])
    report.check("102817827/10^8 > 257/250 and G(t) > 257/250",
                 data["lower_bound_gt_257_250"] and data["G_gt_257_250"])
    report.check("1 - P + tG + 1/100 + 1/100 = 1 - G + 1/50 < -1/125",
                 data["expression_eq_1_minus_G_plus_1_50"]
                 and data["expression_lt_minus_1_125"])
    report.check(f"least J with 97 t (4t)^J/(1-4t) < 1/100 exists "
                 f"(J = {j_min})", j_min is not None)
    return data


def bracket(f, c):
    """Largest k in [0, SCALE/4) with f(k/SCALE) < c (f increasing).

    Returns None when f(0) < c <= f(1/4) fails, so that no root of f = c
    lies in (0, 1/4].  A returned k satisfies f(k/s) < c <= f((k+1)/s); this
    is re-verified after the search."""
    lo, hi = 0, SCALE // 4
    if not (f(Fraction(lo, SCALE)) < c <= f(Fraction(hi, SCALE))):
        return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if f(Fraction(mid, SCALE)) < c:
            lo = mid
        else:
            hi = mid
    if not (f(Fraction(lo, SCALE)) < c <= f(Fraction(lo + 1, SCALE))):
        return None
    return lo


def thresholds_data(G, report):
    g = lambda t: poly_eval(G, t)
    route = lambda t: 3 * t * (1 + t) * Fraction(53, 50) ** 2
    square = lambda t: t * t
    data = {
        "scale": SCALE,
        "G_quarter": frac_str(g(Fraction(1, 4))),
        "G_increasing": all(a >= 0 for a in G) and len(G) > 1 and G[1] > 0,
        "G_eq_1": bracket(g, Fraction(1)),
        "G_eq_51_50": bracket(g, Fraction(51, 50)),
        "G_eq_257_250": bracket(g, Fraction(257, 250)),
        "bound_route": bracket(route, Fraction(257, 250)),
        "t_sq_eq_3_50": bracket(square, Fraction(3, 50)),
    }
    keys = ("G_eq_1", "G_eq_51_50", "G_eq_257_250", "bound_route",
            "t_sq_eq_3_50")
    exist = all(data[k] is not None for k in keys)
    data["paper_t_inside"] = exist and all(
        PAPER_T > Fraction(data[k] + 1, SCALE) for k in keys)
    report.check("G has nonnegative coefficients and positive t-coefficient, "
                 "so it is increasing on t > 0", data["G_increasing"])
    report.check("each threshold has a root in (0, 1/4], bracketed and "
                 "re-verified at both grid points", exist)
    report.check("t = 49/200 lies above every threshold bracket "
                 + ", ".join(f"{k} in ({data[k]}, {data[k] + 1}]/10^12"
                             if data[k] is not None else f"{k} has no root"
                             for k in keys), data["paper_t_inside"])
    return data


# --------------------------------------------------------------------------
# (c) counts


def neg_orbits(points, n):
    seen, orbits = set(), 0
    for p in points:
        if p in seen:
            continue
        q = ((-p[0]) % n, (-p[1]) % n)
        seen.update({p, q})
        orbits += 1
    return orbits


def counts_data(quotient_rank, report):
    rank_f, index_k = 7, 16
    euler_t = 0 - 6
    data = {
        "rank_F": rank_f,
        "index_K": index_k,
        "schreier_rank_K": 1 + index_k * (rank_f - 1),
        "euler_T": euler_t,
        "punctures_cover": 16 * 6,
        "euler_cover": 16 * euler_t,
        "rank_from_euler": 1 - 16 * euler_t,
        "markings": 3 * 16,
        "rank_Pi": 3 * 16 - 1,
        "rank_L": 3 * 16,
        "rank_Pi_pair": quotient_rank,
    }
    n = 6
    two_torsion = {(3 * a % n, 3 * c % n) for a in range(2) for c in range(2)}
    kernel_pts = {(x, y) for x in range(n) for y in range(n)
                  if (x + y) % n == 0 and (2 * y - x) % n == 0}
    data["excluded_points"] = neg_orbits(sorted(two_torsion | kernel_pts), n)
    data["rank_Gamma"] = data["excluded_points"] - 1
    collisions = 0
    for e1, e2 in ((1, 0), (0, 1), (1, 1)):
        pts = [(x, y) for x in range(8) for y in range(8)
               if (4 * x - 4 * e1) % 8 == 0 and (4 * y - 4 * e2) % 8 == 0]
        collisions += neg_orbits(pts, 8)
    data["collisions"] = collisions
    data["shift_classes"] = sorted([(-x) % 4, (-y) % 4] for x in range(4)
                                   for y in range(4) if x % 2 or y % 2)
    report.check("Schreier rank 1 + 16(7-1) = 97 = 1 - chi(torus minus 96 "
                 "points)", data["schreier_rank_K"] == data["rank_from_euler"]
                 == 97)
    report.check("rank table: Pi 47; Frattini rank of L modulo the "
                 "selected relators = 24, the geometric rank of Pi_pair; "
                 "Gamma 4 from 5 excluded points",
                 data["rank_Pi"] == 47 and quotient_rank == 24
                 and data["excluded_points"] == 5 and data["rank_Gamma"] == 4)
    report.check("24 collisions (8 sign orbits above each nonzero 2-torsion "
                 "point)", collisions == 24)
    report.check("-2v mod 4Lambda (v in (1/2)Lambda, v not in Lambda) gives "
                 "exactly the 12 odd classes",
                 data["shift_classes"] == [list(b) for b in ODD_CLASSES])
    return data


# --------------------------------------------------------------------------
# Driver


def summary_bytes(summary):
    return json.dumps(summary, sort_keys=True, separators=(",", ":")).encode()


def run(control=None, stream=None):
    if stream is None:
        stream = sys.stdout
    report = Report()
    summary = {"schema": SCHEMA}
    classes = list(ODD_CLASSES)
    if control == "even-shift":
        classes.append((2, 0))
    report.check("there are 12 odd shift classes b in (Z/4)^2",
                 len(ODD_CLASSES) == 12)
    required = [[b1, b2] for b1 in range(4) for b2 in range(4)
                if b1 % 2 or b2 % 2]
    entries = []
    for b in classes:
        entry, _ = class_data(b, control, report)
        entries.append(entry)
    summary["classes"] = entries

    active = [0, 1] if control == "drop-block" else [0, 1, 2]
    weights = entries[0]["complements"][0]["weights"]
    relator_weights = sorted(w for _ in active for w in weights)
    min_rank = min(c["rank_g_sigma_g"] for e in entries
                   for c in e["complements"])
    max_quot = max(e["quotient_dim"] for e in entries)
    min_rel = min(c["rank_relators"] for e in entries
                  for c in e["complements"])
    assembly = {
        "generators": 3 * DIM,
        "active_blocks": active,
        "relators": 8 * len(active),
        "relator_weights": relator_weights,
        "global_rank": sum(min_rank if j in active else 0 for j in range(3)),
        "quotient_rank": sum(DIM - (min_rel if j in active else 0)
                             for j in range(3)),
        "involution_quotient_rank": 3 * max_quot,
    }
    summary["assembly"] = assembly
    report.check("24 relators g in three blocks; their g, sigma(g) span the "
                 "48-dimensional Frattini quotient",
                 assembly["relators"] == 24 and assembly["global_rank"] == 48)
    per_choice = all(c["rank_relators"] == e["rank_sigma_plus_id"]
                     for e in entries for c in e["complements"])
    report.check("for every (b, v), the selected relators have the same "
                 "Frattini image rank as sigma + id; worst cases: L modulo the "
                 "selected relators and L modulo all sigma(x)x^-1 both have "
                 "Frattini rank 24",
                 per_choice and assembly["quotient_rank"]
                 == assembly["involution_quotient_rank"] == 24)

    P = poly_from_exponents([weight(k) for _ in range(3) for k in range(DIM)])
    G = poly_from_exponents(relator_weights)
    cost = poly_from_exponents([w + 1 for w in relator_weights])
    P_closed = poly_scale(poly_mul(T1, poly_mul(GEOM4, GEOM4)), 3)
    G_closed = poly_scale(poly_mul(T1, poly_mul(ONE_PLUS_T,
                                                poly_mul(ONE_PLUS_T2,
                                                         ONE_PLUS_T2))), 3)
    polys = {
        "P": P,
        "P_closed": P_closed,
        "G": G,
        "G_closed": G_closed,
        "relator_cost": cost,
        "block_identity": poly_mul(T1, poly_mul(ONE_PLUS_T2, GEOM4))
        == poly_mul(T1, poly_mul(ONE_PLUS_T, poly_mul(ONE_PLUS_T2,
                                                       ONE_PLUS_T2))),
        "P_eq_1_plus_t_G": P == poly_mul(ONE_PLUS_T, G),
        "net_eq_G": poly_add(P, poly_scale(cost, -1)) == G,
    }
    summary["polynomials"] = polys
    report.check("P = 3t(1+t+t^2+t^3)^2 and G = 3t(1+t)(1+t^2)^2 from the "
                 "actual weights", P == P_closed and G == G_closed)
    report.check("t(1+t^2)(1+t+t^2+t^3) = t(1+t)(1+t^2)^2, P = (1+t)G and "
                 "P - tG = G", polys["block_identity"]
                 and polys["P_eq_1_plus_t_G"] and polys["net_eq_G"])

    t = {"t-quarter": Fraction(1, 4),
         "t-6-25": Fraction(6, 25)}.get(control, PAPER_T)
    summary["margin"] = margin_data(t, polys, report)
    summary["thresholds"] = thresholds_data(G, report)
    summary["counts"] = counts_data(assembly["quotient_rank"], report)
    processed = [e["b"] for e in entries]
    report.check("the per-class records cover exactly the 12 odd classes, in "
                 "order, and as a set they equal the lattice shift classes",
                 processed == required
                 and sorted(processed) == summary["counts"]["shift_classes"])

    digest = hashlib.sha256(summary_bytes(summary)).hexdigest()
    if control is None:
        report.check("summary hash matches the pinned independent hash",
                     digest == EXPECTED_SUMMARY_SHA256)
    for line in report.lines:
        print(line, file=stream)
    print(f"summary_sha256 = {digest}", file=stream)
    return report, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--negative-control", choices=CONTROLS)
    parser.add_argument("--summary-json")
    args = parser.parse_args(argv)
    report, summary = run(args.negative_control)
    if args.summary_json:
        with open(args.summary_json, "wb") as handle:
            handle.write(summary_bytes(summary))
    if report.failed:
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception as exc:          # never let a crash pass as a control
        print(f"internal error: {exc!r}", file=sys.stderr)
        sys.exit(2)
