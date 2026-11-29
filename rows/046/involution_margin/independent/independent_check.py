#!/usr/bin/env python3
"""Independent exact check for family 046: involution relators and margin.

This script re-derives, from the manuscript excerpts in ../source/, the
Frattini-quotient facts behind Proposition prop:involution and the numerical
margin of Proposition prop:infinite-quotient of "A surface counterexample to
Shafarevich holomorphic convexity".  It follows TASK.md in this directory.

Method:

* R = F_2[xi, eta]/(xi^4, eta^4) is modelled as truncated polynomials: an
  element is a frozenset of exponent pairs (i, l) with 0 <= i, l < 4, and
  addition is symmetric difference.  The involution is computed by
  polynomial substitution and multiplication in R.
* Ranks, null spaces and span comparisons use a list-based Gaussian
  elimination over F_2 on vectors of 0/1 entries.
* Root brackets use a decimal digit-by-digit search with exact rationals.

Only int, fractions.Fraction and F_2 arithmetic are used.  No assert
statement carries verification logic, so `python3 -O` behaves the same.

Exit status: 0 with "RESULT: holds" if every check passes, 1 with
"RESULT: fails" otherwise, and 2 (without any RESULT line) on an
unexpected error.
"""

import argparse
import hashlib
import json
import sys
import traceback
from fractions import Fraction

SCHEMA = "family046-involution-margin/1"

CONTROLS = (
    "even-shift",
    "odd-complement",
    "d-no-shift",
    "t-quarter",
    "t-6-25",
    "drop-block",
)

# ---------------------------------------------------------------------------
# The ring R = F_2[xi, eta]/(xi^4, eta^4) as truncated polynomials.
# ---------------------------------------------------------------------------

TRUNC = 4
EXPONENTS = [(i, l) for i in range(TRUNC) for l in range(TRUNC)]  # k = 4i + l

ZERO = frozenset()
ONE = frozenset({(0, 0)})
XI = frozenset({(1, 0)})
ETA = frozenset({(0, 1)})


def index_of(mon):
    """Index k = 4*i + l of the monomial xi^i eta^l."""
    return TRUNC * mon[0] + mon[1]


def weight_of(mon):
    """Assigned weight i + l + 1 of xi^i eta^l."""
    return mon[0] + mon[1] + 1


def degree_of(mon):
    """Polynomial degree i + l of xi^i eta^l."""
    return mon[0] + mon[1]


def monomial(i, l):
    """The element xi^i eta^l of R (zero if an exponent is at least 4)."""
    if i < TRUNC and l < TRUNC:
        return frozenset({(i, l)})
    return ZERO


BASIS = [monomial(i, l) for (i, l) in EXPONENTS]


def r_add(*elements):
    """Sum in R (characteristic two: symmetric difference of monomials)."""
    acc = set()
    for element in elements:
        acc ^= element
    return frozenset(acc)


def r_mul(f, g):
    """Product in R, truncating xi^4 = eta^4 = 0."""
    acc = set()
    for (i1, l1) in f:
        for (i2, l2) in g:
            i, l = i1 + i2, l1 + l2
            if i < TRUNC and l < TRUNC:
                acc ^= {(i, l)}
    return frozenset(acc)


def r_pow(f, n):
    """f^n in R, with f^0 = 1."""
    acc = ONE
    for _ in range(n):
        acc = r_mul(acc, f)
    return acc


def r_substitute(f, a, b):
    """f(a, b): replace xi by a and eta by b, computed in R."""
    terms = [r_mul(r_pow(a, i), r_pow(b, l)) for (i, l) in f]
    return r_add(*terms)


def r_d_dxi(f):
    """Formal partial derivative with respect to xi, over F_2."""
    return r_add(*[monomial(i - 1, l) for (i, l) in f if i % 2 == 1])


def r_d_deta(f):
    """Formal partial derivative with respect to eta, over F_2."""
    return r_add(*[monomial(i, l - 1) for (i, l) in f if l % 2 == 1])


def r_mask(f):
    """Output encoding: sum of 2^k over the monomials of f."""
    return sum(1 << index_of(mon) for mon in f)


def r_vector(f):
    """Coordinate vector (list of 16 entries in {0, 1}) of f."""
    vec = [0] * len(EXPONENTS)
    for mon in f:
        vec[index_of(mon)] = 1
    return vec


def r_from_vector(vec):
    """Element of R with the given coordinate vector."""
    return frozenset(EXPONENTS[k] for k, entry in enumerate(vec) if entry == 1)


def r_apply(images, f):
    """Apply the F_2-linear operator with images[k] = image of monomial k."""
    return r_add(*[images[index_of(mon)] for mon in f])


def r_weight_part(f, w):
    """The part of f made of monomials of weight exactly w."""
    return frozenset(mon for mon in f if weight_of(mon) == w)


# ---------------------------------------------------------------------------
# Linear algebra over F_2 on lists of 0/1 entries.
# ---------------------------------------------------------------------------


def row_reduce(rows, ncols):
    """Reduced row echelon form over F_2.

    Returns (nonzero reduced rows, pivot columns).
    """
    work = [list(row) for row in rows]
    for row in work:
        if len(row) != ncols or any(entry not in (0, 1) for entry in row):
            raise ValueError("row is not a 0/1 vector of the right length")
    pivots = []
    top = 0
    for col in range(ncols):
        if top == len(work):
            break
        pivot = None
        for r in range(top, len(work)):
            if work[r][col] == 1:
                pivot = r
                break
        if pivot is None:
            continue
        work[top], work[pivot] = work[pivot], work[top]
        for r in range(len(work)):
            if r != top and work[r][col] == 1:
                work[r] = [(x + y) % 2 for x, y in zip(work[r], work[top])]
        pivots.append(col)
        top += 1
    return work[:top], pivots


def rank_of(vectors, ncols=len(EXPONENTS)):
    """Rank over F_2 of a list of 0/1 vectors."""
    if not vectors:
        return 0
    reduced, _ = row_reduce(vectors, ncols)
    return len(reduced)


def null_space(images, ncols=len(EXPONENTS)):
    """Basis of the null space of the linear map with the given column images.

    images[k] is the coordinate vector of the image of basis vector k.  The
    matrix has entry (r, k) = images[k][r].
    """
    nrows = len(images[0])
    matrix = [[images[k][r] for k in range(ncols)] for r in range(nrows)]
    reduced, pivots = row_reduce(matrix, ncols)
    free = [col for col in range(ncols) if col not in pivots]
    basis = []
    for f in free:
        vec = [0] * ncols
        vec[f] = 1
        for row, p in zip(reduced, pivots):
            vec[p] = row[f]
        basis.append(vec)
    # Guard: every returned vector must be mapped to zero.
    for vec in basis:
        image = [0] * nrows
        for k in range(ncols):
            if vec[k] == 1:
                image = [(x + y) % 2 for x, y in zip(image, images[k])]
        if any(image):
            raise RuntimeError("null space computation is inconsistent")
    return basis


def same_span(first, second):
    """True iff the two lists of vectors span the same F_2-subspace."""
    r1 = rank_of(first)
    r2 = rank_of(second)
    r12 = rank_of(list(first) + list(second))
    return r1 == r2 == r12


# ---------------------------------------------------------------------------
# Section 1: one shift class.
# ---------------------------------------------------------------------------

ODD_CLASSES = [
    (b1, b2)
    for b1 in range(4)
    for b2 in range(4)
    if (b1 % 2, b2 % 2) != (0, 0)
]

# The 12 odd classes in the conventional order of TASK.md section 0, written
# out by hand.  Used only for the coverage checks, independently of
# ODD_CLASSES, which builds the records.
CONVENTIONAL_ODD_CLASSES = [
    [0, 1], [0, 3], [1, 0], [1, 1], [1, 2], [1, 3],
    [2, 1], [2, 3], [3, 0], [3, 1], [3, 2], [3, 3],
]

EVEN_PAIRS = [(0, 0), (0, 1), (0, 2), (0, 3), (2, 0), (2, 1), (2, 2), (2, 3)]
ODD_PAIRS = [(1, 0), (1, 1), (1, 2), (1, 3), (3, 0), (3, 1), (3, 2), (3, 3)]

H_ELEMENTS = [(h1, h2) for h1 in range(4) for h2 in range(4)]

X_SHIFT = r_add(ONE, XI)
Y_SHIFT = r_add(ONE, ETA)
X_INV = r_add(ONE, XI, r_pow(XI, 2), r_pow(XI, 3))
Y_INV = r_add(ONE, ETA, r_pow(ETA, 2), r_pow(ETA, 3))
if r_mul(X_SHIFT, X_INV) != ONE or r_mul(Y_SHIFT, Y_INV) != ONE:
    raise RuntimeError("1 + xi + xi^2 + xi^3 is not the inverse of 1 + xi")

LINEAR_FORMS = [XI, ETA, r_add(XI, ETA)]


def make_sigma(b):
    """sigma(f) = X^b1 Y^b2 f(X^-1 - 1, Y^-1 - 1) on R."""
    b1, b2 = b
    prefactor = r_mul(r_pow(X_SHIFT, b1), r_pow(Y_SHIFT, b2))
    sub_xi = r_add(X_INV, ONE)
    sub_eta = r_add(Y_INV, ONE)

    def sigma(f):
        return r_mul(prefactor, r_substitute(f, sub_xi, sub_eta))

    return sigma


def formula_d(b, f, with_shift):
    """eq:frattini-differential: (b1 xi + b2 eta) f + xi^2 f_xi + eta^2 f_eta."""
    terms = []
    if with_shift:
        if b[0] % 2 == 1:
            terms.append(r_mul(XI, f))
        if b[1] % 2 == 1:
            terms.append(r_mul(ETA, f))
    terms.append(r_mul(r_pow(XI, 2), r_d_dxi(f)))
    terms.append(r_mul(r_pow(ETA, 2), r_d_deta(f)))
    return r_add(*terms)


def complement_record(u, v, pairs, sigma, d, tau_vectors, kernel, image):
    """The complement entry for one linear form v (section 1)."""
    elements = [r_mul(r_pow(u, a), r_pow(v, c)) for (a, c) in pairs]
    weights = [a + c + 1 for (a, c) in pairs]
    homogeneous = all(
        element != ZERO and all(degree_of(mon) == a + c for mon in element)
        for element, (a, c) in zip(elements, pairs)
    )
    d_elements = [d(element) for element in elements]
    c_vectors = [r_vector(element) for element in elements]
    dc_vectors = [r_vector(element) for element in d_elements]

    leading_ok = True
    relator_vectors = []
    for element, w, d_element in zip(elements, weights, d_elements):
        relator = r_add(sigma(element), element)
        relator_vectors.append(r_vector(relator))
        if relator == ZERO:
            leading_ok = False
            continue
        lowest = min(weight_of(mon) for mon in relator)
        if lowest != w + 1 or r_weight_part(relator, lowest) != d_element:
            leading_ok = False

    ker_d_eq_im_d = same_span(kernel, image) and same_span(image, dc_vectors)
    sigma_vectors = [r_vector(sigma(element)) for element in elements]

    return {
        "v": r_mask(v),
        "C": [r_mask(element) for element in elements],
        "weights": weights,
        "homogeneous": homogeneous,
        "dC": [r_mask(element) for element in d_elements],
        "rank_C": rank_of(c_vectors),
        "rank_dC": rank_of(dc_vectors),
        "rank_C_dC": rank_of(c_vectors + dc_vectors),
        "ker_d_eq_im_d": ker_d_eq_im_d,
        "leading_ok": leading_ok,
        "rank_g_sigma_g": rank_of(c_vectors + sigma_vectors),
        "rank_relators": rank_of(relator_vectors),
        "relators_span_imposing": same_span(relator_vectors, tau_vectors),
    }


def class_record(b, pairs, d_no_shift):
    """The per-class dictionary of section 1."""
    b1, b2 = b
    sigma = make_sigma(b)
    sigma_images = [sigma(m) for m in BASIS]

    sigma_involution = all(sigma(sigma(m)) == m for m in BASIS)
    reverses_shifts = all(
        sigma(r_mul(X_SHIFT, sigma(m))) == r_mul(X_INV, m)
        and sigma(r_mul(Y_SHIFT, sigma(m))) == r_mul(Y_INV, m)
        for m in BASIS
    )

    def reflect(h):
        return ((b1 - h[0]) % 4, (b2 - h[1]) % 4)

    fixed_points = sum(1 for h in H_ELEMENTS if reflect(h) == h)
    orbits = {frozenset({h, reflect(h)}) for h in H_ELEMENTS}
    free_pairs = sum(1 for orbit in orbits if len(orbit) == 2)

    tau_images = [r_add(sigma_images[k], BASIS[k]) for k in range(len(BASIS))]
    raises_weight = all(
        all(weight_of(mon) >= weight_of(EXPONENTS[k]) + 1 for mon in tau_images[k])
        for k in range(len(BASIS))
    )
    leading = [
        r_weight_part(tau_images[k], weight_of(EXPONENTS[k]) + 1)
        for k in range(len(BASIS))
    ]
    formula = [formula_d(b, m, with_shift=not d_no_shift) for m in BASIS]
    d_formula = leading == formula
    d_images = formula if d_no_shift else leading

    def d(f):
        return r_apply(d_images, f)

    d_squared_zero = all(d(d(m)) == ZERO for m in BASIS)

    u = r_add(XI if b1 % 2 == 1 else ZERO, ETA if b2 % 2 == 1 else ZERO)

    tau_vectors = [r_vector(x) for x in tau_images]
    rank_tau = rank_of(tau_vectors)

    d_vectors = [r_vector(x) for x in d_images]
    kernel = null_space(d_vectors)
    image = d_vectors

    complements = [
        complement_record(u, v, pairs, sigma, d, tau_vectors, kernel, image)
        for v in LINEAR_FORMS
        if v != u
    ]

    return {
        "b": [b1, b2],
        "sigma": [r_mask(x) for x in sigma_images],
        "sigma_involution": sigma_involution,
        "reverses_shifts": reverses_shifts,
        "fixed_points": fixed_points,
        "free_pairs": free_pairs,
        "raises_weight": raises_weight,
        "d": [r_mask(x) for x in d_images],
        "d_formula": d_formula,
        "d_squared_zero": d_squared_zero,
        "u": r_mask(u),
        "rank_sigma_plus_id": rank_tau,
        "quotient_dim": len(BASIS) - rank_tau,
        "complements": complements,
    }


def class_failures(record):
    """Names of the failed pass conditions of one class (empty if it passes)."""
    failed = []
    for key in ("sigma_involution", "reverses_shifts", "raises_weight",
                "d_formula", "d_squared_zero"):
        if record[key] is not True:
            failed.append(key)
    if record["fixed_points"] != 0:
        failed.append("fixed_points = 0")
    if record["free_pairs"] != 8:
        failed.append("free_pairs = 8")
    if record["u"] == 0:
        failed.append("u != 0")
    if record["rank_sigma_plus_id"] != 8:
        failed.append("rank_sigma_plus_id = 8")
    # Revision 2: the complement forms are xi, eta, xi + eta with u removed,
    # and there are exactly two of them.
    expected_forms = [r_mask(v) for v in LINEAR_FORMS if r_mask(v) != record["u"]]
    actual_forms = [entry["v"] for entry in record["complements"]]
    if actual_forms != expected_forms or len(actual_forms) != 2:
        failed.append("complement forms = linear forms without u, exactly 2")
    for entry in record["complements"]:
        label = "v=%d" % entry["v"]
        for key in ("homogeneous", "ker_d_eq_im_d", "leading_ok",
                    "relators_span_imposing"):
            if entry[key] is not True:
                failed.append("%s %s" % (label, key))
        for key, want in (("rank_C", 8), ("rank_dC", 8), ("rank_C_dC", 16),
                          ("rank_g_sigma_g", 16)):
            if entry[key] != want:
                failed.append("%s %s = %d" % (label, key, want))
    return failed


# ---------------------------------------------------------------------------
# Sections 2 and 3: assembly and weight polynomials.
# ---------------------------------------------------------------------------

BLOCKS = [0, 1, 2]


def assembly_record(classes, pairs, active):
    """The assembly dictionary of section 2."""
    weights = [a + c + 1 for (a, c) in pairs]
    relator_weights = sorted(w for _ in active for w in weights)
    min_global = min(
        entry["rank_g_sigma_g"]
        for record in classes
        for entry in record["complements"]
    )
    min_relator_rank = min(
        entry["rank_relators"]
        for record in classes
        for entry in record["complements"]
    )
    # Revision 3: the worst case (maximum) of the full involution quotient.
    max_quotient = max(record["quotient_dim"] for record in classes)
    global_rank = sum(min_global if j in active else 0 for j in BLOCKS)
    # Revision 2: Frattini rank of L modulo the relators actually selected.
    quotient_rank = sum(
        len(BASIS) - (min_relator_rank if j in active else 0) for j in BLOCKS
    )
    involution_quotient_rank = sum(max_quotient for _ in BLOCKS)
    return {
        "generators": len(BLOCKS) * len(BASIS),
        "active_blocks": list(active),
        "relators": len(pairs) * len(active),
        "relator_weights": relator_weights,
        "global_rank": global_rank,
        "quotient_rank": quotient_rank,
        "involution_quotient_rank": involution_quotient_rank,
    }


def p_trim(p):
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def p_add(p, q):
    n = max(len(p), len(q))
    return p_trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                   for i in range(n)])


def p_neg(p):
    return [-c for c in p]


def p_mul(p, q):
    if not p or not q:
        return []
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, c in enumerate(q):
            out[i + j] += a * c
    return p_trim(out)


def p_pow(p, n):
    out = [1]
    for _ in range(n):
        out = p_mul(out, p)
    return out


def p_from_exponents(exponents):
    """sum of t^e over the given list of exponents."""
    out = []
    for e in exponents:
        out = p_add(out, [0] * e + [1])
    return out


def p_eval(p, x):
    """Exact Horner evaluation at the rational x."""
    acc = Fraction(0)
    for coeff in reversed(p):
        acc = acc * x + coeff
    return acc


def polynomial_record(assembly):
    """The polynomials dictionary of section 3."""
    t = [0, 1]
    one_plus_t = [1, 1]
    one_plus_t2 = [1, 0, 1]
    cube = [1, 1, 1, 1]

    P = p_from_exponents([i + l + 1 for _ in BLOCKS for (i, l) in EXPONENTS])
    P_closed = p_mul([0, 3], p_pow(cube, 2))
    G = p_from_exponents(assembly["relator_weights"])
    G_closed = p_mul(p_mul([0, 3], one_plus_t), p_pow(one_plus_t2, 2))
    relator_cost = p_from_exponents([w + 1 for w in assembly["relator_weights"]])
    block_identity = (p_mul(p_mul(t, one_plus_t2), cube)
                      == p_mul(p_mul(t, one_plus_t), p_pow(one_plus_t2, 2)))
    return {
        "P": P,
        "P_closed": P_closed,
        "G": G,
        "G_closed": G_closed,
        "relator_cost": relator_cost,
        "block_identity": block_identity,
        "P_eq_1_plus_t_G": P == p_mul(one_plus_t, G),
        "net_eq_G": p_add(P, p_neg(relator_cost)) == G,
    }


# ---------------------------------------------------------------------------
# Sections 4 and 5: margin and thresholds.
# ---------------------------------------------------------------------------


def rat(x):
    """Rational as the string "p/q" in lowest terms with q > 0."""
    x = Fraction(x)
    return "%d/%d" % (x.numerator, x.denominator)


def monodromy_j_min(t):
    """Least J >= 1 with 97 t (4t)^J / (1 - 4t) < 1/100, or None if 4t >= 1."""
    if not 4 * t < 1:
        return None
    if not t > 0:
        raise ValueError("the monodromy series needs t > 0")
    target = Fraction(1, 100)
    j = 1
    while not 97 * t * (4 * t) ** j / (1 - 4 * t) < target:
        j += 1
    return j


def margin_record(polys, t):
    """The margin dictionary of section 4."""
    P_t = p_eval(polys["P"], t)
    G_t = p_eval(polys["G"], t)
    cost_t = p_eval(polys["relator_cost"], t)
    t_sq = t * t
    lower_bound = 3 * t * (1 + t) * (1 + Fraction(3, 50)) ** 2
    expression = 1 - P_t + cost_t + Fraction(1, 100) + Fraction(1, 100)
    j_min = monodromy_j_min(t)
    return {
        "t": rat(t),
        "four_t_lt_1": 4 * t < 1,
        "t_sq": rat(t_sq),
        "t_sq_gt_3_50": t_sq > Fraction(3, 50),
        "G": rat(G_t),
        "lower_bound": rat(lower_bound),
        "lower_bound_below_G": lower_bound < G_t,
        "paper_lower_bound": lower_bound == Fraction(102817827, 100000000),
        "lower_bound_gt_257_250": lower_bound > Fraction(257, 250),
        "G_gt_257_250": G_t > Fraction(257, 250),
        "expression": rat(expression),
        "expression_eq_1_minus_G_plus_1_50": expression == 1 - G_t + Fraction(1, 50),
        "expression_lt_minus_1_125": expression < Fraction(-1, 125),
        "margin_G_minus_257_250": rat(G_t - Fraction(257, 250)),
        "margin_G_minus_51_50": rat(G_t - Fraction(51, 50)),
        "margin_lower_bound_minus_257_250": rat(lower_bound - Fraction(257, 250)),
        "margin_t_sq_minus_3_50": rat(t_sq - Fraction(3, 50)),
        "monodromy_J_min": j_min,
    }


MARGIN_BOOLEANS = (
    "four_t_lt_1",
    "t_sq_gt_3_50",
    "lower_bound_below_G",
    "paper_lower_bound",
    "lower_bound_gt_257_250",
    "G_gt_257_250",
    "expression_eq_1_minus_G_plus_1_50",
    "expression_lt_minus_1_125",
)

SCALE = 10 ** 12
DIGITS = 12


def decimal_bracket(f, c, scale=SCALE, digits=DIGITS):
    """Largest k with 0 <= k < scale/4 and f(k/scale) < c, for increasing f.

    The bracket exists only when f(0) < c <= f(1/4); otherwise the result is
    None.  k/scale = 0.d1 d2 ... d12 is found one decimal digit at a time,
    trying the digits 0..9 in order and keeping the largest one that still
    gives a value inside [0, 1/4) with f < c.  The result is then verified:
    f(k/scale) < c <= f((k+1)/scale).
    """
    if 10 ** digits != scale or scale % 4 != 0:
        raise ValueError("scale must be 10^digits and divisible by 4")
    if not (f(Fraction(0)) < c <= f(Fraction(1, 4))):
        return None

    def admissible(k):
        return 4 * k < scale and f(Fraction(k, scale)) < c

    k = 0
    place = scale // 10
    for _ in range(digits):
        best = 0
        for digit in range(10):
            if admissible(k + digit * place):
                best = digit
            else:
                break
        k += best * place
        place //= 10
    # Verification: f(k/s) < c <= f((k+1)/s), with k inside [0, s/4).
    if not (0 <= k and 4 * k < scale
            and f(Fraction(k, scale)) < c <= f(Fraction(k + 1, scale))):
        raise RuntimeError("decimal bracket fails f(k/s) < c <= f((k+1)/s)")
    return k


def threshold_record(polys):
    """The thresholds dictionary of section 5."""
    G = polys["G"]
    G_increasing = all(c >= 0 for c in G) and len(G) > 1 and G[1] > 0

    def g_of(x):
        return p_eval(G, x)

    def bound_route(x):
        return 3 * x * (1 + x) * Fraction(53, 50) ** 2

    def square(x):
        return x * x

    brackets = {
        "G_eq_1": decimal_bracket(g_of, Fraction(1)),
        "G_eq_51_50": decimal_bracket(g_of, Fraction(51, 50)),
        "G_eq_257_250": decimal_bracket(g_of, Fraction(257, 250)),
        "bound_route": decimal_bracket(bound_route, Fraction(257, 250)),
        "t_sq_eq_3_50": decimal_bracket(square, Fraction(3, 50)),
    }
    paper_t = Fraction(49, 200)
    paper_t_inside = all(
        k is not None and paper_t > Fraction(k + 1, SCALE)
        for k in brackets.values()
    )
    record = {
        "scale": SCALE,
        "G_quarter": rat(g_of(Fraction(1, 4))),
        "G_increasing": G_increasing,
        "paper_t_inside": paper_t_inside,
    }
    record.update(brackets)
    return record


# ---------------------------------------------------------------------------
# Section 6: counts in lattice coordinates.
# ---------------------------------------------------------------------------


def lattice_points(n):
    """All points (x, y) mod n, meaning (x + y omega)/n in E."""
    return [(x, y) for x in range(n) for y in range(n)]


def times_omega(p, n):
    """Multiplication by omega: (x, y) -> (-y, x - y)."""
    return ((-p[1]) % n, (p[0] - p[1]) % n)


def negate(p, n):
    return ((-p[0]) % n, (-p[1]) % n)


def negation_orbits(points, n):
    """Number of orbits of negation on a negation-stable set of points."""
    point_set = set(points)
    for p in point_set:
        if negate(p, n) not in point_set:
            raise RuntimeError("set is not stable under negation")
    return len({frozenset({p, negate(p, n)}) for p in point_set})


def counts_record(quotient_rank):
    """The counts dictionary of section 6."""
    rank_F = 7
    index_K = 16
    punctures = 6
    euler_T = 0 - punctures
    euler_cover = index_K * euler_T

    n6 = 6
    two_torsion_6 = [p for p in lattice_points(n6)
                     if (2 * p[0]) % n6 == 0 and (2 * p[1]) % n6 == 0]
    fixed_by_omega_6 = [p for p in lattice_points(n6) if times_omega(p, n6) == p]
    excluded_points = negation_orbits(set(two_torsion_6) | set(fixed_by_omega_6), n6)

    n8 = 8
    nonzero_two_torsion_8 = [p for p in lattice_points(n8)
                             if (2 * p[0]) % n8 == 0 and (2 * p[1]) % n8 == 0
                             and p != (0, 0)]
    collisions = 0
    for e in nonzero_two_torsion_8:
        fiber = [p for p in lattice_points(n8)
                 if ((4 * p[0]) % n8, (4 * p[1]) % n8) == e]
        collisions += negation_orbits(fiber, n8)

    shift_classes = sorted(
        [(-x) % 4, (-y) % 4]
        for x in range(4)
        for y in range(4)
        if not (x % 2 == 0 and y % 2 == 0)
    )

    return {
        "rank_F": rank_F,
        "index_K": index_K,
        "schreier_rank_K": 1 + index_K * (rank_F - 1),
        "euler_T": euler_T,
        "punctures_cover": index_K * punctures,
        "euler_cover": euler_cover,
        "rank_from_euler": 1 - euler_cover,
        "markings": 3 * index_K,
        "rank_Pi": 3 * index_K - 1,
        "rank_L": 3 * index_K,
        "rank_Pi_pair": quotient_rank,
        "excluded_points": excluded_points,
        "rank_Gamma": excluded_points - 1,
        "collisions": collisions,
        "shift_classes": shift_classes,
    }


# ---------------------------------------------------------------------------
# Summary, checks and output.
# ---------------------------------------------------------------------------


def build_summary(control=None, classes_override=None):
    """Compute the summary dictionary, with one input changed by `control`.

    `classes_override` replaces the class list (for tests only; the command
    line never sets it).
    """
    if control is not None and control not in CONTROLS:
        raise ValueError("unknown negative control %r" % (control,))
    class_list = list(ODD_CLASSES if classes_override is None else classes_override)
    if control == "even-shift":
        class_list.append((2, 0))
    pairs = ODD_PAIRS if control == "odd-complement" else EVEN_PAIRS
    d_no_shift = control == "d-no-shift"
    if control == "t-quarter":
        t = Fraction(1, 4)
    elif control == "t-6-25":
        t = Fraction(6, 25)
    else:
        t = Fraction(49, 200)
    active = [0, 1] if control == "drop-block" else [0, 1, 2]

    classes = [class_record(b, pairs, d_no_shift) for b in class_list]
    assembly = assembly_record(classes, pairs, active)
    polys = polynomial_record(assembly)
    return {
        "schema": SCHEMA,
        "classes": classes,
        "assembly": assembly,
        "polynomials": polys,
        "margin": margin_record(polys, t),
        "thresholds": threshold_record(polys),
        "counts": counts_record(assembly["quotient_rank"]),
    }


def evaluate_checks(summary):
    """List of (passed, text) pairs, one per check."""
    checks = []
    for record in summary["classes"]:
        failed = class_failures(record)
        text = ("class b = (%d,%d): sigma is an involution reversing both shifts "
                "and raising weight, d matches eq:frattini-differential with "
                "d^2 = 0, 8 free pairs, rank(sigma + id) = 8, and each of the "
                "two complements (v in xi, eta, xi + eta without u) is "
                "homogeneous with ranks 8/8/16, ker d = im d = dC, "
                "leading terms dC, rank(C, sigma C) = 16 and relators spanning "
                "im(sigma + id)" % tuple(record["b"]))
        if failed:
            text += " [failed: %s]" % "; ".join(failed)
        checks.append((not failed, text))

    # Revision 3: class coverage, against a list written out independently
    # of the class list used to build the records.
    record_bs = [list(record["b"]) for record in summary["classes"]]
    checks.append((record_bs == CONVENTIONAL_ODD_CLASSES,
                   "coverage: the per-class records are the 12 odd classes in the "
                   "conventional order (got %d records)" % len(record_bs)))
    lattice_set = {tuple(b) for b in summary["counts"]["shift_classes"]}
    checks.append(({tuple(b) for b in record_bs} == lattice_set,
                   "coverage: the set of record classes equals the lattice shift classes -2v"))

    asm = summary["assembly"]
    checks.append((asm["relators"] == 24,
                   "assembly: relators = 24 (got %d)" % asm["relators"]))
    checks.append((asm["global_rank"] == 48,
                   "assembly: global rank of g, sigma(g) = 48 (got %d)" % asm["global_rank"]))
    checks.append((asm["quotient_rank"] == 24,
                   "assembly: Frattini rank of L modulo the selected relators = 24 (got %d)"
                   % asm["quotient_rank"]))
    checks.append((asm["involution_quotient_rank"] == 24,
                   "assembly: involution quotient rank (worst case over classes) = 24 (got %d)"
                   % asm["involution_quotient_rank"]))
    mismatched = [
        "(%d,%d) v=%d: %d vs %d" % (record["b"][0], record["b"][1], entry["v"],
                                    entry["rank_relators"], record["rank_sigma_plus_id"])
        for record in summary["classes"]
        for entry in record["complements"]
        if entry["rank_relators"] != record["rank_sigma_plus_id"]
    ]
    checks.append((not mismatched,
                   "assembly: for each choice (b, v), rank of the selected relators = "
                   "rank(sigma + id), so the selected and full quotients agree"
                   + (" [mismatch: %s]" % "; ".join(mismatched) if mismatched else "")))

    pol = summary["polynomials"]
    checks.append((pol["P"] == pol["P_closed"],
                   "polynomials: P = 3t(1+t+t^2+t^3)^2 (P = %s)" % pol["P"]))
    checks.append((pol["G"] == pol["G_closed"],
                   "polynomials: G = 3t(1+t)(1+t^2)^2 (G = %s)" % pol["G"]))
    checks.append((pol["block_identity"] is True,
                   "polynomials: t(1+t^2)(1+t+t^2+t^3) = t(1+t)(1+t^2)^2"))
    checks.append((pol["P_eq_1_plus_t_G"] is True, "polynomials: P = (1+t)G"))
    checks.append((pol["net_eq_G"] is True, "polynomials: P - relator_cost = G"))

    mar = summary["margin"]
    texts = {
        "four_t_lt_1": "margin: 4t < 1 at t = %s" % mar["t"],
        "t_sq_gt_3_50": "margin: t^2 = %s > 3/50" % mar["t_sq"],
        "lower_bound_below_G": "margin: lower bound %s < G(t) = %s" % (mar["lower_bound"], mar["G"]),
        "paper_lower_bound": "margin: lower bound = 102817827/100000000",
        "lower_bound_gt_257_250": "margin: lower bound > 257/250",
        "G_gt_257_250": "margin: G(t) > 257/250",
        "expression_eq_1_minus_G_plus_1_50": "margin: 1 - P + cost + 1/100 + 1/100 = 1 - G + 1/50",
        "expression_lt_minus_1_125": "margin: expression %s < -1/125" % mar["expression"],
    }
    for key in MARGIN_BOOLEANS:
        checks.append((mar[key] is True, texts[key]))
    checks.append((mar["monodromy_J_min"] is not None,
                   "margin: monodromy cost < 1/100 from J = %s" % (mar["monodromy_J_min"],)))

    thr = summary["thresholds"]
    bracket_keys = ("G_eq_1", "G_eq_51_50", "G_eq_257_250", "bound_route", "t_sq_eq_3_50")
    missing = [key for key in bracket_keys if thr[key] is None]
    checks.append((thr["G_increasing"] is True,
                   "thresholds: G has nonnegative coefficients and positive t coefficient"))
    checks.append((not missing,
                   "thresholds: all five brackets exist, f(0) < c <= f(1/4)"
                   + (" [missing: %s]" % ", ".join(missing) if missing else "")))
    checks.append((thr["paper_t_inside"] is True,
                   "thresholds: 49/200 lies above all five root brackets "
                   "(G=1: %s, G=51/50: %s, G=257/250: %s, bound route: %s, t^2=3/50: %s; scale 10^12)"
                   % tuple(thr[key] for key in bracket_keys)))

    cnt = summary["counts"]
    checks.append((cnt["schreier_rank_K"] == 97,
                   "counts: Schreier rank of K = %d (want 97)" % cnt["schreier_rank_K"]))
    checks.append((cnt["rank_from_euler"] == 97,
                   "counts: rank of K from the Euler characteristic = %d (want 97)" % cnt["rank_from_euler"]))
    checks.append((cnt["rank_Pi"] == 47, "counts: rank of Pi = %d (want 47)" % cnt["rank_Pi"]))
    checks.append((cnt["rank_Pi_pair"] == 24,
                   "counts: Frattini rank of L modulo the selected relators = %d, "
                   "compared with the geometric rank 24 of Pi_pair" % cnt["rank_Pi_pair"]))
    checks.append((cnt["excluded_points"] == 5,
                   "counts: excluded parameter points = %d (want 5)" % cnt["excluded_points"]))
    checks.append((cnt["rank_Gamma"] == 4, "counts: rank of Gamma = %d (want 4)" % cnt["rank_Gamma"]))
    checks.append((cnt["collisions"] == 24,
                   "counts: marking collisions = %d (want 24)" % cnt["collisions"]))
    checks.append((cnt["shift_classes"] == CONVENTIONAL_ODD_CLASSES,
                   "counts: the shift classes -2v are exactly the 12 odd classes"))
    return checks


def serialize(summary):
    return json.dumps(summary, sort_keys=True, separators=(",", ":")).encode()


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--negative-control", choices=CONTROLS, default=None)
    parser.add_argument("--summary-json", metavar="PATH", default=None)
    args = parser.parse_args(argv)

    summary = build_summary(args.negative_control)
    checks = evaluate_checks(summary)
    payload = serialize(summary)
    digest = hashlib.sha256(payload).hexdigest()
    if args.summary_json is not None:
        with open(args.summary_json, "wb") as handle:
            handle.write(payload)

    lines = []
    if args.negative_control is not None:
        lines.append("negative control: %s" % args.negative_control)
    for passed, text in checks:
        lines.append(("ok: " if passed else "FAIL: ") + text)
    lines.append("summary_sha256 = %s" % digest)
    holds = all(passed for passed, _ in checks)
    lines.append("RESULT: holds" if holds else "RESULT: fails")
    sys.stdout.write("\n".join(lines) + "\n")
    sys.stdout.flush()
    return 0 if holds else 1


if __name__ == "__main__":
    try:
        status = main(sys.argv[1:])
    except SystemExit:
        raise
    except Exception:  # unexpected error: never report a RESULT
        traceback.print_exc()
        sys.exit(2)
    sys.exit(status)
