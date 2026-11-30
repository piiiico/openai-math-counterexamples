#!/usr/bin/env python3
"""Exact checks for the finite design data of row 197 (torsion-free paper).

Target: ``sections/random.tex`` lines 14-221 of *A Torsion-Free Group Algebra
That Is Not Directly Finite* (openai/math at fd4aeeb2ee4f, 4 October 2026).

The script builds PG(2,128) as the Singer difference set of F_{2^21} over
F_{2^7}, the seven extra letters with the Fano-complement family, one explicit
type table for m = 13, and then checks prop:types, eq:extra-counts,
eq:turn-count (with explicit error constants) and the two row bounds of
lem:word-decay (with explicit lambda, h0 and a Perron-root enclosure).  All
decisions use int and Fraction arithmetic.  Standard library only.

Usage:
    python3 check.py                                  # RESULT: holds, exit 0
    python3 check.py --negative-control NAME          # RESULT: fails, exit 1
    python3 check.py --summary-json PATH              # also write the hashed bytes
"""

import argparse
import hashlib
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction

Q = 128
V = Q * Q + Q + 1
NUM_EXTRA = 7
ALPHABET = V + NUM_EXTRA
P = Fraction(Q + 1, V)
DEFAULT_M = 13

FIELD_DEGREE = 21
MODULUS = (1 << 21) | (1 << 2) | 1          # x^21 + x^2 + 1 over F_2
GROUP_ORDER = (1 << FIELD_DEGREE) - 1       # 2097151 = 7^2 * 127 * 337
GROUP_PRIME_FACTORS = (7, 127, 337)
SUBFIELD_DEGREE = 7                         # F_128 inside F_{2^21}

FULL_EXTRA = (1 << NUM_EXTRA) - 1
SCHEMA = "family197-torsion-free-design/1"
WRITTEN_TURN_BOUND = 4 * (Q + 1) + (Q + 1) * P   # 8537349/16513
PERRON_SCALE = 10 ** 12

CONTROLS = ("six-extras-root", "fano-lines", "m-3-mod-4", "f-one",
            "perturbed-singer")

# Canonical summary hash; the independent implementation reproduces it.
EXPECTED_SUMMARY_SHA256 = (
    "1dbf3f357c734da667bd050da1534363d35c7af0bd9c2cf51629c90fa47e5318")


# --------------------------------------------------------------------------
# Small utilities


def frac_str(x):
    x = Fraction(x)
    return f"{x.numerator}/{x.denominator}"


def histogram(values):
    """Sorted [value, multiplicity] pairs of an iterable of ints."""
    return [[k, c] for k, c in sorted(Counter(values).items())]


def popcount(x):
    return bin(x).count("1")


class Report:
    """Collects named checks; prints one deterministic line per check."""

    def __init__(self, stream=None):
        self.results = []
        self.stream = stream

    def check(self, name, condition):
        ok = bool(condition)
        self.results.append((name, ok))
        if self.stream is not None:
            print(("ok: " if ok else "FAIL: ") + name, file=self.stream)
        return ok

    @property
    def all_ok(self):
        return all(ok for _, ok in self.results)

    def failed(self):
        return [name for name, ok in self.results if not ok]


# --------------------------------------------------------------------------
# F_{2^21} and the Singer difference set


def gf_reduce(x):
    while x.bit_length() > FIELD_DEGREE:
        x ^= MODULUS << (x.bit_length() - FIELD_DEGREE - 1)
    return x


def gf_mul(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        b >>= 1
    return gf_reduce(result)


def gf_pow(a, e):
    result = 1
    while e:
        if e & 1:
            result = gf_mul(result, a)
        a = gf_mul(a, a)
        e >>= 1
    return result


_SPREAD = [0] * 256
for _byte in range(256):
    _s = 0
    for _bit in range(8):
        if _byte >> _bit & 1:
            _s |= 1 << (2 * _bit)
    _SPREAD[_byte] = _s


def gf_square(a):
    """Squaring in characteristic two spreads the bits, then reduces."""
    spread = 0
    shift = 0
    while a:
        spread |= _SPREAD[a & 0xFF] << shift
        a >>= 8
        shift += 16
    return gf_reduce(spread)


def relative_trace(y):
    """Trace from F_{2^21} to F_{2^7}: y + y^(2^7) + y^(2^14)."""
    total = y
    z = y
    for _ in range(FIELD_DEGREE // SUBFIELD_DEGREE - 1):
        for _ in range(SUBFIELD_DEGREE):
            z = gf_square(z)
        total ^= z
    return total


def order_of_x():
    """Exact multiplicative order of x, using the factorization of 2^21 - 1."""
    if gf_pow(2, GROUP_ORDER) != 1:
        return None
    order = GROUP_ORDER
    for prime in GROUP_PRIME_FACTORS:
        while order % prime == 0 and gf_pow(2, order // prime) == 1:
            order //= prime
    return order


def singer_set():
    """D0 = {i in [0, v) : Tr(x^i) = 0}."""
    members = []
    y = 1
    for i in range(V):
        if relative_trace(y) == 0:
            members.append(i)
        y <<= 1
        if y >> FIELD_DEGREE:
            y ^= MODULUS
    return members


def perturb(members):
    """The perturbed-singer control: move the largest element."""
    present = set(members)
    top = max(members)
    replacement = (top + 1) % V
    if replacement in present:
        replacement = min(r for r in range(V) if r not in present)
    return sorted((present - {top}) | {replacement})


def difference_counts(members):
    """r[d] = number of ordered pairs (a, b) in D0^2 with a - b = d mod v."""
    r = [0] * V
    for a in members:
        for b in members:
            r[(a - b) % V] += 1
    return r


def plane_data(members, report):
    """Lines L_j = D0 + j.  Two lines L_i, L_j meet in r[j - i] points, and two
    points a, b lie on r[a - b] common lines, so a perfect difference set gives
    the projective-plane axioms (see PROOF.md)."""
    r = difference_counts(members)
    line_size = len(set(members))
    point_degree = [0] * V
    for j in range(V):
        for d in members:
            point_degree[(d + j) % V] += 1
    nonzero = sorted(set(r[1:]))
    report.check("Singer set has q+1 = 129 distinct elements",
                 line_size == Q + 1 and len(members) == Q + 1)
    report.check("every nonzero residue mod v is a difference of D0 exactly once",
                 r[0] == len(members) and nonzero == [1])
    report.check("every line has 129 points",
                 line_size == Q + 1)
    report.check("every point lies on 129 lines",
                 sorted(set(point_degree)) == [Q + 1])
    return {
        "line_size": line_size,
        "point_degree": (point_degree[0] if len(set(point_degree)) == 1
                         else sorted(set(point_degree))),
        "distinct_line_intersection_sizes": nonzero,
        "distinct_point_pair_line_counts": nonzero,
    }


# --------------------------------------------------------------------------
# Fano plane and its complements


def fano_lines():
    return [sorted({k % 7, (k + 1) % 7, (k + 3) % 7}) for k in range(7)]


def mask_of(letters):
    out = 0
    for k in letters:
        out |= 1 << k
    return out


def fano_data(parts, report):
    """parts: the seven extra parts D_k (as sorted lists)."""
    masks = [mask_of(d) for d in parts]
    sizes = sorted({len(d) for d in parts})
    inter = sorted({popcount(masks[i] & masks[j])
                    for i in range(7) for j in range(7) if i != j})
    letter_deg = sorted({sum(1 for mk in masks if mk >> e & 1)
                         for e in range(NUM_EXTRA)})
    pair_deg = sorted({sum(1 for mk in masks if mk >> e & 1 and mk >> f & 1)
                       for e in range(NUM_EXTRA) for f in range(e + 1, NUM_EXTRA)})
    lines = fano_lines()
    line_masks = [mask_of(line) for line in lines]
    fano_ok = (
        all(len(line) == 3 for line in lines)
        and all(sum(1 for lm in line_masks if lm >> e & 1 and lm >> f & 1) == 1
                for e in range(7) for f in range(e + 1, 7)))
    report.check("Fano lines {k,k+1,k+3} mod 7 form a 2-(7,3,1) design", fano_ok)
    report.check("each member of the extra family has 4 elements", sizes == [4])
    report.check("distinct members meet in exactly 2 elements", inter == [2])
    report.check("each extra letter lies in exactly 4 members", letter_deg == [4])
    report.check("each pair of extra letters lies in exactly 2 members",
                 pair_deg == [2])
    return {
        "lines": lines,
        "complements": [sorted(d) for d in parts],
        "complement_sizes": sizes,
        "distinct_complement_intersection_sizes": inter,
        "letter_degrees": letter_deg,
        "pair_degrees": pair_deg,
    }


# --------------------------------------------------------------------------
# Counts a_m, b_m and the demand bound


def extra_counts(m):
    a = Fraction((Q + 1) * m - 1, 4)
    b = Fraction((Q + 1) * (m - 1), 4)
    return a, b


def ceil_div(x, y):
    return -((-x) // y)


def paper_demand_bound_holds(m):
    a, b = extra_counts(m)
    a, b = int(a), int(b)
    return (7 * ceil_div(a, V) + 1 < m - 1) and (7 * ceil_div(b, V) < m - 1)


def counts_data(m, report):
    integral = sorted(r for r in range(4)
                      if all(x.denominator == 1 for x in extra_counts(r + 4)))
    report.check("a_m and b_m are integers exactly when m = 1 mod 4",
                 integral == [1])
    a, b = extra_counts(m)
    ok = report.check(f"a_m and b_m are integers at m = {m}",
                      a.denominator == 1 and b.denominator == 1)
    report.check("demand coefficient 7(q+1)/(4v) = 903/66052 < 1",
                 Fraction(7 * (Q + 1), 4 * V) == Fraction(903, 66052)
                 and Fraction(7 * (Q + 1), 4 * V) < 1)
    candidates = [k for k in range(1, 20001, 4) if paper_demand_bound_holds(k)]
    least = candidates[0]
    report.check("paper demand bound holds for every m = 1 mod 4 in [least, 20000]",
                 candidates == list(range(least, 20001, 4)))
    return ok, {"integral_residues_mod_4": integral,
                "least_m_paper_demand_bound": least}


# --------------------------------------------------------------------------
# Type table


def build_assignment(m, parts, root_mask):
    """Return per-class nonempty extra parts for A and B.

    A: the i-th vertex with extra part D_k sits in class (k*a + i) mod v;
       x_A (extra part root_mask) sits in class (7a) mod v.
    B: the i-th vertex with extra part D_k sits in class (k*b + i) mod v.
    """
    a, b = (int(x) for x in extra_counts(m))
    masks = [mask_of(d) for d in parts]
    cls_a = {}
    cls_b = {}
    for k, mk in enumerate(masks):
        for i in range(a):
            j = (k * a + i) % V
            cls_a.setdefault(j, Counter())[mk] += 1
        for i in range(b):
            j = (k * b + i) % V
            cls_b.setdefault(j, Counter())[mk] += 1
    root_class = (7 * a) % V
    cls_a.setdefault(root_class, Counter())[root_mask] += 1
    return cls_a, cls_b, root_class


def full_classes(nonempty, size):
    """Per-class list of (mask, count) including the empty extra part."""
    out = {}
    for j, counter in nonempty.items():
        used = sum(counter.values())
        items = list(counter.items())
        if size - used > 0:
            items.append((0, size - used))
        out[j] = items
    return out


def type_totals(nonempty, size):
    totals = Counter()
    used_total = 0
    for counter in nonempty.values():
        for mk, c in counter.items():
            totals[mk] += c
            used_total += c
    totals[0] += V * size - used_total
    return totals


def same_class_products(classes_x, classes_y, size_x, size_y):
    """S[(X, Y)] = sum over classes j of c_x(j, X) c_y(j, Y), including the
    empty extra part.  Classes absent from a dict hold only empty parts."""
    out = Counter()
    keys = set(classes_x) | set(classes_y)
    for j in keys:
        items_x = classes_x.get(j, [(0, size_x)])
        items_y = classes_y.get(j, [(0, size_y)])
        for mx, cx in items_x:
            for my, cy in items_y:
                out[(mx, my)] += cx * cy
    plain = V - len(keys)
    if plain and size_x and size_y:
        out[(0, 0)] += plain * size_x * size_y
    return out


def pair_histogram(classes_x, classes_y, totals_x, totals_y, size_x, size_y,
                   line_size, meet):
    same = same_class_products(classes_x, classes_y, size_x, size_y)
    hist = Counter()
    for mx, nx in totals_x.items():
        for my, ny in totals_y.items():
            s = same.get((mx, my), 0)
            inter = popcount(mx & my)
            if s:
                hist[line_size + inter] += s
            if nx * ny - s:
                hist[meet + inter] += nx * ny - s
    return [[k, c] for k, c in sorted(hist.items()) if c]


def types_data(m, members, parts, root_mask, plane, report, assignment=None):
    """prop:types for the type table; `assignment` overrides build_assignment
    (used by the tests to feed deliberately unbalanced tables)."""
    a, b = (int(x) for x in extra_counts(m))
    size_a, size_b = m, m - 1
    if assignment is None:
        assignment = build_assignment(m, parts, root_mask)
    cls_a, cls_b, root_class = assignment
    report.check("type table entries are valid: classes in Z_v, nonempty extra parts,"
                 " positive multiplicities",
                 all(0 <= j < V and all(0 < mk <= FULL_EXTRA and c >= 1
                                        for mk, c in counter.items())
                     for table in (cls_a, cls_b) for j, counter in table.items()))
    demand_a = max(sum(c.values()) for c in cls_a.values())
    demand_b = max(sum(c.values()) for c in cls_b.values()) if cls_b else 0
    report.check("type table fits: class demand <= class size in A and B",
                 demand_a <= size_a and demand_b <= size_b)
    # read the spread off the table itself, class by class
    spread_ok = True
    for nonempty, total in ((cls_a, a), (cls_b, b)):
        for mk in {mask_of(d) for d in parts}:
            per_class = [0] * V
            for j, counter in nonempty.items():
                per_class[j] = counter.get(mk, 0)
            spread_ok = (spread_ok and sum(per_class) == total
                         and max(per_class) - min(per_class) <= 1)
    report.check("each D_k has a_m (A) or b_m (B) vertices, spread over the classes"
                 " with counts differing by <= 1", spread_ok)
    line_size = plane["line_size"]
    meet = plane["distinct_line_intersection_sizes"][0]

    # label balance, exhaustive over all 16520 letters
    count = {"A": [0] * ALPHABET, "B": [0] * ALPHABET}
    for y_name, nonempty, size in (("A", cls_a, size_a), ("B", cls_b, size_b)):
        arr = count[y_name]
        for j in range(V):
            for d in members:
                arr[(d + j) % V] += size
        for counter in nonempty.values():
            for mk, c in counter.items():
                for e in range(NUM_EXTRA):
                    if mk >> e & 1:
                        arr[V + e] += c
    target_a = V * m * P
    target_b = (V * m - V) * P
    report.check("label balance in A: every letter occurs |A|p = (q+1)m times",
                 set(count["A"]) == {target_a})
    report.check("label balance in B: every letter occurs |B|p = (q+1)(m-1) times",
                 set(count["B"]) == {target_b})

    # sizes
    sizes = {}
    for y_name, nonempty, size in (("A", cls_a, size_a), ("B", cls_b, size_b)):
        hist = Counter()
        for mk, c in type_totals(nonempty, size).items():
            if c:
                hist[line_size + popcount(mk)] += c
        sizes[y_name] = [[k, c] for k, c in sorted(hist.items())]
    all_sizes = {k for y in sizes.values() for k, _ in y}
    report.check("129 <= |S_x| <= 136 at every vertex, sizes exactly {129, 133, 136}",
                 all_sizes == {129, 133, 136})
    root_size = line_size + popcount(root_mask)
    report.check("|S_{x_A}| is even", root_size % 2 == 0)

    # pair intersections, all ordered pairs, by type-class combinatorics
    full_a = full_classes(cls_a, size_a)
    full_b = full_classes(cls_b, size_b)
    tot_a = type_totals(cls_a, size_a)
    tot_b = type_totals(cls_b, size_b)
    aa = pair_histogram(full_a, full_a, tot_a, tot_a, size_a, size_a,
                        line_size, meet)
    ab = pair_histogram(full_a, full_b, tot_a, tot_b, size_a, size_b,
                        line_size, meet)
    even_aa = [[k, c] for k, c in aa if k % 2 == 0]
    report.check("AA: |S_x cap S_x'| odd for all ordered pairs except (x_A, x_A)",
                 even_aa == [[root_size, 1]] and tot_a[root_mask] == 1)
    report.check("AB: |S_x cap S_y| odd for all x in A, y in B",
                 all(k % 2 == 1 for k, _ in ab))
    report.check("pair histograms count every ordered pair",
                 sum(c for _, c in aa) == (V * m) ** 2
                 and sum(c for _, c in ab) == (V * m) * (V * (m - 1)))
    data = {
        "label_count_histogram": {
            "A": histogram(int(x) for x in count["A"]),
            "B": histogram(int(x) for x in count["B"])},
        "size_histogram": sizes,
        "pair_intersection_histogram": {"AA": aa, "AB": ab},
        "max_class_demand": {"A": demand_a, "B": demand_b},
    }
    return data, (cls_a, cls_b, size_a, size_b, root_class)


# --------------------------------------------------------------------------
# Turn counts


def turns_data(m, members, plane, assignment, report):
    cls_a, cls_b, size_a, size_b, _ = assignment
    n = V * m
    a, b = (int(x) for x in extra_counts(m))
    meet = plane["distinct_point_pair_line_counts"][0]
    main_pp = n * P * Fraction(1, Q + 1)
    main_pe = n * P * P
    main_ee = n * P * Fraction(1, 2)
    out = {"ordinary_ordinary": {}, "ordinary_extra_histogram": {},
           "extra_extra_histogram": {}, "error_range": {}}
    for y_name, nonempty, size in (("A", cls_a, size_a), ("B", cls_b, size_b)):
        pp = meet * size
        errors = [pp - main_pp]
        pe_hist = Counter()
        for e in range(NUM_EXTRA):
            arr = [0] * V
            for j, counter in nonempty.items():
                c = sum(cnt for mk, cnt in counter.items() if mk >> e & 1)
                if c:
                    for d in members:
                        arr[(d + j) % V] += c
            pe_hist.update(arr)
        errors.append(min(pe_hist) - main_pe)
        errors.append(max(pe_hist) - main_pe)
        ee = []
        for e in range(NUM_EXTRA):
            for f in range(NUM_EXTRA):
                if e != f:
                    ee.append(sum(cnt for counter in nonempty.values()
                                  for mk, cnt in counter.items()
                                  if mk >> e & 1 and mk >> f & 1))
        errors.extend(x - main_ee for x in ee)
        out["ordinary_ordinary"][y_name] = pp
        out["ordinary_extra_histogram"][y_name] = [
            [k, c] for k, c in sorted(pe_hist.items())]
        out["extra_extra_histogram"][y_name] = histogram(ee)
        out["error_range"][y_name] = [frac_str(min(errors)), frac_str(max(errors))]
        report.check(f"turn counts in {y_name}: |count - n p w| <= 4(q+1)+(q+1)p",
                     max(abs(x) for x in errors) <= WRITTEN_TURN_BOUND)
    report.check("both-ordinary turns: m in A and m-1 in B",
                 out["ordinary_ordinary"] == {"A": m, "B": m - 1})
    report.check("both-extra turns: 2a_m+1 = np/2+1/2 in A, 2b_m = (n-v)p/2 in B",
                 out["extra_extra_histogram"]["A"] == [[2 * a + 1, 42]]
                 and out["extra_extra_histogram"]["B"] == [[2 * b, 42]]
                 and 2 * a + 1 == n * P / 2 + Fraction(1, 2)
                 and 2 * b == (n - V) * P / 2)
    report.check("extra letter totals: 4a_m+1 = (q+1)m and 4b_m = (q+1)(m-1)",
                 4 * a + 1 == (Q + 1) * m and 4 * b == (Q + 1) * (m - 1))
    out["written_bound"] = frac_str(WRITTEN_TURN_BOUND)
    return out


# --------------------------------------------------------------------------
# Word decay


def partner(t):
    """The fixed-point-free involution on T = points 0..v-1, extras v..v+6."""
    if t >= V:
        return t - V
    if t < NUM_EXTRA:
        return V + t
    return t + 1 if (t - NUM_EXTRA) % 2 == 0 else t - 1


def is_extra(t):
    return t >= V


def weight(t_bar_extra, u_extra):
    if not t_bar_extra and not u_extra:
        return Fraction(1, Q + 1)
    if t_bar_extra and u_extra:
        return Fraction(1, 2)
    return P


def letter_class(t):
    """0 = extra letters, 1 = points paired with extras, 2 = other points."""
    if is_extra(t):
        return 0
    return 1 if is_extra(partner(t)) else 2


def sturm_sign_changes(seq, x):
    signs = []
    for poly in seq:
        val = Fraction(0)
        for c in poly:
            val = val * x + c
        if val:
            signs.append(val > 0)
    return sum(1 for s, t in zip(signs, signs[1:]) if s != t)


def poly_rem(num, den):
    num = list(num)
    while len(num) >= len(den):
        if num[0] == 0:
            num.pop(0)
            continue
        factor = num[0] / den[0]
        for i in range(len(den)):
            num[i] -= factor * den[i]
        num.pop(0)
    while num and num[0] == 0:
        num.pop(0)
    return num


def sturm_sequence(poly):
    deriv = [c * (len(poly) - 1 - i) for i, c in enumerate(poly[:-1])]
    seq = [poly, deriv]
    while True:
        rem = poly_rem(seq[-2], seq[-1])
        if not rem:
            break
        seq.append([-c for c in rem])
    return seq


def decay_data(f_one, report):
    f = [Fraction(1) if f_one or not is_extra(partner(t)) else Fraction(4)
         for t in range(ALPHABET)]
    sum_f = [Fraction(0), Fraction(0)]       # over ordinary, over extra u
    for u in range(ALPHABET):
        sum_f[1 if is_extra(u) else 0] += f[u]
    class_sizes = [0, 0, 0]
    for u in range(ALPHABET):
        class_sizes[letter_class(u)] += 1
    rows = []
    quotient_rows = {}
    quotient_ok = True
    ord_bound = (Fraction(Q, Q + 1) + 7 * P * P + Fraction(21, (Q + 1) ** 2))
    ext_bound = Fraction(6, 4) + (V + 21) * P * P
    bounds_ok = True
    for t in range(ALPHABET):
        tb = partner(t)
        tbe = is_extra(tb)
        w_ord = weight(tbe, False) ** 2
        w_ext = weight(tbe, True) ** 2
        # sum over all u, then remove the excluded successor u = tbar
        value = w_ord * sum_f[0] + w_ext * sum_f[1] - (w_ext if tbe else w_ord) * f[tb]
        rows.append(value)
        bound = ext_bound if tbe else ord_bound
        if not (value <= bound and bound < f[t]):
            bounds_ok = False
        # quotient row: mass of row t into each class
        masses = [w_ext * class_sizes[0],
                  w_ord * class_sizes[1],
                  w_ord * class_sizes[2]]
        masses[letter_class(tb)] -= w_ext if tbe else w_ord
        key = letter_class(t)
        if key in quotient_rows and quotient_rows[key] != masses:
            quotient_ok = False
        quotient_rows.setdefault(key, masses)
    report.check("row bound (Mf)(t) <= q/(q+1)+7p^2+21/(q+1)^2 < 1 = f(t), tbar ordinary;"
                 " (Mf)(t) <= 6/4+(v+21)p^2 < 4 = f(t), tbar extra; all 16520 rows",
                 bounds_ok)
    ratio = max(rows[t] / f[t] for t in range(ALPHABET))
    report.check("Mf <= lambda f with lambda = max ratio < 1", ratio < 1)
    report.check("lambda equals the paper's ordinary-row bound (attained)",
                 ratio == ord_bound)
    # threshold h0: least h with (4|T|)^2 lambda^(h-2) <= 1
    h0 = None
    if ratio < 1:
        c = (4 * ALPHABET) ** 2
        num, den = ratio.numerator, ratio.denominator
        guess = 2 + math.log(c) / -math.log(num / den)   # only a starting point
        h = max(2, int(guess) - 3)
        while c * num ** (h - 2) > den ** (h - 2):
            h += 1
        while h > 2 and c * num ** (h - 3) <= den ** (h - 3):
            h -= 1
        h0 = h
        report.check("h0 is least: 4|T| lambda^(h-1) <= lambda^(h/2) at h0, not at h0-1",
                     c * num ** (h0 - 2) <= den ** (h0 - 2)
                     and c * num ** (h0 - 3) > den ** (h0 - 3))
    report.check("3-class partition (E, X, R) is equitable for M", quotient_ok)
    bq = [quotient_rows[i] for i in range(3)]
    tr = bq[0][0] + bq[1][1] + bq[2][2]
    minors = (bq[0][0] * bq[1][1] - bq[0][1] * bq[1][0]
              + bq[0][0] * bq[2][2] - bq[0][2] * bq[2][0]
              + bq[1][1] * bq[2][2] - bq[1][2] * bq[2][1])
    det = (bq[0][0] * (bq[1][1] * bq[2][2] - bq[1][2] * bq[2][1])
           - bq[0][1] * (bq[1][0] * bq[2][2] - bq[1][2] * bq[2][0])
           + bq[0][2] * (bq[1][0] * bq[2][1] - bq[1][1] * bq[2][0]))
    charpoly = [Fraction(1), -tr, minors, -det]
    seq = sturm_sequence(charpoly)
    big = Fraction(10 ** 6)

    def roots_above(x):
        return sturm_sign_changes(seq, x) - sturm_sign_changes(seq, big)

    lo, hi = 0, PERRON_SCALE     # invariant: a root above lo/S, none above hi/S
    perron_ok = roots_above(Fraction(0)) >= 1 and roots_above(Fraction(1)) == 0
    while perron_ok and hi - lo > 1:
        mid = (lo + hi) // 2
        if roots_above(Fraction(mid, PERRON_SCALE)) >= 1:
            lo = mid
        else:
            hi = mid
    value_lo = sum(c * Fraction(lo, PERRON_SCALE) ** (3 - i) for i, c in enumerate(charpoly))
    value_hi = sum(c * Fraction(hi, PERRON_SCALE) ** (3 - i) for i, c in enumerate(charpoly))
    perron_ok = (perron_ok and value_lo != 0 and value_hi != 0
                 and (value_lo < 0) != (value_hi < 0)
                 and roots_above(Fraction(lo, PERRON_SCALE)) >= 1
                 and roots_above(Fraction(hi, PERRON_SCALE)) == 0
                 and 1 + max(abs(c) for c in charpoly[1:]) < big)  # Cauchy bound
    report.check("Perron root of the quotient isolated in [k, k+1]/10^12 (Sturm)",
                 perron_ok)
    report.check("Perron root is below lambda", Fraction(hi, PERRON_SCALE) <= ratio)
    row_hist = Counter(rows)
    return {
        "row_value_histogram": [[frac_str(k), c] for k, c in sorted(row_hist.items())],
        "ratio_max": frac_str(ratio),
        "paper_ordinary_bound": frac_str(ord_bound),
        "paper_extra_bound": frac_str(ext_bound),
        "h0": h0,
        "quotient_matrix": [[frac_str(x) for x in row] for row in bq],
        "quotient_charpoly": [frac_str(x) for x in charpoly],
        "perron_floor_1e12": lo,
    }


# --------------------------------------------------------------------------
# Driver


def summary_bytes(summary):
    return json.dumps(summary, sort_keys=True, separators=(",", ":")).encode()


_STDOUT = object()


def run(control=None, stream=_STDOUT, m=None):
    """Run every check.  Returns (report, summary dict)."""
    if stream is _STDOUT:
        stream = sys.stdout
    report = Report(stream)
    if m is None:
        m = 15 if control == "m-3-mod-4" else DEFAULT_M
    lines = fano_lines()
    parts = ([list(line) for line in lines] if control == "fano-lines"
             else [sorted(set(range(7)) - set(line)) for line in lines])
    root_mask = mask_of(range(6)) if control == "six-extras-root" else FULL_EXTRA

    summary = {"schema": SCHEMA}
    order = order_of_x()
    report.check("x has order 2^21-1 in F_2[x]/(x^21+x^2+1)", order == GROUP_ORDER)
    report.check("v = q^2+q+1 = (2^21-1)/(2^7-1) and v-7 is even",
                 V == GROUP_ORDER // (2 ** 7 - 1) and (V - 7) % 2 == 0)
    partners = [partner(t) for t in range(ALPHABET)]
    report.check("t -> tbar is a fixed-point-free involution on T pairing each extra"
                 " with a distinct point",
                 all(partners[t] != t and partners[partners[t]] == t
                     for t in range(ALPHABET))
                 and all(partners[t] < V for t in range(V, ALPHABET)))
    members = singer_set()
    if control == "perturbed-singer":
        members = perturb(members)
    summary["field"] = {"modulus_exponents": [21, 2, 0], "order_of_x": order}
    summary["singer"] = {
        "size": len(members),
        "elements_sha256": hashlib.sha256(
            ",".join(str(i) for i in sorted(members)).encode()).hexdigest()}
    plane = plane_data(members, report)
    summary["plane"] = plane
    summary["fano"] = fano_data(parts, report)
    integral, counts = counts_data(m, report)
    summary["counts"] = counts
    a, b = extra_counts(m)
    summary["parameters"] = {
        "q": Q, "v": V, "extra_letters": NUM_EXTRA, "alphabet_size": ALPHABET,
        "p": frac_str(P), "m": m, "n": V * m, "A_size": V * m,
        "B_size": V * (m - 1),
        "a_m": int(a) if a.denominator == 1 else frac_str(a),
        "b_m": int(b) if b.denominator == 1 else frac_str(b)}
    plane_ok = (plane["distinct_line_intersection_sizes"] == [1]
                and plane["line_size"] == Q + 1)
    if integral and plane_ok:
        types, assignment = types_data(m, members, parts, root_mask, plane, report)
        summary["types"] = types
        summary["turns"] = turns_data(m, members, plane, assignment, report)
    else:
        report.check("type table and turn counts (skipped: prerequisites failed)", False)
    summary["decay"] = decay_data(control == "f-one", report)
    digest = hashlib.sha256(summary_bytes(summary)).hexdigest()
    if control is None and m == DEFAULT_M:
        report.check("summary hash matches the pinned independent hash",
                     digest == EXPECTED_SUMMARY_SHA256)
    if stream is not None:
        print(f"summary_sha256 = {digest}", file=stream)
    return report, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--negative-control", choices=CONTROLS)
    parser.add_argument("--summary-json")
    args = parser.parse_args(argv)
    start = time.time()
    report, summary = run(args.negative_control)
    if args.summary_json:
        with open(args.summary_json, "wb") as handle:
            handle.write(summary_bytes(summary))
    print("RESULT: holds" if report.all_ok else "RESULT: fails")
    print(f"runtime {time.time() - start:.1f} s", file=sys.stderr)
    return 0 if report.all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
