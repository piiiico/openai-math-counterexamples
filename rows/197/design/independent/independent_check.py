#!/usr/bin/env python3
"""Independent exact checker for the section "Types and random matchings".

Target: source/random.tex lines 1-221 (pinned copy of openai/math at
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb), row 197 of the torsion-free paper.

This is the second, independent implementation. It was written from the
task specification and source/random.tex only, without reading check.py.
The two implementations are compared through the SHA-256 hash of one
canonical JSON summary.

Standard library only. Every decision uses exact int or Fraction arithmetic.
Verification logic does not use assert, so the program behaves the same
under python3 -O.

Usage, from the packet directory:

    python3 independent/independent_check.py [--negative-control NAME]
                                             [--summary-json PATH]

Method notes (where this implementation chooses its own route):

* Field F_2[x]/(x^21+x^2+1): elements are 21-bit ints. The order of x is
  computed from a trial-division factorization of 2^21-1, by checking
  x^(2^21-1) = 1 and then removing prime factors while x^(o/r) = 1.
* Trace: Tr(y) = y + y^(2^7) + y^(2^14) is F_2-linear, so Tr(x^j) is
  precomputed for j < 21 and Tr(y) is the XOR over the set bits of y
  (through three 7-bit lookup tables).
* Perfect difference set: counted directly over the 129*128 ordered pairs,
  and again as popcount(L0 & rot(L0, j)) with Python-int bitsets.
* Plane: |L_j cap L_j'| = |L_0 cap L_(j'-j)| by translation. The lines through
  a point P form the bitset rot(N0, P), N0 = bitset of -D0, which gives the
  point degrees and the number of common lines of two points.
* Pair histograms: computed from (line class, extra part) multiplicities.
  Pairs where both extra parts are nonempty are counted by bitset windows
  over the class-difference groups {d : |L_0 cap L_d| = c}. Pairs involving
  an empty extra part follow by complement counting.
* Perron root: Sturm sequence on the exact characteristic polynomial, with
  exact deflation when an evaluation point is a root, and integer bisection
  on the grid 10^-12.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction

SCHEMA = "family197-torsion-free-design/1"

Q = 128
NUM_EXTRA = 7
MOD_EXPONENTS = (21, 2, 0)
FIELD_DEGREE = 21
SUBFIELD_DEGREE = 7
DEFAULT_M = 13
CONTROL_M = 15
PERRON_SCALE = 10 ** 12
WRITTEN_BOUND_LITERAL = Fraction(8537349, 16513)
EXPECTED_GROUP_FACTORS = {7: 2, 127: 1, 337: 1}
LEAST_M_SEARCH_LIMIT = 10 ** 6
H0_SEARCH_LIMIT = 10 ** 5

CONTROLS = (
    "six-extras-root",
    "fano-lines",
    "m-3-mod-4",
    "f-one",
    "perturbed-singer",
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def rs(x):
    """Rational string "num/den" in lowest terms, den > 0, always with a slash."""
    x = Fraction(x)
    return f"{x.numerator}/{x.denominator}"


def int_or_rs(x):
    x = Fraction(x)
    if x.denominator == 1:
        return x.numerator
    return rs(x)


def int_hist(counter):
    return [[k, counter[k]] for k in sorted(counter) if counter[k] != 0]


def rat_hist(counter):
    return [[rs(k), counter[k]] for k in sorted(counter) if counter[k] != 0]


def bump(counter, key, amount=1):
    if amount:
        counter[key] = counter.get(key, 0) + amount


def single_or_list(values):
    distinct = sorted(set(values))
    if len(distinct) == 1:
        return distinct[0]
    return distinct


class Report:
    """Collects one deterministic stdout line per check."""

    def __init__(self):
        self.lines = []
        self.ok = True

    def check(self, name, condition):
        passed = bool(condition)
        self.lines.append(("ok: " if passed else "FAIL: ") + name)
        if not passed:
            self.ok = False
        return passed

    def note(self, text):
        print(text, file=sys.stderr)


# ---------------------------------------------------------------------------
# Field arithmetic over F_2[x]/(modulus)
# ---------------------------------------------------------------------------


def gf2_mulmod(a, b, modulus, degree):
    top = 1 << degree
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & top:
            a ^= modulus
    return result


def gf2_powmod(base, exponent, modulus, degree):
    result = 1
    while exponent:
        if exponent & 1:
            result = gf2_mulmod(result, base, modulus, degree)
        base = gf2_mulmod(base, base, modulus, degree)
        exponent >>= 1
    return result


def gf2_frobenius(y, times, modulus, degree):
    for _ in range(times):
        y = gf2_mulmod(y, y, modulus, degree)
    return y


def factorize(n):
    factors = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def multiplicative_order(element, group_order, factors, modulus, degree):
    """Exact order of element, or None if element^group_order != 1."""
    if gf2_powmod(element, group_order, modulus, degree) != 1:
        return None
    order = group_order
    for prime in sorted(factors):
        while order % prime == 0 and gf2_powmod(element, order // prime, modulus, degree) == 1:
            order //= prime
    return order


# ---------------------------------------------------------------------------
# Cyclic bitsets over Z_v
# ---------------------------------------------------------------------------


def rotate(bits, shift, v, mask):
    """Bitset of {(k + shift) mod v : k in bits}."""
    shift %= v
    if shift == 0:
        return bits
    return ((bits << shift) | (bits >> (v - shift))) & mask


def bitset(elements):
    bits = 0
    for e in elements:
        bits |= 1 << e
    return bits


def layers_of(class_counts):
    """Decompose a multiplicity vector {class: count} into 0/1 layer bitsets."""
    top = max(class_counts.values(), default=0)
    layers = []
    for r in range(1, top + 1):
        layers.append(bitset(j for j, cnt in class_counts.items() if cnt >= r))
    return layers


def plane_data(D0, v):
    mask = (1 << v) - 1
    L0 = bitset(D0)
    N0 = bitset((-d) % v for d in D0)
    line_sizes = [0] * v
    point_degrees = [0] * v
    line_meet = [0] * v
    point_join = [0] * v
    for j in range(v):
        Lj = rotate(L0, j, v, mask)  # line L_j = D0 + j
        Nj = rotate(N0, j, v, mask)  # lines through point j = j - D0
        line_sizes[j] = Lj.bit_count()
        point_degrees[j] = Nj.bit_count()
        line_meet[j] = (L0 & Lj).bit_count()  # |L_0 cap L_j|
        point_join[j] = (N0 & Nj).bit_count()  # lines through 0 and j
    return {
        "line_sizes": line_sizes,
        "point_degrees": point_degrees,
        "line_meet": line_meet,
        "point_join": point_join,
    }


def pair_intersection_histogram(line_meet, v, size1, types1, size2, types2):
    """Histogram of |S_x cap S_y| over all ordered pairs x in Y1, y in Y2.

    line_meet[d] = |L_j cap L_(j+d)| for every j. size1, size2 are the class
    sizes. types1, types2 map each nonempty extra part (frozenset) to
    {line class: multiplicity}. Requires each class's nonempty demand to be at
    most its class size. Returns {value: number of ordered pairs}.
    """
    mask = (1 << v) - 1
    groups = {}
    for d in range(v):
        groups[line_meet[d]] = groups.get(line_meet[d], 0) | (1 << d)
    group_sizes = {c: g.bit_count() for c, g in groups.items()}
    layers2 = {X: layers_of(cls) for X, cls in types2.items()}
    total1 = {X: sum(cls.values()) for X, cls in types1.items()}
    total2 = {X: sum(cls.values()) for X, cls in types2.items()}

    # both[(X1, X2, c)] = #pairs with extra parts X1, X2 and |L_j cap L_j'| = c
    both = {}
    for X1, cls in types1.items():
        for j, weight in cls.items():
            for c, group in groups.items():
                window = rotate(group, j, v, mask)  # classes j' with j' - j in group
                for X2, layers in layers2.items():
                    k = 0
                    for layer in layers:
                        k += (layer & window).bit_count()
                    if k:
                        key = (X1, X2, c)
                        both[key] = both.get(key, 0) + weight * k

    hist = {}
    sum_total1 = sum(total1.values())
    sum_total2 = sum(total2.values())
    for c, gsize in group_sizes.items():
        both_sum = 0
        for X1 in types1:
            row = 0
            for X2 in types2:
                k = both.get((X1, X2, c), 0)
                row += k
                bump(hist, c + len(X1 & X2), k)
            bump(hist, c, size2 * gsize * total1[X1] - row)  # X1 against empty parts
            both_sum += row
        for X2 in types2:
            col = sum(both.get((X1, X2, c), 0) for X1 in types1)
            bump(hist, c, size1 * gsize * total2[X2] - col)  # empty parts against X2
        empty_empty = (
            size1 * size2 * v * gsize
            - size2 * gsize * sum_total1
            - size1 * gsize * sum_total2
            + both_sum
        )
        bump(hist, c, empty_empty)
    return hist


# ---------------------------------------------------------------------------
# Exact polynomials (coefficient lists, lowest degree first) and Sturm counts
# ---------------------------------------------------------------------------


def poly_trim(P):
    P = list(P)
    while P and P[-1] == 0:
        P.pop()
    return P


def poly_eval(P, x):
    acc = Fraction(0)
    for coef in reversed(P):
        acc = acc * x + coef
    return acc


def poly_deriv(P):
    return poly_trim([i * P[i] for i in range(1, len(P))])


def poly_rem(A, B):
    A = poly_trim(A)
    B = poly_trim(B)
    while A and len(A) >= len(B):
        coef = Fraction(A[-1]) / B[-1]
        shift = len(A) - len(B)
        for i, b in enumerate(B):
            A[i + shift] -= coef * b
        A = poly_trim(A)
    return A


def poly_deflate(P, root):
    """Exact quotient of P by (x - root); requires P(root) = 0."""
    P = poly_trim(P)
    n = len(P) - 1
    quotient = [Fraction(0)] * n
    carry = Fraction(0)
    for i in range(n, 0, -1):
        carry = carry * root + P[i]
        quotient[i - 1] = carry
    return poly_trim(quotient)


def sturm_chain(P):
    chain = [poly_trim(P), poly_deriv(P)]
    while chain[-1] and len(chain[-1]) > 1:
        r = poly_rem(chain[-2], chain[-1])
        if not r:
            break
        chain.append([-c for c in r])
    return [c for c in chain if c]


def sign(x):
    return (x > 0) - (x < 0)


def sign_changes(signs):
    signs = [s for s in signs if s != 0]
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def count_roots_above(P, a):
    """Number of distinct real roots of P strictly greater than a (exact)."""
    P = poly_trim(P)
    while len(P) > 1 and poly_eval(P, a) == 0:
        P = poly_deflate(P, a)
    if len(P) <= 1:
        return 0
    chain = sturm_chain(P)
    at_a = sign_changes([sign(poly_eval(C, a)) for C in chain])
    at_inf = sign_changes([sign(C[-1]) for C in chain])
    return at_a - at_inf


def largest_root_floor(P, scale):
    """floor(scale * rho), rho the largest real root of P, certified exactly.

    Returns (floor_value, certified). Bisection keeps the invariant
    "a root exceeds lo/scale" and "no root exceeds hi/scale".
    """
    P = poly_trim(P)
    lead = P[-1]
    bound = 1 + max(abs(Fraction(c) / lead) for c in P[:-1])  # Cauchy bound
    hi = -((-bound.numerator * scale) // bound.denominator) + 1
    lo = -hi
    if not (count_roots_above(P, Fraction(lo, scale)) >= 1 and count_roots_above(P, Fraction(hi, scale)) == 0):
        return None, False
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if count_roots_above(P, Fraction(mid, scale)) >= 1:
            lo = mid
        else:
            hi = mid
    # rho in (lo/scale, hi/scale], hi = lo + 1
    if poly_eval(P, Fraction(hi, scale)) == 0:
        return hi, True
    certified = count_roots_above(P, Fraction(lo, scale)) >= 1 and count_roots_above(P, Fraction(hi, scale)) == 0
    return lo, certified


def det3(Mx):
    """Determinant by exact Gaussian elimination (independent of the cofactor formula)."""
    A = [[Fraction(x) for x in row] for row in Mx]
    n = len(A)
    det = Fraction(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if A[r][col] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            det = -det
        det *= A[col][col]
        for r in range(col + 1, n):
            factor = A[r][col] / A[col][col]
            for k in range(col, n):
                A[r][k] -= factor * A[col][k]
    return det


# ---------------------------------------------------------------------------
# The checker
# ---------------------------------------------------------------------------


def run(control, rep):
    summary = {"schema": SCHEMA}
    complete = True

    q = Q
    v = q * q + q + 1
    p = Fraction(q + 1, v)
    alphabet = v + NUM_EXTRA
    m = CONTROL_M if control == "m-3-mod-4" else DEFAULT_M
    n = v * m
    class_size = {"A": m, "B": m - 1}
    sizes = {"A": n, "B": n - v}
    a_m = Fraction((q + 1) * m - 1, 4)
    b_m = Fraction((q + 1) * (m - 1), 4)
    summary["parameters"] = {
        "q": q,
        "v": v,
        "extra_letters": NUM_EXTRA,
        "alphabet_size": alphabet,
        "p": rs(p),
        "m": m,
        "n": n,
        "A_size": sizes["A"],
        "B_size": sizes["B"],
        "a_m": int_or_rs(a_m),
        "b_m": int_or_rs(b_m),
    }

    # ---- 1. Field, Singer set, plane ------------------------------------
    modulus = bitset(MOD_EXPONENTS)
    degree = FIELD_DEGREE
    group_order = (1 << degree) - 1
    factors = factorize(group_order)
    rep.check("field: 2^21-1 = 7^2*127*337 by trial division", factors == EXPECTED_GROUP_FACTORS)
    rep.check("field: 2^21-1 = (q-1)*v", group_order == (q - 1) * v)
    x_elem = 0b10
    order = multiplicative_order(x_elem, group_order, factors, modulus, degree)
    summary["field"] = {"modulus_exponents": list(MOD_EXPONENTS), "order_of_x": order}
    field_ok = rep.check("field: x has multiplicative order 2^21-1", order == group_order)

    D0 = None
    plane = None
    if field_ok:
        alpha_v = gf2_powmod(x_elem, v, modulus, degree)
        rep.check(
            "singer: alpha^v lies in the subfield of order 128",
            gf2_frobenius(alpha_v, SUBFIELD_DEGREE, modulus, degree) == alpha_v,
        )
        trace_basis = []
        for j in range(degree):
            y = 1 << j
            trace_basis.append(
                y
                ^ gf2_frobenius(y, SUBFIELD_DEGREE, modulus, degree)
                ^ gf2_frobenius(y, 2 * SUBFIELD_DEGREE, modulus, degree)
            )
        chunk_bits = SUBFIELD_DEGREE
        chunk_mask = (1 << chunk_bits) - 1
        tables = []
        for c in range(degree // chunk_bits):
            table = [0] * (1 << chunk_bits)
            for b in range(1, 1 << chunk_bits):
                low = b & -b
                table[b] = table[b ^ low] ^ trace_basis[chunk_bits * c + low.bit_length() - 1]
            tables.append(table)
        t0, t1, t2 = tables
        D0 = []
        y = 1
        top = 1 << degree
        for i in range(v):
            tr = t0[y & chunk_mask] ^ t1[(y >> chunk_bits) & chunk_mask] ^ t2[y >> (2 * chunk_bits)]
            if tr == 0:
                D0.append(i)
            y <<= 1
            if y & top:
                y ^= modulus

        if control == "perturbed-singer":
            members = set(D0)
            largest = max(D0)
            replacement = (largest + 1) % v
            if replacement in members:
                replacement = min(r for r in range(v) if r not in members)
            members.discard(largest)
            members.add(replacement)
            D0 = sorted(members)
            rep.note(f"perturbed-singer: replaced {largest} by {replacement}")

        D0 = sorted(D0)
        summary["singer"] = {
            "size": len(D0),
            "elements_sha256": hashlib.sha256(",".join(str(i) for i in D0).encode("utf-8")).hexdigest(),
        }
        rep.check("singer: |D0| = 129", len(D0) == q + 1)
        differences = [0] * v
        for d in D0:
            for e in D0:
                if d != e:
                    differences[(d - e) % v] += 1
        rep.check(
            "singer: perfect difference set (ordered pair count)",
            differences[0] == 0 and all(differences[r] == 1 for r in range(1, v)),
        )

        plane = plane_data(D0, v)
        line_meet = plane["line_meet"]
        point_join = plane["point_join"]
        rep.check(
            "singer: popcount(L0 & rot(L0, j)) = 1 for j != 0",
            all(line_meet[j] == 1 for j in range(1, v)),
        )
        rep.check("plane: every line has 129 points", all(s == q + 1 for s in plane["line_sizes"]))
        rep.check("plane: every point lies on 129 lines", all(s == q + 1 for s in plane["point_degrees"]))
        rep.check("plane: two distinct lines meet in exactly one point", all(line_meet[j] == 1 for j in range(1, v)))
        rep.check(
            "plane: two distinct points lie on exactly one common line",
            all(point_join[j] == 1 for j in range(1, v)),
        )
        summary["plane"] = {
            "line_size": single_or_list(plane["line_sizes"]),
            "point_degree": single_or_list(plane["point_degrees"]),
            "distinct_line_intersection_sizes": sorted(set(line_meet[1:])),
            "distinct_point_pair_line_counts": sorted(set(point_join[1:])),
        }
    else:
        complete = False
        rep.note("skipped: Singer set, plane, types, turns (field check failed)")

    # ---- 2. Fano complements --------------------------------------------
    extras = list(range(NUM_EXTRA))
    fano_lines = [sorted({k % 7, (k + 1) % 7, (k + 3) % 7}) for k in range(7)]
    complements = [sorted(set(extras) - set(line)) for line in fano_lines]
    family = fano_lines if control == "fano-lines" else complements
    if control == "fano-lines":
        rep.note("fano-lines: extra parts D_k replaced by the Fano lines F_k")
    fano_pairs = [(e, f) for e in extras for f in extras if e < f]
    rep.check(
        "fano: F_0..F_6 are the lines of a Fano plane",
        all(len(line) == 3 for line in fano_lines)
        and all(sum(1 for line in fano_lines if e in line and f in line) == 1 for e, f in fano_pairs),
    )
    family_sizes = sorted({len(D) for D in family})
    family_meets = sorted({len(set(family[i]) & set(family[j])) for i in range(7) for j in range(7) if i != j})
    letter_degrees = sorted({sum(1 for D in family if e in D) for e in extras})
    pair_degrees = sorted({sum(1 for D in family if e in D and f in D) for e, f in fano_pairs})
    rep.check("fano: each D_k has 4 elements", family_sizes == [4])
    rep.check("fano: distinct D_k meet in exactly 2", family_meets == [2])
    rep.check("fano: each extra letter lies in exactly 4 D_k", letter_degrees == [4])
    rep.check("fano: each pair of distinct extras lies in exactly 2 D_k", pair_degrees == [2])
    summary["fano"] = {
        "lines": fano_lines,
        "complements": family,
        "complement_sizes": family_sizes,
        "distinct_complement_intersection_sizes": family_meets,
        "letter_degrees": letter_degrees,
        "pair_degrees": pair_degrees,
    }

    # ---- 3. Counts --------------------------------------------------------
    integral = a_m.denominator == 1 and b_m.denominator == 1
    rep.check("counts: a_m and b_m are integers", integral)
    residues = [r for r in range(4) if ((q + 1) * r - 1) % 4 == 0 and ((q + 1) * (r - 1)) % 4 == 0]
    rep.check("counts: both integral exactly for m = 1 mod 4", residues == [1])

    def demand_bound_holds(mm):
        am = Fraction((q + 1) * mm - 1, 4)
        bm = Fraction((q + 1) * (mm - 1), 4)
        if am.denominator != 1 or bm.denominator != 1:
            return False
        ceil_a = -((-am.numerator) // v)
        ceil_b = -((-bm.numerator) // v)
        return 7 * ceil_a + 1 < mm - 1 and 7 * ceil_b < mm - 1

    least_m = None
    mm = 1
    while mm <= LEAST_M_SEARCH_LIMIT:
        if demand_bound_holds(mm):
            least_m = mm
            break
        mm += 4
    rep.check("counts: least m = 1 mod 4 with the paper demand bound exists", least_m is not None)
    rep.check("counts: paper demand bound holds at m", demand_bound_holds(m))
    summary["counts"] = {"integral_residues_mod_4": residues, "least_m_paper_demand_bound": least_m}

    # ---- 4. Assignment and prop:types -------------------------------------
    feasible = False
    if not integral:
        complete = False
        rep.note("skipped: assignment, types, turns (a_m or b_m is not an integer)")
    if field_ok and integral:
        a = a_m.numerator
        b = b_m.numerator
        root_extra = frozenset(range(6)) if control == "six-extras-root" else frozenset(extras)
        if control == "six-extras-root":
            rep.note("six-extras-root: x_A has extra part {0..5}")
        root_class = (7 * a) % v

        types = {"A": {}, "B": {}}
        per_member = {"A": [], "B": []}
        for Y, count in (("A", a), ("B", b)):
            for k in range(7):
                X = frozenset(family[k])
                member_counts = {}
                cls = types[Y].setdefault(X, {})
                for i in range(count):
                    j = (k * count + i) % v
                    cls[j] = cls.get(j, 0) + 1
                    member_counts[j] = member_counts.get(j, 0) + 1
                per_member[Y].append(member_counts)
        root_cls = types["A"].setdefault(root_extra, {})
        root_cls[root_class] = root_cls.get(root_class, 0) + 1

        def balanced(member_counts):
            values = list(member_counts.values())
            lowest = min(values) if len(member_counts) == v else 0
            return max(values, default=0) - lowest <= 1

        rep.check(
            "assignment: each D_k spread over line classes with counts differing by at most 1",
            all(balanced(mc) for Y in ("A", "B") for mc in per_member[Y]),
        )
        demand = {}
        for Y in ("A", "B"):
            dem = {}
            for cls in types[Y].values():
                for j, cnt in cls.items():
                    dem[j] = dem.get(j, 0) + cnt
            demand[Y] = dem
        max_demand = {Y: max(demand[Y].values(), default=0) for Y in ("A", "B")}
        feasible = rep.check(
            "assignment: class demand at most class size (m in A, m-1 in B)",
            all(max_demand[Y] <= class_size[Y] for Y in ("A", "B")) and class_size["B"] >= 0,
        )
        if not feasible:
            complete = False
            rep.note("skipped: types, turns (assignment infeasible)")

    if field_ok and integral and feasible:
        line_sizes = plane["line_sizes"]
        point_degrees = plane["point_degrees"]
        line_meet = plane["line_meet"]
        point_join = plane["point_join"]

        # label balance
        label_hist = {}
        balance_ok = True
        for Y in ("A", "B"):
            target = sizes[Y] * p
            hist = {}
            for P in range(v):
                cnt = class_size[Y] * point_degrees[P]
                bump(hist, cnt)
                if cnt != target:
                    balance_ok = False
            for e in extras:
                cnt = sum(sum(cls.values()) for X, cls in types[Y].items() if e in X)
                bump(hist, cnt)
                if cnt != target:
                    balance_ok = False
            label_hist[Y] = hist
        rep.check("types: label balance |{x in Y : t in S_x}| = |Y| p for all t and Y", balance_ok)

        # sizes |S_x|
        size_hist = {}
        for Y in ("A", "B"):
            hist = {}
            for j in range(v):
                bump(hist, line_sizes[j], class_size[Y] - demand[Y].get(j, 0))
            for X, cls in types[Y].items():
                for j, cnt in cls.items():
                    bump(hist, line_sizes[j] + len(X), cnt)
            size_hist[Y] = hist
        root_size = line_sizes[root_class] + len(root_extra)
        rep.check(
            "types: 129 <= |S_x| <= 136 at every vertex",
            all(129 <= s <= 136 for Y in ("A", "B") for s, c in size_hist[Y].items() if c),
        )
        rep.check("types: |S_x_A| is even", root_size % 2 == 0)

        # pair intersection histograms
        hist_AA = pair_intersection_histogram(line_meet, v, class_size["A"], types["A"], class_size["A"], types["A"])
        hist_AB = pair_intersection_histogram(line_meet, v, class_size["A"], types["A"], class_size["B"], types["B"])
        rep.check(
            "types: pair histograms are nonnegative with totals |A|^2 and |A||B|",
            all(c >= 0 for c in hist_AA.values())
            and all(c >= 0 for c in hist_AB.values())
            and sum(hist_AA.values()) == sizes["A"] ** 2
            and sum(hist_AB.values()) == sizes["A"] * sizes["B"],
        )
        even_AA = {val: c for val, c in hist_AA.items() if val % 2 == 0 and c}
        rep.check(
            "types: AA intersections odd except one even pair (x_A, x_A) of size 136",
            even_AA == {136: 1} and root_size == 136,
        )
        rep.check(
            "types: AB intersections all odd",
            all(val % 2 == 1 for val, c in hist_AB.items() if c),
        )
        summary["types"] = {
            "label_count_histogram": {Y: int_hist(label_hist[Y]) for Y in ("A", "B")},
            "size_histogram": {Y: int_hist(size_hist[Y]) for Y in ("A", "B")},
            "pair_intersection_histogram": {"AA": int_hist(hist_AA), "AB": int_hist(hist_AB)},
            "max_class_demand": {Y: max_demand[Y] for Y in ("A", "B")},
        }

        # ---- 5. Turn counts ----------------------------------------------
        w_oo = Fraction(1, q + 1)
        w_oe = p
        w_ee = Fraction(1, 2)
        main_oo = n * p * w_oo
        main_oe = n * p * w_oe
        main_ee = n * p * w_ee
        written_bound = 4 * (q + 1) + (q + 1) * p
        rep.check("turns: written bound 4(q+1) + (q+1)p = 8537349/16513", written_bound == WRITTEN_BOUND_LITERAL)
        turns = {
            "ordinary_ordinary": {},
            "ordinary_extra_histogram": {},
            "extra_extra_histogram": {},
            "error_range": {},
            "written_bound": rs(written_bound),
        }
        oo_ok = True
        for Y in ("A", "B"):
            errors = set()
            oo_hist = {}
            for d in range(1, v):
                bump(oo_hist, class_size[Y] * point_join[d], v)  # v ordered pairs (P, P + d)
            if set(oo_hist) != {class_size[Y]}:
                oo_ok = False
            for cnt in oo_hist:
                errors.add(cnt - main_oo)
            turns["ordinary_ordinary"][Y] = (
                next(iter(oo_hist)) if len(oo_hist) == 1 else int_hist(oo_hist)
            )

            oe_hist = {}
            for e in extras:
                with_e = {}
                for X, cls in types[Y].items():
                    if e in X:
                        for j, cnt in cls.items():
                            with_e[j] = with_e.get(j, 0) + cnt
                per_point = [0] * v
                for j, cnt in with_e.items():
                    for d in D0:
                        per_point[(j + d) % v] += cnt  # point j + d lies on line L_j
                for cnt in per_point:
                    bump(oe_hist, cnt)
            for cnt in oe_hist:
                errors.add(cnt - main_oe)
            turns["ordinary_extra_histogram"][Y] = int_hist(oe_hist)

            ee_hist = {}
            for e in extras:
                for f in extras:
                    if e != f:
                        cnt = sum(sum(cls.values()) for X, cls in types[Y].items() if e in X and f in X)
                        bump(ee_hist, cnt)
            for cnt in ee_hist:
                errors.add(cnt - main_ee)
            turns["extra_extra_histogram"][Y] = int_hist(ee_hist)

            lo, hi = min(errors), max(errors)
            turns["error_range"][Y] = [rs(lo), rs(hi)]
            rep.check(
                f"turns: max |count - n p w| <= 4(q+1)+(q+1)p in {Y}",
                max(abs(lo), abs(hi)) <= written_bound,
            )
        rep.check("turns: two distinct points occur together m times in A, m-1 in B", oo_ok)
        summary["turns"] = turns

    # ---- 6. lem:word-decay -------------------------------------------------
    def bar(t):
        if t >= v:
            return t - v
        if t < NUM_EXTRA:
            return v + t
        return t + 1 if (t - NUM_EXTRA) % 2 == 0 else t - 1

    rep.check(
        "involution: fixed-point free, e_k <-> point k, 7+2i <-> 8+2i",
        all(0 <= bar(t) < alphabet and bar(t) != t and bar(bar(t)) == t for t in range(alphabet))
        and all(bar(v + k) == k for k in extras),
    )

    def is_extra(t):
        return t >= v

    def weight(s_extra, u_extra):
        if s_extra and u_extra:
            return Fraction(1, 2)
        if s_extra or u_extra:
            return p
        return Fraction(1, q + 1)

    if control == "f-one":
        rep.note("f-one: f = 1 everywhere in the decay certificate")
        fval = [1] * alphabet
    else:
        fval = [4 if is_extra(bar(t)) else 1 for t in range(alphabet)]

    successor_groups = {}
    for u in range(alphabet):
        bump(successor_groups, (is_extra(u), fval[u]))

    paper_ordinary = Fraction(q, q + 1) + 7 * p * p + Fraction(21, (q + 1) ** 2)
    paper_extra = Fraction(6, 4) + (v + 21) * p * p
    row_hist = {}
    rows_ok = True
    ratio_max = None
    for t in range(alphabet):
        s = bar(t)  # outgoing label already used; w(t, bar t) = 0
        s_key = (is_extra(s), fval[s])
        value = Fraction(0)
        for (u_extra, u_f), cnt in successor_groups.items():
            allowed = cnt - (1 if (u_extra, u_f) == s_key else 0)
            value += allowed * weight(is_extra(s), u_extra) ** 2 * u_f
        bump(row_hist, value)
        bound = paper_extra if is_extra(s) else paper_ordinary
        if not (value <= bound < fval[t]):
            rows_ok = False
        ratio = value / fval[t]
        if ratio_max is None or ratio > ratio_max:
            ratio_max = ratio
    rep.check("decay: (Mf)(t) <= paper bound < f(t) for every t in T", rows_ok)
    lam_ok = rep.check("decay: ratio_max = max (Mf)/f < 1", ratio_max < 1)

    K = (4 * alphabet) ** 2

    def threshold_holds(h):
        num, den = ratio_max.numerator, ratio_max.denominator
        e = h - 2
        if e >= 0:
            return K * num ** e <= den ** e
        return K * den ** (-e) <= num ** (-e)

    h0 = None
    if threshold_holds(1):
        h0 = 1
    elif lam_ok:
        num, den = ratio_max.numerator, ratio_max.denominator
        lhs, rhs, e = K, 1, 0
        while e <= H0_SEARCH_LIMIT:
            if lhs <= rhs:
                h0 = e + 2
                break
            lhs *= num
            rhs *= den
            e += 1
    rep.check(
        "decay: h0 exact ((4|T|)^2 lambda^(h0-2) <= 1 and fails at h0-1)",
        h0 is not None and threshold_holds(h0) and (h0 == 1 or not threshold_holds(h0 - 1)) and lam_ok,
    )

    # equitable 3-class quotient, classes E, X, R
    exceptional = {bar(v + k) for k in extras}

    def class_of(u):
        if is_extra(u):
            return 0
        return 1 if u in exceptional else 2

    class_members = [0, 0, 0]
    class_types = [set(), set(), set()]
    for u in range(alphabet):
        class_members[class_of(u)] += 1
        class_types[class_of(u)].add(is_extra(u))
    homogeneous = all(len(ts) == 1 for ts in class_types)
    quotient = [None, None, None]
    constant = homogeneous
    if homogeneous:
        class_extra = [next(iter(ts)) for ts in class_types]
        for t in range(alphabet):
            s = bar(t)
            row = tuple(
                (class_members[C] - (1 if class_of(s) == C else 0)) * weight(is_extra(s), class_extra[C]) ** 2
                for C in range(3)
            )
            i = class_of(t)
            if quotient[i] is None:
                quotient[i] = row
            elif quotient[i] != row:
                constant = False
    constant = constant and all(row is not None for row in quotient)
    rep.check("decay: quotient row sums constant on every row of each class E, X, R", constant)

    decay = {
        "row_value_histogram": rat_hist(row_hist),
        "ratio_max": rs(ratio_max),
        "paper_ordinary_bound": rs(paper_ordinary),
        "paper_extra_bound": rs(paper_extra),
        "h0": h0,
    }
    if constant:
        Bq = [list(row) for row in quotient]
        trace = Bq[0][0] + Bq[1][1] + Bq[2][2]
        minors = (
            Bq[0][0] * Bq[1][1] - Bq[0][1] * Bq[1][0]
            + Bq[0][0] * Bq[2][2] - Bq[0][2] * Bq[2][0]
            + Bq[1][1] * Bq[2][2] - Bq[1][2] * Bq[2][1]
        )
        det = (
            Bq[0][0] * (Bq[1][1] * Bq[2][2] - Bq[1][2] * Bq[2][1])
            - Bq[0][1] * (Bq[1][0] * Bq[2][2] - Bq[1][2] * Bq[2][0])
            + Bq[0][2] * (Bq[1][0] * Bq[2][1] - Bq[1][1] * Bq[2][0])
        )
        charpoly_high = [Fraction(1), -trace, minors, -det]  # x^3 down to x^0
        charpoly = list(reversed(charpoly_high))  # lowest degree first
        rep.check(
            "decay: characteristic polynomial matches det(xI - B) at x = 0..3",
            all(
                poly_eval(charpoly, xv)
                == det3([[(xv if i == j else 0) - Bq[i][j] for j in range(3)] for i in range(3)])
                for xv in (Fraction(0), Fraction(1), Fraction(2), Fraction(3))
            ),
        )
        perron_floor, certified = largest_root_floor(charpoly, PERRON_SCALE)
        rep.check("decay: floor(10^12 rho) certified by Sturm counts", certified)
        rep.check(
            "decay: largest real root rho <= ratio_max (Collatz-Wielandt)",
            count_roots_above(charpoly, ratio_max) == 0,
        )
        decay["quotient_matrix"] = [[rs(x) for x in row] for row in Bq]
        decay["quotient_charpoly"] = [rs(c) for c in charpoly_high]
        decay["perron_floor_1e12"] = perron_floor
    else:
        complete = False
    summary["decay"] = decay

    return summary, complete


def canonical_bytes(summary):
    return json.dumps(summary, sort_keys=True, separators=(",", ":")).encode("utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--negative-control", choices=CONTROLS, default=None)
    parser.add_argument("--summary-json", default=None, help="write the exact hashed bytes here")
    args = parser.parse_args(argv)

    start = time.perf_counter()
    rep = Report()
    try:
        summary, complete = run(args.negative_control, rep)
        payload = canonical_bytes(summary)
        if not complete:
            print("note: summary is partial (dependent checks skipped)", file=sys.stderr)
    except Exception as exc:  # report, never a traceback
        print(f"internal error: {type(exc).__name__}: {exc}", file=sys.stderr)
        rep.check("internal error", False)
        payload = b"incomplete"
    digest = hashlib.sha256(payload).hexdigest()
    if args.summary_json:
        try:
            with open(args.summary_json, "wb") as handle:
                handle.write(payload)
        except OSError as exc:
            print(f"cannot write summary: {exc}", file=sys.stderr)
            rep.check("summary json written", False)
    for line in rep.lines:
        print(line)
    print(f"summary_sha256 = {digest}")
    print("RESULT: holds" if rep.ok else "RESULT: fails")
    elapsed = time.perf_counter() - start
    print(f"runtime: {elapsed:.2f} s", file=sys.stderr)
    return 0 if rep.ok else 1


if __name__ == "__main__":
    sys.exit(main())
