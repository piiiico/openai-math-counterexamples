#!/usr/bin/env python3
"""Independent second implementation for the family 209 orbit packet.

It checks Lemma lem:orbit of "An Integral Counterexample to Gersten's
Conjecture" (openai/math commit fd4aeeb, source/geometry.tex lines 1-235 and
source/main-proof.tex lines 99-131) and the local and lifting data around it,
and it emits the canonical JSON summary defined in independent/TASK.md.

The group law is computed on the cubic model

    Y^2 = c1 t^3 + c2 t^2 + c3 t + c4,      s = sigma + 1/t,  w = Y / t^2,

where c_j are the Taylor coefficients of f(s) = s^4 + 1 at the branch point
sigma, so f(sigma + e) = sum_j c_j e^j with c0 = 0 and c4 = 1. The origin
o = (sigma, 0) is the flex t = infinity of this cubic, and the chord-tangent
law (P + R + S = O for collinear P, R, S) is used directly on this non-monic
cubic. No Weierstrass model in x = A / (s - sigma) is used.

Finite-field arithmetic uses galois; the Galois ring W(k)/5^6, the ring
(Z/5^6)[u]/(Phi_5(u + 1)) and the group law are hand-written with Python
integers. Every check is an explicit comparison recorded in a list; no
`assert` is used, so `python -O` behaves the same.

Written with Anthropic Claude (Claude Code) for Alexander Richard Towell.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import sys
from math import comb

import galois
import numpy as np

PRIME = 5
PRECISION = 6
MODULUS = PRIME**PRECISION
SCHEMA = "family209-orbit-summary/1"

# Conventions fixed by TASK.md. They are compared with computed values, never
# used in place of a computation.
SPEC_K0_MODULUS = [2, 4, 4, 0, 1]
SPEC_SIGMA_EXPONENT = 78
SPEC_SIGMA_ENCODING = [0, 4, 4, 4]
SPEC_EMBEDDING_EXPONENT = 626
CURVE_QUARTIC = [1, 0, 0, 0, 1]  # f(s) = s^4 + 1, low degree first


class Checks:
    """An ordered record of named boolean checks."""

    def __init__(self) -> None:
        self.items: list[tuple[str, bool]] = []

    def record(self, name: str, value: object) -> bool:
        flag = bool(value)
        self.items.append((name, flag))
        return flag

    def failed(self) -> list[str]:
        return [name for name, flag in self.items if not flag]


# ---------------------------------------------------------------------------
# Finite-field helpers (galois)
# ---------------------------------------------------------------------------


def raw_ints(array) -> np.ndarray:
    """The integer representations of a galois array."""
    return np.asarray(array.view(np.ndarray), dtype=np.int64)


def base5_digits(value: int, count: int) -> list[int]:
    out = []
    for _ in range(count):
        out.append(value % PRIME)
        value //= PRIME
    if value != 0:
        raise ValueError("integer representation has too many digits")
    return out


def encode_k0(x) -> list[int]:
    """[c0, c1, c2, c3] for c0 + c1 alpha + c2 alpha^2 + c3 alpha^3."""
    return [int(c) for c in np.asarray(x.vector().view(np.ndarray))[::-1]]


def poly_low_first(poly) -> list[int]:
    return [int(c) for c in np.asarray(poly.coeffs.view(np.ndarray))[::-1]]


def is_zero(x) -> bool:
    return bool(x == 0)


def same(x, y) -> bool:
    return bool(x == y)


# ---------------------------------------------------------------------------
# The genus-one curve E: w^2 = s^4 + 1 and its cubic model
# ---------------------------------------------------------------------------
#
# E-points are tuples ("aff", s, w) or ("inf", r) with field-element entries
# (r is the value of w/s^2 at q = 1/s = 0). Model points are None (the origin
# O at t = infinity) or (t, Y).


class CubicModel:
    """Y^2 = a t^3 + b t^2 + c t + d with origin the flex at infinity."""

    def __init__(self, field, a, b, c, d) -> None:
        self.field = field
        self.a, self.b, self.c, self.d = a, b, c, d
        self.two = field(2)
        self.three = field(3)

    def rhs(self, t):
        return ((self.a * t + self.b) * t + self.c) * t + self.d

    def on_curve(self, point) -> bool:
        if point is None:
            return True
        t, y = point
        return same(y * y, self.rhs(t))

    @staticmethod
    def key(point):
        if point is None:
            return None
        return (int(point[0]), int(point[1]))

    @staticmethod
    def neg(point):
        if point is None:
            return None
        return (point[0], -point[1])

    def add(self, p, r):
        if p is None:
            return r
        if r is None:
            return p
        t1, y1 = p
        t2, y2 = r
        if same(t1, t2):
            if same(y1, -y2):
                return None
            # Then y1 == y2 != 0: tangent line.
            lam = (self.three * self.a * t1 * t1 + self.two * self.b * t1 + self.c) / (
                self.two * y1
            )
            t3 = (lam * lam - self.b) / self.a - t1 - t1
        else:
            lam = (y2 - y1) / (t2 - t1)
            t3 = (lam * lam - self.b) / self.a - t1 - t2
        y3 = -(y1 + lam * (t3 - t1))
        return (t3, y3)

    def mul(self, n: int, point):
        if n < 0:
            return self.mul(-n, self.neg(point))
        result = None
        addend = point
        while n:
            if n & 1:
                result = self.add(result, addend)
            n >>= 1
            if n:
                addend = self.add(addend, addend)
        return result


def taylor_coefficients(field, quartic: list[int], centre) -> list:
    """c_j with f(centre + e) = sum_j c_j e^j, for f given low degree first."""
    degree = len(quartic) - 1
    coeffs = []
    for j in range(degree + 1):
        total = field(0)
        for i in range(j, degree + 1):
            if quartic[i] % PRIME:
                total = total + field((quartic[i] * comb(i, j)) % PRIME) * centre ** (i - j)
        coeffs.append(total)
    return coeffs


class Geometry:
    """E over a field, with origin o = (sigma, 0), via the cubic model."""

    def __init__(self, field, sigma) -> None:
        self.field = field
        self.sigma = sigma
        self.zero = field(0)
        self.one = field(1)
        self.taylor = taylor_coefficients(field, CURVE_QUARTIC, sigma)
        c0, c1, c2, c3, c4 = self.taylor
        self.taylor_ok = is_zero(c0) and not is_zero(c1) and same(c4, self.one)
        self.model = CubicModel(field, c1, c2, c3, c4)

    # E-point helpers
    def on_E(self, pt) -> bool:
        if pt[0] == "inf":
            return same(pt[1] * pt[1], self.one)
        s, w = pt[1], pt[2]
        return same(w * w, s**4 + self.one)

    @staticmethod
    def key(pt):
        if pt[0] == "inf":
            return ("inf", int(pt[1]))
        return ("aff", int(pt[1]), int(pt[2]))

    def origin(self):
        return ("aff", self.sigma, self.zero)

    def neg_E(self, pt):
        if pt[0] == "inf":
            return ("inf", -pt[1])
        return ("aff", pt[1], -pt[2])

    # model map and its inverse
    def to_model(self, pt):
        if pt[0] == "inf":
            return (self.zero, pt[1])
        s, w = pt[1], pt[2]
        if same(s, self.sigma):
            if not is_zero(w):
                raise ValueError("point with s = sigma and w != 0 is not on E")
            return None
        t = self.one / (s - self.sigma)
        return (t, w * t * t)

    def from_model(self, m):
        if m is None:
            return self.origin()
        t, y = m
        if is_zero(t):
            return ("inf", y)
        inv_t = self.one / t
        return ("aff", self.sigma + inv_t, y * inv_t * inv_t)

    # group law on E transported from the model
    def add(self, p, r):
        return self.from_model(self.model.add(self.to_model(p), self.to_model(r)))

    def mul(self, n: int, p):
        return self.from_model(self.model.mul(n, self.to_model(p)))

    def is_origin(self, p) -> bool:
        return self.to_model(p) is None


def h_point(field, x, y, z):
    """h: D -> E, s = X/Y, w = Z^2/Y^2; on Y = 0, q = Y/X = 0, r = Z^2/X^2."""
    if not is_zero(y):
        return ("aff", x / y, (z * z) / (y * y))
    return ("inf", (z * z) / (x * x))


def enumerate_E(field):
    """All points of E(field), including the two points at infinity."""
    elements = field.elements
    squares = raw_ints(elements**2)
    element_ints = raw_ints(elements)
    roots: dict[int, list[int]] = {}
    for root, square in zip(element_ints.tolist(), squares.tolist()):
        roots.setdefault(square, []).append(root)
    values = raw_ints(elements**4 + field(1)).tolist()
    points = []
    for s_int, f_int in zip(element_ints.tolist(), values):
        for w_int in sorted(roots.get(f_int, [])):
            points.append(("aff", field(s_int), field(w_int)))
    # At q = 0 the equation r^2 = 1 + q^4 reads r^2 = 1.
    for r_int in sorted(roots.get(int(field(1)), [])):
        points.append(("inf", field(r_int)))
    return points


def count_E(field) -> int:
    """#E(field) by vectorized enumeration of s, plus the points at q = 0."""
    elements = field.elements
    values = elements**4 + field(1)
    zero_mask = np.asarray(values == 0)
    square_mask = np.asarray(values.is_square()) & ~zero_mask
    at_infinity = int(np.count_nonzero(np.asarray(elements**2 == field(1))))
    return 2 * int(np.count_nonzero(square_mask)) + int(np.count_nonzero(zero_mask)) + at_infinity


def factorize(n: int) -> list[int]:
    primes = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        primes.append(n)
    return primes


def valuation(n: int, p: int) -> int:
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


# ---------------------------------------------------------------------------
# The ring R = (Z/5^6)[u]/(Phi(u)), Phi(u) = ((u+1)^5 - 1)/u
# ---------------------------------------------------------------------------


class CyclotomicRing:
    def __init__(self, phi: list[int]) -> None:
        self.phi = phi  # monic, degree 4, low first
        self.n = len(phi) - 1

    def reduce(self, coeffs: list[int]) -> list[int]:
        c = list(coeffs) + [0] * max(0, self.n - len(coeffs))
        for deg in range(len(c) - 1, self.n - 1, -1):
            top = c[deg]
            if top:
                for i in range(self.n):
                    c[deg - self.n + i] -= top * self.phi[i]
                c[deg] = 0
        return [v % MODULUS for v in c[: self.n]]

    def mul(self, x: list[int], y: list[int]) -> list[int]:
        prod = [0] * (len(x) + len(y) - 1)
        for i, xi in enumerate(x):
            if xi:
                for j, yj in enumerate(y):
                    prod[i + j] += xi * yj
        return self.reduce(prod)

    def add(self, x, y):
        return [(a + b) % MODULUS for a, b in zip(x, y)]

    def scale(self, k: int, x):
        return [(k * a) % MODULUS for a in x]

    def power(self, x, e: int):
        result = self.one()
        base = list(x)
        while e:
            if e & 1:
                result = self.mul(result, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return result

    def one(self):
        return [1] + [0] * (self.n - 1)

    def u(self):
        return [0, 1] + [0] * (self.n - 2)

    def u_valuation(self, x) -> int:
        """v_u in O/u^(4*PRECISION); basis 1, u, u^2, u^3 has distinct values mod 4."""
        cap = self.n * PRECISION
        best = cap
        for i, xi in enumerate(x):
            xi %= MODULUS
            if xi:
                best = min(best, self.n * valuation(xi, PRIME) + i)
        return best

    def evaluate(self, poly_low: list[int], x):
        """Evaluate an integer polynomial at x in R (Horner)."""
        acc = [0] * self.n
        for coeff in reversed(poly_low):
            acc = self.add(self.mul(acc, x), [coeff % MODULUS] + [0] * (self.n - 1))
        return acc

    def substitute(self, x, image_of_u):
        """The ring map u -> image_of_u applied to x = sum x_i u^i."""
        return self.evaluate(list(x), image_of_u)


def hensel_digits_R(ring: CyclotomicRing, func, first_digit: int):
    """u-adic digits d_j in {0..4}, j = 0..23, with func(x) = 0 in R.

    Returns (x, unique) where unique is True if each step had exactly one
    admissible digit.
    """
    cap = ring.n * PRECISION
    x = [first_digit % MODULUS] + [0] * (ring.n - 1)
    if ring.u_valuation(func(x)) < 1:
        return x, False
    unique = True
    u_power = ring.u()
    for j in range(1, cap):
        admissible = []
        for d in range(PRIME):
            candidate = ring.add(x, ring.scale(d, u_power))
            if ring.u_valuation(func(candidate)) >= j + 1:
                admissible.append(candidate)
        if len(admissible) != 1:
            unique = False
            if not admissible:
                return x, False
        x = admissible[0]
        u_power = ring.mul(u_power, ring.u())
    return x, unique


def teichmuller_digits(c: int):
    """omega(c) mod 5^6 by 5-adic Hensel digits on x^4 - 1."""
    x = c % PRIME
    if (x**4 - 1) % PRIME:
        return None
    for j in range(1, PRECISION):
        admissible = [x + d * PRIME**j for d in range(PRIME) if (pow(x + d * PRIME**j, 4) - 1) % PRIME ** (j + 1) == 0]
        if len(admissible) != 1:
            return None
        x = admissible[0]
    return x % MODULUS


# ---------------------------------------------------------------------------
# The Galois ring V = (Z/5^6)[x]/(F(x)), F a monic lift of the modulus of k
# ---------------------------------------------------------------------------


class GaloisRing:
    def __init__(self, modulus_low: list[int], field) -> None:
        self.f = modulus_low
        self.n = len(modulus_low) - 1
        self.field = field

    def reduce(self, coeffs):
        c = list(coeffs) + [0] * max(0, self.n - len(coeffs))
        for deg in range(len(c) - 1, self.n - 1, -1):
            top = c[deg] % MODULUS
            if top:
                for i in range(self.n):
                    c[deg - self.n + i] -= top * self.f[i]
            c[deg] = 0
        return [v % MODULUS for v in c[: self.n]]

    def mul(self, x, y):
        prod = [0] * (2 * self.n - 1)
        for i, xi in enumerate(x):
            if xi:
                for j, yj in enumerate(y):
                    if yj:
                        prod[i + j] += xi * yj
        return self.reduce(prod)

    def add(self, x, y):
        return [(a + b) % MODULUS for a, b in zip(x, y)]

    def sub(self, x, y):
        return [(a - b) % MODULUS for a, b in zip(x, y)]

    def scale(self, k: int, x):
        return [(k * a) % MODULUS for a in x]

    def one(self):
        return [1] + [0] * (self.n - 1)

    def power(self, x, e: int):
        result = self.one()
        base = list(x)
        while e:
            if e & 1:
                result = self.mul(result, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return result

    def lift(self, element) -> list[int]:
        """Coefficients in {0..4} of a k-element in the basis 1, x, ..., x^7."""
        return [int(c) for c in np.asarray(element.vector().view(np.ndarray))[::-1]]

    def residue(self, x):
        value = 0
        for i, c in enumerate(x):
            value += (c % PRIME) * PRIME**i
        return self.field(value)

    def multiplication_matrix(self, z):
        basis = [[1 if i == j else 0 for i in range(self.n)] for j in range(self.n)]
        columns = [self.mul(z, b) for b in basis]
        return [[columns[j][i] for j in range(self.n)] for i in range(self.n)]

    def trace(self, z) -> int:
        m = self.multiplication_matrix(z)
        return sum(m[i][i] for i in range(self.n)) % MODULUS

    def norm(self, z) -> int:
        return determinant_bareiss(self.multiplication_matrix(z)) % MODULUS


def determinant_bareiss(matrix) -> int:
    """Exact integer determinant by fraction-free elimination."""
    a = [list(row) for row in matrix]
    n = len(a)
    sign = 1
    previous = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * a[k][k] - a[i][k] * a[k][j]
                if numerator % previous:
                    raise ArithmeticError("Bareiss division was not exact")
                a[i][j] = numerator // previous
        previous = a[k][k]
    return sign * a[n - 1][n - 1]


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------


def build_summary(checks: Checks, notes: list[str]) -> dict:
    F5 = galois.GF(PRIME)
    F25 = galois.GF(PRIME**2)
    K0 = galois.GF(PRIME**4)
    K = galois.GF(PRIME**8)

    # --- k0 and its presentation -----------------------------------------
    k0_modulus = poly_low_first(K0.irreducible_poly)
    checks.record("k0_modulus_matches_task", k0_modulus == SPEC_K0_MODULUS)
    k0_modulus_irreducible = bool(K0.irreducible_poly.is_irreducible())
    checks.record("k0_modulus_irreducible", k0_modulus_irreducible)

    # Integer representation vs polynomial coefficients.
    vecs = np.asarray(K0.elements.vector().view(np.ndarray))
    ints = raw_ints(K0.elements)
    rep_ok = all(
        base5_digits(int(v), 4) == [int(c) for c in row[::-1]] for v, row in zip(ints, vecs)
    )
    checks.record("k0_integer_representation_is_base5", rep_ok)

    alpha = K0(PRIME)  # the class of x
    checks.record("alpha_is_x", encode_k0(alpha) == [0, 1, 0, 0])
    m4_at_alpha = K0(0)
    for i, c in enumerate(k0_modulus):
        m4_at_alpha = m4_at_alpha + K0(c) * alpha**i
    checks.record("m4_alpha_zero", is_zero(m4_at_alpha))
    alpha_order = int(alpha.multiplicative_order())

    sigma = alpha**SPEC_SIGMA_EXPONENT
    checks.record("sigma_encoding_matches_task", encode_k0(sigma) == SPEC_SIGMA_ENCODING)
    checks.record("sigma_is_root_of_s4_plus_1", is_zero(sigma**4 + K0(1)))
    geo0 = Geometry(K0, sigma)
    checks.record("taylor_c0_zero_c1_nonzero_c4_one", geo0.taylor_ok)
    origin = geo0.origin()

    # --- k and the embedding k0 -> k ----------------------------------------
    gamma = K(PRIME)
    checks.record(
        "gamma_is_x",
        [int(c) for c in np.asarray(gamma.vector().view(np.ndarray))[::-1]] == [0, 1, 0, 0, 0, 0, 0, 0],
    )
    checks.record("gamma_is_primitive", int(gamma.multiplicative_order()) == PRIME**8 - 1)
    checks.record(
        "embedding_exponent_is_index",
        SPEC_EMBEDDING_EXPONENT == (PRIME**8 - 1) // (PRIME**4 - 1),
    )
    image_alpha = gamma**SPEC_EMBEDDING_EXPONENT
    m4_at_image = K(0)
    for i, c in enumerate(k0_modulus):
        m4_at_image = m4_at_image + K(c) * image_alpha**i
    checks.record("m4_gamma626_zero", is_zero(m4_at_image))

    powers = [image_alpha**i for i in range(4)]
    coeff_cols = vecs[:, ::-1]  # low first
    images = K.Zeros(len(ints))
    for i in range(4):
        images = images + K(np.asarray(coeff_cols[:, i], dtype=np.int64)) * powers[i]
    image_ints = raw_ints(images)
    phi_table = {int(a): int(b) for a, b in zip(ints, image_ints)}
    back_table = {int(b): int(a) for a, b in zip(ints, image_ints)}
    checks.record("embedding_injective", len(back_table) == PRIME**4)
    # Multiplicativity over all pairs (additivity is built in).
    prod_k0 = raw_ints(K0.elements[:, None] * K0.elements[None, :])
    prod_k = raw_ints(images[:, None] * images[None, :])
    phi_vec = np.zeros(PRIME**4, dtype=np.int64)
    for a, b in phi_table.items():
        phi_vec[a] = b
    checks.record("embedding_multiplicative", bool(np.array_equal(phi_vec[prod_k0], prod_k)))

    def phi(x):
        return K(phi_table[int(x)])

    def back(y):
        value = int(y)
        if value not in back_table:
            raise ValueError("element of k is not in the image of k0")
        return K0(back_table[value])

    def in_k0(y) -> bool:
        return int(y) in back_table

    def phi_point(pt):
        if pt[0] == "inf":
            return ("inf", phi(pt[1]))
        return ("aff", phi(pt[1]), phi(pt[2]))

    def back_point(pt):
        if pt[0] == "inf":
            return ("inf", back(pt[1]))
        return ("aff", back(pt[1]), back(pt[2]))

    def encode_point(pt):
        if pt[0] == "inf":
            if same(pt[1], K0(1)):
                return {"inf": 1}
            if same(pt[1], -K0(1)):
                return {"inf": -1}
            raise ValueError("point at infinity with r not +-1")
        return {"s": encode_k0(pt[1]), "w": encode_k0(pt[2])}

    geoK = Geometry(K, phi(sigma))
    checks.record("taylor_k_ok", geoK.taylor_ok)
    checks.record(
        "taylor_coefficients_compatible_with_embedding",
        all(same(phi(c0), cK) for c0, cK in zip(geo0.taylor, geoK.taylor)),
    )

    # --- point counts --------------------------------------------------------
    counts = {
        "1": count_E(F5),
        "2": count_E(F25),
        "4": count_E(K0),
        "8": count_E(K),
    }
    traces = [2, PRIME + 1 - counts["1"]]
    for m in range(2, 9):
        traces.append(traces[1] * traces[m - 1] - PRIME * traces[m - 2])
    counts_rec = {str(m): PRIME**m + 1 - traces[m] for m in (1, 2, 4, 8)}
    checks.record("point_counts_agree", counts == counts_rec)

    E0 = enumerate_E(K0)
    n4 = len(E0)
    checks.record("E_k0_list_matches_count", n4 == counts["4"])
    checks.record("E_k0_points_on_curve", all(geo0.on_E(p) for p in E0))
    E0_keys = {Geometry.key(p) for p in E0}
    checks.record("E_k0_points_distinct", len(E0_keys) == n4)

    # --- model verification over k0 -----------------------------------------
    model0 = geo0.model
    nonzero = K0.elements[1:]
    lhs = nonzero**4 * ((sigma + K0(1) / nonzero) ** 4 + K0(1))
    rhs = ((model0.a * nonzero + model0.b) * nonzero + model0.c) * nonzero + model0.d
    checks.record("model_substitution_identity", bool(np.all(np.asarray(lhs == rhs))))
    # The literal form written in TASK.md (c3 t^3 + c2 t^2 + c1 t + 1), for the record.
    c0_, c1_, c2_, c3_, c4_ = geo0.taylor
    literal = ((c3_ * nonzero + c2_) * nonzero + c1_) * nonzero + c4_
    literal_ok = bool(np.all(np.asarray(lhs == literal)))
    notes.append(
        "note: cubic in the literal TASK.md index order (c3 t^3 + c2 t^2 + c1 t + 1) "
        f"is a model of E: {literal_ok}; used Y^2 = c1 t^3 + c2 t^2 + c3 t + c4"
    )
    # Smoothness: the cubic has three distinct roots in k0 and a != 0.
    roots_t = [t for t in K0.elements if is_zero(model0.rhs(t))]
    deriv_ok = all(
        not is_zero(K0(3) * model0.a * t * t + K0(2) * model0.b * t + model0.c) for t in roots_t
    )
    checks.record("model_smooth", (not is_zero(model0.a)) and len(roots_t) == 3 and deriv_ok)

    model_images = [geo0.to_model(p) for p in E0]
    checks.record("model_images_on_cubic", all(model0.on_curve(m) for m in model_images))
    image_keys = {CubicModel.key(m) for m in model_images}
    model_points = {None}
    sq_roots: dict[int, list[int]] = {}
    for e in K0.elements:
        sq_roots.setdefault(int(e * e), []).append(int(e))
    for t in K0.elements:
        for y in sq_roots.get(int(model0.rhs(t)), []):
            model_points.add((int(t), y))
    checks.record(
        "model_map_bijective",
        len(image_keys) == n4 and image_keys == model_points and len(model_points) == n4,
    )
    checks.record(
        "model_map_inverse",
        all(Geometry.key(geo0.from_model(geo0.to_model(p))) == Geometry.key(p) for p in E0),
    )
    checks.record(
        "w_to_minus_w_is_negation",
        all(
            CubicModel.key(geo0.to_model(geo0.neg_E(p))) == CubicModel.key(model0.neg(geo0.to_model(p)))
            for p in E0
        )
        and all(geo0.is_origin(geo0.add(p, geo0.neg_E(p))) for p in E0),
    )

    # --- group-law sanity -----------------------------------------------------
    rng = random.Random(209)
    lagrange_ok = all(model0.mul(n4, m) is None for m in model_images)
    checks.record("lagrange_640_kills_E_k0", lagrange_ok)
    assoc_ok = True
    comm_ok = True
    for _ in range(300):
        p, r, s = (model_images[rng.randrange(n4)] for _ in range(3))
        left = model0.add(model0.add(p, r), s)
        right = model0.add(p, model0.add(r, s))
        assoc_ok &= CubicModel.key(left) == CubicModel.key(right)
        comm_ok &= CubicModel.key(model0.add(p, r)) == CubicModel.key(model0.add(r, p))
    checks.record("associativity_sample", assoc_ok)
    checks.record("commutativity_sample", comm_ok)
    # Cross-check against the quartic itself: for affine P1, P2 with s1, s2,
    # sigma distinct, the parabola w = g(s) through P1, P2, o meets E again in
    # -(P1 + P2), because div(w - g) = P1 + P2 + o + R4 - 2(inf+) - 2(inf-)
    # and (inf+) + (inf-) ~ 2(o).
    affine = [p for p in E0 if p[0] == "aff" and not same(p[1], sigma)]
    tested = 0
    parabola_ok = True
    attempts = 0
    while tested < 200 and attempts < 5000:
        attempts += 1
        p1 = affine[rng.randrange(len(affine))]
        p2 = affine[rng.randrange(len(affine))]
        s1, w1, s2, w2 = p1[1], p1[2], p2[1], p2[2]
        if same(s1, s2):
            continue
        nodes = [(s1, w1), (s2, w2), (sigma, K0(0))]
        # Lagrange interpolation, coefficients of g low first.
        g = [K0(0), K0(0), K0(0)]
        for i, (si, wi) in enumerate(nodes):
            others = [nodes[j][0] for j in range(3) if j != i]
            denom = (si - others[0]) * (si - others[1])
            scale = wi / denom
            # (s - o0)(s - o1) = s^2 - (o0 + o1) s + o0 o1
            g[0] = g[0] + scale * others[0] * others[1]
            g[1] = g[1] - scale * (others[0] + others[1])
            g[2] = g[2] + scale
        if same(g[2] * g[2], K0(1)):
            continue
        r4 = geo0.neg_E(geo0.add(p1, p2))
        if r4[0] != "aff":
            parabola_ok = False
            break
        s4 = r4[1]
        parabola_ok &= same(r4[2], g[0] + g[1] * s4 + g[2] * s4 * s4)
        tested += 1
    checks.record("quartic_parabola_cross_check", parabola_ok and tested == 200)

    # --- branch points ----------------------------------------------------------
    branch = [p for p in E0 if p[0] == "aff" and is_zero(p[2])]
    branch_sorted = sorted(branch, key=lambda p: encode_k0(p[1]))
    branch_two_torsion = len(branch) == 4 and any(
        Geometry.key(b) == Geometry.key(origin) for b in branch
    )
    for b in branch:
        doubled = geo0.add(b, b)
        is_o = Geometry.key(b) == Geometry.key(origin)
        branch_two_torsion &= geo0.is_origin(doubled)
        branch_two_torsion &= is_o or not geo0.is_origin(b)
    checks.record("branch_points_two_torsion", branch_two_torsion)
    branch_keys = {Geometry.key(b) for b in branch}

    # --- D(k0) and h -------------------------------------------------------------
    els = K0.elements
    x4 = els**4
    grid = x4[:, None] + x4[None, :]
    affine_idx = np.argwhere(np.asarray(grid == K0(1)))
    D0 = [(els[int(i)], els[int(j)], K0(1)) for i, j in affine_idx]
    z0_idx = np.flatnonzero(np.asarray(x4 + K0(1) == 0))
    D0_z0 = [(els[int(i)], K0(1), K0(0)) for i in z0_idx]
    D0_all = D0 + D0_z0
    D_k0_count = len(D0_all)
    checks.record(
        "D_k0_points_on_D",
        all(same(X**4 + Y**4, Z**4) for X, Y, Z in D0_all),
    )
    images_D0 = [h_point(K0, X, Y, Z) for X, Y, Z in D0_all]
    h_into = all(geo0.on_E(p) and Geometry.key(p) in E0_keys for p in images_D0)
    z0_images = {Geometry.key(h_point(K0, X, Y, Z)) for X, Y, Z in D0_z0}
    h_z0_branch = len(D0_z0) == 4 and z0_images == branch_keys
    # Paper's identity h o g_a = h (a^2 = 1) and [-1] o h (a^2 = -1), on all of D(k0).
    sign_identity_ok = True
    for a_int in range(1, PRIME):
        a = K0(a_int)
        for (X, Y, Z), image in zip(D0_all, images_D0):
            moved = h_point(K0, a * X, a * Y, Z)
            expected = image if (a_int * a_int) % PRIME == 1 else geo0.neg_E(image)
            sign_identity_ok &= Geometry.key(moved) == Geometry.key(expected)
    checks.record("h_g_a_sign_identity_on_D_k0", sign_identity_ok)

    # --- Q --------------------------------------------------------------------
    Q = ("aff", alpha, K0(2) - alpha)
    checks.record("Q_on_E_k0", geo0.on_E(Q) and Geometry.key(Q) in E0_keys)
    Qm = geo0.to_model(Q)
    order = n4
    for p in factorize(n4):
        while order % p == 0 and model0.mul(order // p, Qm) is None:
            order //= p
    checks.record("Q_order_divides_count", model0.mul(order, Qm) is None)
    Q_order = order

    five_torsion = 0
    five_multiples = set()
    for m in model_images:
        m5 = model0.mul(PRIME, m)
        if m5 is None:
            five_torsion += 1
        five_multiples.add(CubicModel.key(m5))
    Q_in_5E_k0_direct = CubicModel.key(Qm) in five_multiples

    cof0 = n4 // PRIME
    checks.record("k0_cofactor_is_128", n4 % PRIME == 0 and cof0 == 128)
    checks.record("v5_E_k0_is_one", valuation(n4, PRIME) == 1)
    Q_times_128 = geo0.mul(cof0, Q)

    n8 = counts["8"]
    cof8 = n8 // PRIME
    checks.record("k_cofactor_is_78336", n8 % PRIME == 0 and cof8 == 78336)
    # 5E(k) = ker[cof8] exactly because v_5(#E(k)) = 1.
    checks.record("v5_E_k_is_one", valuation(n8, PRIME) == 1)
    QK = phi_point(Q)
    Q_times_78336_K = geoK.mul(cof8, QK)
    Q_times_78336 = back_point(Q_times_78336_K)
    checks.record(
        "Q_times_78336_same_over_k0",
        Geometry.key(Q_times_78336) == Geometry.key(geo0.mul(cof8, Q)),
    )
    Q_in_5E_k = geoK.is_origin(Q_times_78336_K)

    # --- P -------------------------------------------------------------------
    target = phi(K0(2) - alpha)
    roots_beta = np.flatnonzero(np.asarray(K.elements**2 == target))
    fibre_k = len(roots_beta)  # points (alpha : 1 : Z), Z^2 = 2 - alpha
    if fibre_k == 0:
        raise ValueError("2 - alpha has no square root in k")
    beta = K.elements[int(roots_beta[0])]
    PX, PY, PZ = phi(alpha), K(1), beta
    # Points with Y = 0 map to infinity, so they are not over the affine Q;
    # each (alpha : 1 : Z) with Z^2 = 2 - alpha lies on D:
    checks.record(
        "fibre_over_Q_k_points_on_D",
        all(same(PX**4 + K(1), K.elements[int(i)] ** 4) for i in roots_beta),
    )
    minpoly = beta.minimal_poly()
    minpoly_low = poly_low_first(minpoly)
    mp_value = K(0)
    for c in reversed(minpoly_low):
        mp_value = mp_value * beta + K(c)
    checks.record(
        "minpoly_valid",
        minpoly_low[-1] == 1 and bool(minpoly.is_irreducible()) and is_zero(mp_value),
    )
    P_in_k0 = in_k0(beta)
    # Trace/norm canonicity needs -beta to be a conjugate of beta, i.e. beta not in k0.
    checks.record("beta_not_in_k0_for_canonical_lift_data", not P_in_k0)
    P_on_D = same(PX**4 + PY**4, PZ**4)
    P_Z_nonzero = not is_zero(PZ)
    hP = h_point(K, PX, PY, PZ)
    h_P_equals_Q = Geometry.key(hP) == Geometry.key(QK)
    fibre_k0 = sum(1 for p in images_D0 if Geometry.key(p) == Geometry.key(Q))

    # --- orbit and weighted sums -------------------------------------------------
    orbit = []
    orbit_images_K = []
    negQK = geoK.neg_E(QK)
    for a_int in range(1, PRIME):
        a = K(a_int)
        image = h_point(K, a * PX, a * PY, PZ)
        orbit_images_K.append(image)
        if Geometry.key(image) == Geometry.key(QK):
            sign = 1
        elif Geometry.key(image) == Geometry.key(negQK):
            sign = -1
        else:
            sign = 0
        orbit.append({"a": a_int, "image": encode_point(back_point(image)), "sign": sign})
    checks.record(
        "orbit_signs_follow_a_squared",
        [o["sign"] for o in orbit] == [1 if (a * a) % PRIME == 1 else -1 for a in range(1, PRIME)],
    )

    def weighted(weights):
        total = geoK.origin()
        for wgt, image in zip(weights, orbit_images_K):
            total = geoK.add(total, geoK.mul(wgt, image))
        return total

    lifts = [a * a for a in range(1, PRIME)]
    reduced = [(a * a) % PRIME for a in range(1, PRIME)]
    linear = list(range(1, PRIME))
    sum_int = weighted(lifts)
    sum_red = weighted(reduced)
    sum_lin = weighted(linear)
    four_Q_K = geoK.mul(4, QK)
    four_Q = geo0.mul(4, Q)
    checks.record("four_Q_same_over_k", Geometry.key(back_point(four_Q_K)) == Geometry.key(four_Q))
    weighted_equals = Geometry.key(sum_int) == Geometry.key(four_Q_K)
    red_minus = geoK.add(sum_red, geoK.neg_E(four_Q_K))
    reduced_minus_in = geoK.is_origin(geoK.mul(cof8, red_minus))
    four_Q_in = geoK.is_origin(geoK.mul(cof8, four_Q_K))
    weight_a_in = geoK.is_origin(geoK.mul(cof8, sum_lin))
    scalar_sum = sum(reduced) % PRIME

    # --- local data: R = (Z/5^6)[u]/(Phi) ----------------------------------------
    cyclo = [comb(PRIME, i + 1) for i in range(PRIME)]  # ((u+1)^5 - 1)/u
    eisenstein = (
        cyclo[-1] == 1
        and all(c % PRIME == 0 for c in cyclo[:-1])
        and cyclo[0] % (PRIME * PRIME) != 0
    )
    divisible = all(c % PRIME == 0 for c in cyclo[:-1])
    unit = [c // PRIME for c in cyclo[:-1]] if divisible else [0, 0, 0, 0]
    unit_identity = divisible and [PRIME * e for e in unit] + [1] == cyclo
    ring = CyclotomicRing(cyclo)
    u_el = ring.u()
    checks.record(
        "u4_equals_minus5_e_in_R",
        ring.power(u_el, 4) == ring.scale(-PRIME, unit),
    )
    rho, rho_unique = hensel_digits_R(
        ring, lambda x: ring.add(ring.mul(ring.power(x, 4), unit), ring.scale(-1, ring.one())), 1
    )
    rho_ok = ring.mul(ring.power(rho, 4), unit) == ring.one() and rho[0] % PRIME == 1
    checks.record("rho_solves_and_unique", rho_ok and rho_unique)
    t_el = ring.mul(u_el, rho)
    t4_ok = ring.power(t_el, 4) == [(-PRIME) % MODULUS, 0, 0, 0]
    teich = []
    teich_ok = True
    for c in range(1, PRIME):
        omega = teichmuller_digits(c)
        if omega is None:
            teich_ok = False
            omega = 0
        teich_ok &= pow(omega, 4, MODULUS) == 1 and omega % PRIME == c
        teich_ok &= omega == pow(c, PRIME ** (PRECISION - 1), MODULUS)
        teich.append(omega)
    checks.record("teichmuller_ok", teich_ok)
    ratio_ok = True
    for c, omega in zip(range(1, PRIME), teich):
        delta_u = ring.add(ring.power(ring.add(ring.one(), u_el), c), ring.scale(-1, ring.one()))
        # delta_c is a well-defined ring endomorphism of R:
        ratio_ok &= ring.evaluate(cyclo, delta_u) == [0, 0, 0, 0]
        ratio_ok &= ring.substitute(t_el, delta_u) == ring.scale(omega, t_el)
    local = {
        "cyclotomic_shift": cyclo,
        "eisenstein": bool(eisenstein),
        "unit": unit,
        "unit_identity": bool(unit_identity),
        "precision": PRECISION,
        "rho": [int(v) for v in rho],
        "t": [int(v) for v in t_el],
        "t4_equals_minus5": bool(t4_ok),
        "teichmuller": teich,
        "galois_ratio_holds": bool(ratio_ok),
    }

    # --- lift data: V = W(k)/5^6 ----------------------------------------------
    k_modulus = poly_low_first(K.irreducible_poly)
    V = GaloisRing(k_modulus, K)
    checks.record("k_modulus_monic_degree_8", len(k_modulus) == 9 and k_modulus[-1] == 1)
    basis_ok = True
    for _ in range(200):
        a = K(rng.randrange(PRIME**8))
        b = K(rng.randrange(PRIME**8))
        basis_ok &= same(V.residue(V.mul(V.lift(a), V.lift(b))), a * b)
    checks.record("galois_ring_reduces_to_k", basis_ok)
    q = PRIME**8
    inv_beta = K(1) / beta
    Y0 = V.power(V.lift(inv_beta), q**(PRECISION - 1))
    checks.record("Y0_is_teichmuller", V.power(Y0, q) == Y0 and same(V.residue(Y0), inv_beta))
    target_x = V.sub(V.one(), V.power(Y0, 4))
    x_bar = PX / beta
    X0 = V.lift(x_bar)

    def g_x(x):
        return V.sub(V.power(x, 4), target_x)

    lift_ok = all(c % PRIME == 0 for c in g_x(X0)) and not is_zero(x_bar)
    derivative_bar = K(4) * x_bar**3
    for j in range(1, PRECISION):
        value = g_x(X0)
        if any(c % PRIME**j for c in value):
            lift_ok = False
            break
        g_bar = V.residue([c // PRIME**j for c in value])
        digit = -g_bar / derivative_bar
        X0 = V.add(X0, V.scale(PRIME**j, V.lift(digit)))
    lift_ok &= g_x(X0) == [0] * 8
    checks.record("X0_hensel_lift", lift_ok)
    fermat = V.add(V.power(X0, 4), V.power(Y0, 4)) == V.one()
    reduces = same(V.residue(X0), x_bar) and same(V.residue(Y0), inv_beta)
    split_ok = True
    for c, omega in zip(range(1, PRIME), teich):
        cX, cY = V.scale(omega, X0), V.scale(omega, Y0)
        split_ok &= V.add(V.power(cX, 4), V.power(cY, 4)) == V.one()
        gX, gY, gZ = K(c) * PX, K(c) * PY, PZ
        split_ok &= same(V.residue(cX), gX / gZ) and same(V.residue(cY), gY / gZ)
    lift = {
        "precision": PRECISION,
        "Y0_trace": V.trace(Y0),
        "Y0_norm": V.norm(Y0),
        "X0_trace": V.trace(X0),
        "X0_norm": V.norm(X0),
        "fermat_holds": bool(fermat),
        "reduces_to_P": bool(reduces),
        "split_points_reduce_to_orbit": bool(split_ok),
    }

    summary = {
        "schema": SCHEMA,
        "k0_modulus": k0_modulus,
        "k0_modulus_irreducible": k0_modulus_irreducible,
        "alpha_order": alpha_order,
        "origin": encode_point(origin),
        "frobenius_traces": traces,
        "point_counts_enumerated": counts,
        "point_counts_recursion": counts_rec,
        "branch_points": [encode_point(b) for b in branch_sorted],
        "branch_points_two_torsion": bool(branch_two_torsion),
        "D_k0_count": D_k0_count,
        "h_maps_D_k0_into_E_k0": bool(h_into),
        "h_Z0_to_branch": bool(h_z0_branch),
        "Q": encode_point(Q),
        "Q_order": Q_order,
        "E_k0_five_torsion_count": five_torsion,
        "E_k0_5E_size": len(five_multiples),
        "Q_in_5E_k0_direct": bool(Q_in_5E_k0_direct),
        "Q_times_128": encode_point(Q_times_128),
        "Q_times_78336": encode_point(Q_times_78336),
        "Q_in_5E_k_criterion": bool(Q_in_5E_k),
        "P_X_over_Y": encode_k0(back(PX / PY)),
        "P_Z_over_Y_squared": encode_k0(back((PZ / PY) ** 2)),
        "P_Z_over_Y_minpoly": minpoly_low,
        "P_Z_over_Y_in_k0": bool(P_in_k0),
        "P_on_D": bool(P_on_D),
        "P_Z_nonzero": bool(P_Z_nonzero),
        "h_P_equals_Q": bool(h_P_equals_Q),
        "fibre_over_Q_k0_count": fibre_k0,
        "fibre_over_Q_k_count": fibre_k,
        "orbit": orbit,
        "four_Q": encode_point(four_Q),
        "weighted_sum_integer_lifts": encode_point(back_point(sum_int)),
        "weighted_sum_reduced_weights": encode_point(back_point(sum_red)),
        "weighted_sum_equals_four_Q": bool(weighted_equals),
        "reduced_minus_four_Q_in_5E_k": bool(reduced_minus_in),
        "four_Q_in_5E_k": bool(four_Q_in),
        "weight_a_sum": encode_point(back_point(sum_lin)),
        "weight_a_sum_in_5E_k": bool(weight_a_in),
        "scalar_sum_mod5": scalar_sum,
        "local": local,
        "lift": lift,
    }

    # --- the checks that make up "the lemma holds" ------------------------------
    expect_true = [
        "k0_modulus_irreducible",
        "branch_points_two_torsion",
        "h_maps_D_k0_into_E_k0",
        "h_Z0_to_branch",
        "P_on_D",
        "P_Z_nonzero",
        "h_P_equals_Q",
        "weighted_sum_equals_four_Q",
        "reduced_minus_four_Q_in_5E_k",
    ]
    expect_false = ["Q_in_5E_k0_direct", "Q_in_5E_k_criterion", "four_Q_in_5E_k"]
    for name in expect_true:
        checks.record(f"summary:{name}", summary[name] is True)
    for name in expect_false:
        checks.record(f"summary:not {name}", summary[name] is False)
    checks.record("summary:counts_enumerated_eq_recursion", counts == counts_rec)
    checks.record("summary:Q_order_multiple_of_5", Q_order % PRIME == 0)
    for name in ("eisenstein", "unit_identity", "t4_equals_minus5", "galois_ratio_holds"):
        checks.record(f"summary:local.{name}", local[name] is True)
    for name in ("fermat_holds", "reduces_to_P", "split_points_reduce_to_orbit"):
        checks.record(f"summary:lift.{name}", lift[name] is True)
    return summary


def canonical_bytes(summary: dict) -> bytes:
    return json.dumps(summary, sort_keys=True, separators=(",", ":")).encode("ascii")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--summary-json", metavar="PATH", help="write the hashed bytes to PATH")
    args = parser.parse_args(argv)

    checks = Checks()
    notes: list[str] = []
    summary = build_summary(checks, notes)
    payload = canonical_bytes(summary)
    digest = hashlib.sha256(payload).hexdigest()
    if args.summary_json:
        with open(args.summary_json, "wb") as handle:
            handle.write(payload)

    print("family 209 orbit: independent implementation (cubic model in t = 1/(s - sigma))")
    print(f"#E(F_5^m), m = 1, 2, 4, 8: {summary['point_counts_enumerated']}")
    print(f"Q_order = {summary['Q_order']}, D_k0_count = {summary['D_k0_count']}")
    print(f"orbit signs = {[o['sign'] for o in summary['orbit']]}")
    print(f"lift: {summary['lift']}")
    for line in notes:
        print(line)
    print(f"checks passed: {sum(1 for _, ok in checks.items if ok)}/{len(checks.items)}")
    failed = checks.failed()
    for name in failed:
        print(f"FAILED: {name}")
    print(f"summary_sha256 = {digest}")
    if failed:
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
