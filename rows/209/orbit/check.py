#!/usr/bin/env python3
"""Exact checks for explicit objects in Lemma lem:orbit (row 209, Gersten).

Target: Lemma ``lem:orbit`` of *An Integral Counterexample to Gersten's
Conjecture* (openai/math at fd4aeeb2ee4f, ``build/source/sections/
geometry.tex`` lines 101-166), used at ``main-proof.tex`` lines 102-113, and
the local-algebra identities of ``geometry.tex`` lines 194-235.

Explicit objects (hand-rolled arithmetic, standard library only):

* k_0 = F_5[alpha]/(alpha^4 + 4 alpha^2 + 4 alpha + 2)   (Conway polynomial);
* k = F_5[beta]/(M8(beta)), M8(T) = m4(4 T^2 + 2), with the embedding
  k_0 -> k, alpha -> 4 beta^2 + 2, so that beta^2 = 2 - alpha;
* origin o = (sigma, 0) with sigma = alpha^78, a branch point of E;
* Q = (alpha, 2 - alpha) on E: w^2 = s^4 + 1, a k_0-point;
* P = (alpha : 1 : beta) on D: X^4 + Y^4 = Z^4, a k-point with h(P) = Q.

The group law is the chord-tangent law of the Weierstrass model
y^2 = x^3 + B x^2 + C A x + A^2 obtained by x = A/(s - sigma),
y = A w/(s - sigma)^2 (A, B, C the Taylor coefficients of s^4 + 1 at sigma);
the model map is checked to be a bijection E(k_0) -> W(k_0) taking o to O and
w -> -w to negation.  Membership in 5E(k) is decided by [#E(k)/5] R = O,
which is exact because v_5(#E(k)) = 1 (PROOF.md, section 2); over k_0 it is
also decided by enumerating 5E(k_0).

Usage:
    python3 check.py                                  # RESULT: holds, exit 0
    python3 check.py --negative-control NAME          # RESULT: fails, exit 1
    python3 check.py --summary-json PATH              # also write the hashed bytes
"""

import argparse
import hashlib
import itertools
import json
import math
import sys
import time

SUMMARY_SCHEMA = "family209-orbit-summary/1"
P5 = 5
M4 = (2, 4, 4, 0, 1)            # alpha^4 + 4 alpha^2 + 4 alpha + 2, low first
SIGMA_EXPONENT = 78             # sigma = alpha^78, a primitive 8th root of 1
Q_S = (0, 1, 0, 0)              # alpha
Q_W = (2, 4, 0, 0)              # 2 + 4 alpha = 2 - alpha
LOCAL_PRECISION = 6
LIFT_PRECISION = 6

# Values stated in geometry.tex (lines 119-131) and the brief's #E(k).
PAPER_COUNT_F5 = 4
PAPER_A1 = 2
PAPER_A4 = -14
PAPER_COUNT_K0 = 640
STATED_COUNT_K = 391680          # 2^9 * 3^2 * 5 * 17

CONTROLS = ("weight-a", "branch-point", "p-over-k0", "twist-2s4", "q-in-5E")

# Canonical summary hash; the independent implementation reproduces it.
EXPECTED_SUMMARY_SHA256 = (
    "9d83cda81d41eaba850b08a75793e4260db33d9ffc20506b6e80cef63d968732")


# ---------------------------------------------------------------------------
# Polynomials over F_5 (lists, lowest degree first)

def ptrim(a):
    a = [c % P5 for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def pmul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return ptrim(r)


def pdivmod(a, b):
    a = ptrim(a)
    b = ptrim(b)
    inv_lead = pow(b[-1], P5 - 2, P5)
    q = [0] * max(len(a) - len(b) + 1, 1)
    while len(a) >= len(b) and a:
        c = a[-1] * inv_lead % P5
        sh = len(a) - len(b)
        q[sh] = c
        for i, y in enumerate(b):
            a[sh + i] = (a[sh + i] - c * y) % P5
        a = ptrim(a)
    return ptrim(q), a


def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        a, b = b, pdivmod(a, b)[1]
    if a:                                   # make the gcd monic
        inv_lead = pow(a[-1], P5 - 2, P5)
        a = [(c * inv_lead) % P5 for c in a]
    return a


def ppowmod(base, e, m):
    r = [1]
    base = pdivmod(base, m)[1]
    while e:
        if e & 1:
            r = pdivmod(pmul(r, base), m)[1]
        base = pdivmod(pmul(base, base), m)[1]
        e >>= 1
    return r


def rabin_irreducible(m):
    """Rabin's test over F_5 for a monic m of degree n."""
    if len(m) < 2 or m[-1] % P5 != 1:
        return False                       # only monic, positive degree
    n = len(m) - 1
    x = [0, 1]
    if ptrim(ppowmod(x, P5 ** n, m)) != ptrim(pdivmod(x, m)[1]):
        return False
    primes = [p for p in range(2, n + 1)
              if n % p == 0 and all(p % d for d in range(2, p))]
    for p in primes:
        h = ppowmod(x, P5 ** (n // p), m)
        diff = ptrim([(c - d) for c, d in itertools.zip_longest(h, x, fillvalue=0)])
        if pgcd(diff, m) != [1]:
            return False
    return True


def eisenstein_at_5(coeffs):
    """Monic integer polynomial (low first), Eisenstein at the prime 5."""
    return (coeffs[-1] == 1 and all(c % 5 == 0 for c in coeffs[:-1])
            and coeffs[0] % 25 != 0)


def compose_quadratic(m, c2, c0):
    """m(c2 T^2 + c0) as a polynomial in T over F_5."""
    inner = [c0 % P5, 0, c2 % P5]
    result = []
    power = [1]
    for coeff in m:
        result = ptrim([x + coeff * y for x, y in
                        itertools.zip_longest(result, power, fillvalue=0)])
        power = pmul(power, inner)
    return result


# ---------------------------------------------------------------------------
# Finite fields F_5[t]/(m(t)); elements are tuples, lowest degree first.

class Field:
    def __init__(self, mod, name):
        self.mod = tuple(mod)
        self.n = len(mod) - 1
        self.q = P5 ** self.n
        self.name = name

    def reduce(self, coeffs):
        r = [c % P5 for c in coeffs]
        n, m = self.n, self.mod
        for top in range(len(r) - 1, n - 1, -1):
            c = r[top]
            if c:
                base = top - n
                for i in range(n + 1):
                    r[base + i] = (r[base + i] - c * m[i]) % P5
        r = r[:n] + [0] * (n - len(r))
        return tuple(r)

    def const(self, v):
        return self.reduce([v])

    def zero(self):
        return (0,) * self.n

    def one(self):
        return self.const(1)

    def add(self, a, b):
        return tuple((x + y) % P5 for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple((x - y) % P5 for x, y in zip(a, b))

    def neg(self, a):
        return tuple((-x) % P5 for x in a)

    def mul(self, a, b):
        r = [0] * (2 * self.n - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        r[i + j] += x * y
        return self.reduce(r)

    def pow(self, a, e):
        r = self.one()
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def inv(self, a):
        if a == self.zero():
            raise ZeroDivisionError("inverse of zero")
        return self.pow(a, self.q - 2)

    def elements(self):
        return [tuple(t[::-1]) for t in itertools.product(range(P5), repeat=self.n)]

    def in_subfield(self, a, d):
        return self.pow(a, P5 ** d) == a

    def order(self, a):
        n = self.q - 1
        for p in prime_factors(n):
            while n % p == 0 and self.pow(a, n // p) == self.one():
                n //= p
        return n

    def enc(self, a):
        return sum(c * P5 ** i for i, c in enumerate(a))


def prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


# ---------------------------------------------------------------------------
# The genus-one curve E_c: w^2 = c s^4 + 1 and its Weierstrass model.
# E-points: ("aff", s, w) or ("inf", r) with r^2 = c (q = 1/s = 0, r = w/s^2).

class Quartic:
    def __init__(self, F, c4, sigma):
        self.F, self.c4 = F, F.const(c4)
        self.sigma = sigma
        f = F
        s2 = f.mul(sigma, sigma)
        # Taylor coefficients of c4 s^4 + 1 at sigma.
        self.A = f.mul(self.c4, f.mul(f.const(4), f.mul(s2, sigma)))
        self.B = f.mul(self.c4, f.mul(f.const(6), s2))
        self.C = f.mul(self.c4, f.mul(f.const(4), sigma))
        self.a2 = self.B
        self.a4 = f.mul(self.C, self.A)
        self.a6 = f.mul(self.c4, f.mul(self.A, self.A))

    def fval(self, s):
        f = self.F
        return f.add(f.mul(self.c4, f.pow(s, 4)), f.one())

    def on_curve(self, pt):
        f = self.F
        if pt[0] == "inf":
            return f.mul(pt[1], pt[1]) == self.c4
        _, s, w = pt
        return f.mul(w, w) == self.fval(s)

    def weierstrass_rhs(self, x):
        f = self.F
        return f.add(f.add(f.add(f.pow(x, 3), f.mul(self.a2, f.mul(x, x))),
                           f.mul(self.a4, x)), self.a6)

    def to_w(self, pt):
        f = self.F
        if pt[0] == "inf":
            return (f.zero(), f.mul(self.A, pt[1]))
        _, s, w = pt
        if s == self.sigma and w == f.zero():
            return None
        di = f.inv(f.sub(s, self.sigma))
        return (f.mul(self.A, di), f.mul(f.mul(self.A, w), f.mul(di, di)))

    def from_w(self, wp):
        f = self.F
        if wp is None:
            return ("aff", self.sigma, f.zero())
        x, y = wp
        if x == f.zero():
            return ("inf", f.mul(y, f.inv(self.A)))
        xi = f.inv(x)
        return ("aff", f.add(self.sigma, f.mul(self.A, xi)),
                f.mul(f.mul(self.A, y), f.mul(xi, xi)))

    # chord-tangent law on y^2 = x^3 + a2 x^2 + a4 x + a6, O = None
    def wadd(self, p1, p2):
        f = self.F
        if p1 is None:
            return p2
        if p2 is None:
            return p1
        (x1, y1), (x2, y2) = p1, p2
        if x1 == x2:
            if f.add(y1, y2) == f.zero():
                return None
            num = f.add(f.add(f.mul(f.const(3), f.mul(x1, x1)),
                              f.mul(f.const(2), f.mul(self.a2, x1))), self.a4)
            lam = f.mul(num, f.inv(f.mul(f.const(2), y1)))
        else:
            lam = f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1)))
        x3 = f.sub(f.sub(f.sub(f.mul(lam, lam), self.a2), x1), x2)
        y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1)
        return (x3, y3)

    def wneg(self, p):
        return None if p is None else (p[0], self.F.neg(p[1]))

    def wmul(self, n, p):
        if n < 0:
            return self.wmul(-n, self.wneg(p))
        r = None
        while n:
            if n & 1:
                r = self.wadd(r, p)
            p = self.wadd(p, p)
            n >>= 1
        return r

    def wsum(self, terms):
        r = None
        for coeff, p in terms:
            r = self.wadd(r, self.wmul(coeff, p))
        return r

    def worder(self, p, group_order):
        n = group_order
        for prime in prime_factors(group_order):
            while n % prime == 0 and self.wmul(n // prime, p) is None:
                n //= prime
        return n


# ---------------------------------------------------------------------------
# Point counts

def count_subfield(F, c4, d):
    """#E_c(F_{5^d}) for the subfield F_{5^d} of F, by enumeration."""
    sub = [a for a in F.elements() if F.in_subfield(a, d)]
    squares = {}
    for a in sub:
        sq = F.mul(a, a)
        squares[sq] = squares.get(sq, 0) + 1
    affine = 0
    cc = F.const(c4)
    for s in sub:
        val = F.add(F.mul(cc, F.pow(s, 4)), F.one())
        affine += squares.get(val, 0)
    at_infinity = squares.get(cc, 0)          # r^2 = c4 at q = 0
    return len(sub), affine + at_infinity, at_infinity


def count_big_field(K, c4, g):
    """#E_c(K) by enumeration with exp/log tables for a primitive g of K."""
    n = K.q - 1
    exp = [0] * n
    log = [-1] * K.q
    cur = K.one()
    for i in range(n):
        e = K.enc(cur)
        exp[i] = e
        log[e] = i
        cur = K.mul_g(cur)
    if cur != K.one() or min(log[1:]) < 0:
        raise RuntimeError("g is not primitive")
    def chi(e):
        if e == 0:
            return 0
        return 1 if log[e] % 2 == 0 else -1
    log_c4 = log[c4 % P5]
    affine = 1 + chi(1)                         # s = 0: w^2 = 1
    for j in range(n // 4):                     # s^4 = g^(4j), hit 4 times
        e = exp[(log_c4 + 4 * j) % n]
        e1 = e - 4 if e % P5 == 4 else e + 1    # add 1 to the constant digit
        affine += 4 * (1 + chi(e1))
    at_infinity = 1 + chi(c4 % P5)
    return affine + at_infinity, at_infinity


def frobenius_traces(a1, upto):
    a = [2, a1]
    for _ in range(2, upto + 1):
        a.append(a1 * a[-1] - P5 * a[-2])
    return a


# ---------------------------------------------------------------------------
# Z[u]/(Phi) mod 5^n and the Galois ring W(k) mod 5^n

def zmul_mod(a, b, mod_poly, modulus):
    """Product in (Z/modulus)[u]/(mod_poly), mod_poly monic."""
    n = len(mod_poly) - 1
    r = [0] * (2 * n - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    for top in range(len(r) - 1, n - 1, -1):
        c = r[top]
        if c:
            for i in range(n + 1):
                r[top - n + i] -= c * mod_poly[i]
    return [c % modulus for c in r[:n]]


def zpow_mod(a, e, mod_poly, modulus):
    n = len(mod_poly) - 1
    r = [1] + [0] * (n - 1)
    while e:
        if e & 1:
            r = zmul_mod(r, a, mod_poly, modulus)
        a = zmul_mod(a, a, mod_poly, modulus)
        e >>= 1
    return r


def zinv_unit(a, residue_inverse, mod_poly, modulus, steps):
    """Newton inverse of a unit, starting from a residue inverse."""
    y = list(residue_inverse)
    n = len(mod_poly) - 1
    two = [2] + [0] * (n - 1)
    for _ in range(steps):
        ay = zmul_mod(a, y, mod_poly, modulus)
        y = zmul_mod(y, [(t - s) % modulus for t, s in zip(two, ay)],
                     mod_poly, modulus)
    return y


def zsub(a, b, modulus):
    return [(x - y) % modulus for x, y in zip(a, b)]


def zscale(c, a, modulus):
    return [(c * x) % modulus for x in a]


def bareiss_det(mat):
    m = [row[:] for row in mat]
    n = len(m)
    sign, prev = 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if m[i][k] != 0), None)
            if swap is None:
                return 0
            m[k], m[swap] = m[swap], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def mult_matrix(a, mod_poly, modulus):
    n = len(mod_poly) - 1
    cols = []
    for i in range(n):
        basis = [0] * n
        basis[i] = 1
        cols.append(zmul_mod(a, basis, mod_poly, modulus))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def trace_norm(a, mod_poly, modulus):
    mat = mult_matrix(a, mod_poly, modulus)
    tr = sum(mat[i][i] for i in range(len(mat))) % modulus
    return tr, bareiss_det(mat) % modulus


# ---------------------------------------------------------------------------
# The verification

class NotEvaluated(Exception):
    """A prerequisite failed; the dependent checks are not run."""


class Report:
    def __init__(self):
        self.checks = []

    def check(self, name, ok, detail=""):
        self.checks.append((name, bool(ok), detail))

    def ok(self):
        return all(ok for _, ok, _ in self.checks)


def build_fields():
    K0 = Field(M4, "k0")
    M8 = compose_quadratic(list(M4), 4, 2)
    K = Field(M8, "k")
    beta = K.reduce([0, 1])
    # A primitive element g = beta^2 + c1 beta + c0 of K (no linear one is
    # primitive), used only for the exp/log tables of the point count.
    m = K.mod
    def mul_beta(a):
        top = a[-1]
        r = [0] + list(a[:-1])
        if top:
            r = [(r[i] - top * m[i]) % P5 for i in range(8)]
        return r
    for c1, c0 in itertools.product(range(P5), repeat=2):
        g = K.reduce([c0, c1, 1])
        if K.order(g) == K.q - 1:
            break
    else:
        raise RuntimeError("no primitive beta^2 + c1 beta + c0")
    def mul_g(a, c1=c1, c0=c0):
        b1 = mul_beta(a)
        b2 = mul_beta(b1)
        return tuple((x + c1 * y + c0 * z) % P5 for x, y, z in zip(b2, b1, a))
    K.mul_g = mul_g
    K.g_const = (c0, c1, 1)
    iota_alpha = K.add(K.mul(K.const(4), K.mul(beta, beta)), K.const(2))
    powers = [K.one()]
    for _ in range(3):
        powers.append(K.mul(powers[-1], iota_alpha))
    def iota(a):
        r = K.zero()
        for c_i, p in zip(a, powers):
            r = K.add(r, K.mul(K.const(c_i), p))
        return r
    image = {iota(a): a for a in K0.elements()}
    return K0, K, M8, beta, iota_alpha, iota, image


def encode_point(pt, back):
    if pt[0] == "inf":
        return {"inf": 1 if back(pt[1]) == (1, 0, 0, 0) else -1}
    return {"s": list(back(pt[1])), "w": list(back(pt[2]))}


def run(control=None):
    rep = Report()
    t0 = time.perf_counter()
    K0, K, M8, beta, iota_alpha, iota, image = build_fields()
    alpha = K0.reduce([0, 1])
    c4 = 2 if control == "twist-2s4" else 1

    # --- fields -----------------------------------------------------------
    rep.check("m4 irreducible (Rabin)", rabin_irreducible(list(M4)))
    rep.check("M8 = m4(4T^2+2) irreducible (Rabin)", rabin_irreducible(M8))
    rep.check("M8 monic of degree 8", len(M8) == 9 and M8[-1] == 1, str(M8))
    alpha_order = K0.order(alpha)
    rep.check("alpha primitive in k0 (order 624)", alpha_order == 624)
    m4_at = K.zero()
    for i, coeff in enumerate(M4):
        m4_at = K.add(m4_at, K.mul(K.const(coeff), K.pow(iota_alpha, i)))
    rep.check("iota(alpha) is a root of m4 in k", m4_at == K.zero())
    rep.check("iota(alpha) lies in the subfield of order 625",
              K.in_subfield(iota_alpha, 4))
    rep.check("iota is injective on k0", len(image) == 625)
    # iota is evaluation at a root of m4, hence a ring map; spot-check it.
    rep.check("iota is multiplicative on 272 sample pairs (alpha^i, alpha^j)",
              all(iota(K0.mul(K0.pow(alpha, i), K0.pow(alpha, j))) ==
                  K.mul(iota(K0.pow(alpha, i)), iota(K0.pow(alpha, j)))
                  for i in range(0, 624, 37) for j in range(0, 624, 41)))
    rep.check("beta^2 = iota(2 - alpha)",
              K.mul(beta, beta) == iota(K0.reduce([2, -1])))
    rep.check("8 divides 5^4 - 1", (P5 ** 4 - 1) % 8 == 0)

    def back(x):                       # k0 coordinates of an element of iota(k0)
        return image[x]

    # --- the curve, origin, Weierstrass model ----------------------------
    sigma0 = K0.pow(alpha, SIGMA_EXPONENT)
    if c4 != 1:
        roots = sorted(a for a in K0.elements()
                       if K0.add(K0.mul(K0.const(c4), K0.pow(a, 4)), K0.one()) == K0.zero())
        sigma0 = roots[0]
    E0 = Quartic(K0, c4, sigma0)
    E = Quartic(K, c4, iota(sigma0))
    rep.check("sigma is a root of c s^4 + 1", E0.fval(sigma0) == K0.zero())
    roots = [a for a in K0.elements() if E0.fval(a) == K0.zero()]
    rep.check("c s^4 + 1 has four distinct roots in k0", len(roots) == 4)
    rep.check("model identity x^4 f(sigma + A/x) = A^2 W(x) at all x in k0^x",
              all(K0.mul(K0.pow(x, 4), E0.fval(K0.add(sigma0, K0.mul(E0.A, K0.inv(x)))))
                  == K0.mul(K0.mul(E0.A, E0.A), E0.weierstrass_rhs(x))
                  for x in K0.elements() if x != K0.zero()))

    # E(k0) by enumeration
    sq0 = {}
    for a in K0.elements():
        sq0.setdefault(K0.mul(a, a), []).append(a)
    pts0 = []
    for s in K0.elements():
        for w in sq0.get(E0.fval(s), []):
            pts0.append(("aff", s, w))
    for r in sq0.get(E0.c4, []):
        pts0.append(("inf", r))
    wpts = [E0.to_w(p) for p in pts0]
    rep.check("model map sends E(k0) onto distinct points of W",
              len(set(wpts)) == len(pts0)
              and all(wp is None or K0.mul(wp[1], wp[1]) == E0.weierstrass_rhs(wp[0])
                      for wp in wpts))
    wcount = 1 + sum(len(sq0.get(E0.weierstrass_rhs(x), [])) for x in K0.elements())
    rep.check("#W(k0) = #E(k0) (bijection)", wcount == len(pts0))
    rep.check("model map inverse is the identity on E(k0)",
              all(E0.from_w(E0.to_w(p)) == p for p in pts0))
    rep.check("w -> -w is negation for origin o",
              all(E0.to_w(("aff", p[1], K0.neg(p[2])) if p[0] == "aff" else
                          ("inf", K0.neg(p[1]))) == E0.wneg(E0.to_w(p)) for p in pts0))

    # --- point counts -----------------------------------------------------
    counts = {}
    for d in (1, 2):
        _, cnt, inf = count_subfield(K0, c4, d)
        counts[str(d)] = cnt
    counts["4"] = len(pts0)
    cnt8, inf8 = count_big_field(K, c4, None)
    counts["8"] = cnt8
    a1 = P5 + 1 - counts["1"]
    traces = frobenius_traces(a1, 8)
    recursion = {str(m): P5 ** m + 1 - traces[m] for m in (1, 2, 4, 8)}
    rep.check("#E(F_5) = 4 (paper line 119)", counts["1"] == PAPER_COUNT_F5,
              str(counts["1"]))
    rep.check("Frobenius polynomial T^2 - 2T + 5 (a_1 = 2)", a1 == PAPER_A1, str(a1))
    rep.check("a_4 = -14 (paper line 129)", traces[4] == PAPER_A4, str(traces[4]))
    rep.check("#E(k0) = 640 (paper line 131)", counts["4"] == PAPER_COUNT_K0,
              str(counts["4"]))
    rep.check("#E(k) = 391680 = 2^9 3^2 5 17", counts["8"] == STATED_COUNT_K
              and STATED_COUNT_K == 2 ** 9 * 3 ** 2 * 5 * 17, str(counts["8"]))
    rep.check("enumerated counts equal the recursion for m = 1, 2, 4, 8",
              counts == recursion, f"{counts} vs {recursion}")
    N0, N = counts["4"], counts["8"]
    v5 = lambda n: next(e for e in range(40) if n % P5 ** (e + 1))
    rep.check("v_5(#E(k0)) = v_5(#E(k)) = 1", v5(N0) == 1 and v5(N) == 1)

    # --- origin, branch points -------------------------------------------
    origin = ("aff", sigma0, K0.zero())
    branch = sorted([("aff", r, K0.zero()) for r in roots], key=lambda p: p[1])
    rep.check("branch points are 2-torsion, nonzero except o",
              all(E0.wmul(2, E0.to_w(b)) is None and (b == origin or E0.to_w(b) is not None)
                  for b in branch))

    # --- D(k0) and h -----------------------------------------------------
    fourth = {}
    for a in K0.elements():
        fourth.setdefault(K0.pow(a, 4), []).append(a)
    d_pts = []                          # (X, Y, Z) normalized: Y = 1, or Y = 0, X = 1
    for X in K0.elements():
        for Z in fourth.get(K0.add(K0.pow(X, 4), K0.one()), []):
            d_pts.append((X, K0.one(), Z))
    for Z in fourth.get(K0.one(), []):
        d_pts.append((K0.one(), K0.zero(), Z))

    def h0(pt):
        X, Y, Z = pt
        if Y != K0.zero():
            yi = K0.inv(Y)
            return ("aff", K0.mul(X, yi), K0.mul(K0.mul(Z, Z), K0.mul(yi, yi)))
        xi = K0.inv(X)
        return ("inf", K0.mul(K0.mul(Z, Z), K0.mul(xi, xi)))
    images = [h0(p) for p in d_pts]
    rep.check("h maps D(k0) into E(k0)", all(E0.on_curve(p) for p in images))
    z0_images = sorted({h0(p) for p in d_pts if p[2] == K0.zero()}, key=lambda p: p[1])
    rep.check("h maps the Z = 0 points of D(k0) onto the four branch points",
              z0_images == branch and sum(1 for p in d_pts if p[2] == K0.zero()) == 4)

    # --- local algebra (geometry.tex:194-235) -----------------------------
    binom = [math.comb(5, i) for i in range(6)]   # (u+1)^5, low first
    cyc = binom[1:]                               # ((u+1)^5 - 1)/u
    eisen = eisenstein_at_5(cyc)
    rep.check("((u+1)^5 - 1)/u = u^4 + 5u^3 + 10u^2 + 10u + 5", cyc == [5, 10, 10, 5, 1])
    rep.check("Eisenstein at 5", eisen)
    unit = [(c - (1 if i == 4 else 0)) // 5 for i, c in enumerate(cyc)][:4]
    rep.check("u^4/(-5) = 1 + 2u + 2u^2 + u^3", unit == [1, 2, 2, 1])
    rep.check("u^4 + 5(1 + 2u + 2u^2 + u^3) = Phi_5(u+1) in Z[u]",
              [5 * c for c in unit] + [1] == cyc)
    mod_l = 5 ** LOCAL_PRECISION
    steps = 2 * (4 * LOCAL_PRECISION).bit_length() + 2
    e_l = [c % mod_l for c in unit]
    one_l = [1, 0, 0, 0]
    rho = list(one_l)
    for _ in range(steps):
        r3 = zpow_mod(rho, 3, cyc, mod_l)
        fval = zsub(zmul_mod(e_l, zmul_mod(r3, rho, cyc, mod_l), cyc, mod_l), one_l, mod_l)
        deriv = zscale(4, zmul_mod(e_l, r3, cyc, mod_l), mod_l)
        dinv = zinv_unit(deriv, [pow(deriv[0] % 5, 3, 5), 0, 0, 0], cyc, mod_l, steps)
        rho = zsub(rho, zmul_mod(fval, dinv, cyc, mod_l), mod_l)
    rho_ok = (zmul_mod(e_l, zpow_mod(rho, 4, cyc, mod_l), cyc, mod_l) == one_l
              and rho[0] % 5 == 1)
    rep.check("rho^4 (1+2u+2u^2+u^3) = 1 and rho = 1 mod u, mod 5^6", rho_ok)
    t_l = zmul_mod([0, 1, 0, 0], rho, cyc, mod_l)
    t4 = zpow_mod(t_l, 4, cyc, mod_l)
    rep.check("t = u rho satisfies t^4 = -5 mod 5^6", t4 == [(-5) % mod_l, 0, 0, 0])
    rep.check("t/u = rho = 1 mod u", rho[0] % 5 == 1)
    teich = [pow(c, 5 ** (LOCAL_PRECISION - 1), mod_l) for c in range(1, 5)]
    rep.check("Teichmuller lifts: omega(c)^4 = 1, omega(c) = c mod 5",
              all(pow(w_, 4, mod_l) == 1 and w_ % 5 == c for c, w_ in zip(range(1, 5), teich)))

    def delta(c, a):
        du = zsub(zpow_mod([1, 1, 0, 0], c, cyc, mod_l), one_l, mod_l)
        r = [0, 0, 0, 0]
        pw = list(one_l)
        for coeff in a:
            r = [(x + coeff * y) % mod_l for x, y in zip(r, pw)]
            pw = zmul_mod(pw, du, cyc, mod_l)
        return r
    galois_ok = all(delta(c, t_l) == zscale(teich[c - 1], t_l, mod_l) for c in range(1, 5))
    rep.check("delta_c(t) = omega(c) t for c = 1..4 (chi(delta) = c)", galois_ok)
    rep.check("T^4 + 5 is Eisenstein", eisenstein_at_5([5, 0, 0, 0, 1]))

    summary = None
    try:
        # --- Q ---------------------------------------------------------------
        Q = ("aff", K0.reduce(list(Q_S)), K0.reduce(list(Q_W)))
        if control == "branch-point":
            Q = next(b for b in branch if b != origin)
        if control == "q-in-5E":
            Q = E0.from_w(E0.wmul(5, E0.to_w(Q)))
        rep.check("Q lies on E over k0", E0.on_curve(Q))
        if not E0.on_curve(Q):
            raise NotEvaluated("checks that depend on Q (Q is not a point of E)")
        Qw0 = E0.to_w(Q) if E0.on_curve(Q) else None
        q_order = E0.worder(Qw0, N0) if Qw0 is not None else 1
        fiveE0 = {E0.wmul(5, wp) for wp in wpts}
        five_torsion0 = sum(1 for wp in wpts if E0.wmul(5, wp) is None)
        rep.check("#5E(k0) = #E(k0)/5 = 128 by enumeration", len(fiveE0) == N0 // 5)
        rep.check("criterion [128]R = O decides R in 5E(k0) on all of E(k0)",
                  all((E0.wmul(N0 // 5, wp) is None) == (wp in fiveE0) for wp in wpts))
        q_in_5e0 = Qw0 in fiveE0
        candidates = [p for p, wp in zip(pts0, wpts) if wp not in fiveE0]
        nonsplit = sum(1 for p in candidates if p[0] == "aff" and p[2] not in sq0)
        rep.check("Q not in 5E(k0) (direct enumeration)", not q_in_5e0)

        # Over k: the same point in E(k), group law on the same model over k.
        Qk = ("aff", iota(Q[1]), iota(Q[2]))
        Qw = E.to_w(Qk) if E.on_curve(Qk) else None
        q_times_n0 = E.wmul(N0 // 5, Qw)
        q_times_n = E.wmul(N // 5, Qw)
        q_in_5e = q_times_n is None
        rep.check("Q not in 5E(k): [#E(k)/5] Q != O", not q_in_5e)
        rep.check("Q is not a branch point", Q not in branch)
        # Membership in 5E does not depend on which branch point is the origin
        # (two branch points differ by a 2-torsion class); check all four.
        rep.check("Q not in 5E(k0) for each of the four branch-point origins",
                  all(Quartic(K0, c4, b[1]).wmul(N0 // 5, Quartic(K0, c4, b[1]).to_w(Q))
                      is not None for b in branch if Q != b))
        rep.check("Q has order 40 for each of the four branch-point origins",
                  [Quartic(K0, c4, b[1]).worder(Quartic(K0, c4, b[1]).to_w(Q), N0)
                   for b in branch if Q != b] == [40] * 4)

        # --- P ---------------------------------------------------------------
        # The fibre of h over an affine k0-point (s0, w0) with w0 != 0 consists of
        # (s0 : 1 : v), v^2 = w0.  k = k0(beta), beta^2 = 2 - alpha a non-square
        # of k0, so v = sqrt_k0(w0) or v = sqrt_k0(w0 / (2 - alpha)) * beta.
        s0, w0 = Q[1], Q[2]
        fib0 = [p for p in d_pts if h0(p) == Q]
        if control == "p-over-k0":
            roots0 = sorted(sq0.get(w0, []))
            v = iota(roots0[0]) if roots0 else None
        else:
            roots0 = sorted(sq0.get(w0, []))
            if roots0:
                v = iota(roots0[0])
            else:
                ratio = K0.mul(w0, K0.inv(K0.reduce([2, -1])))
                v = K.mul(iota(sorted(sq0[ratio])[0]), beta)
        if v is not None:
            Pt = (iota(s0), K.one(), v)
        else:
            Pt = None
        rep.check("a point P over Q exists in the chosen field", Pt is not None)
        if Pt is None:
            raise NotEvaluated("checks that depend on P (no point of D over Q "
                               "in the chosen field)")
        if control is None:
            rep.check("P is the stated object (alpha : 1 : beta)",
                      Pt == (iota_alpha, K.one(), beta))
        X, Y, Z = Pt
        p_on_d = K.add(K.pow(X, 4), K.pow(Y, 4)) == K.pow(Z, 4)
        rep.check("P lies on D over k", p_on_d)
        rep.check("Z(P) != 0", Z != K.zero())

        def hk(pt):
            X, Y, Z = pt
            yi = K.inv(Y)
            return ("aff", K.mul(X, yi), K.mul(K.mul(Z, Z), K.mul(yi, yi)))
        hP = hk(Pt)
        rep.check("h(P) = Q", hP == Qk)
        zy = K.mul(Z, K.inv(Y))
        # minimal polynomial of Z/Y over F_5
        conj = []
        c_ = zy
        while c_ not in conj:
            conj.append(c_)
            c_ = K.pow(c_, P5)
        poly = [K.one()]
        for r_ in conj:
            new = [K.zero()] * (len(poly) + 1)
            for i, co in enumerate(poly):
                new[i + 1] = K.add(new[i + 1], co)
                new[i] = K.sub(new[i], K.mul(co, r_))
            poly = new
        minpoly_ok = all(co[1:] == (0,) * 7 for co in poly)
        minpoly = [co[0] for co in poly]
        rep.check("minimal polynomial of Z(P)/Y(P) has F_5 coefficients", minpoly_ok)
        zy_in_k0 = K.in_subfield(zy, 4)
        rep.check("P is not a k0-point (fibre over this Q not split over k0; "
                  "a property of this Q, not a hypothesis of the lemma)",
                  not zy_in_k0 and len(fib0) == 0)
        w0k = iota(w0)
        if w0k == K.zero():
            fib_k = 1
        else:
            fib_k = 2 if K.pow(w0k, (K.q - 1) // 2) == K.one() else 0

        # --- orbit and weighted sums ----------------------------------------
        orbit = []
        images_w = []
        for a in range(1, 5):
            gaP = (K.mul(K.const(a), X), K.mul(K.const(a), Y), Z)
            img = hk(gaP)
            minus_q = ("aff", Qk[1], K.neg(Qk[2]))
            sign = 1 if img == Qk else (-1 if img == minus_q else 0)
            expected_sign = 1 if (a * a) % P5 == 1 else -1
            expected = Qk if expected_sign > 0 else minus_q
            rep.check(f"h(g_{a} P) = {'+' if expected_sign > 0 else '-'}Q", img == expected)
            rep.check(f"h(g_{a} P) is a k0-point", img[1] in image and img[2] in image)
            orbit.append((a, img, sign))
            images_w.append(E.to_w(img) if E.on_curve(img) else None)
        weights = [1, 2, 3, 4] if control == "weight-a" else [a * a for a in range(1, 5)]
        four_q = E.wmul(4, Qw)
        sum_int = E.wsum(zip(weights, images_w))
        sum_red = E.wsum(zip([w % P5 for w in weights], images_w))
        sum_a = E.wsum(zip([1, 2, 3, 4], images_w))
        rep.check("weighted sum with integer lifts equals 4Q", sum_int == four_q)
        in5 = lambda wp: E.wmul(N // 5, wp) is None
        red_minus = E.wadd(sum_red, E.wneg(four_q))
        rep.check("reduced-weight sum minus 4Q lies in 5E(k)", in5(red_minus))
        rep.check("weighted sum is nonzero in E(k)/5E(k)", not in5(sum_red))
        rep.check("4Q is nonzero in E(k)/5E(k)", not in5(four_q))
        scalar = (1 + 4 + 4 + 1) % P5
        rep.check("scalar sum 1+4+4+1 = 0 in F_5 (main-proof.tex:129)", scalar == 0)

        # --- Hensel lift of P to W(k) mod 5^6 --------------------------------
        mod_v = 5 ** LIFT_PRECISION
        Mv = list(M8)
        if Z == K.zero():
            raise NotEvaluated("the lift of P (Z(P) = 0, so P is not in the chart Z = 1)")
        xbar = K.mul(X, K.inv(Z))
        ybar = K.mul(Y, K.inv(Z))
        lift_y_naive = list(ybar)
        y_lift = zpow_mod(lift_y_naive, P5 ** (8 * (LIFT_PRECISION - 1)), Mv, mod_v)
        one_v = [1] + [0] * 7
        rhs = zsub(one_v, zpow_mod(y_lift, 4, Mv, mod_v), mod_v)
        x_lift = list(xbar)
        vsteps = 2 * LIFT_PRECISION.bit_length() + 3
        for _ in range(vsteps):
            x3 = zpow_mod(x_lift, 3, Mv, mod_v)
            fval = zsub(zmul_mod(x3, x_lift, Mv, mod_v), rhs, mod_v)
            deriv = zscale(4, x3, mod_v)
            res_inv = K.inv(tuple(c % 5 for c in deriv)) if any(c % 5 for c in deriv) else K.zero()
            dinv = zinv_unit(deriv, list(res_inv), Mv, mod_v, vsteps)
            x_lift = zsub(x_lift, zmul_mod(fval, dinv, Mv, mod_v), mod_v)
        x4_plus_y4 = [(a + b) % mod_v for a, b in
                      zip(zpow_mod(x_lift, 4, Mv, mod_v), zpow_mod(y_lift, 4, Mv, mod_v))]
        fermat = x4_plus_y4 == one_v
        rep.check("Y_0 is a Teichmuller lift (Y_0^(5^8) = Y_0)",
                  zpow_mod(y_lift, P5 ** 8, Mv, mod_v) == y_lift)
        rep.check("X_0^4 + Y_0^4 = 1 mod 5^6", fermat)
        reduces = (tuple(c % 5 for c in x_lift) == xbar and tuple(c % 5 for c in y_lift) == ybar)
        rep.check("(X_0, Y_0) reduces to P in the chart Z = 1", reduces)
        split_ok = True
        for c in range(1, 5):
            om = teich[c - 1]
            xs, ys = zscale(om, x_lift, mod_v), zscale(om, y_lift, mod_v)
            fer = [(a + b) % mod_v for a, b in zip(zpow_mod(xs, 4, Mv, mod_v), zpow_mod(ys, 4, Mv, mod_v))]
            red = (tuple(c_ % 5 for c_ in xs) == K.mul(K.const(c), xbar)
                   and tuple(c_ % 5 for c_ in ys) == K.mul(K.const(c), ybar))
            split_ok = split_ok and fer == one_v and red
        rep.check("split points (omega(c) X_0, omega(c) Y_0) satisfy Fermat and reduce to g_c P",
                  split_ok)
        y_tr, y_nm = trace_norm(y_lift, Mv, mod_v)
        x_tr, x_nm = trace_norm(x_lift, Mv, mod_v)

        # --- canonical summary ----------------------------------------------
        def enc0(pt):
            return encode_point(pt, lambda x: x)
        def enck(pt):
            return encode_point(pt, back)
        def encw(wp):
            return enck(E.from_w(wp))
        summary = {
            "schema": SUMMARY_SCHEMA,
            "k0_modulus": list(M4),
            "k0_modulus_irreducible": rabin_irreducible(list(M4)),
            "alpha_order": alpha_order,
            "origin": enc0(origin),
            "frobenius_traces": traces,
            "point_counts_enumerated": counts,
            "point_counts_recursion": recursion,
            "branch_points": [enc0(b) for b in branch],
            "branch_points_two_torsion": all(E0.wmul(2, E0.to_w(b)) is None for b in branch),
            "D_k0_count": len(d_pts),
            "h_maps_D_k0_into_E_k0": all(E0.on_curve(p) for p in images),
            "h_Z0_to_branch": z0_images == branch,
            "Q": enc0(Q),
            "Q_order": q_order,
            "E_k0_five_torsion_count": five_torsion0,
            "E_k0_5E_size": len(fiveE0),
            "Q_in_5E_k0_direct": q_in_5e0,
            "Q_times_128": encw(q_times_n0),
            "Q_times_78336": encw(q_times_n),
            "Q_in_5E_k_criterion": q_in_5e,
            "P_X_over_Y": list(back(K.mul(X, K.inv(Y)))),
            "P_Z_over_Y_squared": list(back(K.mul(zy, zy))),
            "P_Z_over_Y_minpoly": minpoly,
            "P_Z_over_Y_in_k0": zy_in_k0,
            "P_on_D": p_on_d,
            "P_Z_nonzero": Z != K.zero(),
            "h_P_equals_Q": hP == Qk,
            "fibre_over_Q_k0_count": len(fib0),
            "fibre_over_Q_k_count": fib_k,
            "orbit": [{"a": a, "image": enck(img), "sign": sg} for a, img, sg in orbit],
            "four_Q": encw(four_q),
            "weighted_sum_integer_lifts": encw(sum_int),
            "weighted_sum_reduced_weights": encw(sum_red),
            "weighted_sum_equals_four_Q": sum_int == four_q,
            "reduced_minus_four_Q_in_5E_k": in5(red_minus),
            "four_Q_in_5E_k": in5(four_q),
            "weight_a_sum": encw(sum_a),
            "weight_a_sum_in_5E_k": in5(sum_a),
            "scalar_sum_mod5": scalar,
            "local": {
                "cyclotomic_shift": cyc,
                "eisenstein": eisen,
                "unit": unit,
                "unit_identity": [5 * c for c in unit] + [1] == cyc,
                "precision": LOCAL_PRECISION,
                "rho": rho,
                "t": t_l,
                "t4_equals_minus5": t4 == [(-5) % mod_l, 0, 0, 0],
                "teichmuller": teich,
                "galois_ratio_holds": galois_ok,
            },
            "lift": {
                "precision": LIFT_PRECISION,
                "Y0_trace": y_tr, "Y0_norm": y_nm,
                "X0_trace": x_tr, "X0_norm": x_nm,
                "fermat_holds": fermat,
                "reduces_to_P": reduces,
                "split_points_reduce_to_orbit": split_ok,
            },
        }
    except NotEvaluated as exc:
        rep.check(f"not evaluated: {exc}", False)
    if summary is None:
        return rep, None, None, None, None
    blob = json.dumps(summary, sort_keys=True, separators=(",", ":")).encode("ascii")
    digest = hashlib.sha256(blob).hexdigest()
    if control is None:
        rep.check("summary hash equals the pinned hash", digest == EXPECTED_SUMMARY_SHA256,
                  digest)
    info = {
        "M8": M8, "primitive_g": K.g_const, "Q_order": q_order,
        "Q_times_128": summary["Q_times_128"], "four_Q": summary["four_Q"],
        "rho": rho, "t": t_l, "D_k0_count": len(d_pts), "counts": counts,
        "not_in_5E_k0": len(candidates), "not_in_5E_k0_nonsplit_fibre": nonsplit,
        "seconds": round(time.perf_counter() - t0, 1),
    }
    return rep, summary, blob, digest, info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    ap.add_argument("--summary-json")
    args = ap.parse_args(argv)
    try:
        rep, summary, blob, digest, info = run(args.negative_control)
    except Exception as exc:                      # report, never pass silently
        print(f"internal error: {type(exc).__name__}: {exc}")
        print("RESULT: error")
        return 2
    if args.negative_control:
        print(f"negative control: {args.negative_control}")
    for name, ok, detail in rep.checks:
        if args.negative_control and ok:
            continue
        line = f"{'PASS' if ok else 'FAIL'}: {name}"
        if detail and not ok:
            line += f" [{detail}]"
        print(line)
    if not args.negative_control and summary is not None:
        print(f"Q = (alpha, 2 - alpha) = {summary['Q']}, order {summary['Q_order']} in E(k0)")
        print(f"P = (alpha : 1 : beta), beta^2 = 2 - alpha, minpoly of beta = {summary['P_Z_over_Y_minpoly']}")
        print(f"[128]Q = {summary['Q_times_128']}")
        print(f"4Q = {summary['four_Q']}")
        print(f"point counts {summary['point_counts_enumerated']}")
        print(f"rho mod 5^6 = {summary['local']['rho']}, t = {summary['local']['t']}")
        print(f"points of E(k0) outside 5E(k0): {info['not_in_5E_k0']}, "
              f"of which {info['not_in_5E_k0_nonsplit_fibre']} have no k0-point of D above them")
        print(f"summary_sha256 = {digest}")
    if args.summary_json and blob is not None:
        with open(args.summary_json, "wb") as fh:
            fh.write(blob)
    print("RESULT: holds" if rep.ok() else "RESULT: fails")
    return 0 if rep.ok() else 1


if __name__ == "__main__":
    sys.exit(main())
