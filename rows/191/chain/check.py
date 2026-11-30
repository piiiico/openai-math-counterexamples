#!/usr/bin/env python3
"""Exact checks of the explicit parameter, digit, cap and exponent chain of
"A power improvement in the Heilbronn triangle lower bound" (openai/math
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, build/sections/*.tex), family 191.

Implementation 1.  Integers and fractions.Fraction throughout; sympy only for
exact symbolic cancellation of the exponent and area algebra (positive
symbols).  Logarithms in the prime-interval appendix are enclosed by exact
rational bounds (atanh series with a bounded tail), so every verdict is an
exact or rigorously enclosed comparison.  No floating point is used for any
verdict and no assert is used, so python -O behaves the same.

Run:  uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
--negative-control NAME mutates one hypothesis; the affected items must then
fail and the program exits 1.
"""

import argparse
import bisect
import hashlib
import itertools
import math
import random
import sys
from collections import defaultdict
from fractions import Fraction as Fr

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = ("d-even", "positions-shift", "base-10", "bertrand-467",
            "q-exponent-99", "cap-square")
ORDER = ("N01 N02 N03 N04 N05 N06 "
         "E01 E02 E03 E04 E05 E06 E07 E08 E09 E10 E11 "
         "B01 B02 B03 B04 "
         "A01 A02 A03 A04 A05 A06 A07 A08 "
         "S01 S02 S03 "
         "D01 D02 D03 D04 D05 D06 D07 D08 D09 D10 D11").split()
VALUE_ORDER = ("M", "T_digits", "T_mod_1e12", "k_digits", "k_mod_2",
               "alpha_digits", "norm_d3_r3_terms", "norm_d3_r3_triples",
               "norm_d3_r5_terms", "norm_d3_r5_triples",
               "bertrand_log_last_failure", "bertrand_log_threshold",
               "binomial_zero_exponent_exceptions", "A0_max_count_k60",
               "cap_max_line_meet", "aux_good_a1_q2003_H1",
               "affine_indep_triples_q3", "W_constants",
               "lean_exponent_ratio_floor")
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "5261b7eafb65334c7da823cda3c49d8a8ca4abe2f7d4f9ee4e760bd77fcbbdb3")

CONTROL = None
VERDICT = {}
VALUES = {}
NOTES = []
ITEMS = []


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def item(ident):
    def wrap(fn):
        def run():
            try:
                fn()
                VERDICT[ident] = "holds"
            except CheckFailure as exc:
                VERDICT[ident] = "fails"
                NOTES.append(f"{ident}: {exc}")
        run.ident = ident
        ITEMS.append(run)
        return run
    return wrap


# ---------------------------------------------------------------- parameters

def d_param():
    return 40 if CONTROL == "d-even" else 41


def small_d():
    """Odd degree used for the finite norm-decomposition check."""
    return 2 if CONTROL == "d-even" else 3


def base_factor():
    """Printed lower factor in 100 k^2 L^3 < B <= 200 k^2 L^3."""
    return 10 if CONTROL == "base-10" else 100


def q_exponent():
    return 99 if CONTROL == "q-exponent-99" else 100


def bertrand_threshold():
    """Our claimed first n of the appendix log inequality."""
    return 467 if CONTROL == "bertrand-467" else 468


def ell_pos(T, a):
    if CONTROL == "positions-shift":
        return T * T - T * a
    return T * T - (T + 1) * a


def params():
    d = d_param()
    M = math.comb(4 * d - 1, d)
    T = math.comb(M, 3)
    k = T * T + 1
    return d, M, T, k


def is_prime(n):
    """Deterministic Miller-Rabin; the 13 prime bases up to 41 are proven
    correct for n < 3.317e24 (Sorenson-Webster 2015)."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for p in small:
        if n % p == 0:
            return n == p
    if n >= 3317044064679887385961981:
        raise CheckFailure(f"primality test out of proven range: {n}")
    dd, s = n - 1, 0
    while dd % 2 == 0:
        dd //= 2
        s += 1
    for a in small:
        x = pow(a, dd, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sieve(n):
    flags = bytearray([1]) * (n + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(n) + 1):
        if flags[i]:
            flags[i * i::i] = bytearray(len(flags[i * i::i]))
    return [i for i in range(n + 1) if flags[i]]


# ------------------------------------------------------- finite field F_{r^d}

class Field:
    """F_{r^d} as F_r[x]/(f), f monic irreducible of degree d (found by
    search); elements are integers 0..r^d-1 in base-r coordinates."""

    def __init__(self, r, d):
        self.r, self.d, self.Q = r, d, r ** d
        self.mod = self._irreducible()
        Q = self.Q
        self.mul = [[self._enc(self._mulv(self._dec(a), self._dec(b)))
                     for b in range(Q)] for a in range(Q)]
        self.add = [[self._enc([(x + y) % r for x, y in
                                zip(self._dec(a), self._dec(b))])
                     for b in range(Q)] for a in range(Q)]
        self.neg = [self._enc([(-x) % r for x in self._dec(a)])
                    for a in range(Q)]
        self.sub = [[self.add[a][self.neg[b]] for b in range(Q)]
                    for a in range(Q)]
        self.frob = [self.pow(a, r) for a in range(Q)]

    def _dec(self, e):
        return [(e // self.r ** i) % self.r for i in range(self.d)]

    def _enc(self, v):
        return sum(c * self.r ** i for i, c in enumerate(v))

    def _mulv(self, a, b):
        r, d = self.r, self.d
        p = [0] * (2 * d - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                p[i + j] = (p[i + j] + x * y) % r
        for deg in range(2 * d - 2, d - 1, -1):
            c = p[deg]
            p[deg] = 0
            for i in range(d):
                p[deg - d + i] = (p[deg - d + i] - c * self.mod[i]) % r
        return p[:d]

    def _irreducible(self):
        r, d = self.r, self.d
        for coeffs in itertools.product(range(r), repeat=d):
            f = list(coeffs) + [1]
            if self._is_irreducible(f):
                return f
        raise CheckFailure("no irreducible polynomial")

    def _is_irreducible(self, f):
        # degree <= 3: irreducible iff no root
        r = self.r
        if len(f) - 1 > 3:
            raise CheckFailure("irreducibility test only for degree <= 3")
        if len(f) - 1 == 1:
            return True
        return all(sum(c * pow(a, i, r) for i, c in enumerate(f)) % r
                   for a in range(r))

    def pow(self, a, e):
        res = 1
        for _ in range(e):
            res = self.mul[res][a]
        return res

    def coords(self, e):
        return self._dec(e)

    def norm(self, t):
        res = 1
        cur = t
        for _ in range(self.d):
            res = self.mul[res][cur]
            cur = self.frob[cur]
        return res


def perm_sign(p):
    s = 1
    for a in range(len(p)):
        for b in range(a + 1, len(p)):
            if p[a] > p[b]:
                s = -s
    return s


def norm_polynomial(r, d):
    """N = prod_j sigma^j(D) for D = det(Z(X1),Z(X2),Z(X3)), basis
    beta_nu = theta^nu.  Variables: id g*3d + i*d + nu (group g, row i,
    basis index nu).  Returns (field, N as dict sorted-tuple -> coeff)."""
    K = Field(r, d)
    beta = [K._enc([1 if j == nu else 0 for j in range(d)]) for nu in range(d)]
    D = {}
    for perm in itertools.permutations(range(3)):
        sgn = perm_sign(perm)
        for nus in itertools.product(range(d), repeat=3):
            c = 1
            for g in range(3):
                c = K.mul[c][beta[nus[g]]]
            if sgn < 0:
                c = K.neg[c]
            mono = tuple(g * 3 * d + perm[g] * d + nus[g] for g in range(3))
            D[mono] = K.add[D.get(mono, 0)][c]
    factors = [D]
    for _ in range(d - 1):
        factors.append({m: K.frob[c] for m, c in factors[-1].items()})
    N = {(): 1}
    for P in factors:
        out = defaultdict(int)
        for m1, c1 in N.items():
            for m2, c2 in P.items():
                m = tuple(sorted(m1 + m2))
                out[m] = K.add[out[m]][K.mul[c1][c2]]
        N = {m: c for m, c in out.items() if c}
    return K, N


def split_groups(mono, d):
    """Sorted monomial -> (m_1, m_2, m_3), each a sorted tuple of local
    variable indices i*d+nu within its group."""
    parts = [[], [], []]
    for v in mono:
        parts[v // (3 * d)].append(v % (3 * d))
    return tuple(tuple(p) for p in parts)


NORM_CACHE = {}


def norm_data(r, d):
    key = (r, d)
    if key not in NORM_CACHE:
        NORM_CACHE[key] = norm_polynomial(r, d)
    return NORM_CACHE[key]


# --------------------------------------------- exact rational log enclosures

PREC_BITS = 240
SERIES_TERMS = 70


def _round_out(lo, hi):
    s = 1 << PREC_BITS
    return (Fr(math.floor(lo * s), s), Fr(math.ceil(hi * s), s))


def atanh_bounds(z):
    """Enclosure of atanh(z) for rational 0 <= z <= 1/3."""
    need(0 <= z <= Fr(1, 3), f"atanh argument {z} out of range")
    S = Fr(0)
    zp = z
    z2 = z * z
    for j in range(SERIES_TERMS):
        S += zp / (2 * j + 1)
        zp *= z2
        if j % 8 == 7:
            S = Fr(math.floor(S * (1 << (PREC_BITS + 40))), 1 << (PREC_BITS + 40))
    # truncation of S: rounding down by < 2^-(P+40) per step, at most
    # SERIES_TERMS/8 times; tail <= z^(2K+1) / ((2K+1)(1 - z^2)).
    slack = Fr(SERIES_TERMS, 1 << (PREC_BITS + 40))
    tail = zp / ((2 * SERIES_TERMS + 1) * (1 - z2))
    return _round_out(S, S + tail + slack)


LN2 = None


def ln2_bounds():
    global LN2
    if LN2 is None:
        lo, hi = atanh_bounds(Fr(1, 3))
        LN2 = (2 * lo, 2 * hi)
    return LN2


def ln_bounds(y):
    """Enclosure of ln(y) for rational y >= 1."""
    y = Fr(y)
    need(y >= 1, "ln_bounds needs y >= 1")
    e = y.numerator.bit_length() - y.denominator.bit_length()
    while Fr(2) ** e > y:
        e -= 1
    while Fr(2) ** (e + 1) <= y:
        e += 1
    m = y / Fr(2) ** e
    z = (m - 1) / (m + 1)
    alo, ahi = atanh_bounds(z)
    l2lo, l2hi = ln2_bounds()
    return (e * l2lo + 2 * alo, e * l2hi + 2 * ahi)


def sqrt_bounds(n):
    s = 1 << PREC_BITS
    lo = math.isqrt(n * s * s)
    return (Fr(lo, s), Fr(lo + 1, s))


def bertrand_f_bounds(n):
    """Enclosure of f(n) = (n/3) ln 4 - sqrt(2n) ln(2n) - ln(2n+1)."""
    l2lo, l2hi = ln2_bounds()
    a_lo, a_hi = Fr(2 * n, 3) * l2lo, Fr(2 * n, 3) * l2hi
    slo, shi = sqrt_bounds(2 * n)
    llo, lhi = ln_bounds(2 * n)
    mlo, mhi = ln_bounds(2 * n + 1)
    return (a_lo - shi * lhi - mhi, a_hi - slo * llo - mlo)


def bertrand_fprime_bounds(n):
    """Enclosure of f'(n) = ln4/3 - (ln(2n)+2)/sqrt(2n) - 2/(2n+1)."""
    l2lo, l2hi = ln2_bounds()
    slo, shi = sqrt_bounds(2 * n)
    llo, lhi = ln_bounds(2 * n)
    return (Fr(2, 3) * l2lo - (lhi + 2) / slo - Fr(2, 2 * n + 1),
            Fr(2, 3) * l2hi - (llo + 2) / shi - Fr(2, 2 * n + 1))


def sign_of(bounds, what):
    lo, hi = bounds
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    raise CheckFailure(f"enclosure of {what} contains 0")


# ------------------------------------------------------------- symbolic aux

def sym_zero(expr):
    return sp.simplify(sp.powsimp(sp.expand(expr), force=True)) == 0


# =====================================================================
# Section 3: the norm polynomial and the digit encoding
# =====================================================================

@item("N01")
def n01():
    d, M, T, k = params()
    need(d % 2 == 1, f"d = {d} is not odd")
    need(M >= 3 and T >= 1 and k >= 2, "M >= 3, T >= 1, k >= 2 fail")
    VALUES["M"] = str(M)
    VALUES["T_digits"] = str(len(str(T)))
    VALUES["T_mod_1e12"] = str(T % 10 ** 12)
    VALUES["k_digits"] = str(len(str(k)))
    VALUES["k_mod_2"] = str(k % 2)
    alpha = 45435 * k + 16
    VALUES["alpha_digits"] = str(len(str(alpha)))


@item("N02")
def n02():
    # M = number of degree-d monomials in 3d variables = C(4d-1, d):
    # enumerate the multisets for d = 1..4.
    for d in range(1, 5):
        count = sum(1 for _ in itertools.combinations_with_replacement(
            range(3 * d), d))
        need(count == math.comb(4 * d - 1, d),
             f"d={d}: {count} monomials, C(4d-1,d) = {math.comb(4*d-1, d)}")


def _norm_items(r):
    d = small_d()
    K, N = norm_data(r, d)
    # coefficients in F_r (Frobenius-fixed) and homogeneous degree d per group
    for mono, c in N.items():
        need(K.frob[c] == c, f"r={r}: coefficient {c} not in F_r")
        parts = split_groups(mono, d)
        need(all(len(p) == d for p in parts),
             f"r={r}: monomial {mono} not of degree {d} in each group")
    return K, N


@item("N03")
def n03():
    for r in (3, 5):
        K, N = _norm_items(r)
        VALUES[f"norm_d3_r{r}_terms"] = str(len(N))


def _coefficient_table(K, N, d):
    table = {}
    for mono, c in N.items():
        table[split_groups(mono, d)] = c
    return table


@item("N04")
def n04():
    # alternation: coefficients with a repeated monomial vanish, and the six
    # orderings of (m_p, m_q, m_s) carry the permutation signs.
    d = small_d()
    for r in (3, 5):
        K, N = norm_data(r, d)
        table = _coefficient_table(K, N, d)
        for key, c in table.items():
            need(len(set(key)) == 3,
                 f"r={r}: nonzero coefficient {c} on repeated monomials {key}")
            for perm in itertools.permutations(range(3)):
                other = tuple(key[perm[j]] for j in range(3))
                want = c if perm_sign(perm) > 0 else K.neg[c]
                need(table.get(other, 0) == want,
                     f"r={r}: alternation fails at {key} -> {other}")


@item("N05")
def n05():
    # reconstruct N = sum_a det(f_ia(X^(j))) with (f_1a,f_2a,f_3a) =
    # (c_pqs m_p, m_q, m_s) over the triples p<q<s, and compare as polynomials.
    d = small_d()
    for r in (3, 5):
        K, N = norm_data(r, d)
        table = _coefficient_table(K, N, d)
        triples = sorted(key for key in table if list(key) == sorted(key))
        recon = defaultdict(int)
        for key in triples:
            c = table[key]
            for perm in itertools.permutations(range(3)):
                # det row i = monomial key[i], column j = group j:
                # term sgn(perm) prod_j f_{perm(j)}(X^(j))
                coeff = c if perm_sign(perm) > 0 else K.neg[c]
                mono = tuple(sorted(
                    g * 3 * d + v for g in range(3) for v in key[perm[g]]))
                recon[mono] = K.add[recon[mono]][coeff]
        recon = {m: c for m, c in recon.items() if c}
        need(recon == N, f"r={r}: sum of monomial determinants != N")
        M_small = math.comb(4 * d - 1, d)
        need(len(triples) <= math.comb(M_small, 3),
             f"r={r}: {len(triples)} triples exceed T = C(M,3)")
        VALUES[f"norm_d3_r{r}_triples"] = str(len(triples))


def z_coords(K, xi):
    # X(xi): coordinates of z(xi) = (1, xi, xi^2) in the basis theta^nu
    z = [1, xi, K.mul[xi][xi]]
    return [K.coords(e) for e in z]


@item("N06")
def n06():
    d = small_d()
    for r in (3, 5):
        K, N = norm_data(r, d)
        Q = K.Q
        # det(z1,z2,z3) = prod_{i<j}(xi_j - xi_i): every ordered triple for
        # r = 3, 2000 seeded triples (with repeats allowed) for r = 5
        vrng = random.Random(5191)
        triples = (itertools.product(range(Q), repeat=3) if r == 3 else
                   [tuple(vrng.choice(range(Q)) for _ in range(3))
                    for _ in range(2000)])
        for x1, x2, x3 in triples:
            cols = [[1, x, K.mul[x][x]] for x in (x1, x2, x3)]
            det = 0
            for perm in itertools.permutations(range(3)):
                t = 1
                for j in range(3):
                    t = K.mul[t][cols[j][perm[j]]]
                det = K.add[det][t if perm_sign(perm) > 0 else K.neg[t]]
            van = K.mul[K.mul[K.sub[x2][x1]][K.sub[x3][x1]]][K.sub[x3][x2]]
            need(det == van, f"r={r}: Vandermonde fails at {(x1, x2, x3)}")
            if len({x1, x2, x3}) == 3:
                need(K.norm(van) != 0, "norm of a nonzero element is zero")
        # polynomial N at seeded distinct label triples equals Nm(Vandermonde)
        rng = random.Random(191 + r)
        for _ in range(40):
            xs = rng.sample(range(Q), 3)
            vals = []
            for g, xi in enumerate(xs):
                zc = z_coords(K, xi)
                for i in range(3):
                    for nu in range(d):
                        vals.append(zc[i][nu])
            ev = 0
            for mono, c in N.items():
                t = c
                for v in mono:
                    t = K.mul[t][vals[v]]
                ev = K.add[ev][t]
            van = K.mul[K.mul[K.sub[xs[1]][xs[0]]][K.sub[xs[2]][xs[0]]]][
                K.sub[xs[2]][xs[1]]]
            need(ev == K.norm(van) and ev != 0,
                 f"r={r}: N(X(xi)) != Nm(Vandermonde) at {xs}")


@item("E01")
def e01():
    # Lemma norm:prime-interval holds for every n >= 1: a sieve covers
    # n < threshold, and the appendix argument (B01-B04) covers n >= threshold.
    n0 = bertrand_threshold()
    primes = sieve(2 * n0)
    for n in range(1, n0):
        need(any(n < p <= 2 * n for p in primes), f"no prime in ({n}, {2*n}]")


@item("E02")
def e02():
    d, M, T, k = params()
    f = base_factor()
    for r in (3, 5, 7, 11):
        L = r ** 10
        n = 100 * k * k * L ** 3
        need(n >= bertrand_threshold(), "100 k^2 L^3 below the threshold")
        need(L < n, "L >= B")
    # derived uses: B - 1 >= 100 k^2 L^3 (B integer > it), B odd (B > 2),
    # and A0/(B-1) <= 3/50 under the printed lower factor
    need(Fr(6, f) <= Fr(3, 50), f"A0/(B-1) <= 6/{f} exceeds 3/50")


@item("E03")
def e03():
    Ts = sp.symbols("T", positive=True, integer=True)
    a = sp.symbols("a", integer=True)
    ell = sp.expand(ell_pos(Ts, a))
    need(sp.expand(ell.subs(a, 0) - Ts ** 2) == 0, "ell_0 != T^2")
    need(sp.expand(ell.subs(a, Ts - 1) - 1) == 0, "ell_{T-1} != 1")
    for T in range(1, 61):
        k = T * T + 1
        I = [a_ for a_ in range(T)]
        J = [T * a_ for a_ in range(T)]
        Lr = [ell_pos(T, a_) for a_ in range(T)]
        for row, lo, hi in ((I, 0, T - 1), (J, 0, T * T - T), (Lr, 1, T * T)):
            need(len(set(row)) == T, f"T={T}: repeated position")
            need(all(lo <= x <= hi for x in row), f"T={T}: position range")
            need(all(0 <= x < k for x in row), f"T={T}: position outside [0,k)")


@item("E04")
def e04():
    for T in range(1, 41):
        k = T * T + 1
        L = [ell_pos(T, a) for a in range(T)]
        for a, b, c in itertools.product(range(T), repeat=3):
            hit = (a + T * b + L[c] == k - 1)
            need(hit == (a == b == c),
                 f"T={T}: matching fails at {(a, b, c)}")


@item("E05")
def e05():
    r = 3
    L = r ** 10
    counts = [0] * r
    for x in range(1, L + 1):
        counts[x % r] += 1
    need(counts == [r ** 9] * r, f"residue counts {counts}")
    # L < B: every digit in 1..L is a unit modulo the prime B > L
    d, M, T, k = params()
    need(L < 100 * k * k * L ** 3, "L not below B")


@item("E06")
def e06():
    mx = 0
    for k in range(1, 61):
        cnt = defaultdict(int)
        for v in itertools.product(range(k), repeat=2):
            for v3 in range(k):
                cnt[v[0] + v[1] + v3] += 1
        m = max(cnt.values())
        need(m <= k * k, f"k={k}: {m} position triples exceed k^2")
        mx = m
    VALUES["A0_max_count_k60"] = str(mx)


@item("E07")
def e07():
    # gamma_{k-1} of det(sum_v c_iv^(j) Y^v) with every undesignated digit
    # reduced to 0 (mod r) equals sum_a det(f_ia(xi_j)) exactly, T = 1..3.
    Y = sp.Symbol("Y")
    for T in (1, 2, 3):
        k = T * T + 1
        y = {}
        mat = [[0] * 3 for _ in range(3)]
        for j in range(3):
            for i in range(3):
                poly = 0
                for a in range(T):
                    pos = (a, T * a, ell_pos(T, a))[i]
                    sym = sp.Symbol(f"y_{i}_{a}_{j}")
                    y[(i, a, j)] = sym
                    poly += sym * Y ** pos
                mat[i][j] = poly
        F = sp.expand(sp.Matrix(mat).det(method="berkowitz"))
        gamma = sp.Poly(F, Y).coeff_monomial(Y ** (k - 1))
        target = sum(sp.Matrix(3, 3, lambda i, j: y[(i, a, j)]).det()
                     for a in range(T))
        need(sp.expand(gamma - target) == 0,
             f"T={T}: designated coefficient differs from the sum")


@item("E08")
def e08():
    B, h, k, L, X = sp.symbols("B h k L X", positive=True)
    f = base_factor()
    # A0/(B-1) <= 6 k^2 L^3 / (f k^2 L^3) = 6/f; printed 3/50
    ratio = sp.simplify(6 * k ** 2 * L ** 3 / (f * k ** 2 * L ** 3))
    need(ratio <= sp.Rational(3, 50), f"A0/(B-1) bound {ratio} > 3/50")
    # sum_{u<k} B^u = (h-1)/(B-1), sum_{u<k-1} B^u = (B^(k-1)-1)/(B-1)
    for Bv in range(2, 40):
        for kv in range(1, 12):
            need(sum(Bv ** u for u in range(kv)) * (Bv - 1) == Bv ** kv - 1,
                 f"geometric sum at B={Bv}, k={kv}")
    # (3/50)(h-1) < h/2 for every h >= 1: h/2 - ratio (h-1) is affine in h
    gap = sp.expand(h / 2 - ratio * (h - 1))
    need(gap.subs(h, 1) > 0 and sp.diff(gap, h) >= 0,
         f"centered bound fails: h/2 - {ratio}(h-1) = {gap}")


@item("E09")
def e09():
    X = sp.Symbol("X", positive=True)
    lower = X - sp.Rational(3, 50) * (X - 1)
    need(sp.expand(lower - (47 * X + 3) / 50) == 0, "(47X+3)/50 identity")
    # (47X+3)/50 > X/2 >= tau = floor(X/2) for every X >= 0
    need(sp.expand(lower - X / 2) == sp.expand((22 * X + 3) / 50),
         "(47X+3)/50 - X/2")
    for X_ in range(1, 5001):
        need(Fr(47 * X_ + 3, 50) > X_ // 2, f"S_C lower bound at X={X_}")
    # other representatives: |S + m h| >= |m| h - |S| > h/2 > tau when
    # |S| < h/2 and tau <= B^(k-1)/2 < h/2


def find_B(lo_excl, hi_incl):
    n = lo_excl + 1
    if n % 2 == 0:
        n += 1
    while n <= hi_incl:
        if is_prime(n):
            return n
        n += 2
    raise CheckFailure("no prime in the B interval")


@item("E10")
def e10():
    # End-to-end obstruction at d = 1 (K = F_r, T = 1, k = 2), r = 3, 5,
    # with the printed B interval: seeded digit draws, all ordered distinct
    # label triples.  gamma_{k-1} = det(z(xi_j)) mod r and no representative
    # of det C mod h in [-tau, tau].
    f = base_factor()
    for r in (3, 5):
        L = r ** 10
        k = 2
        B = find_B(f * k * k * L ** 3, 2 * f * k * k * L ** 3)
        h = B ** k
        tau = B ** (k - 1) // 2
        rng = random.Random(1910 + r)
        positions = {(0, 0): 0, (1, 0): 1, (2, 1): 2}  # (row, pos) -> z index
        Ysym = sp.Symbol("Y")

        def digit(res):
            base = res if res else r
            return base + r * rng.randrange(r ** 9)

        for labels in itertools.permutations(range(r), 3):
            for _ in range(8):
                C = [[0] * 3 for _ in range(3)]
                Cpoly = [[None] * 3 for _ in range(3)]
                for j, xi in enumerate(labels):
                    z = (1, xi, xi * xi % r)
                    for i in range(3):
                        digits = []
                        for v in range(k):
                            res = z[positions[(i, v)]] if (i, v) in positions else 0
                            digits.append(digit(res))
                        Cpoly[i][j] = sum(c * Ysym ** v for v, c in enumerate(digits))
                        C[i][j] = sum(c * B ** v for v, c in enumerate(digits)) % h
                det = sp.Matrix(C).det()
                rep = int(det) % h
                if rep > h // 2:
                    rep -= h
                need(abs(rep) > tau,
                     f"r={r}: |det C mod h| <= tau ({rep}) for {labels}")
                # gamma_u from the actual digit polynomials F(Y)
                gam = sp.Poly(sp.expand(sp.Matrix(Cpoly).det()), Ysym)
                coeffs = [int(gam.coeff_monomial(Ysym ** u)) for u in range(3 * k - 2)]
                van = ((labels[1] - labels[0]) * (labels[2] - labels[0])
                       * (labels[2] - labels[1])) % r
                need(coeffs[k - 1] % r == van and van != 0,
                     "gamma_{k-1} != Vandermonde mod r")
                A0 = 6 * k * k * L ** 3
                need(all(abs(c) <= A0 for c in coeffs), "|gamma_u| > A0")
                S = sum(coeffs[u] * B ** u for u in range(k))
                need((S - int(det)) % h == 0, "S_C does not represent det C")
                need(2 * abs(S) < h and abs(S) > tau and S == rep,
                     "S_C is not the centered representative beyond tau")


@item("E11")
def e11():
    for Q in range(2, 31):
        bad = sum(1 for t in itertools.product(range(Q), repeat=3)
                  if len(set(t)) < 3)
        need(Fr(bad, Q ** 3) == Fr(3 * Q - 2, Q ** 2), f"Q={Q}: coincidence")
        need(Fr(bad, Q ** 3) <= Fr(3, Q), f"Q={Q}: union bound")


# =====================================================================
# Appendix: the prime-interval estimate
# =====================================================================

BERTRAND_SCAN = 1200


@item("B01")
def b01():
    primes = sieve(2 * BERTRAND_SCAN + 1)
    P = 1
    idx = 0
    for x in range(1, 2 * BERTRAND_SCAN + 2):
        while idx < len(primes) and primes[idx] <= x:
            P *= primes[idx]
            idx += 1
        need(P < 4 ** x, f"P({x}) >= 4^{x}")
    for m in range(1, BERTRAND_SCAN + 1):
        need(math.comb(2 * m + 1, m) < 4 ** m, f"C(2m+1,m) >= 4^m at m={m}")


def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


@item("B02")
def b02():
    primes = sieve(2 * BERTRAND_SCAN)
    exceptions = []
    for n in range(1, BERTRAND_SCAN + 1):
        c = math.comb(2 * n, n)
        need(4 ** n <= (2 * n + 1) * c, f"4^n > (2n+1) C(2n,n) at n={n}")
        for p in primes:
            if p > 2 * n:
                break
            j, pj, e = 1, p, 0
            while pj <= 2 * n:
                s = (2 * n) // pj - 2 * (n // pj)
                need(s in (0, 1), f"Legendre summand {s} at n={n}, p={p}")
                e += s
                pj *= p
            need(e == vp(c, p), f"Legendre sum != v_p at n={n}, p={p}")
            need(p ** e <= 2 * n, f"p^e > 2n at n={n}, p={p}")
            if p * p > 2 * n:
                need(e <= 1, f"exponent > 1 for p > sqrt(2n) at n={n}")
            if 3 * p > 2 * n and p <= n and e != 0:
                exceptions.append(n)
    VALUES["binomial_zero_exponent_exceptions"] = ",".join(
        str(n) for n in sorted(set(exceptions))) or "none"
    need(all(n < 5 for n in exceptions), "(2n/3, n] exponent not zero")


@item("B03")
def b03():
    n0 = bertrand_threshold()
    last_fail = None
    for n in range(1, BERTRAND_SCAN + 1):
        s = sign_of(bertrand_f_bounds(n), f"f({n})")
        if s < 0:
            last_fail = n
    VALUES["bertrand_log_last_failure"] = str(last_fail)
    need(last_fail == n0 - 1,
         f"last failure {last_fail}, claimed threshold {n0}")
    fails = [n for n in range(1, n0)
             if sign_of(bertrand_f_bounds(n), f"f({n})") < 0]
    need(fails == list(range(1, n0)), "not every n below the threshold fails")
    VALUES["bertrand_log_threshold"] = str(n0)


@item("B04")
def b04():
    n0 = bertrand_threshold()
    need(sign_of(bertrand_fprime_bounds(n0), f"f'({n0})") > 0,
         f"f'({n0}) not positive")
    need(sign_of(bertrand_f_bounds(n0), f"f({n0})") > 0, f"f({n0}) not positive")
    # g(y) = (ln y + 2)/sqrt(y) is decreasing for y > 1 (g' = -ln y/(2y^(3/2))),
    # so f' is increasing on [n0, oo); PROOF.md section 2.
    y = sp.Symbol("y", positive=True)
    g = (sp.log(y) + 2) / sp.sqrt(y)
    need(sp.simplify(sp.diff(g, y) + sp.log(y) / (2 * y ** sp.Rational(3, 2)))
         == 0, "g' formula")


# =====================================================================
# Section 5: the auxiliary cap
# =====================================================================

@item("A01")
def a01():
    hh = sp.Symbol("h", positive=True)
    # q > h^100 >= 2000 H^2 = 2000 h^4 for every h >= 2 (h^96 >= 2^96 > 2000)
    E = q_exponent()
    # h^E >= 2000 h^4 for every h >= 2 iff 2^(E-4) >= 2000 (monotone in h)
    need(E > 4 and 2 ** (E - 4) >= 2000, f"h^{E} < 2000 h^4 at h = 2")
    need(2 ** E >= bertrand_threshold(), f"h^{E} below the Bertrand threshold")
    # w = floor(x), x = q/(1000 H^2) >= 2: x/2 <= floor(x) <= x
    for num in range(2000, 40000, 7):
        x = Fr(num, 1000)
        need(x / 2 <= math.floor(x) <= x, f"floor bound at {x}")


def nonsquare(q):
    sq = {x * x % q for x in range(q)}
    if CONTROL == "cap-square":
        return 1
    return min(x for x in range(1, q) if x not in sq)


def gamma_set(q):
    nu = nonsquare(q)
    return {(x, y, (x * x - nu * y * y) % q) for x in range(q) for y in range(q)}


def directions(q):
    out = []
    for v in itertools.product(range(q), repeat=3):
        if v == (0, 0, 0):
            continue
        lead = next(c for c in v if c)
        if lead == 1:
            out.append(v)
    return out


@item("A02")
def a02():
    worst = 0
    for q in (3, 5, 7):
        G = gamma_set(q)
        nu = nonsquare(q)
        need(all((x * x - nu * y * y) % q for x in range(q) for y in range(q)
                 if (x, y) != (0, 0)), f"q={q}: Q has a nontrivial zero")
        for P in itertools.product(range(q), repeat=3):
            for v in directions(q):
                pts = sum(1 for t in range(q) if tuple(
                    (P[i] + t * v[i]) % q for i in range(3)) in G)
                worst = max(worst, pts)
                need(pts <= 2, f"q={q}: line {P}+t{v} meets Gamma {pts} times")
                if v[0] == 0 and v[1] == 0:
                    need(pts == 1, f"q={q}: vertical line meets {pts} times")
    VALUES["cap_max_line_meet"] = str(worst)


@item("A03")
def a03():
    for q in (3, 5, 7):
        G = list(gamma_set(q))
        need(len(G) == q * q, "|Gamma| != q^2")
        for w in range(1, q + 1):
            total = 0
            best = 0
            for b in itertools.product(range(q), repeat=3):
                c = sum(1 for g in G if all((g[i] + b[i]) % q < w
                                            for i in range(3)))
                total += c
                best = max(best, c)
            need(total == q * q * w ** 3, f"q={q}, w={w}: translate sum")
            need(Fr(best) >= Fr(w ** 3, q), f"q={q}, w={w}: no good translate")


@item("A04")
def a04():
    q, H = sp.symbols("q H", positive=True)
    w_lo = q / (2000 * H ** 2)
    need(sp.simplify(w_lo ** 3 / q - q ** 2 / (2000 ** 3 * H ** 6)) == 0,
         "w^3/q >= q^2/(2000^3 H^6) identity")


def norm_q(t, q):
    t %= q
    return min(t, q - t)


@item("A05")
def a05():
    for q, H in ((2003, 1), (2011, 1), (9973, 1), (8009, 2), (12007, 2)):
        need(is_prime(q) and q >= 2000 * H * H, f"bad test modulus {q}")
        w = q // (1000 * H * H)
        need(3 * H * w < Fr(q, 2), "3Hw >= q/2")
        good = 0
        for m in range(1, 3 * H + 1):
            bad_m = sum(1 for a1 in range(q) if norm_q(m * a1, q) <= 3 * H * w)
            need(bad_m == 6 * H * w + 1, f"q={q}, m={m}: {bad_m} bad shifts")
        for a1 in range(q):
            if all(norm_q(m * a1, q) > 3 * H * w for m in range(1, 3 * H + 1)):
                good += 1
        need(2 * good * q * q >= q ** 3, f"q={q}: |A| < q^3/2")
        union = Fr(3 * H * (6 * H * w + 1), q)
        need(union <= Fr(18, 1000) + Fr(3, 2000 * H) < Fr(1, 2),
             f"q={q}: union bound chain")
        if (q, H) == (2003, 1):
            VALUES["aux_good_a1_q2003_H1"] = str(good)
    # symbolic: 3H(6Hw+1)/q <= 18/1000 + 3/(2000H) once w <= q/(1000H^2)
    # and q >= 2000 H^2 (the two terms separately)


@item("A06")
def a06():
    # Lemma aux:random-set at q = 8009, H = 2, w = 2, S = {0,1}^3 (no three
    # collinear points): m != 0 relations are impossible in the first
    # coordinate for every allowed a_1; m = 0 needs affine dependence.
    q, H = 8009, 2
    w = q // (1000 * H * H)
    S = list(itertools.product(range(w), repeat=3))
    xs = [x for x in itertools.product(range(-H, H + 1), repeat=3)
          if x != (0, 0, 0) and sum(c * c for c in x) <= H * H]
    firsts = list(itertools.product(range(w), repeat=3))
    allowed = [a1 for a1 in range(q)
               if all(norm_q(m * a1, q) > 3 * H * w for m in range(1, 3 * H + 1))]
    need(0 not in allowed, "zero shift allowed")
    need(len(allowed) * 2 >= q, "allowed first coordinates fewer than q/2")
    for x in xs:
        m = sum(x)
        if m == 0:
            continue
        sums = {sum(x[i] * v[i] for i in range(3)) for v in firsts}
        for a1 in allowed:
            for s in sums:
                need((m * a1 + s) % q != 0,
                     f"short relation x={x} possible at a1={a1}")
    # distinct points of S are affinely independent (line property)
    for u1, u2, u3 in itertools.permutations(S, 3):
        d1 = [(u2[i] - u1[i]) % q for i in range(3)]
        d2 = [(u3[i] - u1[i]) % q for i in range(3)]
        cross = [(d1[1] * d2[2] - d1[2] * d2[1]) % q,
                 (d1[2] * d2[0] - d1[0] * d2[2]) % q,
                 (d1[0] * d2[1] - d1[1] * d2[0]) % q]
        need(any(cross), f"collinear triple in S: {u1, u2, u3}")


def mat_vec(G, v, q):
    return tuple(sum(G[i][j] * v[j] for j in range(3)) % q for i in range(3))


def rank3(cols, q):
    """Rank over F_q of the 3x3 matrix with the given columns."""
    m = [list(c) for c in zip(*cols)]
    rank = 0
    for c in range(3):
        piv = next((r_ for r_ in range(rank, 3) if m[r_][c] % q), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        inv = pow(m[rank][c], q - 2, q)
        for r_ in range(3):
            if r_ != rank and m[r_][c] % q:
                f = m[r_][c] * inv % q
                m[r_] = [(m[r_][j] - f * m[rank][j]) % q for j in range(3)]
        rank += 1
    return rank


@item("A07")
def a07():
    q = 3
    pts = list(itertools.product(range(q), repeat=3))
    indep = 0
    for u1, u2, u3 in itertools.product(pts, repeat=3):
        d1 = tuple((u2[i] - u1[i]) % q for i in range(3))
        d2 = tuple((u3[i] - u1[i]) % q for i in range(3))
        if rank3([d1, d2, (0, 0, 0)], q) == 2:
            indep += 1
    need(indep == q ** 3 * (q ** 3 - 1) * (q ** 3 - q),
         f"{indep} affinely independent triples")
    VALUES["affine_indep_triples_q3"] = str(indep)
    pairs = sum(1 for a, b in itertools.product(pts, repeat=2)
                if rank3([a, b, (0, 0, 0)], q) == 2)
    need(pairs == (q ** 3 - 1) * (q ** 3 - q), "independent pairs count")
    # transitivity: the AGL(3,3) orbit of (0, e1, e2) is every such triple
    GL = [G for G in (tuple(tuple(e[3 * i:3 * i + 3]) for i in range(3))
                      for e in itertools.product(range(q), repeat=9))
          if rank3([tuple(G[i][j] for i in range(3)) for j in range(3)], q) == 3]
    need(len(GL) == (q ** 3 - 1) * (q ** 3 - q) * (q ** 3 - q ** 2), "|GL3|")
    base = ((0, 0, 0), (1, 0, 0), (0, 1, 0))
    orbit = set()
    for G in GL:
        img = [mat_vec(G, v, q) for v in base]
        for b in pts:
            orbit.add(tuple(tuple((img[j][i] + b[i]) % q for i in range(3))
                            for j in range(3)))
    need(len(orbit) == indep, f"orbit of size {len(orbit)}")


@item("A08")
def a08():
    qq = sp.Symbol("q", positive=True)
    c_ind = 2 * qq ** 6 / ((qq ** 3 - 1) * (qq ** 3 - qq))
    c_rk2 = qq ** 6 / ((qq ** 3 - 1) * (qq ** 3 - qq))
    c_all = qq ** 3 / (qq ** 3 - 1)
    # each constant is 1/((1-q^-3)(1-q^-2)) or 1/(1-q^-3) up to the factor 2,
    # hence decreasing in q; values at q = 3:
    vals = [sp.nsimplify(c.subs(qq, 3)) for c in (c_ind, c_rk2, c_all)]
    need(vals == [sp.Rational(243, 104), sp.Rational(243, 208),
                  sp.Rational(27, 26)], f"constants {vals}")
    for c in (c_ind, c_rk2, c_all):
        der = sp.together(sp.diff(c, qq))
        num, den = sp.fraction(der)
        poly = sp.Poly(sp.expand(-num), qq)
        # -numerator has nonnegative value for q >= 3: check via shift q = 3+t
        t = sp.Symbol("t", nonnegative=True)
        shifted = sp.Poly(sp.expand(poly.as_expr().subs(qq, 3 + t)), t)
        need(all(cf >= 0 for cf in shifted.all_coeffs()),
             f"constant {c} not decreasing for q >= 3")
    # the s-dependent factor s(s-1)(s-2)/s^3 <= 1
    VALUES["W_constants"] = ",".join(str(v) for v in vals)


# =====================================================================
# Section 6: sampling identities used by the alteration
# =====================================================================

@item("S01")
def s01():
    for m in (6, 10, 15):
        for t in (1, 2):
            N = m * t
            cnt = defaultdict(int)
            for u in itertools.product(range(N), range(N), range(N, 2 * N)):
                cnt[tuple(c % m for c in u)] += 1
            need(len(cnt) == m ** 3 and set(cnt.values()) == {t ** 3},
                 f"lift counts for m={m}, N={N}")
    h, q, N, O, s, Pr = sp.symbols("h q N O s Pr", positive=True)
    W = (q ** 3 / s) ** 3 * Pr
    lhs = (1 / O) * (Pr / s ** 3) * (h * q / N) ** 9
    need(sym_zero(lhs - h ** 9 / (N ** 9 * O) * W), "lifting identity")


@item("S02")
def s02():
    h, N, D, E = sp.symbols("h N D E", positive=True)
    expr = (h ** 9 / N ** 9) * (D ** 3 * E ** 2 / h ** 8) * (N ** 6 / (D ** 2 * E ** 2))
    need(sym_zero(expr - h * D / N ** 3), "bad-triple algebra")
    # 2 tau < h and tau < q: tau <= B^(k-1)/2, h = B^k, q > h^100
    for B in (3, 5, 7, 11):
        for k in (2, 3, 4):
            tau = B ** (k - 1) // 2
            need(2 * tau < B ** k and tau < B ** k, f"2 tau >= h at B={B}")


@item("S03")
def s03():
    for N in range(1, 9):
        box = list(itertools.product(range(N), range(N), range(N, 2 * N)))
        groups = defaultdict(int)
        for u in box:
            g = math.gcd(math.gcd(u[0], u[1]), u[2])
            z = tuple(c // g for c in u)
            groups[z] += 1
        pairs = sum(c * c for c in groups.values())
        bound = Fr(0)
        for z, c in groups.items():
            nz = sum(x * x for x in z)
            need(c * c * nz <= 6 * N * N, f"N={N}: multiples of {z}")
            bound += Fr(6 * N * N, nz)
        need(pairs <= bound, f"N={N}: {pairs} proportional pairs > {bound}")


# =====================================================================
# Section 8: deletion, area and exponents
# =====================================================================

@item("D01")
def d01():
    n = sp.Symbol("n", positive=True)
    pairs = sp.binomial(2 * n, 2)
    triples = sp.binomial(2 * n, 3)
    need(sp.simplify(sp.expand_func(pairs) / n - (2 * n - 1)) == 0, "C(2n,2)/n")
    tr = sp.simplify(sp.expand_func(triples) / n)
    need(sp.simplify(tr - (2 * n - 1) * (2 * n - 2) / 3) == 0, "C(2n,3)/n")
    need(sp.expand(sp.Rational(4, 3) * n ** 2 - tr) == sp.expand(2 * n - sp.Rational(2, 3)),
         "C(2n,3)/n <= (4/3) n^2")


def alt_symbols():
    return sp.symbols("r h q tau B k", positive=True)


@item("D02")
def d02():
    r, h, q, tau, B, k = alt_symbols()
    N = (h * q) ** 10
    a = r * sp.sqrt(N ** 3 / tau)
    need(sym_zero(a * (h * q) ** 6 / N ** 3 - r / sp.sqrt(tau) * (h * q) ** -9),
         "first term")


@item("D03")
def d03():
    r, h, q, tau, B, k = alt_symbols()
    d = sp.Symbol("d", positive=True)
    lg = sp.Symbol("lg", positive=True)
    N = (h * q) ** 10
    a = r * sp.sqrt(N ** 3 / tau)
    need(sym_zero(a ** 2 * lg ** 2 * h / (N ** 3 * r ** d)
                  - lg ** 2 * (h / tau) * r ** (2 - d)), "second term")


@item("D04")
def d04():
    for x in range(2, 20001):
        need(3 * (x // 2) >= x, f"floor(x/2) < x/3 at x={x}")
    d, M, T, k = params()
    # h/tau <= 3B and B <= 200 k^2 r^30 give r^(2-d) h/tau <= 600 k^2 r^(32-d)
    need(2 - d + 30 == -9, f"r exponent {2 - d + 30} != -9")
    # log(2N): N = (hq)^10 <= (2 h^101)^10 = 2^10 h^1010
    E = q_exponent()
    need(10 * (1 + E) <= 1010, f"N <= 2^10 h^{10 * (1 + E)} is not <= 2^10 h^1010")


@item("D05")
def d05():
    A = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"A{i+1}{j+1}"))
    p = [(A[0, j] / A[2, j], A[1, j] / A[2, j]) for j in range(3)]
    det2 = ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1])
            - (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]))
    need(sp.simplify(det2 - A.det() / (A[2, 0] * A[2, 1] * A[2, 2])) == 0,
         "area identity")
    # |det A| >= tau + 1 and A_3j <= 2N - 1: (tau+1)/(2(2N-1)^3) > tau/(16N^3)
    Nn, t = sp.symbols("N t", positive=True)
    diff = sp.expand(16 * Nn ** 3 * (t + 1) - 2 * t * (2 * Nn - 1) ** 3)
    shifted = sp.Poly(sp.expand(diff.subs(Nn, 1 + Nn).subs(t, 1 + t)), Nn, t)
    need(all(c >= 0 for c in shifted.coeffs()) and diff.subs({Nn: 1, t: 1}) > 0,
         "area lower bound tau/(16N^3)")


@item("D06")
def d06():
    r, h, q, tau, B, k = alt_symbols()
    # a_r^2 = r^2 N^3 / tau > r^2 h^30 / h = r^2 h^29 (N >= h^10, tau < h)
    # floor(a) >= a/2 for every a >= 1 (checked on a rational grid) and
    # a_r > r h^(29/2) >= 1, so n_r >= a_r/2 for every r
    for j in range(1000, 20001):
        a = Fr(j, 1000)
        need(math.floor(a) >= a / 2, f"floor({a}) < {a}/2")
    N = sp.Symbol("N", positive=True)
    n2_lower = (r ** 2 * N ** 3 / tau) / 4
    need(sym_zero(n2_lower * tau / (16 * N ** 3) - r ** 2 / 64), "r^2/64")


@item("D07")
def d07():
    k = sp.Symbol("k", positive=True)
    E = q_exponent()
    beta = 1515 * k - (k - 1) / 2
    need(sp.expand(beta - (3029 * k + 1) / 2) == 0, "beta identity")
    # a_r^2 = r^2 N^3/tau, N^3 = (hq)^30 in (h^(30(1+E)), 2^30 h^(30(1+E))],
    # 1/tau in [2, 3] / B^(k-1), h = B^k:  exponent of B in the bounds
    exponent = 30 * (1 + E) * k - (k - 1)
    need(sp.expand(exponent - 2 * beta) == 0,
         f"B exponent {exponent} != 2 beta = {sp.expand(2 * beta)}")
    need(2 == sp.sqrt(2) ** 2 and 3 * 2 ** 30 == (2 ** 15 * sp.sqrt(3)) ** 2,
         "constants")


@item("D08")
def d08():
    k = sp.Symbol("k", positive=True)
    beta = (3029 * k + 1) / 2
    E = q_exponent()
    # the B-exponent derived in D07 under the printed q interval
    two_beta = 30 * (1 + E) * k - (k - 1)
    alpha = 1 + 30 * two_beta / 2
    need(sp.expand(alpha - (45435 * k + 16)) == 0,
         f"alpha = {sp.expand(alpha)} != 45435k + 16")
    # A_k = (100 k^2)^beta / sqrt 2, D_k = 2^15 sqrt 3 (200 k^2)^beta:
    # B > 100 k^2 r^30 and n_r >= a_r/2 > (sqrt2/2) r B^beta
    need(sp.expand(1 + 30 * beta - (45435 * k + 16)) == 0, "1 + 30 beta")
    Ak = (100 * k ** 2) ** beta / sp.sqrt(2)
    Dk = 2 ** 15 * sp.sqrt(3) * (200 * k ** 2) ** beta
    r = sp.Symbol("r", positive=True)
    # n_r^2 >= a_r^2/4 > (1/4) * 2 r^2 B^(2 beta), B > 100 k^2 r^30, and
    # n_r^2 <= a_r^2 <= 3 * 2^30 r^2 B^(2 beta), B <= 200 k^2 r^30
    lower_sq = sp.Rational(1, 4) * 2 * r ** 2 * (100 * k ** 2 * r ** 30) ** (2 * beta)
    upper_sq = 3 * 2 ** 30 * r ** 2 * (200 * k ** 2 * r ** 30) ** (2 * beta)
    al = 45435 * k + 16
    need(sym_zero(Ak ** 2 * r ** (2 * al) - lower_sq), "A_k r^alpha normalization")
    need(sym_zero(Dk ** 2 * r ** (2 * al) - upper_sq), "D_k r^alpha normalization")
    need(sp.simplify(sp.powsimp(Dk / Ak / (2 ** (15 + beta) * sp.sqrt(6)),
                                force=True)) == 1,
         "D_k/A_k != 2^(15+beta) sqrt 6")
    d, M, T, kk = params()
    need((3029 * kk + 1) % 2 == 0, "beta not an integer for the actual k")


@item("D09")
def d09():
    n, D, al, r = sp.symbols("n D alpha r", positive=True)
    k = sp.Symbol("k", positive=True)
    E = q_exponent()
    alpha_derived = 1 + 15 * (30 * (1 + E) * k - (k - 1))
    eta_printed = sp.Rational(2) / (45435 * k + 16)
    # n_r <= D r^alpha gives (n_r/D)^eta <= r^(alpha eta); the paper needs
    # alpha eta = 2 with alpha derived from the chain and eta as printed
    need(sp.simplify(alpha_derived * eta_printed - 2) == 0,
         f"alpha * eta = {sp.simplify(alpha_derived * eta_printed)} != 2")
    eta = 2 / al
    need(sym_zero((D * r ** al / D) ** eta - r ** 2), "(D r^alpha / D)^eta != r^2")
    r2 = (n / D) ** eta
    need(sym_zero(r2 / (64 * n ** 2) - n ** (-2 + eta) / (64 * D ** eta)),
         "c_* identity")
    # 0 < eta < 2 since alpha >= 2
    d_, M, T, kk = params()
    need(0 < Fr(2, 45435 * kk + 16) < 2, "eta not in (0, 2)")


@item("D10")
def d10():
    # interpolation: m = ceil((n/A)^(1/alpha)) <= 2 (n/A)^(1/alpha) once
    # (n/A)^(1/alpha) >= 1, a prime r in (m, 2m] gives A r^alpha > n and
    # D r^alpha <= 4^alpha (D/A) n.  Exact integer emulation, A = 1.
    primes = sieve(130000)

    def iroot_ceil(n, alpha):
        lo, hi = 1, n
        while lo < hi:
            mid = (lo + hi) // 2
            if mid ** alpha >= n:
                hi = mid
            else:
                lo = mid + 1
        return lo

    for alpha in (1, 2, 3, 5):
        for n in range(1, 60001):
            m = iroot_ceil(n, alpha)
            need(m ** alpha >= n and (m == 1 or (m - 1) ** alpha < n), "ceil")
            need(m ** alpha <= 2 ** alpha * n, f"m > 2x at n={n}")
            i = bisect.bisect_right(primes, m)
            j = bisect.bisect_right(primes, 2 * m) - 1
            need(i <= j, f"no prime in ({m}, {2*m}]")
            # the window condition is monotone in r: check both extremes
            for p in (primes[i], primes[j]):
                need(n < p ** alpha <= 4 ** alpha * n,
                     f"cardinality window fails at n={n}, r={p}")
    nn, Ck, c = sp.symbols("n C c", positive=True)
    eta = sp.Symbol("eta", positive=True)
    need(sym_zero(c * (Ck * nn) ** (-2 + eta) - c * Ck ** (-2 + eta) * nn ** (-2 + eta)),
         "c_1 = c_* C_k^(-2+eta)")


@item("D11")
def d11():
    d, M, T, k = params()
    lean = Fr(1, 100000 * k)
    eta = Fr(2, 45435 * k + 16)
    need(lean < eta, "Lean exponent not below eta")
    VALUES["lean_exponent_ratio_floor"] = str(math.floor(eta / lean))


# ------------------------------------------------------------------ driver

def canonical_lines():
    lines = ["family191 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for ident in ORDER:
        lines.append(f"{ident} {VERDICT.get(ident, 'unchecked')}")
    for name in VALUE_ORDER:
        lines.append(f"value {name} {VALUES.get(name, 'missing')}")
    lines.append("end")
    return lines


def main(argv=None):
    global CONTROL, LN2
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    VERDICT.clear()
    VALUES.clear()
    NOTES.clear()
    NORM_CACHE.clear()
    LN2 = None
    if [f.ident for f in ITEMS] != list(ORDER):
        print("RESULT: fails (item order)")
        return 1
    for fn in ITEMS:
        fn()
    lines = canonical_lines()
    text = "".join(line + "\n" for line in lines)
    digest = hashlib.sha256(text.encode()).hexdigest()
    sys.stdout.write(text)
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    for note in NOTES:
        print(f"# {note}")
    bad = [i for i in ORDER if VERDICT.get(i) != "holds"]
    missing = [n for n in VALUE_ORDER if n not in VALUES]
    pinned_ok = PINNED_SUMMARY_SHA256 == digest
    if bad or missing or not pinned_ok:
        if bad:
            print(f"# not holding: {' '.join(bad)}")
        if missing:
            print(f"# missing values: {' '.join(missing)}")
        if not pinned_ok:
            print("# summary hash differs from the pinned hash")
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
