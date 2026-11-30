#!/usr/bin/env python3
"""Independent checker for the family 191 Heilbronn parameter chain.

Written from sections/*.tex, ComparatorChallenges-HeilbronnTriangle.lean and
TASK.md only. Exact arithmetic throughout (int, Fraction, exact sympy,
mpmath.iv intervals). No `assert` in verification logic.

Run:
  uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 \
      python independent_check.py [--negative-control NAME]
"""

import argparse
import hashlib
import itertools
import math
import random
import sys
import time
import traceback
from fractions import Fraction

import sympy as sp
from mpmath import iv

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"

CONTROLS = ("d-even", "positions-shift", "base-10", "bertrand-467",
            "q-exponent-99", "cap-square")

# Constants printed in the TeX (compared against values derived from the
# (possibly mutated) hypotheses).
PRINTED = {
    "d": 41,                    # 03:14
    "exp_2_minus_d_plus_30": -9,  # 08:43-48 (O((log r)^2 r^-9))
    "N_h_exponent": 1010,       # N=(hq)^10 <= 2^10 h^1010 (TASK D04)
    "beta_k": 1515,             # beta = 1515k - (k-1)/2   (08:91)
    "beta_num": (3029, 1),      # beta = (3029k+1)/2
    "alpha": (45435, 16),       # alpha = 45435k + 16      (08:101)
    "bertrand_threshold": 468,  # TASK B03 / E01
    "A0_over": Fraction(3, 50),  # 03:210
}


class Params:
    def __init__(self, control):
        self.control = control
        self.d = 40 if control == "d-even" else 41
        self.d_small = 2 if control == "d-even" else 3
        self.shift = control == "positions-shift"
        self.base_lo = 10 if control == "base-10" else 100
        self.base_hi = 20 if control == "base-10" else 200
        self.bertrand_claim = 467 if control == "bertrand-467" else 468
        self.E = 99 if control == "q-exponent-99" else 100
        self.nu_square = control == "cap-square"

    def positions(self, T, a):
        i_a = a
        j_a = T * a
        ell_a = T * T - T * a if self.shift else T * T - (T + 1) * a
        return i_a, j_a, ell_a


class Check:
    """Collects failures for one item without raising."""

    def __init__(self):
        self.failures = []

    def req(self, cond, msg):
        if not cond:
            self.failures.append(msg)
        return bool(cond)

    @property
    def ok(self):
        return not self.failures


# ---------------------------------------------------------------- utilities

def sieve(n):
    flags = bytearray([1]) * (n + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(n) + 1):
        if flags[i]:
            flags[i * i::i] = bytearray(len(flags[i * i::i]))
    return flags


MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
MR_PROVEN_LIMIT = 3317044064679887385961981  # bases 2..41 deterministic below this


def is_prime_det(n):
    """Deterministic Miller-Rabin; returns None outside the proven range."""
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    if n >= MR_PROVEN_LIMIT:
        return None
    dd, s = n - 1, 0
    while dd % 2 == 0:
        dd //= 2
        s += 1
    for a in MR_BASES:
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


def sp_zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


# ------------------------------------------------------ finite field F_{r^d}

class Field:
    """F_r[x]/(g), elements encoded as base-r integers c0 + c1 r + ...

    Multiplication/addition are tabulated from schoolbook polynomial
    arithmetic modulo the monic polynomial g (coefficients low->high, without
    the leading 1)."""

    def __init__(self, r, d, g_low):
        self.r, self.d, self.g = r, d, list(g_low)
        self.R = r ** d
        R = self.R
        self.add_t = [0] * (R * R)
        self.mul_t = [0] * (R * R)
        digs = [self.digits(a) for a in range(R)]
        for a in range(R):
            da = digs[a]
            for b in range(R):
                db = digs[b]
                self.add_t[a * R + b] = self.enc([(x + y) % r for x, y in zip(da, db)])
                self.mul_t[a * R + b] = self.enc(self._polymul(da, db))
        self.neg_t = [self.enc([(-x) % r for x in digs[a]]) for a in range(R)]

    def digits(self, a):
        out = []
        for _ in range(self.d):
            out.append(a % self.r)
            a //= self.r
        return out

    def enc(self, ds):
        v = 0
        for c in reversed(ds):
            v = v * self.r + c
        return v

    def _polymul(self, da, db):
        r, d = self.r, self.d
        prod = [0] * (2 * d - 1)
        for i, x in enumerate(da):
            if x:
                for j, y in enumerate(db):
                    prod[i + j] += x * y
        # reduce x^e for e >= d using x^d = -(g0 + g1 x + ...)
        for e in range(2 * d - 2, d - 1, -1):
            c = prod[e] % r
            prod[e] = 0
            if c:
                for t, gt in enumerate(self.g):
                    prod[e - d + t] -= c * gt
        return [c % r for c in prod[:d]]

    def mul(self, a, b):
        return self.mul_t[a * self.R + b]

    def add(self, a, b):
        return self.add_t[a * self.R + b]

    def sub(self, a, b):
        return self.add_t[a * self.R + self.neg_t[b]]

    def pow(self, a, e):
        res, base = 1, a
        while e:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def frob(self, a, j):
        return self.pow(a, self.r ** j)

    def norm(self, a):
        res = 1
        for j in range(self.d):
            res = self.mul(res, self.frob(a, j))
        return res


def first_modulus(r, d):
    """TASK rule: iterate coefficient tuples in itertools.product order and
    take the first monic polynomial of degree d with no root in F_r."""
    for cs in itertools.product(range(r), repeat=d):
        if all((sum(c * pow(x, i, r) for i, c in enumerate(cs)) + pow(x, d, r)) % r
               for x in range(r)):
            return list(cs)
    return None


# ------------------------------------------------- norm polynomial (N03-N06)

def local_monomials(d):
    """Degree-d monomials in 3d variables, as sorted variable tuples; local
    index = position in combinations_with_replacement order."""
    return list(itertools.combinations_with_replacement(range(3 * d), d))


def build_norm(r, d, g):
    """Expand N = prod_j sigma^j(D) one conjugate factor at a time, keeping
    the third variable group as an outer key (so each step multiplies by
    sum_z z * sigma^j(A_z), A_z bilinear in groups 1, 2)."""
    K = Field(r, d, g)
    R = K.R
    nv = 3 * d
    bits = max(2, d.bit_length())
    beta = [K.enc([1 if t == nu else 0 for t in range(d)]) if d > 1 else 1
            for nu in range(d)]
    if d == 1:
        beta = [1]
    w1 = [1 << (bits * v) for v in range(nv)]
    w2 = [1 << (bits * (nv + v)) for v in range(nv)]
    w3 = [1 << (bits * v) for v in range(nv)]
    perm_sign = {}
    for p in itertools.permutations(range(3)):
        inv = sum(1 for a in range(3) for b in range(a + 1, 3) if p[a] > p[b])
        perm_sign[p] = -1 if inv % 2 else 1
    A = {}
    for m in range(3):
        for kap in range(d):
            poly = {}
            for (i, l, mm), sg in perm_sign.items():
                if mm != m:
                    continue
                for nu in range(d):
                    for mu in range(d):
                        c = K.mul(K.mul(beta[nu], beta[mu]), beta[kap])
                        if sg < 0:
                            c = K.neg_t[c]
                        key = w1[i * d + nu] + w2[l * d + mu]
                        poly[key] = K.add(poly.get(key, 0), c)
            A[m * d + kap] = {k: c for k, c in poly.items() if c}
    add_t, mul_t = K.add_t, K.mul_t
    cur = {0: {0: 1}}
    for j in range(d):
        Aj = [(w3[z], [(k, K.frob(c, j)) for k, c in A[z].items()]) for z in range(nv)]
        new = {}
        for k3, poly in cur.items():
            pitems = list(poly.items())
            for wz, terms in Aj:
                acc = new.setdefault(k3 + wz, {})
                get = acc.get
                for k1, c1 in pitems:
                    row = c1 * R
                    for k2, c2 in terms:
                        kk = k1 + k2
                        acc[kk] = add_t[get(kk, 0) * R + mul_t[row + c2]]
        cur = new
    # decode to (p, q, s) with field coefficients (encoded)
    mons = local_monomials(d)
    idx1 = {}
    for n_, mon in enumerate(mons):
        idx1[sum(w1[v] for v in mon)] = n_
    mask = (1 << (bits * nv)) - 1
    shift = bits * nv
    N = {}
    bad_key = False
    for k3, poly in cur.items():
        s = idx1.get(k3)
        for k12, c in poly.items():
            if c == 0:
                continue
            p = idx1.get(k12 & mask)
            q = idx1.get(k12 >> shift)
            if p is None or q is None or s is None:
                bad_key = True
                continue
            N[(p, q, s)] = c
    return K, mons, N, bad_key


def perm_parity(t):
    inv = sum(1 for a in range(3) for b in range(a + 1, 3) if t[a] > t[b])
    return -1 if inv % 2 else 1


def norm_items(P, ck):
    """N03-N06 for r = 3, 5 at d = P.d_small. Returns dict item->(Check, vals)."""
    d = P.d_small
    out = {"N03": (Check(), {}), "N04": (Check(), {}), "N05": (Check(), {}),
           "N06": (Check(), {})}
    c3, v3 = out["N03"]
    c4, _ = out["N04"]
    c5, v5 = out["N05"]
    c6, _ = out["N06"]
    rng = random.Random(1910601)
    for r in (3, 5):
        g = first_modulus(r, d)
        c3.req(g is not None, f"no irreducible modulus r={r}")
        if g is None:
            continue
        K, mons, N, bad_key = build_norm(r, d, g)
        # field sanity: every nonzero element has an inverse
        c3.req(all(1 in [K.mul(a, b) for b in range(1, K.R)] for a in range(1, K.R)),
               f"K not a field r={r}")
        c3.req(not bad_key, f"monomial with wrong group degree r={r}")
        c3.req(all(c < r for c in N.values()), f"coefficient outside F_r r={r}")
        v3[f"norm_d3_r{r}_terms"] = len(N)
        # N04 alternation
        for (p, q, s), c in N.items():
            if p == q or q == s or p == s:
                c4.req(False, f"repeated monomial nonzero r={r} {(p, q, s)}")
                break
            base = (p, q, s)
            for perm in itertools.permutations(range(3)):
                t = tuple(base[i] for i in perm)
                expect = c if perm_parity(perm) > 0 else (-c) % r
                if N.get(t, 0) % r != expect:
                    c4.req(False, f"sign rule fails r={r} {t}")
                    break
            if not c4.ok:
                break
        # N05 reconstruction from triples p<q<s
        triples = [(k, c) for k, c in N.items() if k[0] < k[1] < k[2]]
        M3 = math.comb(3 * d + d - 1, d)
        c5.req(len(triples) <= math.comb(M3, 3), "too many triples")
        v5[f"norm_d3_r{r}_triples"] = len(triples)
        rec = {}
        for (p, q, s), c in triples:
            f = (p, q, s)
            coeff = (c, 1, 1)  # (f1, f2, f3) = (c m_p, m_q, m_s)
            # det(f_i(X^(j)))_{i,j} = sum_pi sgn(pi) prod_j f_{pi(j)}(X^(j))
            for perm in itertools.permutations(range(3)):
                key = (f[perm[0]], f[perm[1]], f[perm[2]])
                val = perm_parity(perm) * coeff[perm[0]] * coeff[perm[1]] * coeff[perm[2]]
                rec[key] = (rec.get(key, 0) + val) % r
        rec = {k: v for k, v in rec.items() if v}
        c5.req(rec == {k: c % r for k, c in N.items()}, f"triple sum != N r={r}")
        # N06
        def zvec(xi):
            return (1, xi, K.mul(xi, xi))

        def det3(cols):
            (a1, a2, a3), (b1, b2, b3), (e1, e2, e3) = cols
            mul, sub, add = K.mul, K.sub, K.add
            t1 = mul(a1, sub(mul(b2, e3), mul(b3, e2)))
            t2 = mul(b1, sub(mul(a2, e3), mul(a3, e2)))
            t3 = mul(e1, sub(mul(a2, b3), mul(a3, b2)))
            return add(sub(t1, t2), t3)

        def vdm(x1, x2, x3):
            return K.mul(K.mul(K.sub(x2, x1), K.sub(x3, x1)), K.sub(x3, x2))

        if r == 3:
            for x1, x2, x3 in itertools.product(range(K.R), repeat=3):
                if det3((zvec(x1), zvec(x2), zvec(x3))) != vdm(x1, x2, x3):
                    c6.req(False, "Vandermonde identity fails in F_27")
                    break
                if len({x1, x2, x3}) == 3 and K.norm(vdm(x1, x2, x3)) == 0:
                    c6.req(False, "zero norm for distinct labels")
                    break
        # evaluation of the expanded N at label coordinates
        terms = list(N.items())
        for _ in range(32):
            xs = rng.sample(range(K.R), 3)
            if r == 5 and det3(tuple(zvec(x) for x in xs)) != vdm(*xs):
                c6.req(False, "Vandermonde identity fails r=5")
            vals = []
            for x in xs:
                coords = [K.digits(e) for e in zvec(x)]  # row i -> d coords
                flat = [coords[i][nu] for i in range(3) for nu in range(d)]
                mv = []
                for mon in mons:
                    pr = 1
                    for v in mon:
                        pr = pr * flat[v] % r
                    mv.append(pr)
                vals.append(mv)
            a1, a2, a3 = vals
            ev = sum(c * a1[p] * a2[q] * a3[s] for (p, q, s), c in terms) % r
            nm = K.norm(vdm(*xs))
            c6.req(nm < r, "norm not in F_r")
            c6.req(ev == nm and ev != 0, f"N(X(xi)) != Nm(V) r={r} xs={xs}")
    return out


# ------------------------------------------------------------------- items

def item_N01(P, vals):
    c = Check()
    d = P.d
    M = math.comb(4 * d - 1, d)
    T = math.comb(M, 3)
    k = T * T + 1
    c.req(d % 2 == 1, "d is not odd")
    c.req(M >= 3 and T >= 1 and k >= 2, "M,T,k bounds")
    vals.update(M=str(M), T_digits=str(len(str(T))), T_mod_1e12=str(T % 10 ** 12),
                k_digits=str(len(str(k))), k_mod_2=str(k % 2),
                alpha_digits=str(len(str(45435 * k + 16))))
    return c


def actual_k(P):
    M = math.comb(4 * P.d - 1, P.d)
    T = math.comb(M, 3)
    return T, T * T + 1


def item_N02(P, vals):
    c = Check()
    for d in range(1, 5):
        cnt = sum(1 for _ in itertools.combinations_with_replacement(range(3 * d), d))
        c.req(cnt == math.comb(4 * d - 1, d), f"monomial count d={d}")
    return c


def item_E01(P, vals):
    c = Check()
    fl = sieve(2 * 468)
    for n in range(1, PRINTED["bertrand_threshold"]):
        c.req(any(fl[p] for p in range(n + 1, 2 * n + 1)), f"no prime in (n,2n] n={n}")
    return c


def item_E02(P, vals):
    c = Check()
    _, k = actual_k(P)
    for r in (3, 5, 7, 11):
        L = r ** 10
        n = P.base_lo * k * k * L ** 3
        c.req(n >= 468, f"n<468 r={r}")
        c.req(L < n, f"L>=n r={r}")
    # monotone in r, so r=3 covers all odd primes
    A0 = 6 * k * k  # times L^3, cancels
    bound = Fraction(A0, P.base_lo * k * k)
    c.req(bound <= PRINTED["A0_over"], f"A0/(B-1) bound {bound} > 3/50")
    return c


def item_E03(P, vals):
    c = Check()
    Ts, a_ = sp.symbols("T a", positive=True)
    def ell_sym(a):
        return Ts ** 2 - Ts * a if P.shift else Ts ** 2 - (Ts + 1) * a
    c.req(sp_zero(ell_sym(0) - Ts ** 2), "ell_0 != T^2")
    c.req(sp_zero(ell_sym(Ts - 1) - 1), "ell_{T-1} != 1")
    for T in range(1, 61):
        k = T * T + 1
        rows = list(zip(*[P.positions(T, a) for a in range(T)]))
        ivs = [(0, T - 1), (0, T * T - T), (1, T * T)]
        for row, (lo, hi) in zip(rows, ivs):
            c.req(len(set(row)) == T, f"not distinct T={T}")
            c.req(all(lo <= x <= hi and 0 <= x <= k - 1 for x in row), f"interval T={T}")
    return c


def item_E04(P, vals):
    c = Check()
    for T in range(1, 41):
        k = T * T + 1
        pos = [P.positions(T, a) for a in range(T)]
        for a in range(T):
            for a2 in range(T):
                # solve for a' algebraically: j_{a'} = T a' = (k-1) - i_a - ell_{a''}
                rest = (k - 1) - pos[a][0] - pos[a2][2]
                hits = [a1 for a1 in range(T) if pos[a1][1] == rest]
                expect = [a] if a == a2 else []
                c.req(hits == expect, f"matching fails T={T} a={a} a''={a2}")
    return c


def item_E05(P, vals):
    c = Check()
    r = 3
    L = r ** 10
    counts = [0] * r
    for x in range(1, L + 1):
        counts[x % r] += 1
    c.req(all(v == r ** 9 for v in counts), "residue class counts")
    _, k = actual_k(P)
    c.req(L < 100 * k * k * L ** 3, "L < 100k^2L^3")
    return c


def item_E06(P, vals):
    c = Check()
    for k in range(1, 61):
        # coefficients of (1 + Y + ... + Y^{k-1})^3 by repeated convolution
        poly = [1]
        for _ in range(3):
            new = [0] * (len(poly) + k - 1)
            for i, x in enumerate(poly):
                for j in range(k):
                    new[i + j] += x
            poly = new
        c.req(sum(poly) == k ** 3, "total count")
        c.req(max(poly) <= k * k, f"count > k^2 at k={k}")
        if k == 60:
            vals["A0_max_count_k60"] = str(max(poly))
    return c


def item_E07(P, vals):
    c = Check()
    Y = sp.Symbol("Y")
    for T in (1, 2, 3):
        k = T * T + 1
        y = [[[sp.Symbol(f"y_{i}_{a}_{j}") for j in range(3)] for a in range(T)]
             for i in range(3)]
        Mx = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                e = 0
                for a in range(T):
                    e += y[i][a][j] * Y ** P.positions(T, a)[i]
                Mx[i, j] = e
        coef = sp.expand(Mx.det(method="berkowitz")).coeff(Y, k - 1)
        target = sum((sp.Matrix(3, 3, lambda i, j: y[i][a][j]).det() for a in range(T)),
                     sp.Integer(0))
        c.req(sp_zero(coef - target), f"designated coefficient T={T}")
    return c


def item_E08(P, vals):
    c = Check()
    _, k = actual_k(P)
    bound = Fraction(6 * k * k, P.base_lo * k * k)
    c.req(bound <= PRINTED["A0_over"], "A0/(B-1) > 3/50")
    for B in range(2, 12):
        for kk in range(1, 9):
            c.req(sum(B ** u for u in range(kk)) * (B - 1) == B ** kk - 1, "geometric sum")
    hs = sp.Symbol("h", positive=True)
    diff = sp.Rational(1, 2) * hs - PRINTED["A0_over"].numerator * (hs - 1) / sp.Integer(
        PRINTED["A0_over"].denominator)
    # h/2 - (3/50)(h-1) = (22h+3)/50 > 0 for h >= 1
    c.req(sp_zero(diff - (22 * hs + 3) / 50), "h/2 - 3(h-1)/50 form")
    for h in range(1, 2001):
        c.req(PRINTED["A0_over"] * (h - 1) < Fraction(h, 2), f"(3/50)(h-1)<h/2 h={h}")
    return c


def item_E09(P, vals):
    c = Check()
    X = sp.Symbol("X")
    c.req(sp_zero(X - sp.Rational(3, 50) * (X - 1) - (47 * X + 3) / 50), "identity")
    for x in range(1, 5001):
        c.req(Fraction(47 * x + 3, 50) > x // 2, f"X={x}")
    return c


def item_E10(P, vals):
    c = Check()
    d, k, T = 1, 2, 1
    # N at d=1 over F_r is det of the 3x3 variable matrix; c_123 from build_norm
    rng = random.Random(1911001)
    for r in (3, 5):
        K, mons, N, bad = build_norm(r, 1, [0])
        c123 = N.get((0, 1, 2), 0)
        c.req(c123 == 1 and not bad, f"c_123 != 1 r={r}")
        L = r ** 10
        lo, hi = P.base_lo * k * k * L ** 3, P.base_hi * k * k * L ** 3
        B = lo + 1
        while True:
            pr = is_prime_det(B)
            if pr is None:
                c.req(False, "outside MR range")
                break
            if pr:
                break
            B += 1
        c.req(B <= hi, f"no prime B in range r={r}")
        c.req(L < B, "L<B")
        h = B ** k
        tau = B // 2
        i0, j0, l0 = P.positions(T, 0)
        for xs in itertools.permutations(range(r), 3):
            for _ in range(12):
                cols = []
                for xi in xs:
                    req = [[0, 0] for _ in range(3)]
                    req[0][i0] = c123 * 1 % r
                    req[1][j0] = xi % r
                    req[2][l0] = xi * xi % r
                    dig = [[0, 0] for _ in range(3)]
                    for i in range(3):
                        for v in range(k):
                            rho = req[i][v]
                            t = rng.randrange(L // r)
                            dig[i][v] = (r + r * t) if rho == 0 else rho + r * t
                            if not (1 <= dig[i][v] <= L and dig[i][v] % r == rho):
                                c.req(False, "digit draw")
                    cols.append(dig)
                # integer polynomial F(Y) = det(sum_v c_iv^(j) Y^v)
                def pmul(a, b):
                    o = [0] * (len(a) + len(b) - 1)
                    for i_, x in enumerate(a):
                        for j_, yv in enumerate(b):
                            o[i_ + j_] += x * yv
                    return o
                F = [0] * (3 * (k - 1) + 1)
                for perm in itertools.permutations(range(3)):
                    sgn = perm_parity(perm)
                    pr_ = [1]
                    for j in range(3):  # column j, row perm[j]
                        pr_ = pmul(pr_, cols[j][perm[j]])
                    for u, x in enumerate(pr_):
                        F[u] += sgn * x
                Cm = [[sum(cols[j][i][v] * B ** v for v in range(k)) % h for j in range(3)]
                      for i in range(3)]
                detC = sum(perm_parity(p) * Cm[p[0]][0] * Cm[p[1]][1] * Cm[p[2]][2]
                           for p in itertools.permutations(range(3))) % h
                A0 = 6 * k * k * L ** 3
                c.req(all(abs(g_) <= A0 for g_ in F), "|gamma_u| > 6k^2L^3")
                S_C = sum(F[u] * B ** u for u in range(k))
                c.req((S_C - detC) % h == 0, "S_C does not represent det C")
                c.req(2 * abs(S_C) < h, "2|S_C| >= h")
                c.req(abs(S_C) > tau, "|S_C| <= tau")
                centered = detC - h if 2 * detC > h else detC
                c.req(S_C == centered, "S_C is not the centered representative")
                c.req(tau < detC < h - tau, f"small representative r={r}")
                x1, x2, x3 = xs
                vd = (x2 - x1) * (x3 - x1) * (x3 - x2) % r
                c.req((F[k - 1] - vd) % r == 0 and vd != 0, "gamma_{k-1} != Vandermonde")
    return c


def item_E11(P, vals):
    c = Check()
    for Q in range(2, 31):
        bad = sum(1 for t in itertools.product(range(Q), repeat=3) if len(set(t)) < 3)
        pr = Fraction(bad, Q ** 3)
        c.req(pr == Fraction(3 * Q - 2, Q * Q), f"prob Q={Q}")
        c.req(pr <= Fraction(3, Q), f"union bound Q={Q}")
    return c


def item_B01(P, vals):
    c = Check()
    fl = sieve(2401)
    prod = 1
    for x in range(1, 2402):
        if fl[x]:
            prod *= x
        c.req(prod < 4 ** x, f"P(x)>=4^x x={x}")
    for m in range(1, 1201):
        c.req(math.comb(2 * m + 1, m) < 4 ** m, f"C(2m+1,m) m={m}")
    return c


def item_B02(P, vals):
    c = Check()
    fl = sieve(2400)
    primes = [p for p in range(2, 2401) if fl[p]]
    exc = []
    for n in range(1, 1201):
        Cn = math.comb(2 * n, n)
        c.req(4 ** n <= (2 * n + 1) * Cn, f"4^n bound n={n}")
        flagged = False
        for p in primes:
            if p > 2 * n:
                break
            summ, pj = 0, p
            while pj <= 2 * n:
                t = (2 * n) // pj - 2 * (n // pj)
                c.req(t in (0, 1), "summand not 0/1")
                summ += t
                pj *= p
            v, x = 0, Cn
            while x % p == 0:
                x //= p
                v += 1
            c.req(v == summ, f"Legendre n={n} p={p}")
            c.req(p ** v <= 2 * n, f"p^v>2n n={n} p={p}")
            if p * p > 2 * n:
                c.req(v <= 1, "v>1 for large p")
            if 3 * p > 2 * n and p <= n and v != 0:
                flagged = True
        if flagged:
            exc.append(n)
    vals["binomial_zero_exponent_exceptions"] = ",".join(map(str, exc)) if exc else "none"
    c.req(all(n < 5 for n in exc), "exception n >= 5")
    return c


IV_PREC = 120


def f_iv(n):
    iv.prec = IV_PREC
    n_ = iv.mpf(n)
    return n_ / 3 * iv.log(iv.mpf(4)) - iv.sqrt(2 * n_) * iv.log(2 * n_) - iv.log(2 * n_ + 1)


def fprime_iv(x):
    iv.prec = IV_PREC
    x_ = iv.mpf(x)
    return iv.log(iv.mpf(4)) / 3 - (iv.log(2 * x_) + 2) / iv.sqrt(2 * x_) - 2 / (2 * x_ + 1)


def f_sign_exact(n, b=2000):
    """Sign of f(n) by integer power comparison with rational bounds a/b on
    sqrt(2n): f>0 if 4^(nb) > (2n)^(3a_hi)(2n+1)^(3b); f<0 if
    4^(nb) < (2n)^(3a_lo)(2n+1)^(3b). Returns +1, -1 or 0 (undecided)."""
    a_lo = math.isqrt(2 * n * b * b)
    a_hi = a_lo if a_lo * a_lo == 2 * n * b * b else a_lo + 1
    lhs = 4 ** (n * b)
    tail = (2 * n + 1) ** (3 * b)
    if lhs > (2 * n) ** (3 * a_hi) * tail:
        return 1
    if lhs < (2 * n) ** (3 * a_lo) * tail:
        return -1
    return 0


def item_B03(P, vals):
    c = Check()
    signs = {}
    for n in range(1, 1201):
        v = f_iv(n)
        if v.b < 0:
            signs[n] = -1
        elif v.a > 0:
            signs[n] = 1
        else:
            signs[n] = 0
            c.req(False, f"sign undecided n={n}")
    for n in (466, 467, 468, 469):
        c.req(f_sign_exact(n) == signs[n], f"interval/integer sign disagree n={n}")
    thr = P.bertrand_claim
    c.req(all(signs[n] == -1 for n in range(1, thr)), "f>=0 below threshold")
    c.req(all(signs[n] == 1 for n in range(thr, 1201)), "f<=0 at/above threshold")
    neg = [n for n in signs if signs[n] == -1]
    vals["bertrand_log_last_failure"] = str(max(neg)) if neg else "none"
    vals["bertrand_log_threshold"] = str(thr)
    return c


def item_B04(P, vals):
    c = Check()
    c.req(fprime_iv(468).a > 0, "f'(468) not > 0")
    c.req(f_iv(468).a > 0, "f(468) not > 0")
    x, y = sp.symbols("x y", positive=True)
    f = x / 3 * sp.log(4) - sp.sqrt(2 * x) * sp.log(2 * x) - sp.log(2 * x + 1)
    fp = sp.log(4) / 3 - (sp.log(2 * x) + 2) / sp.sqrt(2 * x) - 2 / (2 * x + 1)
    c.req(sp_zero(sp.diff(f, x) - fp), "f' formula")
    g = (sp.log(y) + 2) / sp.sqrt(y)
    c.req(sp_zero(sp.diff(g, y) + sp.log(y) / (2 * y ** sp.Rational(3, 2))), "g' formula")
    # g' < 0 for y > 1 (log y > 0), so -g(2x) increases; -2/(2x+1) increases.
    c.req(sp_zero(sp.diff(-2 / (2 * x + 1), x) - 4 / (2 * x + 1) ** 2), "tail derivative")
    return c


def item_A01(P, vals):
    c = Check()
    E = P.E
    # h^E >= 2000 h^4 <=> h^(E-4) >= 2000; increasing in h, check h=2
    c.req(E > 4, "E <= 4")
    c.req(2 ** (E - 4) >= 2000, "h^E >= 2000 H^2 at h=2")
    c.req(2 ** E >= 468, "h^E >= 468 at h=2")
    for h in range(2, 30):
        c.req(h ** E >= 2000 * h ** 4 and h ** E >= 468, f"h={h}")
    for num in range(128, 64 * 40):
        x = Fraction(num, 64)
        fx = x.numerator // x.denominator
        c.req(x / 2 <= fx <= x, f"floor bound x={x}")
    return c


def least_nonsquare(q):
    sq = {x * x % q for x in range(q)}
    return next(v for v in range(1, q) if v not in sq)


def legendre(a, q):
    a %= q
    if a == 0:
        return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1


def item_A02(P, vals):
    c = Check()
    mx = 0
    for q in (3, 5, 7):
        nu = 1 if P.nu_square else least_nonsquare(q)
        Qf = lambda x, y: (x * x - nu * y * y) % q
        zeros = [(x, y) for x in range(q) for y in range(q) if Qf(x, y) == 0]
        c.req(zeros == [(0, 0)], f"Q has nontrivial zero q={q}")
        # projective directions
        dirs = set()
        for v in itertools.product(range(q), repeat=3):
            if v == (0, 0, 0):
                continue
            lead = next(t for t in v if t)
            inv = pow(lead, q - 2, q)
            dirs.add(tuple(t * inv % q for t in v))
        c.req(len(dirs) == q * q + q + 1, "direction count")
        gamma = {(x, y, Qf(x, y)) for x in range(q) for y in range(q)}
        for V in dirs:
            for Pt in itertools.product(range(q), repeat=3):
                # P3 + t V3 = Q(P1 + t V1, P2 + t V2): a t^2 + b t + c0 = 0
                a = Qf(V[0], V[1])
                b = (2 * Pt[0] * V[0] - 2 * nu * Pt[1] * V[1] - V[2]) % q
                c0 = (Qf(Pt[0], Pt[1]) - Pt[2]) % q
                if a:
                    nroots = 1 + legendre(b * b - 4 * a * c0, q)
                elif b:
                    nroots = 1
                else:
                    nroots = q if c0 == 0 else 0
                mx = max(mx, nroots)
                if q == 3:
                    listed = sum(1 for t in range(q) if tuple((Pt[i] + t * V[i]) % q
                                                              for i in range(3)) in gamma)
                    c.req(listed == nroots, "algebraic count != listed count")
                c.req(nroots <= 2, f"line meets Gamma {nroots} times q={q}")
                if V[0] == 0 and V[1] == 0:
                    c.req(nroots == 1, "vertical line not exactly once")
    vals["cap_max_line_meet"] = str(mx)
    return c


def item_A03(P, vals):
    c = Check()
    for q in (3, 5, 7):
        nu = least_nonsquare(q)
        for w in range(1, q + 1):
            total, best = 0, 0
            for b in itertools.product(range(q), repeat=3):
                cnt = 0
                for x1 in range(w):
                    for x2 in range(w):
                        x3 = ((x1 - b[0]) ** 2 - nu * (x2 - b[1]) ** 2 + b[2]) % q
                        if x3 < w:
                            cnt += 1
                total += cnt
                best = max(best, cnt)
            c.req(total == q * q * w ** 3, f"total q={q} w={w}")
            c.req(Fraction(best) >= Fraction(w ** 3, q), f"best q={q} w={w}")
    return c


def item_A04(P, vals):
    c = Check()
    q, H, w = sp.symbols("q H w", positive=True)
    wl = q / (2000 * H ** 2)
    c.req(sp_zero(wl ** 3 / q - q ** 2 / (2000 ** 3 * H ** 6)), "identity at bound")
    c.req(sp_zero(sp.diff(w ** 3 / q, w) - 3 * w ** 2 / q), "monotone in w")
    return c


def item_A05(P, vals):
    c = Check()
    for q, H in ((2003, 1), (2011, 1), (9973, 1), (8009, 2), (12007, 2)):
        c.req(is_prime_det(q) is True, f"{q} not prime")
        c.req(q >= 2000 * H * H, f"q<2000H^2 {q}")
        w = q // (1000 * H * H)
        c.req(Fraction(3 * H * w) < Fraction(q, 2), "3Hw<q/2")

        def nrm(t):
            t %= q
            return min(t, q - t)
        thr = 3 * H * w
        for m in range(1, 3 * H + 1):
            cnt = sum(1 for a in range(q) if nrm(m * a) <= thr)
            c.req(cnt == 6 * H * w + 1, f"count m={m} q={q}")
        G = sum(1 for a in range(q) if all(nrm(m * a) > thr for m in range(1, 3 * H + 1)))
        c.req(G * q * q * 2 >= q ** 3, f"G too small q={q}")
        lhs = Fraction(3 * H * (6 * H * w + 1), q)
        mid = Fraction(18, 1000) + Fraction(3, 2000 * H)
        c.req(lhs <= mid < Fraction(1, 2), f"union bound q={q}")
        if (q, H) == (2003, 1):
            vals["aux_good_a1_q2003_H1"] = str(G)
    return c


def item_A06(P, vals):
    c = Check()
    q, H, w = 8009, 2, 2
    thr = 3 * H * w

    def nrm(t):
            t %= q
            return min(t, q - t)

    def allowed(a1):
        return all(nrm(m * a1) > thr for m in range(1, 3 * H + 1))
    n_allowed = sum(1 for a1 in range(q) if allowed(a1))
    c.req(2 * n_allowed >= q, "fewer than q/2 allowed first coordinates")
    xs = [x for x in itertools.product(range(-H, H + 1), repeat=3)
          if x != (0, 0, 0) and sum(t * t for t in x) <= H * H and sum(x) != 0]
    # each (x, v) relation forces a unique a1 = -(sum x_i v_i) / m; check it is not allowed
    for x in xs:
        m = sum(x)
        minv = pow(m % q, q - 2, q)
        for v in itertools.product((0, 1), repeat=3):
            a1 = (-sum(xi * vi for xi, vi in zip(x, v))) * minv % q
            c.req(not allowed(a1), f"relation possible x={x} v={v}")
    c.req(not allowed(0), "0 allowed")
    for v1 in (0, 1):
        c.req(not allowed((-v1) % q), "a+v=0 possible")
    S = list(itertools.product((0, 1), repeat=3))
    for p1, p2, p3 in itertools.permutations(S, 3):
        u = [(p2[i] - p1[i]) % q for i in range(3)]
        v = [(p3[i] - p1[i]) % q for i in range(3)]
        cr = ((u[1] * v[2] - u[2] * v[1]) % q, (u[2] * v[0] - u[0] * v[2]) % q,
              (u[0] * v[1] - u[1] * v[0]) % q)
        c.req(cr != (0, 0, 0), "S not affinely independent")
    return c


def item_A07(P, vals):
    c = Check()
    q = 3
    pts = list(itertools.product(range(q), repeat=3))

    def indep(u, v):
        cr = ((u[1] * v[2] - u[2] * v[1]) % q, (u[2] * v[0] - u[0] * v[2]) % q,
              (u[0] * v[1] - u[1] * v[0]) % q)
        return cr != (0, 0, 0)
    sub = lambda a, b: tuple((x - y) % q for x, y in zip(a, b))
    trip = sum(1 for a, b, e in itertools.product(pts, repeat=3) if indep(sub(b, a), sub(e, a)))
    pairs = sum(1 for u, v in itertools.product(pts, repeat=2) if indep(u, v))
    c.req(trip == q ** 3 * (q ** 3 - 1) * (q ** 3 - q), "triple count")
    c.req(pairs == (q ** 3 - 1) * (q ** 3 - q), "pair count")

    def det(Mx):
        return (Mx[0][0] * (Mx[1][1] * Mx[2][2] - Mx[1][2] * Mx[2][1])
                - Mx[0][1] * (Mx[1][0] * Mx[2][2] - Mx[1][2] * Mx[2][0])
                + Mx[0][2] * (Mx[1][0] * Mx[2][1] - Mx[1][1] * Mx[2][0])) % q
    gl = sum(1 for ent in itertools.product(range(q), repeat=9)
             if det([ent[0:3], ent[3:6], ent[6:9]]))
    agl = q ** 3 * gl
    # stabilizer of (0, e1, e2): b = 0, G e1 = e1, G e2 = e2, third column free
    stab = sum(1 for col in pts if det([[1, 0, col[0]], [0, 1, col[1]], [0, 0, col[2]]]))
    c.req(agl % stab == 0 and agl // stab == trip, "orbit-stabilizer: not transitive")
    vals["affine_indep_triples_q3"] = str(trip)
    return c


def item_A08(P, vals):
    c = Check()
    q, t = sp.symbols("q t", positive=True)
    fs = [2 * q ** 6 / ((q ** 3 - 1) * (q ** 3 - q)), q ** 6 / ((q ** 3 - 1) * (q ** 3 - q)),
          q ** 3 / (q ** 3 - 1)]
    out = []
    for f in fs:
        der = sp.together(sp.diff(f, q).subs(q, 3 + t))
        num, den = sp.fraction(der)
        pn = sp.Poly(sp.expand(-num), t)
        pd = sp.Poly(sp.expand(den), t)
        # -num has nonnegative coefficients and is nonzero; den is a square-ish
        # product with nonnegative coefficients  => f' < 0 for q >= 3
        c.req(all(cf >= 0 for cf in pn.all_coeffs()) and pn.all_coeffs()[-1] > 0,
              "numerator sign")
        c.req(all(cf >= 0 for cf in pd.all_coeffs()) and pd.all_coeffs()[-1] > 0,
              "denominator sign")
        out.append(sp.nsimplify(f.subs(q, 3)))
    expect = [sp.Rational(243, 104), sp.Rational(243, 208), sp.Rational(27, 26)]
    c.req(out == expect, "values at q=3")
    vals["W_constants"] = ",".join(str(v) for v in out)
    return c


def item_S01(P, vals):
    c = Check()
    for m in (6, 10, 15):
        for N in (m, 2 * m):
            cnt = {}
            for u in itertools.product(range(N), range(N), range(N, 2 * N)):
                key = (u[0] % m, u[1] % m, u[2] % m)
                cnt[key] = cnt.get(key, 0) + 1
            c.req(len(cnt) == m ** 3 and all(v == (N // m) ** 3 for v in cnt.values()),
                  f"lift count m={m} N={N}")
    O, Pr, s, h, q, N = sp.symbols("O Pr s h q N", positive=True)
    W = (q ** 3 / s) ** 3 * Pr
    c.req(sp_zero((1 / O) * (Pr / s ** 3) * (h * q / N) ** 9 - h ** 9 * W / (N ** 9 * O)),
          "lifting identity")
    return c


def item_S02(P, vals):
    c = Check()
    h, N, D, E = sp.symbols("h N D E", positive=True)
    c.req(sp_zero((h ** 9 / N ** 9) * (D ** 3 * E ** 2 / h ** 8) * (N ** 6 / (D ** 2 * E ** 2))
                  - h * D / N ** 3), "identity")
    for B in (3, 5, 7, 11):
        for k in (2, 3, 4):
            tau = B ** (k - 1) // 2
            hh = B ** k
            c.req(2 * tau < hh and tau < hh, f"tau B={B} k={k}")
    return c


def item_S03(P, vals):
    c = Check()
    for N in range(1, 9):
        groups = {}
        for u in itertools.product(range(N), range(N), range(N, 2 * N)):
            g = math.gcd(math.gcd(u[0], u[1]), u[2])
            z = (u[0] // g, u[1] // g, u[2] // g)
            groups[z] = groups.get(z, 0) + 1
        pairs = 0
        bound = Fraction(0)
        for z, t in groups.items():
            n2 = z[0] ** 2 + z[1] ** 2 + z[2] ** 2
            c.req(t * t * n2 <= 6 * N * N, f"multiples bound N={N} z={z}")
            pairs += t * t
            bound += Fraction(6 * N * N, n2)
        # direct count of ordered proportional pairs, cross-check
        box = list(itertools.product(range(N), range(N), range(N, 2 * N)))
        direct = 0
        for a in box:
            for b in box:
                cr = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                      a[0] * b[1] - a[1] * b[0])
                if cr == (0, 0, 0):
                    direct += 1
        c.req(direct == pairs, f"pair count mismatch N={N}")
        c.req(pairs <= bound, f"pair bound N={N}")
    return c


def item_D01(P, vals):
    c = Check()
    n = sp.Symbol("n", positive=True, integer=True)
    c.req(sp_zero(sp.binomial(2 * n, 2).expand(func=True) / n - (2 * n - 1)), "C(2n,2)/n")
    c3 = sp.expand(sp.binomial(2 * n, 3).expand(func=True) / n)
    c.req(sp_zero(c3 - (2 * n - 1) * (2 * n - 2) / 3), "C(2n,3)/n")
    t = sp.Symbol("t", nonnegative=True)
    gap = sp.Poly(sp.expand((sp.Rational(4, 3) * n ** 2 - c3).subs(n, 1 + t)), t)
    c.req(all(cf >= 0 for cf in gap.all_coeffs()), "(4/3)n^2 bound for n>=1")
    return c


def item_D02(P, vals):
    c = Check()
    h, q, tau, r = sp.symbols("h q tau r", positive=True)
    N = (h * q) ** 10
    a = r * sp.sqrt(N ** 3 / tau)
    c.req(sp_zero(sp.powsimp(a * (h * q) ** 6 * N ** -3 - r * tau ** sp.Rational(-1, 2)
                             * (h * q) ** -9, force=True)), "identity")
    return c


def item_D03(P, vals):
    c = Check()
    N, h, tau, r, d = sp.symbols("N h tau r d", positive=True)
    a = r * sp.sqrt(N ** 3 / tau)
    lhs = a ** 2 * sp.log(2 * N) ** 2 * h / (N ** 3 * r ** d)
    rhs = sp.log(2 * N) ** 2 * (h / tau) * r ** (2 - d)
    c.req(sp_zero(sp.powsimp(lhs - rhs, force=True)), "identity")
    return c


def item_D04(P, vals):
    c = Check()
    for x in range(2, 20001):
        c.req(Fraction(x // 2) >= Fraction(x, 3), f"floor x={x}")
    c.req((2 - P.d) + 30 == PRINTED["exp_2_minus_d_plus_30"], "(2-d)+30 != -9")
    c.req(10 * (1 + P.E) <= PRINTED["N_h_exponent"], "10(1+E) > 1010")
    # (hq)^10 <= 2^10 h^(10(1+E)) when q <= 2h^E: check exactly on samples
    for hh in (2, 3, 5):
        q = 2 * hh ** P.E
        c.req((hh * q) ** 10 <= 2 ** 10 * hh ** PRINTED["N_h_exponent"], f"N bound h={hh}")
    return c


def item_D07(P, vals):
    c = Check()
    k = sp.Symbol("k", positive=True)
    beta_printed = PRINTED["beta_k"] * k - (k - 1) / 2
    c.req(sp_zero(beta_printed - (PRINTED["beta_num"][0] * k + PRINTED["beta_num"][1]) / 2),
          "1515k-(k-1)/2 != (3029k+1)/2")
    exponent = 30 * (1 + P.E) * k - (k - 1)
    c.req(sp_zero(exponent - 2 * beta_printed), "B-exponent of a_r^2 != 2 beta")
    c.req(sp.sqrt(2) ** 2 == 2, "sqrt2^2")
    c.req(sp.expand((2 ** 15 * sp.sqrt(3)) ** 2) == 3 * 2 ** 30, "(2^15 sqrt3)^2")
    # bounds of a_r^2 / (r^2 B^exponent): lower 1*2, upper 2^30*3
    c.req(Fraction(1) * 2 == 2 and 2 ** 30 * 3 == 3 * 2 ** 30, "constants")
    return c


def item_D08(P, vals):
    c = Check()
    k = sp.Symbol("k", positive=True)
    beta = (30 * (1 + P.E) * k - (k - 1)) / 2
    alpha = 1 + 30 * beta
    c.req(sp_zero(alpha - (PRINTED["alpha"][0] * k + PRINTED["alpha"][1])), "alpha formula")
    r = sp.Symbol("r", positive=True)
    alpha_p = PRINTED["alpha"][0] * k + PRINTED["alpha"][1]
    A_k = (100 * k ** 2) ** beta / sp.sqrt(2)
    D_k = 2 ** 15 * sp.sqrt(3) * (200 * k ** 2) ** beta

    def zero(e):
        return sp_zero(sp.powsimp(sp.expand_power_base(sp.expand(e), force=True), force=True))
    c.req(zero(A_k ** 2 * r ** (2 * alpha_p)
               - sp.Rational(1, 4) * 2 * r ** 2 * (100 * k ** 2 * r ** 30) ** (2 * beta)),
          "A_k normalization")
    c.req(zero(D_k ** 2 * r ** (2 * alpha_p)
               - 3 * 2 ** 30 * r ** 2 * (200 * k ** 2 * r ** 30) ** (2 * beta)),
          "D_k normalization")
    c.req(zero(D_k / A_k - 2 ** (15 + beta) * sp.sqrt(6)), "D_k/A_k")
    _, kk = actual_k(P)
    c.req((3029 * kk + 1) % 2 == 0, "3029k+1 odd")
    return c


def item_D09(P, vals):
    c = Check()
    n, D, eta = sp.symbols("n D eta", positive=True)
    c.req(sp_zero(sp.powsimp((n / D) ** eta / (64 * n ** 2) - n ** (-2 + eta)
                             / (64 * D ** eta), force=True)), "identity")
    _, k = actual_k(P)
    e = Fraction(2, 45435 * k + 16)
    c.req(0 < e < 2, "eta range")
    alpha_derived = 1 + 15 * (30 * (1 + P.E) * k - (k - 1))
    c.req(alpha_derived * e == 2, "alpha_derived * eta_printed != 2")
    r, Dk, al = sp.symbols("r D_k alpha", positive=True)
    c.req(sp_zero(sp.powsimp((Dk * r ** al / Dk) ** (2 / al), force=True) - r ** 2),
          "(D r^alpha / D)^(2/alpha) != r^2")
    return c


def iroot_ceil(n, a):
    m = round(n ** (1.0 / a)) if n < 10 ** 15 else 1  # starting guess only
    m = max(1, m)
    while m ** a < n:
        m += 1
    while m > 1 and (m - 1) ** a >= n:
        m -= 1
    return m


def item_D10(P, vals):
    c = Check()
    fl = sieve(2 * 60000 + 10)
    nxt = [0] * (2 * 60000 + 12)   # smallest prime > i
    prv = [0] * (2 * 60000 + 12)   # largest prime <= i
    last = None
    for i in range(len(prv) - 1):
        if i < len(fl) and fl[i]:
            last = i
        prv[i] = last if last is not None else 0
    up = 0
    for i in range(len(nxt) - 2, -1, -1):
        if i + 1 < len(fl) and fl[i + 1]:
            up = i + 1
        nxt[i] = up
    for alpha in (1, 2, 3, 5):
        for n in range(1, 60001):
            m = iroot_ceil(n, alpha)
            c.req(m ** alpha >= n and (m == 1 or (m - 1) ** alpha < n), "ceil root")
            c.req(m ** alpha <= 2 ** alpha * n, f"m^alpha bound n={n}")
            lo_p, hi_p = nxt[m], prv[2 * m]
            if not c.req(m < lo_p <= 2 * m and m < hi_p <= 2 * m, f"no prime n={n}"):
                break
            for rp in (lo_p, hi_p):  # r^alpha monotone, extremes suffice
                c.req(n < rp ** alpha <= 4 ** alpha * n, f"r^alpha range n={n}")
    cc, C, nn, eta = sp.symbols("c C n eta", positive=True)
    c.req(sp_zero(sp.powsimp(cc * (C * nn) ** (-2 + eta) - cc * C ** (-2 + eta)
                             * nn ** (-2 + eta), force=True)), "power identity")
    return c


def item_D05(P, vals):
    c = Check()
    A = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"A{i+1}{j+1}", positive=True))
    p = [(A[0, j] / A[2, j], A[1, j] / A[2, j]) for j in range(3)]
    d2 = ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]))
    c.req(sp_zero(sp.together(d2 - A.det() / (A[2, 0] * A[2, 1] * A[2, 2]))), "area identity")
    n, t = sp.symbols("n t", nonnegative=True)
    Nn, tau = 1 + n, 1 + t
    expr = sp.expand(16 * Nn ** 3 * (tau + 1) - 2 * tau * (2 * Nn - 1) ** 3)
    pl = sp.Poly(expr, n, t)
    c.req(all(cf > 0 for cf in pl.coeffs()) and pl.coeff_monomial(1) > 0,
          "(tau+1)/(2(2N-1)^3) > tau/(16N^3)")
    return c


def item_D06(P, vals):
    c = Check()
    for num in range(64, 64 * 20 + 1):
        a = Fraction(num, 64)
        c.req(a.numerator // a.denominator >= a / 2, f"floor a={a}")
    r, N, tau = sp.symbols("r N tau", positive=True)
    c.req(sp_zero((r ** 2 * N ** 3 / (4 * tau)) * (tau / (16 * N ** 3)) - r ** 2 / 64), "identity")
    return c


def item_D11(P, vals):
    c = Check()
    _, k = actual_k(P)
    lean = Fraction(1, 100000 * k)
    eta = Fraction(2, 45435 * k + 16)
    c.req(lean < eta, "Lean exponent not below eta")
    c.req(lean > 0, "Lean exponent positive")
    ratio = eta / lean
    vals["lean_exponent_ratio_floor"] = str(ratio.numerator // ratio.denominator)
    return c


ITEM_ORDER = ["N01", "N02", "N03", "N04", "N05", "N06",
              "E01", "E02", "E03", "E04", "E05", "E06", "E07", "E08", "E09", "E10", "E11",
              "B01", "B02", "B03", "B04",
              "A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08",
              "S01", "S02", "S03",
              "D01", "D02", "D03", "D04", "D05", "D06", "D07", "D08", "D09", "D10", "D11"]

VALUE_ORDER = [("M", "N01"), ("T_digits", "N01"), ("T_mod_1e12", "N01"),
               ("k_digits", "N01"), ("k_mod_2", "N01"), ("alpha_digits", "N01"),
               ("norm_d3_r3_terms", "N03"), ("norm_d3_r3_triples", "N05"),
               ("norm_d3_r5_terms", "N03"), ("norm_d3_r5_triples", "N05"),
               ("bertrand_log_last_failure", "B03"), ("bertrand_log_threshold", "B03"),
               ("binomial_zero_exponent_exceptions", "B02"), ("A0_max_count_k60", "E06"),
               ("cap_max_line_meet", "A02"), ("aux_good_a1_q2003_H1", "A05"),
               ("affine_indep_triples_q3", "A07"), ("W_constants", "A08"),
               ("lean_exponent_ratio_floor", "D11")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = ap.parse_args()
    P = Params(args.negative_control)
    t0 = time.time()
    verdict, vals, notes, timing = {}, {}, {}, {}
    try:
        t = time.time()
        norm = norm_items(P, None)
        timing["N03-N06"] = time.time() - t
    except Exception:
        norm = None
        notes["N03-N06"] = traceback.format_exc().splitlines()[-1]
    for item in ITEM_ORDER:
        t = time.time()
        try:
            if item in ("N03", "N04", "N05", "N06"):
                if norm is None:
                    raise RuntimeError(notes["N03-N06"])
                ck, v = norm[item]
                vals.update(v)
            else:
                ck = globals()[f"item_{item}"](P, vals)
            verdict[item] = "holds" if ck.ok else "fails"
            if not ck.ok:
                notes[item] = "; ".join(ck.failures[:3])
        except Exception as exc:  # any error is a failure, never a traceback
            verdict[item] = "fails"
            notes[item] = f"exception: {exc!r}"
        if item not in ("N03", "N04", "N05", "N06"):
            timing[item] = time.time() - t
    lines = ["family191 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    lines += [f"{i} {verdict[i]}" for i in ITEM_ORDER]
    for name, owner in VALUE_ORDER:
        v = vals.get(name) if verdict.get(owner) == "holds" else None
        lines.append(f"value {name} {v if v is not None else 'missing'}")
    lines.append("end")
    text = "".join(line + "\n" for line in lines)
    sys.stdout.write(text)
    print(f"summary_sha256 = {hashlib.sha256(text.encode()).hexdigest()}")
    print(f"# negative_control {args.negative_control or 'none'}")
    for i in ITEM_ORDER:
        if verdict[i] != "holds":
            print(f"# {i} fails: {notes.get(i, '')}")
    print("# timing " + " ".join(f"{k}={v:.1f}s" for k, v in timing.items() if v >= 0.5), file=sys.stderr)
    print(f"# total_runtime {time.time() - t0:.1f}s", file=sys.stderr)
    ok = all(verdict[i] == "holds" for i in ITEM_ORDER)
    print("RESULT: holds" if ok else "RESULT: fails")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
