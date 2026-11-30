#!/usr/bin/env python3
"""Exact ledger of the symbolic identities of family 072 (strict inverse-first-power bound).

Paper: "A strict inverse-first-power bound for univalent functions"
(openai/math fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb,
preprints/A-strict-inverse-first-power-bound-for-univalent-functions-September-24-2026/
build/sections/*.tex).  Line references are "<section>:<line>", where the
section number names the file (01 = 01-compact-model.tex, and so on).

Every verdict is exact: sympy cancellation to 0 over Q (with real or positive
symbols), polynomial reduction modulo cos^2 + sin^2 - 1, exact Gaussian
rationals (fractions.Fraction pairs), and explicit nonnegativity certificates.
There are no floating-point verdicts and no `assert` statements, so
python -O behaves the same.  --negative-control NAME mutates one hypothesis;
the affected items must fail and the program exits 1.

Holomorphic maps are sympy Functions F0, F1 = F0', F2 = F1', ... whose
derivative is declared by fdiff, so differentiating F0(x + I*y) in y gives
I*F1(x + I*y): the formal complex chain rule.  Real-coordinate statements
(Laplacians, Hessians, gradients of log|F - xi|) use generic cubic jets with
symbolic real and imaginary coefficient parts.
"""

import argparse
import hashlib
import sys
from collections import Counter
from fractions import Fraction as Fr

import sympy as sp
from sympy import I, Rational as R

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "9941cead9e9d022fbac542abbf99a227b29cd160336c85df5d324e609dcbba15")

CONTROLS = ["k-unshifted", "moment-sign", "r-from-zero", "G-plus",
            "cell-shift-one", "barrier-cos-pi"]
CONTROL = None
VALUES = {}


# ---------------------------------------------------------------- hypotheses
def k_of(beta):
    """k as a function of beta (02:102)."""
    if CONTROL == "k-unshifted":
        return (beta + 1) / 3
    return (beta + 2) / 3


def moment_sign():
    """Sign s in d|Q|/dy = s |Q| a / y (02:120)."""
    return -1 if CONTROL == "moment-sign" else 1


def r_min():
    """Lower end of the radius range in prop:disk (01:116)."""
    return R(0) if CONTROL == "r-from-zero" else R(1, 2)


def g_sign():
    """G_F = F + g_sign * i y F'/k (04:12); printed sign is -1."""
    return 1 if CONTROL == "G-plus" else -1


def right_shift():
    """Right translation used in the horizontal average (02:54)."""
    return (Fr(1), Fr(1)) if CONTROL == "cell-shift-one" else (Fr(2), Fr(1))


def barrier_freq():
    """Frequency omega of cos(omega x) in b_eps (06:23)."""
    return sp.pi if CONTROL == "barrier-cos-pi" else sp.pi / 2


# ---------------------------------------------------------------- utilities
def is_zero(expr):
    """Exact zero test for a rational expression (after expanding)."""
    expr = sp.expand(sp.sympify(expr))
    if expr == 0:
        return True
    return sp.cancel(sp.together(expr)) == 0


class F4(sp.Function):
    nargs = 1


class F3(sp.Function):
    nargs = 1

    def fdiff(self, argindex=1):
        return F4(self.args[0])


class F2(sp.Function):
    nargs = 1

    def fdiff(self, argindex=1):
        return F3(self.args[0])


class F1(sp.Function):
    nargs = 1

    def fdiff(self, argindex=1):
        return F2(self.args[0])


class F0(sp.Function):
    nargs = 1

    def fdiff(self, argindex=1):
        return F1(self.args[0])


HOLO = (F0, F1, F2, F3, F4)


def canon(expr):
    """Expand the arguments of F0..F4 so equal points compare equal."""
    return sp.sympify(expr).replace(
        lambda e: isinstance(e, HOLO),
        lambda e: e.func(sp.expand(e.args[0])))


def holo_zero(expr):
    return is_zero(canon(expr))


x, y, s, t = sp.symbols("x y s t", real=True)
X0, Y0 = sp.symbols("X0 Y0", real=True)
beta = sp.symbols("beta", real=True)
Wd = sp.symbols("Wd")  # dummy complex variable for holomorphic derivatives


def hderiv(fn):
    """Derivative of a holomorphic map given as a python callable."""
    return lambda a: sp.diff(fn(Wd), Wd).subs(Wd, a)


def mul(z, w):
    """Affine product on H with points as (re, im) pairs: z.w = x + y w."""
    return (z[0] + z[1] * w[0], z[1] * w[1])


def sharp(z):
    return (-z[0] / z[1], 1 / z[1])


def cplx(p):
    return p[0] + I * p[1]


def T(z):
    """(T_z F)(w) = (F(z.w) - F(z)) / (y F'(z)) for the generic F0."""
    zc = cplx(z)
    return lambda w: (F0(z[0] + z[1] * w) - F0(zc)) / (z[1] * F1(zc))


def ri(expr):
    """Real and imaginary parts of an expression in real symbols."""
    e = sp.expand(sp.expand_complex(expr))
    return sp.re(e), sp.im(e)


def jet(prefix, deg):
    """Generic polynomial sum_j c_j zeta^j with c_j = p_j + i s_j."""
    ps = sp.symbols(f"{prefix}p0:{deg + 1}", real=True)
    qs = sp.symbols(f"{prefix}q0:{deg + 1}", real=True)
    return [ps[j] + I * qs[j] for j in range(deg + 1)], ps, qs


def poly_eval(coeffs, zeta):
    return sum(c * zeta ** j for j, c in enumerate(coeffs))


# ------------------------------------------- nonnegativity certificates
r_, t_ = sp.symbols("r t", real=True)


def certificate_ok(target, terms, boundary):
    """target == sum coef * prod(factors), every coef >= 0 and every factor
    either a polynomial in (r, t) with nonnegative coefficients (nonnegative
    for r, t >= 0) or one of the boundary factors, which are >= 0 on the box."""
    total = 0
    for coef, factors in terms:
        coef = sp.nsimplify(coef)
        if not (coef.is_Rational and coef >= 0):
            return False
        prod = coef
        for f in factors:
            f = sp.expand(f)
            if not any(sp.expand(f - b) == 0 for b in boundary):
                poly = sp.Poly(f, r_, t_)
                if any(c < 0 for c in poly.coeffs()):
                    return False
            prod *= f
        total += prod
    return sp.expand(total - target) == 0


def posy_nonneg(expr, atoms):
    """expr >= 0 when every symbol in `atoms` is >= 0: after combining over a
    common denominator, numerator and denominator are polynomials in the
    atoms whose coefficients are all >= 0 (resp. > 0 for the denominator)
    and contain no other symbols."""
    e = sp.together(sp.expand(expr))
    num, den = sp.fraction(e)
    for part, strict in ((num, False), (den, True)):
        part = sp.expand(part)
        if part.free_symbols - set(atoms):
            return False
        if part == 0:
            if strict:
                return False
            continue
        cs_ = sp.Poly(part, *atoms).coeffs()
        if any(c < 0 for c in cs_) or (strict and not any(c > 0 for c in cs_)):
            return False
    return True


# ===================================================================== items
def m01():
    z = sp.symbols("z")
    m = (z - I) / (z + I)
    return m.subs(z, I) == 0 and is_zero(2 * I * sp.diff(m, z).subs(z, I) - 1)


def m02():
    z = x + I * y
    m = (z - I) / (z + I)
    mr, mi = ri(sp.together(m))
    abs_m2 = sp.cancel(sp.together(mr ** 2 + mi ** 2))
    ok1 = is_zero(1 - abs_m2 - 4 * y / (x ** 2 + (y + 1) ** 2))
    zz = sp.symbols("zz")
    dm = sp.diff((zz - I) / (zz + I), zz).subs(zz, z)
    dr, di = ri(sp.together(2 * I * dm))
    ok2 = is_zero(dr ** 2 + di ** 2 - 16 / (x ** 2 + (y + 1) ** 2) ** 2)
    # |F'| = |2i m'| |f'(m)|, so |Q_F| = |z+i|^2 / (4 |f'(m)|), and
    # |f'|^{-1} = 4 |Q_F| / |x + i(y+1)|^2 (used at 01:143).
    return ok1 and ok2


def m03():
    A, rho, yy = sp.symbols("A rho yy", positive=True)
    one_minus_rho = 4 * yy / (A * (1 + rho))   # from M02: 1 - rho^2 = 4y/A
    bound = A * (1 + rho) ** 3 / (4 * one_minus_rho)
    ok_id = is_zero(bound - A ** 2 * (1 + rho) ** 4 / (16 * yy))
    # 8 - A on |x| <= 2, 0 < y <= 1: (2-|x|)(2+|x|) + (1-y)(3+y) >= 0.
    ax = sp.symbols("ax", real=True)
    A_expr = ax ** 2 + (yy + 1) ** 2
    ok_cert = sp.expand(8 - A_expr - ((2 - ax) * (2 + ax) + (1 - yy) * (3 + yy))) == 0
    A_max = A_expr.subs({ax: 2, yy: 1})
    C = A_max ** 2 * 2 ** 4 / 16                 # rho < 1 gives (1+rho)^4 < 16
    VALUES["strip_C"] = [Fr(int(C))]
    radius = R(1, 2) * 1 / 4                      # s |f'(0)| / 4 with s = 1/2
    c = abs(2 * I) * radius
    VALUES["omitted_radius"] = [Fr(str(c))]
    return ok_id and ok_cert and C == 64 and c == R(1, 4)


def g01():
    z = (x, y)
    w = (s, t)
    u = sp.symbols("u1 u2", real=True)
    e = (sp.Integer(0), sp.Integer(1))
    close = is_zero(mul(z, w)[1] - y * t)
    assoc = all(is_zero(a - b) for a, b in zip(mul(mul(z, w), u), mul(z, mul(w, u))))
    ident = all(is_zero(a - b) for a, b in zip(mul(z, e), z)) and \
        all(is_zero(a - b) for a, b in zip(mul(e, z), z))
    inv = all(is_zero(a - b) for a, b in zip(mul(z, sharp(z)), e)) and \
        all(is_zero(a - b) for a, b in zip(mul(sharp(z), z), e))
    return close and assoc and ident and inv


def g02():
    z = (x, y)
    w = (s, t)
    U = sp.symbols("U")
    TzF = T(z)
    dT = hderiv(TzF)
    in_K = holo_zero(TzF(I)) and holo_zero(dT(I) - 1)
    lhs = (TzF(s + t * U) - TzF(cplx(w))) / (t * dT(cplx(w)))
    zw = mul(z, w)
    rhs = T(zw)(U)
    comp = holo_zero(lhs - rhs)
    Wv = sp.symbols("Wv")
    Q_T = 1 / dT(Wv)
    Q = lambda a: 1 / F1(a)
    ratio = holo_zero(Q_T - Q(x + y * Wv) / Q(cplx(z)))
    return in_K and comp and ratio


def dyadic_products(n):
    a = (Fr(-1, 2), Fr(1, 2))
    b = (Fr(1, 2), Fr(1, 2))
    prods = [(Fr(0), Fr(1))]
    for _ in range(n):
        prods = [mul(p, g) for p in prods for g in (a, b)]
    return prods


def grid(n):
    v = Fr(1, 2 ** n)
    return [(-1 + (2 * j + 1) * v, v) for j in range(2 ** n)]


def d01():
    a = (Fr(-1, 2), Fr(1, 2))
    b = (Fr(1, 2), Fr(1, 2))
    step = {a: Fr(1, 2), b: Fr(1, 2)}          # L = (A_a + A_b)/2
    power = {(Fr(0), Fr(1)): Fr(1)}            # L^0 = A_i
    for n in range(1, 11):
        nxt = Counter()
        for p, wp in power.items():            # A_p A_c = A_{p.c}
            for c, wc in step.items():
                nxt[mul(p, c)] += wp * wc
        power = dict(nxt)
        v = Fr(1, 2 ** n)
        if power != {g: v for g in grid(n)}:   # eq:dyadic: L^n = v sum A_{u_j+iv}
            return False
        sums = Counter()
        for mask in range(2 ** n):
            sums[sum((1 if (mask >> l) & 1 else -1) * Fr(1, 2 ** (l + 1))
                     for l in range(n))] += 1
        if sums != Counter(u for u, _ in grid(n)):
            return False
        # F(z) = z - i has Q_F = 1, so (L^n 1)(F) = sum of the weights.
        if sum(power.values()) != 1:
            return False
    zz = sp.symbols("zz")
    VALUES["dyadic_n3"] = sorted(u for u, _ in grid(3))
    return sp.diff(zz - I, zz) == 1


def d02():
    n = sp.symbols("n", positive=True, integer=True)
    L = sp.symbols("L", positive=True)        # L = log(1/(1-r))
    # v <= 1 - r < 2v with v = 2^-n:  (n-1) log 2 < L <= n log 2.
    lo, hi = (n - 1) * sp.log(2), n * sp.log(2)
    ok = sp.simplify(-sp.log(R(1, 2) ** n * 2) - lo) == 0 and \
        sp.simplify(-sp.log(R(1, 2) ** n) - hi) == 0
    # n/hi <= n/L < n/lo, and both bounds tend to 1/log 2.
    ok = ok and sp.limit(n / hi, n, sp.oo) == 1 / sp.log(2) and \
        sp.limit(n / lo, n, sp.oo) == 1 / sp.log(2)
    return bool(ok)


th = sp.symbols("theta", real=True)
cs, sn = sp.symbols("c s_", real=True)


def reduce_trig(expr):
    """Numerator of expr with cos, sin -> c, s_, reduced mod c^2 + s_^2 - 1."""
    e = sp.together(sp.sympify(expr).subs({sp.cos(th): cs, sp.sin(th): sn}))
    num = sp.expand(sp.numer(e))
    return sp.rem(sp.Poly(num, sn), sp.Poly(sn ** 2 + cs ** 2 - 1, sn)).as_expr()


def disk_xy():
    d = 1 - 2 * r_ * sp.cos(th) + r_ ** 2
    return -2 * r_ * sp.sin(th) / d, (1 - r_ ** 2) / d, d


def p01():
    zeta = r_ * (sp.cos(th) + I * sp.sin(th))
    minv = I * (1 + zeta) / (1 - zeta)
    zz = sp.symbols("zz")
    back = is_zero(((zz - I) / (zz + I)).subs(zz, I * (1 + zz) / (1 - zz)) - zz)
    mr, mi = ri(sp.together(minv))
    xx, yy, _ = disk_xy()
    return back and sp.expand(reduce_trig(mr - xx)) == 0 and \
        sp.expand(reduce_trig(mi - yy)) == 0


def disk_box_boundary():
    return [1 - r_, 1 - t_, r_ - r_min()]


def p02():
    # t = -cos(theta) in [0, 1] contains the arc [3pi/4, 5pi/4] (t >= 1/sqrt2).
    arc = sp.cos(3 * sp.pi / 4) == -sp.sqrt(2) / 2 and sp.cos(5 * sp.pi / 4) == -sp.sqrt(2) / 2
    d = 1 + 2 * r_ * t_ + r_ ** 2
    bnd = disk_box_boundary()
    # |x| <= 1  <=>  d^2 - 4 r^2 sin^2 >= 0, sin^2 = 1 - t^2.
    ok_x = certificate_ok(d ** 2 - 4 * r_ ** 2 * (1 - t_ ** 2),
                          [(1, [1 - r_, 1 - r_, 1 + r_, 1 + r_]),
                           (4, [r_, t_, 1 + r_ ** 2]), (8, [r_, r_, t_, t_])], bnd)
    # y >= v/2: v <= 1 - r, so 2 y >= 1 - r suffices: 2(1-r^2) - (1-r) d >= 0.
    ok_lo = certificate_ok(2 * (1 - r_ ** 2) - (1 - r_) * d,
                           [(1, [1 - r_, 1 - r_, 1 + r_]), (2, [1 - r_, r_, 1 - t_])], bnd)
    # y <= 4v: v > (1-r)/2, so y <= 2(1 - r) suffices: 2(1-r) d - (1-r^2) >= 0.
    ok_hi = certificate_ok(2 * (1 - r_) * d - (1 - r_ ** 2),
                           [(1, [1 - r_, 1 - r_]), (4, [1 - r_, r_, t_]),
                            (2, [1 - r_, r_, r_])], bnd)
    return arc and ok_x and ok_lo and ok_hi


def dxdtheta():
    xx, _, _ = disk_xy()
    return sp.diff(xx, th)


def p03():
    d = 1 - 2 * r_ * sp.cos(th) + r_ ** 2
    printed = (4 * r_ ** 2 - 2 * r_ * (1 + r_ ** 2) * sp.cos(th)) / d ** 2
    return sp.expand(reduce_trig(dxdtheta() - printed)) == 0


def p04():
    d = 1 + 2 * r_ * t_ + r_ ** 2
    num = 4 * r_ ** 2 + 2 * r_ * (1 + r_ ** 2) * t_    # P03 numerator, t = -cos
    rm = r_min()
    four_plus_d = 5 + 2 * r_ * t_ + r_ ** 2
    # 16 num - d^2 = 32 r(1+r^2) t + 64 (r - rm)(r + rm) + (64 rm^2 - 16)
    #              + (4 - d)(4 + d),  4 - d = (1-r)(3+r) + 2 r (1-t).
    ok = certificate_ok(16 * num - d ** 2,
                        [(32, [r_, 1 + r_ ** 2, t_]),
                         (64, [r_ - rm, r_ + rm]),
                         (64 * rm ** 2 - 16, []),
                         (1, [1 - r_, 3 + r_, four_plus_d]),
                         (2, [r_, 1 - t_, four_plus_d])], disk_box_boundary())
    at = sp.nsimplify(dxdtheta().subs({r_: R(1, 2), th: sp.pi}))
    VALUES["dxdtheta_r_half_theta_pi"] = [Fr(str(at))]
    witness = sp.nsimplify(dxdtheta().subs({r_: rm, th: sp.pi}))
    print(f"# P04 dx/dtheta at r = {rm}, theta = pi: {witness}")
    return ok and witness >= R(1, 16)


def p05():
    u, v = sp.symbols("u v", positive=True)
    w = mul(sharp((u, v)), (x, y))
    ok_w = is_zero(w[0] - (x - u) / v) and is_zero(w[1] - y / v)
    # |x - u| <= v gives |Re w| <= 1; 1/2 <= y/v <= 4 is Im w (P02).
    # Q_F(x+iy) = Q_F(u+iv) Q_{T_{u+iv}F}(w) with (u+iv).w = x+iy (eq:action).
    TzF = T((u, v))
    Q_T = 1 / hderiv(TzF)(cplx(w))
    ok_q = holo_zero(1 / F1(x + I * y) - (1 / F1(u + I * v)) * Q_T)
    return ok_w and ok_q


def l01():
    ok = True
    for L in (sp.Matrix([[2, 1], [2, 3]]), sp.Matrix([[1, 1], [4, 1]])):
        rho = max(L.eigenvals())
        if not rho.is_Rational:
            return False
        for tau in (rho + 1, rho + R(1, 2)):
            Rt = (sp.eye(2) - L / tau).inv()
            one = sp.Matrix([1, 1])
            g = Rt * one
            M = max(g)
            Fi = list(g).index(M)
            ok &= all(e == 0 for e in (L * g - tau * (g - one)))
            ok &= all(1 <= gi <= M for gi in g)
            ok &= all(lg <= tau * (1 - 1 / M) * gi for lg, gi in zip(L * g, g))
            ok &= rho <= tau * (1 - 1 / M) and M >= tau / (tau - rho)
            for n in range(1, 9):
                norm = max(sum((L ** n).row(i)) for i in range(2))
                ok &= norm <= M * (tau * (1 - 1 / M)) ** n
            delta = sp.Matrix([[1 if j == Fi else 0 for j in range(2)]])
            mu = delta * Rt / M
            ok &= sum(mu) == 1 and all(e >= 0 for e in mu)
            ok &= all(e == 0 for e in (mu * L - tau * mu + (tau / M) * delta))
    return bool(ok)


def l02():
    sh = right_shift()
    u, v = sp.symbols("u v", positive=True)
    printed = (u + 2 * v, v)
    sym_ok = all(is_zero(a - b) for a, b in
                 zip(mul((u, v), (sp.Integer(sh[0]), sp.Integer(sh[1]))), printed))
    for n in range(1, 11):
        v_ = Fr(1, 2 ** n)
        base = Counter(grid(n))
        shifted = Counter(mul(p, sh) for p in grid(n))
        if shifted - base != Counter([(1 + v_, v_)]) or \
                base - shifted != Counter([(-1 + v_, v_)]):
            return False
    return sym_ok


def l03():
    a, b = (-R(1, 2), R(1, 2)), (R(1, 2), R(1, 2))
    xi1 = (x, sp.Integer(1))
    ok = all(is_zero(p - q) for p, q in zip(mul(a, xi1), (-R(1, 2) + x / 2, R(1, 2))))
    ok &= all(is_zero(p - q) for p, q in zip(mul(b, xi1), (R(1, 2) + x / 2, R(1, 2))))
    ok &= all(is_zero(p - q) for p, q in zip(mul(xi1, (0, R(1, 2))), (x, R(1, 2))))
    cs_ = sp.symbols("g0:5")
    tt = sp.symbols("tt")
    g = lambda arg: sum(cs_[j] * arg ** j for j in range(5))
    lhs = R(1, 2) * sp.integrate(R(1, 2) * (g(-R(1, 2) + x / 2) + g(R(1, 2) + x / 2)), (x, 0, 2))
    rhs = R(1, 2) * sp.integrate(g(tt), (tt, -R(1, 2), R(3, 2)))
    ok &= is_zero(lhs - rhs)
    h, ss = sp.symbols("h ss", positive=True)
    ok &= all(is_zero(p - q) for p, q in zip(mul((0, R(1, 2)), (0, h)), (0, h / 2)))
    rho = 2 ** beta
    # definitional: rho = 2^beta (eq:rho), so (h/2)^beta rho h^-beta... = h^beta;
    # this records the exponent bookkeeping of the 2-periodicity only.
    ok &= sp.simplify(2 ** (-beta) * rho - 1) == 0
    ok &= all(is_zero(p - q) for p, q in zip(mul((0, h), (ss, 1)), mul((h * ss, 1), (0, h))))
    A_, B_, C_, D_ = sp.symbols("A_ B_ C_ D_", real=True)
    lo = sp.symbols("lo", real=True)
    gp = lambda S: A_ + B_ * sp.cos(2 * sp.pi * S) + C_ * sp.sin(2 * sp.pi * S) \
        + D_ * sp.cos(4 * sp.pi * S)
    # u = 2^S, du/u = log 2 dS; int over one period [lo, lo + 1] is A_ log 2.
    per = sp.integrate(gp(ss), (ss, lo, lo + 1)) * sp.log(2)
    ok &= sp.simplify(sp.expand_trig(per) - A_ * sp.log(2)) == 0
    ok &= all(is_zero(p - q) for p, q in zip(mul((0, h), (0, y)), (0, h * y)))
    return bool(ok)


def k01():
    z = x + I * y
    Q = 1 / F1(z)
    Qp = sp.diff(1 / F1(Wd), Wd).subs(Wd, z)
    return holo_zero(I * y * Qp / Q - (-I * y * F2(z) / F1(z)))


def k02():
    k = k_of(beta)
    ok = is_zero(3 * (k - 1) - (beta - 1))
    lo, hi = k.subs(beta, R(1, 4)), k.subs(beta, 1)
    slope = sp.diff(k, beta)
    return ok and slope > 0 and lo == R(3, 4) and hi == 1


def q_of(fn, w):
    """q = i Im(w) Q'/Q for the holomorphic map fn at w = (re, im)."""
    Q = lambda a: 1 / hderiv(fn)(a)
    Qp = hderiv(lambda a: 1 / hderiv(fn)(a))
    return I * w[1] * Qp(cplx(w)) / Q(cplx(w))


def k03():
    z = (x, y)
    w = (s, t)
    zw = mul(z, w)
    lhs = q_of(T(z), w)
    rhs = -I * zw[1] * F2(cplx(zw)) / F1(cplx(zw))
    return holo_zero(lhs - rhs)


def k04():
    c, ps, qs = jet("g", 3)
    X, Y = sp.symbols("X Y", real=True)
    gpoly = poly_eval(c, X + I * Y)
    u = ri(gpoly)[0]                       # log|Q| = Re g, Q = exp(g)
    absQ = sp.exp(u)
    at0 = {X: 0, Y: 0}
    gp0 = c[1]
    a = ri(I * Y0 * gp0)[0]                 # a = Re(i y Q'/Q) at the base point
    ok1 = is_zero(sp.diff(absQ, Y).subs(at0) / absQ.subs(at0) - moment_sign() * a / Y0)
    lap = (sp.diff(absQ, X, 2) + sp.diff(absQ, Y, 2)).subs(at0) / absQ.subs(at0)
    gr, gi = ri(gp0)
    ok2 = is_zero(lap - (gr ** 2 + gi ** 2))
    return ok1 and ok2


def moments():
    yy, xx = sp.symbols("yy xx", positive=True)
    mean = yy ** (-beta)                     # E|Q_F(x+iy)| (02:116-117)
    Ea = sp.diff(mean, yy).subs(yy, 1) / moment_sign()        # |Q(i)| = 1, y = 1
    Eq2 = (sp.diff(mean, yy, 2) + sp.diff(mean, xx, 2)).subs(yy, 1)
    return sp.expand(Ea), sp.expand(Eq2)


def coeffs(expr, n):
    p = sp.Poly(sp.expand(expr), beta)
    out = [Fr(0)] * n
    for (e,), c in p.terms():
        out[e] = Fr(str(c))
    return out


def k05():
    Ea, Eq2 = moments()
    VALUES["Ea_coeffs"] = coeffs(Ea, 2)
    VALUES["Eq2_coeffs"] = coeffs(Eq2, 3)
    return is_zero(Ea + beta) and is_zero(Eq2 - beta * (beta + 1))


def e01():
    z = (x, y)
    val = T(z)(cplx(sharp(z))).subs(F0(I), 0)
    val = canon(val).subs(F0(I), 0)
    return holo_zero(val - (-F0(x + I * y) * (1 / F1(x + I * y)) / y))


def e02():
    A, P, yy, b = sp.symbols("A P yy b", positive=True)
    integrand = (1 / P) * (A / (P * yy)) ** (-3)   # |Q| |T_zF(z#)|^-3, E01
    # eq:law: E[integrand] = y^-b E|F(z#)|^-3, and integrand = y^3 P^2 A^-3.
    return sp.simplify(integrand / (P ** 2 * A ** (-3)) - yy ** 3) == 0 and \
        sp.simplify(yy ** (-b) / yy ** 3 - yy ** (-b - 3)) == 0


def e03():
    z = (x, y)
    yp = sp.symbols("yp", positive=True)
    zp = (x, yp)
    back = all(is_zero(p - q) for p, q in zip(sharp(sharp(zp)), zp))
    absm2 = lambda p: (p[0] ** 2 + (p[1] - 1) ** 2) / (p[0] ** 2 + (p[1] + 1) ** 2)
    keep = is_zero(absm2(sharp(zp)) - absm2(zp))
    height = is_zero(sharp(zp)[1] - 1 / yp)
    Jm = sp.Matrix([[sp.diff(e, v) for v in (x, yp)] for e in sharp(zp)])
    jac = sp.simplify(Jm.det())
    ok_jac = is_zero(jac - yp ** (-3))
    VALUES["involution_jacobian_exponent"] = [Fr(int(sp.degree(sp.denom(jac), yp)) * -1)]
    Yn, b = sp.symbols("Yn b", positive=True)
    w = sp.powsimp((1 / Yn) ** (-b - 3) * Yn ** (-3), force=True)
    return back and keep and height and ok_jac and sp.simplify(w - Yn ** b) == 0


def e04():
    k = k_of(beta)
    yy = sp.symbols("yy", positive=True)
    ok = sp.simplify(sp.powsimp(yy ** (3 * k) / yy ** (beta + 2), force=True)) == 1
    b = sp.symbols("b", positive=True)
    C = sp.powsimp(yy ** (b + 2) / ((yy / 2) ** b * sp.pi * yy ** 2 / 4), force=True)
    return ok and sp.simplify(C - 2 ** (b + 2) / sp.pi) == 0


def e05():
    a0, a1, a2 = sp.symbols("a0 a1 a2", real=True)
    ss = sp.symbols("ss", real=True)
    H = (a0 + a1 * y + a2 * y ** 2) * sp.exp(-y)
    lhs = sp.integrate((y - ss) * sp.diff(H, y, 2), (y, ss, sp.oo))
    ok1 = sp.simplify(lhs - H.subs(y, ss)) == 0
    c, _, _ = jet("f", 2)
    U, V = ri(poly_eval(c, x + I * y))
    uu, vv = sp.symbols("uu vv", real=True)
    pc = sp.symbols("k0:10")
    mons = [uu ** i * vv ** j for i in range(4) for j in range(4 - i)]
    psi = sum(pc[n] * mons[n] for n in range(len(mons)))
    comp = psi.subs({uu: U, vv: V}, simultaneous=True)
    lap = sp.diff(comp, x, 2) + sp.diff(comp, y, 2)
    lap_psi = (sp.diff(psi, uu, 2) + sp.diff(psi, vv, 2)).subs({uu: U, vv: V}, simultaneous=True)
    dr, di = ri(sp.diff(poly_eval(c, sp.symbols("zz")), sp.symbols("zz")).subs(
        sp.symbols("zz"), x + I * y))
    ok2 = sp.expand(lap - (dr ** 2 + di ** 2) * lap_psi) == 0
    return ok1 and ok2


def e06():
    h, yy, Fp, D = sp.symbols("h yy Fp D", positive=True)
    # Witness: |w - z| < y implies Im w > y - y = 0, so B(z, y) lies in H and
    # the local quarter theorem (s = y) puts B(F(z), y|F'(z)|/4) inside F(H).
    # An omitted xi therefore has |F(z) - xi| >= y|F'(z)|/4, i.e. y|F'| <= 4|F - xi|.
    # (definitional: the quarter-theorem radius s|F'(z)|/4 at s = y.)
    radius = yy * Fp / 4
    ok_w = is_zero(4 * radius - yy * Fp)
    # x, x' in [jh, (j+1)h) give |x' - x| < h; with h <= y <= 2h:
    # 1 - h/y = (y - h)/y >= 0 bounds |x'-x|/y < h/y <= 1;
    # h/y - 1/2 = (2h - y)/(2y) >= 0 and 1 - h/y = (y - h)/y >= 0.
    # Ordered hypotheses as nonnegative parameters: h = e + g, y = h + e
    # (so h <= y <= 2h), and |x' - x| = h - f < h.
    e, g, f = sp.symbols("e g f", nonnegative=True)
    hh, yv = e + g, (e + g) + e
    ok_rect = posy_nonneg(1 - (hh - f) / yv, [e, g, f]) and \
        posy_nonneg(1 - hh / yv, [e, g]) and posy_nonneg(hh / yv - R(1, 2), [e, g])
    k = k_of(beta)
    Cc = sp.symbols("Cc", positive=True)
    area = sp.powsimp((Cc / h) * (Cc * h ** k) ** 2, force=True)
    ok_area = sp.simplify(area / (Cc ** 3 * h ** (2 * k - 1))) == 1
    # sum_l 2^(-l(2k-1)) is geometric with ratio 2^-(2k-1) < 1 iff 2k - 1 > 0.
    kmin = k.subs(beta, R(1, 4))                  # k increasing on [1/4, 1]
    ok_sum = 2 * kmin - 1 > 0 and sp.diff(k, beta) > 0 and kmin >= R(3, 4)
    return ok_w and ok_rect and ok_area and bool(ok_sum)


def e07():
    rr, ph, c = sp.symbols("rr ph c", positive=True)
    val = sp.integrate(sp.integrate(rr ** (-3) * rr, (rr, c, sp.oo)), (ph, 0, 2 * sp.pi))
    return sp.simplify(val - 2 * sp.pi / c) == 0


# ---- the critical map
kk = sp.symbols("k", positive=True)
a_, b_ = sp.symbols("a b", real=True)
p1, p2 = sp.symbols("p1 p2", real=True)


def G_expr(z):
    return F0(z) + g_sign() * I * sp.im(z) * F1(z) / kk


def columns():
    z = x + I * y
    G = F0(z) + g_sign() * I * y * F1(z) / kk
    return sp.diff(G, x), sp.diff(G, y)


def j01():
    z = x + I * y
    q = -I * y * F2(z) / F1(z)
    c1, c2 = columns()
    return holo_zero(c1 - (F1(z) / kk) * (kk + q)) and \
        holo_zero(c2 - (I * F1(z) / kk) * (kk - 1 + q))


def J_formula():
    """k^2 J_F as a polynomial in (a, b, k), from the columns of G_F."""
    z = x + I * y
    P = p1 + I * p2
    q = a_ + I * b_
    sub = {F2(z): I * q * P / y, F1(z): P}
    c1, c2 = [sp.expand(c.subs(sub)) for c in columns()]
    r1, i1 = ri(c1)
    r2, i2 = ri(c2)
    det = sp.expand(r1 * i2 - i1 * r2)
    return sp.factor(sp.cancel(kk ** 2 * det / (p1 ** 2 + p2 ** 2)))


def j02():
    return is_zero(J_formula() - (kk * (kk - 1) + (2 * kk - 1) * a_ + a_ ** 2 + b_ ** 2))


def kkEJ():
    """k^2 E J_F(i): replace a by E a(i) and a^2 + b^2 by E|q(i)|^2."""
    Jf = sp.expand(J_formula())
    poly = sp.Poly(Jf, a_, b_)
    c00 = poly.coeff_monomial(1)
    c10 = poly.coeff_monomial(a_)
    c20 = poly.coeff_monomial(a_ ** 2)
    if poly.coeff_monomial(b_ ** 2) != c20 or poly.coeff_monomial(b_) != 0 or \
            poly.coeff_monomial(a_ * b_) != 0 or poly.total_degree() > 2:
        return None
    Ea, Eq2 = moments()
    k = k_of(beta)
    return sp.expand((c00 + c10 * Ea + c20 * Eq2).subs(kk, k))


def j03():
    val = kkEJ()
    if val is None:
        return False
    VALUES["kkEJ"] = coeffs(val, 3)
    return is_zero(val - (4 * beta - 1) * (beta + 2) / 9)


def j04():
    val = kkEJ()
    if val is None:
        return False
    p = sp.Poly(val, beta)
    zero_at = p.eval(R(1, 4)) == 0
    roots_in = p.count_roots(R(1, 4), 1)
    return zero_at and roots_in == 1 and p.eval(1) > 0


def crit_jet():
    """Generic cubic jet at z0 = X0 + i Y0 and the target xi = G_F(z0)."""
    c, _, _ = jet("h", 3)
    X, Y = sp.symbols("X Y", real=True)
    zeta = X + I * Y
    Fz = poly_eval(c, zeta)
    xi = c[0] + g_sign() * I * Y0 * c[1] / kk
    return c, X, Y, Fz, xi


def ell_derivs(Fz, xi, X, Y, yv):
    U, V = ri(Fz - xi)
    N = sp.expand(U ** 2 + V ** 2)
    ell = kk * sp.log(yv + Y) - sp.log(N) / 2
    at0 = {X: 0, Y: 0}
    d = lambda *v: sp.cancel(sp.together(sp.diff(ell, *v).subs(at0)))
    return d, N


def c01():
    c, _, _ = jet("h", 3)
    X, Y = sp.symbols("X Y", real=True)
    x1, x2 = sp.symbols("xi1 xi2", real=True)
    Fz = poly_eval(c, X + I * Y)
    d, _ = ell_derivs(Fz, x1 + I * x2, X, Y, Y0)
    r0 = c[1] / (c[0] - x1 - I * x2)
    rr, rim = ri(sp.together(r0))
    lap = is_zero(d(X, X) + d(Y, Y) + kk / Y0 ** 2)
    grad = is_zero(d(X) + rr) and is_zero(d(Y) - (kk / Y0 + rim))
    return lap and grad


def c02():
    Fv, Fp, xi = sp.symbols("Fv Fp xi")
    yy = sp.symbols("yy", positive=True)
    # grad l = 0 <=> Re r0 = 0 and Im r0 = -k/y <=> r0 = -i k/y.
    sol = sp.solve(sp.Eq(Fp / (Fv - xi), -I * kk / yy), xi)
    G = Fv + g_sign() * I * yy * Fp / kk
    ok = len(sol) == 1 and is_zero(sol[0] - G)
    # A pole is not a preimage: there F - xi = i y F'/k != 0 when F' != 0.
    return ok


def c03():
    z = x + I * y
    xi = F0(z) + g_sign() * I * y * F1(z) / kk          # G_F(z) = xi
    r0 = lambda a: F1(a) / (F0(a) - xi)
    r0p = sp.diff(F1(Wd) / (F0(Wd) - xi), Wd).subs(Wd, z)
    q = -I * y * F2(z) / F1(z)
    ok_rp = holo_zero(r0p - kk * (kk + q) / y ** 2)
    Pm, yy = sp.symbols("Pm yy", positive=True)       # Pm = |F'(z)|
    absdiff = yy * Pm / kk                             # |F - xi| = y|F'|/k
    k = k_of(beta)
    V = (yy ** kk / absdiff)
    ok_v = sp.simplify(V - kk * yy ** (kk - 1) / Pm) == 0
    cube = sp.powsimp((V ** 3).subs(kk, k), force=True)
    ok_c = sp.simplify(cube / (k ** 3 * yy ** (beta - 1) * Pm ** (-3))) == 1
    ok_tw = sp.simplify(yy ** (beta - 1) * Pm ** (-3) - (V.subs(kk, k) / k) ** 3) == 0
    return ok_rp and ok_v and ok_c and ok_tw


def c04():
    # Generic smooth X = (X1, X2): undefined functions of (x, y).
    X1 = sp.Function("X1")(x, y)
    X2 = sp.Function("X2")(x, y)
    nrm = X1 ** 2 + X2 ** 2
    Px = (X1 * sp.diff(X2, x) - X2 * sp.diff(X1, x)) / nrm   # form = Px dx + Py dy
    Py = (X1 * sp.diff(X2, y) - X2 * sp.diff(X1, y)) / nrm
    curl = sp.together(sp.diff(Py, x) - sp.diff(Px, y))
    return sp.expand(sp.numer(curl)) == 0


def hessian():
    c, X, Y, Fz, xi = crit_jet()
    d, _ = ell_derivs(Fz, xi, X, Y, Y0)
    Hm = sp.Matrix([[d(X, X), d(X, Y)], [d(Y, X), d(Y, Y)]])
    q = -I * Y0 * 2 * c[2] / c[1]
    a, b = ri(sp.together(q))
    return Hm, sp.cancel(a), sp.cancel(b), (d(X), d(Y))


def h01():
    Hm, a, b, grad = hessian()
    printed = (kk / Y0 ** 2) * sp.Matrix([[-(kk + a), b], [b, kk - 1 + a]])
    crit = all(is_zero(g) for g in grad)
    return crit and all(is_zero(e) for e in (Hm - printed))


def h02():
    Hm, a, b, _ = hessian()
    J = J_formula().subs({a_: a, b_: b}) / kk ** 2
    det_ok = is_zero(Hm.det() + kk ** 4 / Y0 ** 4 * J)
    ratio = sp.cancel(Hm.det() / (kk ** 4 / Y0 ** 4 * J)) if not is_zero(J) else None
    VALUES["hess_det_factor"] = [Fr(str(ratio))] if ratio is not None and ratio.is_Rational else [Fr(0)]
    tr_ok = is_zero(Hm.trace() + kk / Y0 ** 2)
    return det_ok and tr_ok


def a01():
    tpt = (x, y)
    w = (s, t)
    xi = sp.symbols("xi")
    TF = T(tpt)
    dTF = hderiv(TF)
    tw = mul(tpt, w)
    G_T = TF(cplx(w)) + g_sign() * I * t * dTF(cplx(w)) / kk
    G_F_tw = F0(cplx(tw)) + g_sign() * I * tw[1] * F1(cplx(tw)) / kk
    ok_g = holo_zero(G_T - (G_F_tw - F0(cplx(tpt))) / (y * F1(cplx(tpt))))
    # J depends on q alone (J02), and q_{T_tF}(w) = q_F(t.w) (K03).
    ok_j = k03() and J_formula().free_symbols <= {a_, b_, kk}
    eta = (xi - F0(cplx(tpt))) / (y * F1(cplx(tpt)))
    ok_v1 = holo_zero(TF(cplx(w)) - eta - (F0(cplx(tw)) - xi) / (y * F1(cplx(tpt))))
    Yp, tp, Pm, Dm = sp.symbols("Yp tp Pm Dm", positive=True)   # Y, Im w, |F'(t)|, |F(tw)-xi|
    lhs = tp ** kk / (Dm / (Yp * Pm))
    rhs = Yp ** (1 - kk) * Pm * (Yp * tp) ** kk / Dm
    ok_v2 = sp.simplify(sp.powsimp(lhs / rhs, force=True)) == 1
    return ok_g and ok_j and ok_v1 and ok_v2


def a02():
    U, V, x1, x2, v1, v2, eps = sp.symbols("U V xi1 xi2 v1 v2 eps", real=True)
    logV = -sp.log((U - x1 - eps * v1) ** 2 + (V - x2 - eps * v2) ** 2) / 2
    dd = sp.diff(logV, eps).subs(eps, 0)
    target = ri(sp.together((v1 + I * v2) / ((U - x1) + I * (V - x2))))[0]
    return is_zero(dd - target)


def t01():
    yy, Qm, Jm, b = sp.symbols("yy Qm Jm b", positive=True)
    omega = yy ** (b - 1) * Qm
    return sp.simplify(omega * Jm / (Jm * Qm ** (-2)) - yy ** (b - 1) * Qm ** 3) == 0


def t02():
    yy, b, Qm, EPhi = sp.symbols("yy b Qm EPhi", positive=True)
    # E[|Q| Phi(T_z F)] = y^-b E Phi, omega = y^(b-1)|Q|.
    dens = sp.powsimp(yy ** (b - 1) * yy ** (-b), force=True)
    ok = sp.simplify(dens - 1 / yy) == 0
    area = sp.integrate(1 / y, (x, -1, 1), (y, 1, 2))
    c = sp.simplify(area / sp.log(2))
    VALUES["base_box_log2_coeff"] = [Fr(str(c))] if c.is_Rational else [Fr(0)]
    return ok and c == 2


def t03():
    val = (F0(I) + g_sign() * I * 1 * F1(I) / kk).subs({F0(I): 0, F1(I): 1})
    kg = sp.expand(kk * val)
    VALUES["kG_i"] = [Fr(str(sp.re(kg))), Fr(str(sp.im(kg)))]
    return is_zero(val - (-I / kk))


def t04():
    S, Y, N = sp.symbols("S Y N", positive=True)
    # z in B: |x| <= S, 1 <= y <= Y; partner: y/N <= y' <= N y, |x'-x| <= N y.
    e1, e2, e3, e4, e5, e6 = sp.symbols("e1:7", nonnegative=True)
    # y = 1 + e1, Y = y + e2, y' = y/N + e3 = N y - e4, |x| = S - e5,
    # |x'| = |x| + N y - e6 (from |x' - x| <= N y).
    yv = 1 + e1
    Yv = yv + e2
    yp_lo, yp_hi = yv / N + e3, N * yv - e4
    ax = S - e5
    axp = ax + N * yv - e6
    ok_c = posy_nonneg(yp_lo - 1 / N, [e1, e3, N]) and \
        posy_nonneg(N * Yv - yp_hi, [e2, e4, N]) and \
        posy_nonneg((S + N * Yv) - axp, [e2, e5, e6, N])
    IB = sp.integrate(1 / y, (x, -S, S), (y, 1, Y))
    IBp = sp.integrate(1 / y, (x, -(S + N * Y), S + N * Y), (y, 1 / N, N * Y))
    ok_b = sp.simplify(sp.expand_log(IB - 2 * S * sp.log(Y), force=True)) == 0
    ok_bp = sp.simplify(sp.expand_log(IBp - 2 * (S + N * Y) * (sp.log(Y) + 2 * sp.log(N)),
                                      force=True)) == 0
    ratio = IBp / IB
    l1 = sp.limit(ratio, S, sp.oo)
    l2 = sp.limit(l1, Y, sp.oo)
    return ok_c and ok_b and ok_bp and l2 == 1


def b01():
    kc = k_of(R(1, 4))
    Jf = sp.expand(J_formula().subs(kk, kc))
    poly = sp.Poly(Jf, a_, b_)
    lead = poly.coeff_monomial(a_ ** 2)
    if lead != poly.coeff_monomial(b_ ** 2) or lead == 0:
        return False
    center = -poly.coeff_monomial(a_) / (2 * lead)       # |q - center|^2 = R2
    R2 = center ** 2 - poly.coeff_monomial(1) / lead
    VALUES["barrier_center_radius2"] = [Fr(str(center)), Fr(str(R2))]
    whole = is_zero(Jf - lead * ((a_ - center) ** 2 + b_ ** 2 - R2))
    ok = whole and center == -R(1, 4) and R2 == R(1, 4)
    # |q| >= sqrt(R2) - |center| = 1/4; |F''/F'| = |q|/y >= 1/(4y).
    lower = sp.sqrt(R2) - abs(center)
    return ok and lower == R(1, 4)


def bfun():
    eps = sp.symbols("eps", positive=True)
    om = barrier_freq()
    f = sp.cos(om * x) * sp.sinh(sp.pi * (1 - y) / 2) / sp.sinh(sp.pi / 2)
    return -sp.log(4) + sp.log(1 / eps) * f, f, eps, om


def b02():
    b, _, _, _ = bfun()
    return sp.simplify(sp.diff(b, x, 2) + sp.diff(b, y, 2)) == 0


def b03():
    b, _, eps, om = bfun()
    base = -sp.log(4)
    sides = sp.simplify(b.subs(x, 1) - base) == 0 and sp.simplify(b.subs(x, -1) - base) == 0
    top = sp.simplify(b.subs(y, 1) - base) == 0
    # On these pieces u >= -log 4 - log y >= -log 4 = b (y <= 1).
    # Bottom y = eps: b = -log 4 + log(1/eps) * phi(x) with phi derived from b.
    phi = sp.simplify((b.subs(y, eps) - base) / sp.log(1 / eps))
    cos_part = sp.simplify(phi * sp.sinh(sp.pi / 2) / sp.sinh(sp.pi * (1 - eps) / 2))
    # cos(om x) in [0, 1] on |x| <= 1 needs |om| <= pi/2 (then |om x| <= pi/2).
    cos_ok = sp.simplify(cos_part - sp.cos(om * x)) == 0 and \
        bool(sp.simplify(sp.Abs(om) - sp.pi / 2) <= 0)
    uu = sp.symbols("uu", real=True)
    # sinh' = cosh = 1 + 2 sinh(u/2)^2 > 0, so sinh(pi(1-eps)/2)/sinh(pi/2) is
    # in (0, 1) for 0 < eps < 1/2; then phi in [0, 1] and
    # b <= -log 4 + log(1/eps) = -log 4 - log eps <= u on the bottom.
    sinh_ok = sp.diff(sp.sinh(uu), uu) == sp.cosh(uu) and \
        sp.simplify((sp.cosh(uu) - 1 - 2 * sp.sinh(uu / 2) ** 2).rewrite(sp.exp)) == 0
    coef = sp.simplify(((b.subs({x: 0, y: R(1, 2)}) - base) / sp.log(1 / eps)).rewrite(sp.exp))
    ok_coef = sp.simplify(coef - (1 / (2 * sp.cosh(sp.pi / 4))).rewrite(sp.exp)) == 0
    return bool(sides and top and cos_ok and sinh_ok and ok_coef)


def f01():
    b, n = sp.symbols("b n", positive=True)
    ok = sp.simplify(sp.powsimp(2 ** b * (2 ** (1 - n)) ** (-b), force=True) - 2 ** (b * n)) == 0
    # (1-r)^-b is decreasing in 1-r for b > 0, and 1 - r < 2^(1-n).
    # beta >= 0 (01:109) and beta < b < 1/4 give b in (0, 1/4), so
    # epsilon = 1/4 - b is strictly between 1/4 - 1/4 = 0 and 1/4 - 0 = 1/4,
    # and (2^(1-n))^-b < (1-r)^-b uses t -> t^-b decreasing (derivative < 0).
    tt = sp.symbols("tt", positive=True)
    ok = ok and sp.simplify(sp.diff(tt ** (-b), tt) + b * tt ** (-b - 1)) == 0
    bb = sp.symbols("bb", real=True)
    b_range = sp.Interval.open(0, R(1, 4))     # 0 <= beta < b < 1/4
    eps_range = sp.imageset(sp.Lambda(bb, R(1, 4) - bb), b_range)
    ok = ok and eps_range == sp.Interval.open(0, R(1, 4))
    p = -1
    pred = R(p * p, 4) if abs(p) <= 2 else abs(p) - 1
    VALUES["kraetzer_m1"] = [Fr(str(pred))]
    cont = R(2 ** 2, 4) == 2 - 1
    return ok and pred == R(1, 4) and cont


ITEMS = [
    ("M01", m01), ("M02", m02), ("M03", m03), ("G01", g01), ("G02", g02),
    ("D01", d01), ("D02", d02), ("P01", p01), ("P02", p02), ("P03", p03), ("P04", p04),
    ("P05", p05), ("L01", l01), ("L02", l02), ("L03", l03), ("K01", k01),
    ("K02", k02), ("K03", k03), ("K04", k04), ("K05", k05), ("E01", e01),
    ("E02", e02), ("E03", e03), ("E04", e04), ("E05", e05), ("E06", e06), ("E07", e07),
    ("J01", j01), ("J02", j02), ("J03", j03), ("J04", j04), ("C01", c01),
    ("C02", c02), ("C03", c03), ("C04", c04), ("H01", h01), ("H02", h02), ("A01", a01),
    ("A02", a02), ("T01", t01), ("T02", t02), ("T03", t03), ("T04", t04),
    ("B01", b01), ("B02", b02), ("B03", b03), ("F01", f01),
]

VALUE_ORDER = ["strip_C", "omitted_radius", "dyadic_n3", "dxdtheta_r_half_theta_pi",
               "Ea_coeffs", "Eq2_coeffs", "kkEJ", "involution_jacobian_exponent",
               "hess_det_factor", "base_box_log2_coeff", "kG_i",
               "barrier_center_radius2", "kraetzer_m1"]


def run_items():
    verdicts = []
    for ident, fn in ITEMS:
        try:
            res = fn()
        except Exception as exc:  # a crash is a failed verification, not a pass
            print(f"# {ident} raised {type(exc).__name__}: {exc}")
            res = False
        if res is True or res is sp.true:
            ok = True
        elif res is False or res is sp.false:
            ok = False
        else:
            print(f"# {ident} returned a non-boolean verdict {res!r}")
            ok = False
        verdicts.append((ident, "holds" if ok else "fails"))
    return verdicts


def canonical_lines(verdicts):
    lines = ["family072 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    lines += [f"{i} {v}" for i, v in verdicts]
    for name in VALUE_ORDER:
        vals = VALUES.get(name)
        rendered = " ".join(str(Fr(v)) for v in vals) if vals else "missing"
        lines.append(f"value {name} {rendered}")
    lines.append("end")
    return lines


def main(argv=None):
    global CONTROL
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    VALUES.clear()
    verdicts = run_items()
    lines = canonical_lines(verdicts)
    text = "".join(line + "\n" for line in lines)
    sys.stdout.write(text)
    digest = hashlib.sha256(text.encode()).hexdigest()
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    failed = [i for i, v in verdicts if v != "holds"]
    if failed or any(name not in VALUES for name in VALUE_ORDER):
        print("# failing items: " + " ".join(failed))
        print("RESULT: fails")
        return 1
    if CONTROL is None and digest != PINNED_SUMMARY_SHA256:
        print("# summary hash differs from the pinned hash")
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
