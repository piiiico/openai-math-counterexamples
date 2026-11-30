#!/usr/bin/env python3
"""Exact checks of the metric, curvature and pinching algebra of "A negatively
pinched Kahler threefold without bounded holomorphic coordinates" (openai/math
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, build/sections/07-09), family 359.

Implementation 1.  The derivatives of the Kahler potential at the gauged point
come from an exact truncated Taylor model: Wirtinger symbols (z, zbar, V, Vbar
independent), psi replaced by its degree-4 Taylor polynomial, and
F(s0 + delta) = sum_k F_k delta^k / k! with the printed table F_k
(08:111).  Truncation at total degree four is exact for every derivative of
order <= 4 at the origin.  Gram, Xi and S-contraction identities use complex
sympy expressions in real symbols.  Inequalities are exact identities whose
right side has an evident sign, certified by polynomials with nonnegative
coefficients after an explicit substitution.

Run:  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
No floating point is used for any verdict and no assert is used, so python -O
behaves the same.  --negative-control NAME mutates one hypothesis; the
affected items must then fail and the program exits 1.
"""

import argparse
import hashlib
import itertools
import sys

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = ("fourth-derivative-5x", "gauge-pure-second", "D-coefficient-x",
            "E-equals-3h", "vertical-same-orientation", "S-contraction-2b")
ORDER = ("M01 M02 M03 M04 M05 M06 "
         "C01 C02 C03 C04 C05 C06 C07 C08 C09 C10 C11 C12 C13 C14 C15 C16 "
         "C17 C18 C19 C20 "
         "P01 P02 P03 P04 P05 P06 P07 P08 P09 P10 P11 P12 P13 P14 P15 P16 "
         "P17 P18").split()
VALUE_ORDER = ("F3_over_q", "F4_over_q", "R0000", "zero_section_R0000",
               "disk_curvature", "model_terms", "tensor_components", "C1",
               "limit_K_range", "pinch_margins")
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "1d1f07cd1ad0b218b58e338254ecb324aa0060243437f3be1df5ce0fe92e3061")

Q = sp.Rational
I = sp.I
CONTROL = None
VERDICT = {}
VALUES = {}
NOTES = []


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def is_zero(expr):
    expr = sp.together(sp.expand(expr))
    return sp.expand(sp.numer(expr)) == 0


def need_zero(expr, msg):
    need(is_zero(expr), msg)


def fmt(x):
    x = sp.cancel(sp.sympify(x))
    need(x.is_Rational, f"value {x} is not rational")
    x = sp.Rational(x)
    return str(x.p) if x.q == 1 else f"{x.p}/{x.q}"


def nonneg_coeffs(expr, gens, strict=False):
    """Certificate: expr = num/den with num, den polynomials in gens whose
    rational coefficients are all >= 0 (after one common sign flip), den != 0,
    and num != 0 if strict.  Then expr >= 0 (> 0 if strict) wherever every
    gen is > 0."""
    num, den = sp.fraction(sp.together(sp.expand(expr)))
    num, den = sp.expand(num), sp.expand(den)
    if den == 0:
        return False
    dc = sp.Poly(den, *gens).coeffs()
    if not all(c.is_Rational for c in dc):
        return False
    if all(c <= 0 for c in dc):
        num, den, dc = -num, -den, [-c for c in dc]
    if not all(c >= 0 for c in dc):
        return False
    if num == 0:
        return not strict
    nc = sp.Poly(num, *gens).coeffs()
    return all(c.is_Rational and c >= 0 for c in nc)


# ------------------------------------------------------------ parameters

lam, x = sp.symbols("lambda x", positive=True)
sq = sp.Symbol("sqrt_q", positive=True)  # sqrt(q); sq**2 is reduced to q
qx = x * (1 + x)


def F_table():
    """The printed table 08:111, F_k for k = 1..4, as functions of x."""
    f4 = qx * (1 + 6 * x + 6 * x ** 2)
    if CONTROL == "fourth-derivative-5x":
        f4 = qx * (1 + 5 * x + 6 * x ** 2)
    return {1: x, 2: qx, 3: qx * (1 + 2 * x), 4: f4}


def S3():
    """The coefficient 3 in H_{S_P} = a_P + 3 b_P^2 (08:275)."""
    return 2 if CONTROL == "S-contraction-2b" else 3


def D_coeff():
    return x if CONTROL == "D-coefficient-x" else qx


def _rem_sq(poly_expr):
    r = sp.rem(sp.Poly(sp.expand(poly_expr), sq), sp.Poly(sq ** 2 - qx, sq))
    return sp.expand(r.as_expr())


def reduce_sq(expr):
    """Exact normal form of a rational function of sq in Q(x, ...)[sq]/(sq^2 - q).

    Numerator and denominator are both reduced to the form a + b sq; a
    denominator a + b sq is then rationalized by its conjugate a - b sq, so
    the result has a denominator a^2 - b^2 q free of sq.  A denominator that
    vanishes on the relation raises CheckFailure instead of being ignored."""
    expr = sp.cancel(sp.together(sp.expand(expr)))
    if not expr.has(sq):
        return expr
    num, den = sp.fraction(expr)
    num, den = _rem_sq(num), _rem_sq(den)
    if den.has(sq):
        pd = sp.Poly(den, sq)
        a, b = pd.coeff_monomial(1), pd.coeff_monomial(sq)
        conj = a - b * sq
        num, den = _rem_sq(num * conj), _rem_sq(den * conj)
    need(not is_zero(den), "denominator vanishes modulo sq^2 = q")
    return sp.expand(num) / den


# ---------------------------------------------- Taylor model at the point

z1, z2, zb1, zb2, Vh, Vb = sp.symbols("z1 z2 zb1 zb2 V Vb")
HOL = (z1, z2, Vh)
ANTI = (zb1, zb2, Vb)
GENS = (z1, z2, zb1, zb2, Vh, Vb)
HOLPOS = (0, 1, 4)    # z1, z2, V in GENS
ANTIPOS = (2, 3, 5)   # zb1, zb2, Vb in GENS

hs = [[sp.Symbol(f"h{i}{j}") for j in range(2)] for i in range(2)]


def sym2(name, i, k):
    a, b = min(i, k), max(i, k)
    return f"{name}{a}{b}"


A = [[[sp.Symbol(f"A{sym2('', i, k)}_{j}") for j in range(2)]
      for k in range(2)] for i in range(2)]          # A[i][k][j] = h_{i jbar,k}
Ab = [[[sp.Symbol(f"Ab{i}_{sym2('', j, l)}") for l in range(2)]
       for j in range(2)] for i in range(2)]         # Ab[i][j][l] = h_{i jbar,lbar}
B = [[[[sp.Symbol(f"B{sym2('', i, k)}_{sym2('', j, l)}") for l in range(2)]
       for j in range(2)] for k in range(2)] for i in range(2)]
cub = [sp.Symbol(f"c{n}") for n in range(4)]
cubb = [sp.Symbol(f"cb{n}") for n in range(4)]
pp = [[sp.Symbol(sym2("p", i, k)) for k in range(2)] for i in range(2)]
ppb = [[sp.Symbol(sym2("pb", i, k)) for k in range(2)] for i in range(2)]

ZH = (z1, z2)
ZA = (zb1, zb2)


def phit_poly():
    """Gauged weight phit at the point, through order four (08:31-37)."""
    e = 0
    for i in range(2):
        for j in range(2):
            e += hs[i][j] * ZH[i] * ZA[j]
    for i, k, j in itertools.product(range(2), repeat=3):
        e += Q(1, 2) * A[i][k][j] * ZH[i] * ZH[k] * ZA[j]
        e += Q(1, 2) * Ab[i][j][k] * ZH[i] * ZA[j] * ZA[k]
    for i, k, j, l in itertools.product(range(2), repeat=4):
        e += Q(1, 4) * B[i][k][j][l] * ZH[i] * ZH[k] * ZA[j] * ZA[l]
    mons = (z1 ** 3, z1 ** 2 * z2, z1 * z2 ** 2, z2 ** 3)
    monsb = (zb1 ** 3, zb1 ** 2 * zb2, zb1 * zb2 ** 2, zb2 ** 3)
    e += sum(c * m for c, m in zip(cub, mons)) + sum(c * m for c, m in zip(cubb, monsb))
    if CONTROL == "gauge-pure-second":
        for i, k in itertools.product(range(2), repeat=2):
            e += Q(1, 2) * pp[i][k] * ZH[i] * ZH[k] + Q(1, 2) * ppb[i][k] * ZA[i] * ZA[k]
    return sp.expand(e)


def truncate(expr, deg=4):
    poly = sp.Poly(sp.expand(expr), *GENS)
    out = 0
    for mon, c in poly.terms():
        if sum(mon) <= deg:
            out += c * sp.prod(g ** e for g, e in zip(GENS, mon))
    return sp.expand(out)


def psi_taylor():
    r = z1 * zb1 + z2 * zb2
    return r + r ** 2 / 2


class Model:
    """Derivatives at 0 of a degree-4 truncated polynomial potential."""

    def __init__(self, poly):
        self.poly = sp.Poly(poly, *GENS)
        self.cache = {}

    def d(self, hol, anti):
        key = (tuple(sorted(hol)), tuple(sorted(anti)))
        if key not in self.cache:
            exps = [0] * 6
            for a in hol:
                exps[HOLPOS[a]] += 1
            for b in anti:
                exps[ANTIPOS[b]] += 1
            c = self.poly.coeff_monomial(tuple(exps))
            self.cache[key] = sp.expand(c * sp.prod(sp.factorial(e) for e in exps))
        return self.cache[key]

    def metric(self):
        return sp.Matrix(3, 3, lambda a, b: self.d([a], [b]))

    def curvature(self):
        g = self.metric()
        ginv_std = g.inv()
        R = {}
        for a, b, c, d in itertools.product(range(3), repeat=4):
            val = -self.d([a, c], [b, d])
            for p, e in itertools.product(range(3), repeat=2):
                ge = ginv_std[e, p]   # g^{p ebar}: sum_p g^{p ebar} g_{p jbar} = delta
                if ge != 0:
                    val += ge * self.d([a, c], [e]) * self.d([p], [b, d])
            R[(a, b, c, d)] = val
        return R


_MODEL = {}


def gauged_model():
    if "point" not in _MODEL:
        F = F_table()
        delta = Vh + Vb + phit_poly()
        pot = lam * psi_taylor()
        power = sp.Integer(1)
        for k in range(1, 5):
            power = truncate(power * delta)
            pot += F[k] * power / sp.factorial(k)
        _MODEL["point"] = Model(truncate(pot))
    return _MODEL["point"]


def zero_section_model():
    if "zero" not in _MODEL:
        W, Wb = Vh, Vb   # reuse the fiber slots for W, Wbar
        ph = phit_poly()
        ephi = truncate(1 + ph + ph ** 2 / 2, 2)
        t = truncate(ephi * W * Wb)
        pot = lam * psi_taylor() + t + truncate(t ** 2) / 2
        _MODEL["zero"] = Model(truncate(pot))
    return _MODEL["zero"]


def hmat2():
    return sp.Matrix(2, 2, lambda i, j: hs[i][j])


def Gmat():
    return lam * sp.eye(2) + x * hmat2()


def Dmat():
    h = hmat2()
    return (1 + 2 * x) * h - D_coeff() * h * Gmat().inv() * h


def pad(M2):
    M = sp.zeros(3, 3)
    for i in range(2):
        for j in range(2):
            M[i, j] = M2[i, j]
    return M


VM = sp.diag(0, 0, 1)


def S_of(P):
    return lambda a, b, c, d: P[a, b] * P[c, d] + P[a, d] * P[c, b]


def Ginv_up():
    """G^{p ebar} = (G^{-1})[e, p]."""
    Gi = Gmat().inv()
    return lambda p, e: Gi[e, p]


def T4(i, j, k, l):
    gu = Ginv_up()
    val = -x * B[i][k][j][l]
    for p, e in itertools.product(range(2), repeat=2):
        val += x ** 2 * gu(p, e) * A[i][k][e] * Ab[p][j][l]
    return val


def T3_hol(i, j, k):
    """(T_3)_{i jbar k 0bar} (08:91-94), times 1/sqrt(q)."""
    gu = Ginv_up()
    val = -A[i][k][j]
    for p, e in itertools.product(range(2), repeat=2):
        val += x * gu(p, e) * A[i][k][e] * hs[p][j]
    return val


def T3_conj(a, b, d):
    """(T_3)_{a bbar 0 dbar}, the conjugate type, times 1/sqrt(q)."""
    gu = Ginv_up()
    val = -Ab[a][b][d]
    for p, e in itertools.product(range(2), repeat=2):
        val += x * gu(p, e) * hs[a][e] * Ab[p][b][d]
    return val


def expected_tensor(a, b, c, d):
    """Normalized RHS of eq. (curv:tensor-identity), with sq = sqrt(q)."""
    I3 = pad(sp.eye(2))
    Hh = pad(hmat2())
    Dd = pad(Dmat())
    SI, Sh, SV = S_of(I3), S_of(Hh), S_of(VM)
    SDV, SD = S_of(Dd + VM), S_of(Dd)
    val = (-lam * SI(a, b, c, d) - qx * Sh(a, b, c, d) - SV(a, b, c, d)
           - (SDV(a, b, c, d) - SD(a, b, c, d) - SV(a, b, c, d)))
    idx = (a, b, c, d)
    nv = sum(1 for v in idx if v == 2)
    if nv == 0:
        val += T4(a, b, c, d)
    elif nv == 1:
        if b == 2:
            val += sq * T3_hol(a, d, c)
        elif d == 2:
            val += sq * T3_hol(a, b, c)
        elif c == 2:
            val += sq * T3_conj(a, b, d)
        else:
            val += sq * T3_conj(c, b, d)
    return val


def normalized_matches(Runnorm, idx, expected):
    nv = sum(1 for v in idx if v == 2)
    return is_zero(reduce_sq(expected * sq ** nv) - Runnorm)


# ------------------------------------------------ complex vector helpers

def cvec(name, n):
    re_ = sp.symbols(f"{name}r0:{n}", real=True)
    im_ = sp.symbols(f"{name}i0:{n}", real=True)
    return [re_[k] + I * im_[k] for k in range(n)]


def herm_generic(name, n):
    M = sp.zeros(n, n)
    for a in range(n):
        M[a, a] = sp.Symbol(f"{name}d{a}", real=True)
        for b in range(a + 1, n):
            r_, i_ = sp.symbols(f"{name}r{a}{b} {name}i{a}{b}", real=True)
            M[a, b] = r_ + I * i_
            M[b, a] = r_ - I * i_
    return M


def hv(P, u, v):
    n = P.shape[0]
    return sp.expand(sum(P[a, b] * u[a] * sp.conjugate(v[b])
                         for a in range(n) for b in range(n)))


def re_(e):
    return sp.expand((e + sp.conjugate(e)) / 2)


def im_(e):
    return sp.expand((e - sp.conjugate(e)) / (2 * I))


def a_of(P, u1, u2):
    return sp.expand(re_(hv(P, u1, u1)) * re_(hv(P, u2, u2)) - re_(hv(P, u1, u2)) ** 2)


def b_of(P, u1, u2):
    return im_(hv(P, u1, u2))


def m_of(P, u1, u2, V=None):
    V = VM if V is None else V
    return sp.expand(a_of(P + V, u1, u2) - a_of(P, u1, u2) - a_of(V, u1, u2))


def tval(T, u, v, w, y, n=3):
    return sp.expand(sum(T(a, b, c, d) * u[a] * sp.conjugate(v[b]) * w[c]
                         * sp.conjugate(y[d])
                         for a, b, c, d in itertools.product(range(n), repeat=4)))


def H_of(T, u1, u2, n=3):
    return sp.expand(tval(T, u1, u1, u2, u2, n) - re_(tval(T, u1, u2, u1, u2, n)))


def Xi_of(u1, u2, n=3):
    return [[sp.expand(u1[a] * sp.conjugate(u2[b]) - u2[a] * sp.conjugate(u1[b]))
             for b in range(n)] for a in range(n)]


def P_h(h3, E3, u1, u2):
    return sp.expand(a_of(h3, u1, u2) + 3 * b_of(h3, u1, u2) ** 2 + 4 * a_of(VM, u1, u2)
                     + m_of(E3, u1, u2) + 6 * b_of(E3, u1, u2) * b_of(VM, u1, u2))


ITEMS = []


def item(ident):
    def deco(fn):
        ITEMS.append((ident, fn))
        return fn
    return deco


# ------------------------------------------------------------ section 07

zw1, zw2, zbw1, zbw2, w, wb = sp.symbols("Z1 Z2 Zb1 Zb2 w wb")
PHI = sp.Function("phi")(zw1, zw2, zbw1, zbw2)
HOLW = (zw1, zw2, w)
ANTW = (zbw1, zbw2, wb)
PSIW = -sp.log(1 - zw1 * zbw1 - zw2 * zbw2)


def metric07():
    if "m07" not in _MODEL:
        t = sp.exp(PHI) * w * wb
        K = lam * PSIW - sp.log(1 - t)
        H = sp.Matrix(3, 3, lambda a, b: sp.diff(K, HOLW[a], ANTW[b]))
        theta = [w * sp.diff(PHI, zw1), w * sp.diff(PHI, zw2), 1]
        thetab = [wb * sp.diff(PHI, zbw1), wb * sp.diff(PHI, zbw2), 1]
        Ib = sp.Matrix(2, 2, lambda i, j: sp.diff(PSIW, HOLW[i], ANTW[j]))
        hb = sp.Matrix(2, 2, lambda i, j: sp.diff(PHI, HOLW[i], ANTW[j]))
        _MODEL["m07"] = (t, K, H, theta, thetab, Ib, hb)
    return _MODEL["m07"]


@item("M01")
def m01():
    t, K, H, theta, thetab, Ib, hb = metric07()
    xx = t / (1 - t)
    G = lam * Ib + xx * hb
    for a, b in itertools.product(range(3), repeat=2):
        exp_ = (G[a, b] if a < 2 and b < 2 else 0) + \
            sp.exp(PHI) / (1 - t) ** 2 * theta[a] * thetab[b]
        need_zero(H[a, b] - exp_, f"smooth form entry {a}{b}")


@item("M02")
def m02():
    t, K, H, theta, thetab, Ib, hb = metric07()
    xx = t / (1 - t)
    qq = xx * (1 + xx)
    need_zero(qq - t / (1 - t) ** 2, "q = t/(1-t)^2")
    s = PHI + sp.log(w) + sp.log(wb)
    ds = [sp.diff(s, v) for v in HOLW]
    dsb = [sp.diff(s, v) for v in ANTW]
    for a in range(3):
        need_zero(ds[a] - theta[a] / w, "ds = theta/w")
    G = lam * Ib + xx * hb
    for a, b in itertools.product(range(3), repeat=2):
        exp_ = (G[a, b] if a < 2 and b < 2 else 0) + qq * ds[a] * dsb[b]
        need_zero(H[a, b] - exp_, f"log form entry {a}{b}")


@item("M03")
def m03():
    t, K, H, theta, thetab, Ib, hb = metric07()
    H0 = H.subs({w: 0, wb: 0})
    for a, b in itertools.product(range(3), repeat=2):
        exp_ = lam * Ib[a, b] if a < 2 and b < 2 else 0
        if a == b == 2:
            exp_ = sp.exp(PHI)
        need_zero(H0[a, b] - exp_, f"axis entry {a}{b}")


@item("M04")
def m04():
    t, K, H, theta, thetab, Ib, hb = metric07()
    f = -sp.log(1 - t)
    al = [sp.diff(f, v) for v in HOLW]
    alb = [sp.diff(f, v) for v in ANTW]
    coef = sp.exp(PHI) * wb / (1 - t)
    for a in range(3):
        need_zero(al[a] - coef * theta[a], "d[-log(1-t)] = e^phi wbar/(1-t) theta")
    coefb = sp.exp(PHI) * w / (1 - t)
    for a in range(3):
        need_zero(alb[a] - coefb * thetab[a], "conjugate covector")
    # Norm in the inverse of the smooth form (M01), with the horizontal block
    # G and the jets of phi replaced by independent symbols at the point.
    g = sp.Matrix(2, 2, lambda i, j: sp.Symbol(f"G{i}{j}"))
    p1, p2, pb1, pb2, E, ww, wwb = sp.symbols("p1 p2 pb1 pb2 E ww wwb")
    tt = E * ww * wwb
    th = [ww * p1, ww * p2, 1]
    thb = [wwb * pb1, wwb * pb2, 1]
    # H^{-1} via the polynomial adjugate, with the coefficient E/(1-t)^2 as
    # a symbol cc that is substituted afterwards.
    cc = sp.Symbol("cc")
    Hp = pad(g) + sp.Matrix(3, 3, lambda a, b: cc * th[a] * thb[b])
    adj, det = Hp.adjugate(), sp.expand(Hp.det())
    k, kb = E * wwb / (1 - tt), E * ww / (1 - tt)
    quad = sp.expand(sum(thb[a] * adj[a, b] * th[b] for a in range(3) for b in range(3)))
    norm = (k * kb * quad / det).subs(cc, E / (1 - tt) ** 2)
    need_zero(norm - tt, "norm of d[-log(1-t)] is t")


@item("M05")
def m05():
    Ib = sp.Matrix(2, 2, lambda i, j: sp.diff(PSIW, HOLW[i], ANTW[j]))
    al = sp.Matrix([sp.diff(PSIW, v) for v in HOLW[:2]])
    alb = [sp.diff(PSIW, v) for v in ANTW[:2]]
    # Ib = Ip/(1-r)^2 with Ip polynomial, so Ib^{-1} = (1-r)^2 adj(Ip)/det(Ip)
    r = zw1 * zbw1 + zw2 * zbw2
    Ip = (Ib * (1 - r) ** 2).applyfunc(sp.cancel)
    sol = (1 - r) ** 2 * Ip.adjugate() * al / sp.expand(Ip.det())
    norm = sp.cancel(sp.together(sum(alb[a] * sol[a] for a in range(2))))
    need_zero(norm - (zw1 * zbw1 + zw2 * zbw2), "|dpsi|^2 = |z|^2")


@item("M06")
def m06():
    for n in (1, 2, 3):
        Hm = herm_generic("g", n)
        a_ = sp.symbols(f"ar0:{n}", real=True)
        b_ = sp.symbols(f"br0:{n}", real=True)
        u = [a_[k] + I * b_[k] for k in range(n)]
        quad = 2 * re_(hv(Hm, u, u))
        X = list(a_) + list(b_)
        Greal = sp.Matrix(2 * n, 2 * n, lambda i, j: sp.diff(quad, X[i], X[j]) / 2)
        # parametrize the gradient as gam = Greal xi, so that
        # gam^T Greal^{-1} gam = xi^T Greal xi needs no real inverse
        xi = sp.Matrix(sp.symbols(f"xi0:{2 * n}", real=True))
        gam = Greal * xi
        fx, fy = list(gam[:n]), list(gam[n:])
        grad2 = (xi.T * Greal * xi)[0, 0]
        al = sp.Matrix([(fx[k] - I * fy[k]) / 2 for k in range(n)])
        alb = [(fx[k] + I * fy[k]) / 2 for k in range(n)]
        sol = Hm.adjugate() * al / Hm.det()
        dual = sum(alb[k] * sol[k] for k in range(n))
        need_zero(grad2 - 2 * dual, f"gradient convention, n = {n}")


# ------------------------------------------------------------ section 08

@item("C01")
def c01():
    T = sp.Symbol("T", positive=True)   # T = e^s
    F = -sp.log(1 - T)
    xx = T / (1 - T)
    table = F_table()
    der = F
    got = []
    for k in range(1, 5):
        der = sp.expand(T * sp.diff(der, T))   # d/ds = T d/dT
        got.append(der)
        need_zero(der - table[k].subs(x, xx), f"F^({k})")
    VALUES["F3_over_q"] = " ".join(fmt(c) for c in reversed(
        sp.Poly(sp.cancel(table[3] / qx), x).all_coeffs()))
    VALUES["F4_over_q"] = " ".join(fmt(c) for c in reversed(
        sp.Poly(sp.cancel(table[4] / qx), x).all_coeffs()))


@item("C02")
def c02():
    psi = -sp.log(1 - z1 * zb1 - z2 * zb2)
    at0 = {z1: 0, z2: 0, zb1: 0, zb2: 0}
    for i, j in itertools.product(range(2), repeat=2):
        need(sp.diff(psi, ZH[i], ZA[j]).subs(at0) == (1 if i == j else 0), "psi Hessian")
    for i, k, j in itertools.product(range(2), repeat=3):
        need(sp.diff(psi, ZH[i], ZH[k], ZA[j]).subs(at0) == 0, "psi (2,1)")
        need(sp.diff(psi, ZH[i], ZA[k], ZA[j]).subs(at0) == 0, "psi (1,2)")
    for i, k, j, l in itertools.product(range(2), repeat=4):
        val = sp.diff(psi, ZH[i], ZH[k], ZA[j], ZA[l]).subs(at0)
        need(val == (i == j) * (k == l) + (i == l) * (k == j), "psi (2,2) = S_I")


def _table3(hol, anti):
    """Printed third derivatives (08:128-131) and their conjugate types."""
    F = F_table()
    hol = sorted(hol)
    nvh = hol.count(2)
    if len(anti) == 1:
        (j,) = anti
        if nvh == 0 and j < 2:
            return x * A[hol[0]][hol[1]][j]
        if nvh == 1 and j < 2:
            return F[2] * hs[hol[0]][j]
        if nvh == 2 and j == 2:
            return F[3]
        return 0
    (i,) = hol
    anti = sorted(anti)
    nva = anti.count(2)
    if nva == 0 and i < 2:
        return x * Ab[i][anti[0]][anti[1]]
    if nva == 1 and i < 2:
        return F[2] * hs[i][anti[0]]
    if nva == 2 and i == 2:
        return F[3]
    return 0


@item("C03")
def c03():
    M = gauged_model()
    for hol in itertools.combinations_with_replacement(range(3), 2):
        for j in range(3):
            need_zero(M.d(list(hol), [j]) - _table3(hol, [j]), f"K{hol}{j}")
            need_zero(M.d([j], list(hol)) - _table3([j], hol), f"K{j}{hol}bar")


def _table4(hol, anti):
    F = F_table()
    hol, anti = sorted(hol), sorted(anti)
    nh, na = hol.count(2), anti.count(2)
    if nh == 0 and na == 0:
        i, k = hol
        j, l = anti
        return (lam * ((i == j) * (k == l) + (i == l) * (k == j)) + x * B[i][k][j][l]
                + F[2] * (hs[i][j] * hs[k][l] + hs[i][l] * hs[k][j]))
    if nh == 0 and na == 1:
        return F[2] * A[hol[0]][hol[1]][anti[0]]
    if nh == 1 and na == 0:
        return F[2] * Ab[hol[0]][anti[0]][anti[1]]
    if nh == 1 and na == 1:
        return F[3] * hs[hol[0]][anti[0]]
    if nh == 2 and na == 2:
        return F[4]
    return 0


@item("C04")
def c04():
    M = gauged_model()
    for hol in itertools.combinations_with_replacement(range(3), 2):
        for anti in itertools.combinations_with_replacement(range(3), 2):
            need_zero(M.d(list(hol), list(anti)) - _table4(hol, anti),
                      f"K{hol}{anti}bar")


@item("C05")
def c05():
    F = F_table()
    need_zero(-F[4] + F[3] ** 2 / F[2] + 2 * qx ** 2, "unnormalized VVVV")


def gauged_curvature():
    if "R" not in _MODEL:
        _MODEL["R"] = gauged_model().curvature()
    return _MODEL["R"]


@item("C06")
def c06():
    R = gauged_curvature()
    Dd = Dmat()
    for i, j in itertools.product(range(2), repeat=2):
        need_zero(R[(i, j, 2, 2)] / qx + Dd[i, j], "R_{i jbar 0 0bar} = -D")
        need_zero(R[(i, j, 2, 2)] / qx
                  - (-(1 + 2 * x) * hs[i][j] + qx * (hmat2() * Gmat().inv() * hmat2())[i, j]),
                  "R_{i jbar 0 0bar} printed form")
    for i, k in itertools.product(range(2), repeat=2):
        need_zero(R[(i, 2, k, 2)], "R_{i 0bar k 0bar}")
    for i in range(2):
        need_zero(R[(i, 2, 2, 2)], "R_{i 0bar 0 0bar}")
        need_zero(R[(2, i, 2, 2)], "R_{0 ibar 0 0bar}")
    r0 = sp.cancel(R[(2, 2, 2, 2)] / qx ** 2)
    VALUES["R0000"] = fmt(r0) if r0.is_Rational else "missing"
    need(r0 == -2, "R_{0 0bar 0 0bar} = -2")


@item("C07")
def c07():
    R = gauged_curvature()
    SI, Sh = S_of(pad(sp.eye(2))), S_of(pad(hmat2()))
    for i, j, k, l in itertools.product(range(2), repeat=4):
        exp_ = -lam * SI(i, j, k, l) - qx * Sh(i, j, k, l) + T4(i, j, k, l)
        need_zero(R[(i, j, k, l)] - exp_, f"four-horizontal {i}{j}{k}{l}")


@item("C08")
def c08():
    R = gauged_curvature()
    for i, j, k in itertools.product(range(2), repeat=3):
        need(normalized_matches(R[(i, j, k, 2)], (i, j, k, 2), sq * T3_hol(i, j, k)),
             f"T3 {i}{j}{k}0")
        need(normalized_matches(R[(i, j, 2, k)], (i, j, 2, k), sq * T3_conj(i, j, k)),
             f"T3 conj {i}{j}0{k}")


@item("C09")
def c09():
    R = gauged_curvature()
    n = 0
    for idx in itertools.product(range(3), repeat=4):
        need(normalized_matches(R[idx], idx, expected_tensor(*idx)), f"component {idx}")
        n += 1
    VALUES["tensor_components"] = str(n)


@item("C10")
def c10():
    d = sp.Symbol("d", positive=True)
    Dratio = (1 + 2 * x) - D_coeff() * d * d / (lam + x * d) / d
    need_zero(Dratio - (1 + 2 * x - x * (1 + x) * d / (lam + x * d)), "eigen-ratio")
    frac = x * (1 + x) * d / (lam + x * d)
    need(nonneg_coeffs(frac, (x, d, lam)), "fraction >= 0")
    need_zero(x - frac - x * (lam - d) / (lam + x * d), "x - fraction")
    e = sp.Symbol("e", positive=True)   # lam = d + e >= d
    need(nonneg_coeffs((x * (lam - d) / (lam + x * d)).subs(lam, d + e), (x, d, e)),
         "fraction <= x when lam >= d")
    h, G = hmat2(), Gmat()
    Dd = Dmat()
    for i, j in itertools.product(range(2), repeat=2):
        need_zero(Dd[i, j] - (1 + x) * h[i, j]
                  - (x * h * G.inv() * (lam * sp.eye(2) - h))[i, j], "D - (1+x)h")
        need_zero((1 + 2 * x) * h[i, j] - Dd[i, j] - (qx * h * G.inv() * h)[i, j],
                  "(1+2x)h - D")


@item("C11")
def c11():
    c, d = sp.symbols("c d", positive=True)
    need_zero(x / c - x ** 2 / (lam + c * x) - lam * x / (c * (lam + c * x)), "x^2 bound")
    need(nonneg_coeffs(lam * x / (c * (lam + c * x)), (lam, x, c)), "sign")
    e = sp.Symbol("e", positive=True)   # d = c + e >= c
    need(nonneg_coeffs((1 / (lam + c * x) - 1 / (lam + x * d)).subs(d, c + e),
                       (lam, x, c, e)), "1/(lam+xd) <= 1/(lam+cx)")


def generic_kahler_tensor():
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    Mh = herm_generic("T", 6)
    pidx = {p: n for n, p in enumerate(pairs)}

    def T(a, b, c, d):
        return Mh[pidx[tuple(sorted((a, c)))], pidx[tuple(sorted((b, d)))]]
    return T


@item("C12")
def c12():
    T = generic_kahler_tensor()
    u1, u2 = cvec("u", 3), cvec("v", 3)
    for a, b, c, d in itertools.product(range(3), repeat=4):
        need(T(a, b, c, d) == T(c, b, a, d) == T(a, d, c, b), "Kahler symmetry")
        need(sp.expand(sp.conjugate(T(a, b, c, d)) - T(b, a, d, c)) == 0, "conjugation")
    Xi = Xi_of(u1, u2)
    rhs = -Q(1, 2) * sum(T(a, b, c, d) * Xi[a][b] * Xi[c][d]
                         for a, b, c, d in itertools.product(range(3), repeat=4))
    need(sp.expand(H_of(T, u1, u2) - rhs) == 0, "H_T = -1/2 T Xi Xi")


@item("C13")
def c13():
    P = herm_generic("P", 3)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    cP = hv(P, u1, u2)
    mid = hv(P, u1, u1) * hv(P, u2, u2) + cP * sp.conjugate(cP) - 2 * re_(cP ** 2)
    HS = H_of(S_of(P), u1, u2)
    need(sp.expand(HS - mid) == 0, "H_{S_P} middle form")
    need(sp.expand(HS - a_of(P, u1, u2) - S3() * b_of(P, u1, u2) ** 2) == 0, "a_P + 3 b_P^2")


@item("C14")
def c14():
    P = herm_generic("P", 3)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    need(sp.expand(a_of(VM, u1, u2) - b_of(VM, u1, u2) ** 2) == 0, "a_V = b_V^2")
    cP = hv(P, u1, u2)
    need(sp.expand(a_of(P, u1, u2) - b_of(P, u1, u2) ** 2
                   - (hv(P, u1, u1) * hv(P, u2, u2) - cP * sp.conjugate(cP))) == 0,
         "a_P - b_P^2")


@item("C15")
def c15():
    P = pad(herm_generic("P", 2))
    u1, u2 = cvec("u", 3), cvec("v", 3)
    us = (u1, u2)
    Am = sp.Matrix(2, 2, lambda i, j: re_(hv(P, us[i], us[j])))
    Bm = sp.Matrix(2, 2, lambda i, j: re_(hv(VM, us[i], us[j])))
    need(sp.expand(a_of(P, u1, u2) - Am.det()) == 0, "a_P = det A")
    need(sp.expand(a_of(VM, u1, u2) - Bm.det()) == 0, "a_V = det B")
    need(sp.expand(m_of(P, u1, u2) - (Am.adjugate() * Bm).trace()) == 0,
         "m_P = tr(adj(A) B)")
    c11_, c12_, c22_ = sp.symbols("C11 C12 C22", real=True)
    Cm = sp.Matrix([[c11_, c12_], [c12_, c22_]])
    need(sp.expand(Cm.trace() ** 2 - 4 * Cm.det() - (c11_ - c22_) ** 2 - 4 * c12_ ** 2) == 0,
         "(tr C)^2 - 4 det C")
    s = sp.symbols("a11 a12 a22 b11 b12 b22", real=True)
    As = sp.Matrix([[s[0], s[1]], [s[1], s[2]]])
    Bs = sp.Matrix([[s[3], s[4]], [s[4], s[5]]])
    need_zero(As.det() * (As.inv() * Bs).trace() - (As.adjugate() * Bs).trace(),
              "det A tr(A^-1 B)")


@item("C16")
def c16():
    u1, u2 = cvec("u", 3), cvec("v", 3)
    Xi = Xi_of(u1, u2)
    I3 = pad(sp.eye(2))
    aI, bI, bV = a_of(I3, u1, u2), b_of(I3, u1, u2), b_of(VM, u1, u2)
    mI = m_of(I3, u1, u2)
    nHH = sum(Xi[i][j] * sp.conjugate(Xi[i][j]) for i in range(2) for j in range(2))
    nH0 = sum(Xi[i][2] * sp.conjugate(Xi[i][2]) for i in range(2))
    nmix = nH0 + sum(Xi[2][i] * sp.conjugate(Xi[2][i]) for i in range(2))
    need(sp.expand(nHH - 2 * (aI + bI ** 2)) == 0, "||Xi_HH||^2")
    need(sp.expand(nH0 - (mI + 2 * bI * bV)) == 0, "||Xi_H0||^2")
    need(sp.expand(nmix - 2 * (mI + 2 * bI * bV)) == 0, "||Xi_mix||^2")
    lag = u1[0] * u2[1] - u1[1] * u2[0]
    need(sp.expand(aI - bI ** 2 - lag * sp.conjugate(lag)) == 0, "Lagrange identity")


@item("C17")
def c17():
    Dg = pad(herm_generic("D", 2))
    u1, u2 = cvec("u", 3), cvec("v", 3)
    need(sp.expand(H_of(S_of(VM), u1, u2) - (1 + S3()) * a_of(VM, u1, u2)) == 0, "H_{S_V}")
    SDV, SD, SV = S_of(Dg + VM), S_of(Dg), S_of(VM)
    mixed = H_of(lambda a, b, c, d: SDV(a, b, c, d) - SD(a, b, c, d) - SV(a, b, c, d),
                 u1, u2)
    need(sp.expand(mixed - m_of(Dg, u1, u2)
                   - 2 * S3() * b_of(Dg, u1, u2) * b_of(VM, u1, u2)) == 0, "mixed S term")


@item("C18")
def c18():
    hg, Dg = pad(herm_generic("h", 2)), pad(herm_generic("D", 2))
    I3 = pad(sp.eye(2))
    u1, u2 = cvec("u", 3), cvec("v", 3)
    qs = sp.Symbol("q", positive=True)
    SI, Sh, SV, SDV, SD = S_of(I3), S_of(hg), S_of(VM), S_of(Dg + VM), S_of(Dg)

    def main(a, b, c, d):
        return (-lam * SI(a, b, c, d) - qs * Sh(a, b, c, d) - SV(a, b, c, d)
                - (SDV(a, b, c, d) - SD(a, b, c, d) - SV(a, b, c, d)))
    k3 = S3()
    rhs = (lam * (a_of(I3, u1, u2) + k3 * b_of(I3, u1, u2) ** 2)
           + qs * (a_of(hg, u1, u2) + k3 * b_of(hg, u1, u2) ** 2)
           + (1 + k3) * a_of(VM, u1, u2)
           + m_of(Dg, u1, u2) + 2 * k3 * b_of(Dg, u1, u2) * b_of(VM, u1, u2))
    need(sp.expand(H_of(main, u1, u2) + rhs) == 0, "negative numerator")


@item("C19")
def c19():
    M = zero_section_model()
    g = M.metric()
    need(g == sp.diag(lam, lam, 1), "metric diag(lam I, 1) at the origin")
    R = M.curvature()
    for a, b, c, d in itertools.product(range(3), repeat=4):
        nv = [a, b, c, d].count(2)
        if nv == 0:
            exp_ = -lam * ((a == b) * (c == d) + (a == d) * (c == b))
        elif nv == 2 and (a == 2) != (c == 2) and (b == 2) != (d == 2):
            i = c if a == 2 else a
            j = d if b == 2 else b
            exp_ = -hs[i][j]
        elif nv == 4:
            exp_ = -2
        else:
            exp_ = 0
        need_zero(R[(a, b, c, d)] - exp_, f"zero-section component {(a, b, c, d)}")
    VALUES["zero_section_R0000"] = fmt(R[(2, 2, 2, 2)])


@item("C20")
def c20():
    X, Y = sp.symbols("X Y", real=True)
    Lam = 2 / (1 - X ** 2 - Y ** 2) ** 2      # g = Lam (dX^2 + dY^2)
    L = sp.log(Lam)
    Kg = sp.cancel(-(sp.diff(L, X, 2) + sp.diff(L, Y, 2)) / (2 * Lam))
    VALUES["disk_curvature"] = fmt(Kg) if Kg.is_Rational else "missing"
    need(Kg == -2, "Gaussian curvature of the disk metric")
    ww, wwb = sp.symbols("ww wwb")
    Kp = -sp.log(1 - ww * wwb)
    gw = sp.diff(Kp, ww, wwb)
    Rw = -sp.diff(Kp, ww, ww, wwb, wwb) + sp.diff(Kp, ww, ww, wwb) * sp.diff(Kp, ww, wwb, wwb) / gw
    need_zero(Rw + 2 * gw ** 2, "R = -2 g^2 for the disk potential")
    # u2 = i u1 in H_R / (2 a): 1x1 tensor R, metric g
    Rs, gs = sp.symbols("Rs gs", positive=True)
    u1, u2 = [sp.Integer(1)], [I]
    Hm = H_of(lambda a, b, c, d: -Rs, u1, u2, n=1)
    am = a_of(sp.Matrix([[gs]]), u1, u2)
    need_zero(Hm / (2 * am) + Rs / gs ** 2, "H/(2a) = R/g^2 on a complex line")


# ------------------------------------------------------------ section 09

def model_vectors():
    orient = 1 if CONTROL == "vertical-same-orientation" else -1
    u1 = [sp.Integer(1), sp.Integer(0), sp.Integer(1)]
    u2 = [I, sp.Integer(0), orient * I]
    return u1, u2


@item("P01")
def p01():
    u1, u2 = model_vectors()
    h3 = pad(sp.eye(2))
    E3 = pad((3 if CONTROL == "E-equals-3h" else 2) * sp.eye(2))
    terms = [a_of(h3, u1, u2) + 3 * b_of(h3, u1, u2) ** 2, 4 * a_of(VM, u1, u2),
             m_of(E3, u1, u2), 6 * b_of(E3, u1, u2) * b_of(VM, u1, u2)]
    VALUES["model_terms"] = " ".join(fmt(sp.expand(t)) for t in terms)
    need([sp.expand(t) for t in terms] == [4, 4, 4, -12], "printed terms 4, 4, 4, -12")
    need(sp.expand(sum(terms)) == 0, "sum 0")
    Xi = Xi_of(u1, u2)
    need(all(sp.expand(Xi[i][2]) == 0 and sp.expand(Xi[2][i]) == 0 for i in range(2)),
         "Xi_mix = 0")


@item("P02")
def p02():
    beta, tau = sp.symbols("beta tau", real=True)
    need_zero(((2 - beta) * (1 + tau) - (1 - tau)) / 2
              - ((1 + 3 * tau) / 2 - beta * (1 + tau) / 2), "imaginary-bound identity")


@item("P03")
def p03():
    tau = sp.Symbol("tau", real=True)
    need_zero(1 + 3 * tau ** 2 - ((1 + 3 * tau) / 2) ** 2 - Q(3, 4) * (1 - tau) ** 2,
              "3/4 (1-tau)^2")
    need(sp.solve(Q(3, 4) * (1 - tau) ** 2, tau) == [1], "zero only at tau = 1")


@item("P04")
def p04():
    hg = herm_generic("h", 2)
    Eg = herm_generic("E", 2)
    u, v = cvec("u", 2), cvec("v", 2)
    up = [u[k] + I * v[k] for k in range(2)]
    um = [u[k] - I * v[k] for k in range(2)]
    for P in (hg, Eg):
        bP = im_(hv(P, u, v))
        need(sp.expand(hv(P, up, up) - (hv(P, u, u) + hv(P, v, v) + 2 * bP)) == 0, "u+iv")
        need(sp.expand(hv(P, um, um) - (hv(P, u, u) + hv(P, v, v) - 2 * bP)) == 0, "u-iv")
        need(sp.expand(hv(P, up, up) - hv(P, um, um) - 4 * bP) == 0, "difference 4 b")
    # h-orthonormal pair: h(u,u) = h(v,v) = 1 (real), Re h(u,v) = 0 => a_h = 1
    huu, hvv, rehuv, bh = sp.symbols("huu hvv rehuv bh", real=True)
    need_zero((huu * hvv - rehuv ** 2).subs({huu: 1, hvv: 1, rehuv: 0}) - 1, "a_h = 1")
    need_zero((huu + hvv + 2 * bh).subs({huu: 1, hvv: 1}) - 2 * (1 + bh), "2(1 + b)")


@item("P05")
def p05():
    P = herm_generic("P", 3)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    p, r, s, ww_ = sp.symbols("p r s w", real=True)
    v1 = [p * u1[k] + r * u2[k] for k in range(3)]
    v2 = [s * u1[k] + ww_ * u2[k] for k in range(3)]
    det = p * ww_ - r * s
    need(sp.expand(a_of(P, v1, v2) - det ** 2 * a_of(P, u1, u2)) == 0, "a scales by det^2")
    need(sp.expand(b_of(P, v1, v2) - det * b_of(P, u1, u2)) == 0, "b scales by det")
    X0, X1 = Xi_of(u1, u2), Xi_of(v1, v2)
    need(all(sp.expand(X1[a][b] - det * X0[a][b]) == 0
             for a in range(3) for b in range(3)), "Xi scales by det")


@item("P06")
def p06():
    sA, sU, wq, beta, tau, Bv = sp.symbols("sA sU w beta tau B", real=True)
    A_, U_ = sA ** 2, sU ** 2
    s = sA * wq
    lhs = A_ + 3 * tau ** 2 * A_ + 4 * U_ - 4 * sU * sA * (wq - beta * (1 + tau) / 2)
    rhs = (s - 2 * sU) ** 2 + 2 * beta * (1 + tau) * sA * sU
    need(sp.expand((lhs - rhs).subs(wq ** 2, 1 + 3 * tau ** 2)) == 0
         or sp.expand(sp.rem(sp.Poly(sp.expand(lhs - rhs), wq),
                             sp.Poly(wq ** 2 - 1 - 3 * tau ** 2, wq)).as_expr()) == 0,
         "square completion")
    need(sp.expand(2 * Bv * sU - 6 * Bv * sU + 4 * Bv * sU) == 0, "-4|b_E| sqrt(U) step")


@item("P07")
def p07():
    sA, sU, s, Bv, bh = sp.symbols("sA sU s B bh", real=True)
    lhs = sA ** 2 + 3 * bh ** 2 + 4 * sU ** 2 - 4 * Bv * sU
    rhs = (s - 2 * sU) ** 2 + 4 * sU * (s - Bv)
    diff = sp.expand(lhs - rhs)
    need(sp.expand(diff.subs(s ** 2, sA ** 2 + 3 * bh ** 2)) == 0, "equality-case form")


@item("P08")
def p08():
    hg = herm_generic("h", 2)
    u = cvec("u", 2)
    y1, y2 = sp.symbols("y1 y2", real=True)
    y = y1 + I * y2
    N = hv(hg, u, u)                       # real, > 0 for u != 0
    rel = sp.Poly(y2 ** 2 - (N - y1 ** 2), y2)

    def red(e):
        return sp.expand(sp.rem(sp.Poly(sp.expand(e), y2), rel).as_expr())
    eq_orient = 1 if CONTROL == "vertical-same-orientation" else -1
    Efac = 3 if CONTROL == "E-equals-3h" else 2
    h3, E3 = pad(hg), pad(Efac * hg)
    for sigma in (1, -1):
        u1 = [u[0], u[1], y]
        u2 = [sigma * I * u[0], sigma * I * u[1], eq_orient * sigma * I * y]
        need(red(P_h(h3, E3, u1, u2)) == 0, f"P_h(E) = 0, sigma {sigma}")
        aH, aV = a_of(h3, u1, u2), a_of(VM, u1, u2)
        need(red(aH - aV) == 0, "a_h = a_V")
        need(sp.expand(aH - N ** 2) == 0, "a_h = h(u,u)^2 > 0")
        need(red(b_of(h3, u1, u2) ** 2 - aH) == 0, "|b_h| = sqrt(a_h)")
        need(red(b_of(E3, u1, u2) * b_of(VM, u1, u2) + 2 * N ** 2) == 0,
             "b_E b_V = -2 h(u,u)^2 < 0")
        Xi = Xi_of(u1, u2)
        need(all(sp.expand(Xi[i][2]) == 0 and sp.expand(Xi[2][i]) == 0 for i in range(2)),
             "mixed blocks vanish")
        # same orientation: P_h(E) > 0 and Xi_mix != 0
        w2 = [sigma * I * u[0], sigma * I * u[1], -eq_orient * sigma * I * y]
        val = red(P_h(h3, E3, u1, w2))
        ratio = sp.cancel(val / N ** 2)
        need(ratio.is_Rational and ratio > 0, "same orientation gives P_h(E) > 0")
        Xo = Xi_of(u1, w2)
        nmix = sum(Xo[i][2] * sp.conjugate(Xo[i][2]) + Xo[2][i] * sp.conjugate(Xo[2][i])
                   for i in range(2))
        nuH = u[0] * sp.conjugate(u[0]) + u[1] * sp.conjugate(u[1])
        need(sp.expand(nmix - 8 * nuH * y * sp.conjugate(y)) == 0,
             "same orientation: ||Xi_mix||^2 = 8 |u_H|^2 |y|^2 > 0")


@item("P09")
def p09():
    sI, sV, sM, Kc, c = sp.symbols("sI sV sM K c", positive=True)
    need(sp.expand(2 * sV ** 2 + Kc ** 2 * sI ** 2 / 8 - Kc * sI * sV
                   - 2 * (sV - Kc * sI / 4) ** 2) == 0, "first absorption square")
    lhs = c / 2 * (1 + x) * sM ** 2 + Kc ** 2 * x * sI ** 2 / (2 * c) - Kc * sq * sI * sM
    rhs = (c * (1 + x) * sM - Kc * sq * sI) ** 2 / (2 * c * (1 + x))
    need(is_zero(reduce_sq(sp.together(lhs - rhs) * 2 * c * (1 + x))), "second absorption square")
    need_zero(qx / (1 + x) - x, "q/(1+x) = x")


@item("P10")
def p10():
    d = sp.Symbol("d", positive=True)
    Dratio = (1 + 2 * x) - D_coeff() * d / (lam + x * d)
    need(is_zero(reduce_sq(Dratio * sq - ((1 + 2 * x) - qx * d / (lam + x * d)) * sq)),
         "D ratio")
    # E/h = (D/h)/sqrt(q) = (1+2x)/sqrt(q) - sqrt(q) d/(lam + x d)
    need(is_zero(reduce_sq(sq * (Dratio / sq) * sq
                           - sq * ((1 + 2 * x) / sq - sq * d / (lam + x * d)) * sq)),
         "E/h formula")
    # E >= h (09:261): D >= (1+x) h (C10) and (1+x)/sqrt(q) >= 1, since
    # (1+x)^2 - q = 1 + x > 0
    need_zero((1 + x) ** 2 - qx - (1 + x), "(1+x)^2 - q = 1 + x")


@item("P11")
def p11():
    need_zero((1 + 2 * x) ** 2 - (4 * qx + 1), "(1+2x)^2 = 4q + 1")
    need_zero((1 + 2 * x) ** 2 / qx - (4 + 1 / qx), "square of the ratio")


@item("P12")
def p12():
    C1 = Q(1, 4)
    expr = (2 + C1 / x ** 2) ** 2 - (4 + 1 / qx)
    need(nonneg_coeffs(expr, (x,), strict=True), "sqrt(4 + 1/q) <= 2 + 1/(4 x^2)")
    VALUES["C1"] = fmt(C1)


@item("P13")
def p13():
    c, d, e, f = sp.symbols("c d e f", positive=True)
    need(nonneg_coeffs(qx - x ** 2, (x,)), "q >= x^2")
    need(nonneg_coeffs((d / (lam + x * d) - c / (lam + x * c)).subs(d, c + e),
                       (lam, x, c, e)), "monotone in d")
    # c >= 1: c1 = 1
    need(nonneg_coeffs((c / (lam + x * c) - 1 / (lam + x)).subs(c, 1 + f), (lam, x, f)),
         "c >= 1 case")
    # c <= 1: c1 = c, write c = 1/(1+f)
    need(nonneg_coeffs((c / (lam + x * c) - c / (lam + x)).subs(c, 1 / (1 + f)),
                       (lam, x, f)), "c <= 1 case")


@item("P14")
def p14():
    y, f, g = sp.symbols("y f g", positive=True)   # x = y^2, y = 1 + f
    xq = y ** 2
    qq = xq * (1 + xq)
    need_zero(y ** 3 / (2 * xq ** 2) - 1 / (2 * y), "x^{3/2}/(2x^2) = 1/(2 sqrt x)")
    need(nonneg_coeffs((2 * xq ** 2 - qq).subs(y, 1 + f), (f,)), "q <= 2x^2 for x >= 1")
    # lam = y^3 + g >= y^3: lam/q >= y^3/q >= 1/(2y)
    need(nonneg_coeffs(((y ** 3 + g) / qq - 1 / (2 * y)).subs(y, 1 + f), (f, g)),
         "case lam >= x^{3/2}")
    need_zero(xq / (y ** 3 + xq) - 1 / (y + 1), "x/(x^{3/2} + x) = 1/(sqrt x + 1)")
    need(nonneg_coeffs((1 / (y + 1) - 1 / (2 * y)).subs(y, 1 + f), (f,)), "1/(y+1) >= 1/(2y)")
    # 0 < lam = y^3 - g <= y^3 (0 <= g < y^3): x/(lam + x) >= x/(y^3 + x)
    need_zero(xq / (y ** 3 - g + xq) - xq / (y ** 3 + xq)
              - g * xq / ((y ** 3 - g + xq) * (y ** 3 + xq)), "monotone in lam")


@item("P15")
def p15():
    e = sp.Symbol("e", positive=True)
    G = Gmat()
    h = hmat2()
    for i, j in itertools.product(range(2), repeat=2):
        need_zero(G[i, j] / sq - h[i, j] - (lam / sq * sp.eye(2)[i, j] + (x / sq - 1) * h[i, j]),
                  "G/sqrt(q) - h")
    need_zero(reduce_sq((sq - x) * (sq + x)) - x, "(sqrt q - x)(sqrt q + x) = x")
    # 1 - x/sqrt q = x/(sqrt q (sqrt q + x)); with sqrt q = x + e (e >= 0):
    need(is_zero(reduce_sq((1 - x / sq) * sq * (sq + x)) - x), "1 - x/sqrt q")
    need(nonneg_coeffs((1 / (2 * x) - x / (sq * (sq + x))).subs(sq, x + e), (x, e)),
         "|x/sqrt q - 1| <= 1/(2x)")
    need_zero(x / qx - 1 / (1 + x), "x/q = 1/(1+x)")


@item("P16")
def p16():
    h, G = hmat2(), Gmat()
    Dd = Dmat()
    alt = x * h + lam * (1 + x) * h * G.inv()
    for i, j in itertools.product(range(2), repeat=2):
        need_zero(Dd[i, j] - alt[i, j], "D = x h + lam (1+x) h G^-1")
        lim = (x / sq - 1) * h[i, j] + lam * (1 + x) / sq * (h * G.inv())[i, j]
        need_zero(Dd[i, j] / sq - h[i, j] - lim, "D-limit identity")


@item("P17")
def p17():
    hI = pad(sp.eye(2)) + VM
    av, bv = sp.symbols("a b", positive=True)
    need_zero(-(av + 3 * bv ** 2) / (2 * av) + Q(1, 2) * (1 + 3 * bv ** 2 / av), "K formula")
    claimed = lambda a_, b_: -Q(1, 2) * (1 + S3() * b_ ** 2 / a_)
    vals = []
    for u1, u2 in (([1, 0, 0], [I, 0, 0]), ([1, 0, 0], [0, 1, 0])):
        u1 = [sp.sympify(v) for v in u1]
        u2 = [sp.sympify(v) for v in u2]
        Hm = H_of(lambda a, b, c, d: -S_of(hI)(a, b, c, d), u1, u2)
        K = sp.cancel(Hm / (2 * a_of(hI, u1, u2)))
        vals.append((K, claimed(a_of(hI, u1, u2), b_of(hI, u1, u2))))
    VALUES["limit_K_range"] = f"{fmt(min(v[0] for v in vals))} {fmt(max(v[0] for v in vals))}"
    need(all(K == c for K, c in vals), "K = -(1/2)(1 + 3 b^2/a) on both pairs")
    need([v[0] for v in vals] == [-2, Q(-1, 2)], "endpoints attained")
    r = sp.Symbol("r")
    Kr = -(1 + 3 * r) / 2
    need(Kr.subs(r, 0) == Q(-1, 2) and Kr.subs(r, 1) == -2 and sp.diff(Kr, r) < 0,
         "monotone range [-2, -1/2] for 0 <= b^2/a <= 1")


@item("P18")
def p18():
    lo, hi = -2, Q(-1, 2)
    m1, m2 = lo - (-3), Q(-1, 4) - hi
    need(m1 > 0 and m2 > 0, "positive margins")
    VALUES["pinch_margins"] = f"{fmt(m1)} {fmt(m2)}"


# ------------------------------------------------------------------ main

def canonical_lines():
    lines = ["family359 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for ident in ORDER:
        lines.append(f"{ident} {VERDICT.get(ident, 'unchecked')}")
    for name in VALUE_ORDER:
        lines.append(f"value {name} {VALUES.get(name, 'missing')}")
    lines.append("end")
    return lines


ERRORS = []


def run_items(only=None):
    for ident, fn in ITEMS:
        if only and ident not in only:
            continue
        try:
            fn()
            VERDICT[ident] = "holds"
        except CheckFailure as exc:
            VERDICT[ident] = "fails"
            NOTES.append(f"{ident}: {exc}")
        except Exception as exc:  # an implementation error, not a verdict
            VERDICT[ident] = "error"
            ERRORS.append(f"{ident}: {type(exc).__name__}: {exc}")


def main(argv=None):
    global CONTROL
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    run_items(args.only)
    lines = canonical_lines()
    text = "".join(line + "\n" for line in lines)
    digest = hashlib.sha256(text.encode()).hexdigest()
    sys.stdout.write(text)
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    for note in NOTES:
        print(f"# {note}")
    if ERRORS:
        for err in ERRORS:
            print(f"# implementation error: {err}")
        print("RESULT: error")
        return 2
    if args.only:
        bad = [i for i in ORDER if i in args.only and VERDICT.get(i) != "holds"]
        print(f"# focused run of {' '.join(args.only)}; summary hash not compared")
        print("RESULT: fails" if bad else "RESULT: holds")
        return 1 if bad else 0
    bad = [i for i in ORDER if VERDICT.get(i) != "holds"]
    missing = [n for n in VALUE_ORDER if n not in VALUES]
    if bad or missing or PINNED_SUMMARY_SHA256 != digest:
        if bad:
            print(f"# not holding: {' '.join(bad)}")
        if missing:
            print(f"# missing values: {' '.join(missing)}")
        if not bad and not missing:
            print("# summary hash differs from the pinned hash")
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
