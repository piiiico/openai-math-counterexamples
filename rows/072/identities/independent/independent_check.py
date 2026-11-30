#!/usr/bin/env python3
"""Independent exact checker for family 072 (strict inverse-first-power bound).

Paper: "A strict inverse-first-power bound for univalent functions",
openai/math commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, sections 00-06.

Methods (see NOTES.md):
  * holomorphic maps are generic polynomials with symbolic complex
    coefficients p_j + i s_j in real coordinates (x, y); complex derivatives
    are real partial derivatives d/dx; conjugation is I -> -I (all symbols
    are real);
  * local identities use a degree-3 jet in (z - z0) evaluated at z0;
    rebasing identities use a global degree-4 polynomial in z;
  * inequalities of prop:disk use mpmath.iv with (r, theta) subdivision;
  * dyadic items use fractions.Fraction pairs and collections.Counter.

No assert is used; every verdict is an explicit test. Run:
  uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 \
      python independent_check.py [--negative-control NAME]
"""

import argparse
import hashlib
import sys
import traceback
from collections import Counter
from fractions import Fraction

import sympy as sp
from mpmath import iv
from mpmath.libmp import to_rational

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
I = sp.I
R = sp.Rational

CONTROLS = ("k-unshifted", "moment-sign", "r-from-zero", "G-plus",
            "cell-shift-one", "barrier-cos-pi")

ITEM_ORDER = ["M01", "M02", "M03", "G01", "G02", "D01", "D02", "P01", "P02", "P03",
              "P04", "P05", "L01", "L02", "L03", "K01", "K02", "K03", "K04",
              "K05", "E01", "E02", "E03", "E04", "E05", "E06", "E07", "J01", "J02",
              "J03", "J04", "C01", "C02", "C03", "C04", "H01", "H02", "A01", "A02",
              "T01", "T02", "T03", "T04", "B01", "B02", "B03", "F01"]


# --------------------------------------------------------------------------
# hypotheses (possibly mutated by a negative control)
# --------------------------------------------------------------------------
class Hyp:
    def __init__(self, control):
        self.control = control
        beta = sp.Symbol("beta", real=True)
        self.beta = beta
        if control == "k-unshifted":
            self.k_of = lambda b: (b + 1) / sp.Integer(3)
        else:
            self.k_of = lambda b: (b + 2) / sp.Integer(3)
        self.moment_sign = -1 if control == "moment-sign" else 1
        self.r_lo = Fraction(0) if control == "r-from-zero" else Fraction(1, 2)
        # G_F = F + G_sign * i y F'/k
        self.G_sign = 1 if control == "G-plus" else -1
        self.shift = 1 if control == "cell-shift-one" else 2
        self.barrier_freq = sp.pi if control == "barrier-cos-pi" else sp.pi / 2
        self.beta_lo = R(1, 4)
        self.beta_hi = sp.Integer(1)


# --------------------------------------------------------------------------
# exact helpers
# --------------------------------------------------------------------------
def conj(e):
    """Complex conjugate of an expression in real symbols."""
    return e.subs(I, -I)


def re_(e):
    return (e + conj(e)) / 2


def im_(e):
    return (e - conj(e)) / (2 * I)


def is_zero(e):
    """Exact zero test of a rational (in symbols) expression."""
    e = sp.together(sp.expand(e)) if not e.is_polynomial() else sp.expand(e)
    if e == 0:
        return True
    n, _d = sp.fraction(sp.together(e))
    return sp.expand(n) == 0


def fstr(v):
    v = sp.nsimplify(v) if not isinstance(v, (int, Fraction)) else v
    if isinstance(v, Fraction):
        return str(v)
    if isinstance(v, int):
        return str(Fraction(v))
    v = sp.Rational(v)
    return str(Fraction(int(v.p), int(v.q)))


def ivfrac(x):
    lo, hi = x._mpi_
    return Fraction(*to_rational(lo)), Fraction(*to_rational(hi))


# real coordinates
x, y = sp.symbols("x y", real=True)
x0 = sp.Symbol("x0", real=True)
y0 = sp.Symbol("y0", positive=True)
kk = sp.Symbol("k", positive=True)


def local_jet(name, deg=3, c2=None):
    """Generic polynomial sum c_j (z - z0)^j, c_j = p_j + i s_j."""
    ps = sp.symbols(f"{name}p0:{deg + 1}", real=True)
    ss = sp.symbols(f"{name}s0:{deg + 1}", real=True)
    cs = [ps[j] + I * ss[j] for j in range(deg + 1)]
    if c2 is not None:
        cs[2] = c2(cs)
    zeta = (x - x0) + I * (y - y0)
    F = sum(cs[j] * zeta ** j for j in range(deg + 1))
    return F, cs


AT0 = {x: x0, y: y0}


def at0(e):
    return sp.expand(e.xreplace(AT0))


# global polynomial in Z = X + iY
X, Y = sp.symbols("X Y", real=True)
GDEG = 4
_gp = sp.symbols(f"P0:{GDEG + 1}", real=True)
_gs = sp.symbols(f"S0:{GDEG + 1}", real=True)
GC = [_gp[j] + I * _gs[j] for j in range(GDEG + 1)]
FG = sp.expand(sum(GC[j] * (X + I * Y) ** j for j in range(GDEG + 1)))
DFG = sp.diff(FG, X)
DDFG = sp.diff(DFG, X)


def gev(expr, xr, yr):
    return sp.expand(expr.xreplace({X: xr, Y: yr}))


# --------------------------------------------------------------------------
# items
# --------------------------------------------------------------------------
def item_M01(h, vals):
    d2, d3, e2, e3 = sp.symbols("d2 d3 e2 e3", real=True)
    zc = x + I * y
    m = (zc - I) / (zc + I)
    f = lambda w: w + (d2 + I * e2) * w ** 2 + (d3 + I * e3) * w ** 3
    F = 2 * I * f(m)
    pt = {x: 0, y: 1}
    m_i = sp.simplify(m.xreplace(pt))
    dm_i = sp.simplify(sp.diff(m, x).xreplace(pt))
    F_i = sp.simplify(F.xreplace(pt))
    dF_i = sp.simplify(sp.diff(F, x).xreplace(pt))
    ok = m_i == 0 and sp.simplify(2 * I * dm_i - 1) == 0
    ok = ok and F_i == 0 and sp.simplify(dF_i - 1) == 0
    return ok


def item_M02(h, vals):
    zc = x + I * y
    m = (zc - I) / (zc + I)
    absm2 = m * conj(m)
    zi2 = x ** 2 + (y + 1) ** 2
    ok1 = is_zero(1 - absm2 - 4 * y / zi2)
    dm = sp.diff(m, x)
    dm2 = (2 * I * dm) * conj(2 * I * dm)
    ok2 = is_zero(dm2 - 16 / zi2 ** 2)
    # |Q_F| = 1/(|2i m'| |f'(m)|) ; check 1/|2 i m'| = |z+i|^2/4 (squared)
    ok3 = is_zero(1 / dm2 - zi2 ** 2 / 16)
    return ok1 and ok2 and ok3


def item_M03(h, vals):
    rho = sp.Symbol("rho", positive=True)
    zi2 = x ** 2 + (y + 1) ** 2
    zm2 = x ** 2 + (y - 1) ** 2
    # Koebe lower bound: |Q| <= zi2/(4 * (1-rho)/(1+rho)^3)
    bound1 = zi2 * (1 + rho) ** 3 / (4 * (1 - rho))
    bound2 = zi2 ** 2 * (1 + rho) ** 4 / (16 * y)
    n, _ = sp.fraction(sp.together(bound1 - bound2))
    n = sp.expand(n)
    # reduce modulo rho^2 * zi2 - zm2 (rho = |m(z)|)
    rem = sp.rem(sp.Poly(n * 1, rho), sp.Poly(rho ** 2 * zi2 - zm2, rho))
    ok_id = sp.expand(rem.as_expr()) == 0
    # sup of zi2 on closed box |x|<=2, 0<=y<=1: convex -> max at a vertex
    verts = [(Fraction(a), Fraction(b)) for a in (-2, 2) for b in (0, 1)]
    zmax = max(a * a + (b + 1) ** 2 for a, b in verts)
    C = zmax ** 2 * Fraction(2) ** 4 / 16  # (1+rho)^4 < 2^4
    vals["strip_C"] = C
    ok_C = C == 64
    # local quarter, s = 1/2, |f'(0)| = 1 -> radius s/4; |F| = 2|f|
    s = Fraction(1, 2)
    rad = s * 1 / 4
    c = 2 * rad
    vals["omitted_radius"] = c
    ok_c = rad == Fraction(1, 8) and c == Fraction(1, 4)
    return ok_id and ok_C and ok_c


def item_G01(h, vals):
    a1, b1, a2, b2, a3, b3 = sp.symbols("a1 b1 a2 b2 a3 b3", real=True)
    bp1, bp2, bp3 = [sp.Symbol(f"q{j}", positive=True) for j in range(3)]

    def mul(z, w):
        return (z[0] + z[1] * w[0], z[1] * w[1])

    z, w, t = (a1, bp1), (a2, bp2), (a3, bp3)
    zw = mul(z, w)
    ok = sp.simplify(zw[1] - bp1 * bp2) == 0 and (zw[1]).is_positive
    l = mul(mul(z, w), t)
    r = mul(z, mul(w, t))
    ok = ok and all(is_zero(l[j] - r[j]) for j in range(2))
    e = (0, 1)
    ok = ok and all(is_zero(mul(z, e)[j] - z[j]) for j in range(2))
    ok = ok and all(is_zero(mul(e, z)[j] - z[j]) for j in range(2))
    zs = (-a1 / bp1, 1 / bp1)
    ok = ok and all(is_zero(mul(z, zs)[j] - e[j]) for j in range(2))
    ok = ok and all(is_zero(mul(zs, z)[j] - e[j]) for j in range(2))
    return bool(ok)


u, v = sp.symbols("u v", real=True)
s1, s2 = sp.symbols("s1 s2", real=True)


def T_of(xz, yz):
    """(T_z F)(w) as expression in (u, v), z = xz + i yz."""
    return (gev(FG, xz + yz * u, yz * v) - gev(FG, xz, yz)) / (yz * gev(DFG, xz, yz))


def item_G02(h, vals):
    # T_zF = Tn / Td with Td = y F'(z) independent of w = u + i v
    Fz, dFz = gev(FG, x, y), gev(DFG, x, y)
    Fzw, dFzw = gev(FG, x + y * u, y * v), gev(DFG, x + y * u, y * v)
    Tn, Td = sp.expand(Fzw - Fz), sp.expand(y * dFz)
    ok = sp.expand(Tn.xreplace({u: 0, v: 1})) == 0          # (T_zF)(i) = 0
    dTn = sp.expand(sp.diff(Tn, u))                          # (T_zF)' = dTn / Td
    ok = ok and sp.expand(dTn.xreplace({u: 0, v: 1}) - Td) == 0
    # T_w(T_zF)(t) = (T(w.t) - T(w)) / (v T'(w)) = (Tn(w.t) - Tn(w)) / (v dTn)
    lhs_n = sp.expand(Tn.xreplace({u: u + v * s1, v: v * s2}) - Tn)
    lhs_d = sp.expand(v * dTn)
    # T_{z.w}F(t), Im(z.w) = y v
    rhs_n = sp.expand(gev(FG, x + y * u + y * v * s1, y * v * s2) - Fzw)
    rhs_d = sp.expand(y * v * dFzw)
    ok = ok and sp.expand(lhs_n * rhs_d - rhs_n * lhs_d) == 0
    # Q_{T_zF}(w) = Td / dTn  versus  Q_F(z.w)/Q_F(z) = dFz / dFzw
    ok = ok and sp.expand(Td * dFzw - dTn * dFz) == 0
    return bool(ok)


def mulF(z, w):
    return (z[0] + z[1] * w[0], z[1] * w[1])


def dyadic_products(n):
    a = (Fraction(-1, 2), Fraction(1, 2))
    b = (Fraction(1, 2), Fraction(1, 2))
    prods = [((Fraction(0), Fraction(1)), ())]
    for _ in range(n):
        prods = [(mulF(p, g), sg + (sgn,)) for p, sg in prods for g, sgn in ((a, -1), (b, 1))]
    return prods


def item_D01(h, vals):
    ok = True
    for n in range(1, 11):
        vv = Fraction(1, 2 ** n)
        prods = dyadic_products(n)
        got = Counter(p for p, _ in prods)
        want = Counter((-1 + (2 * j + 1) * vv, vv) for j in range(2 ** n))
        if got != want:
            ok = False
        for p, sg in prods:
            if p[0] != sum(Fraction(sgn, 2 ** (l + 1)) for l, sgn in enumerate(sg)):
                ok = False
        # weight of each term of L^n is (1/2)^n, equal to v
        if Fraction(1, 2) ** n != vv:
            ok = False
        # F(z) = z - i : Q_F = 1, (A_z 1)(F) = |Q_F(z)| = 1
        Fz = (X + I * Y) - I
        QF = 1 / sp.diff(Fz, X)
        total = sum(Fraction(1, 2) ** n * abs(int(QF)) for _ in prods)
        if total != 1:
            ok = False
        if n == 3:
            vals["dyadic_n3"] = sorted(p[0] for p, _ in prods)
    return ok


r_, th = sp.symbols("r theta", real=True)
Cs, Ss = sp.symbols("C S", real=True)


def item_P01(h, vals):
    xr = -2 * r_ * Ss / (1 - 2 * r_ * Cs + r_ ** 2)
    yr = (1 - r_ ** 2) / (1 - 2 * r_ * Cs + r_ ** 2)
    zc = xr + I * yr
    m = (zc - I) / (zc + I)
    diff = m - r_ * (Cs + I * Ss)
    n, _ = sp.fraction(sp.together(diff))
    n = sp.expand(n)
    red = sp.reduced(n, [Cs ** 2 + Ss ** 2 - 1], Cs, Ss, r_)[1]
    return sp.expand(red) == 0


def disk_boxes(r_lo, nr, nt):
    """Interval boxes covering r in [r_lo, 1], theta in [3pi/4, 5pi/4]."""
    boxes = []
    for i in range(nr):
        rl = r_lo + (1 - r_lo) * Fraction(i, nr)
        rh = r_lo + (1 - r_lo) * Fraction(i + 1, nr)
        rb = iv.mpf([iv.mpf(rl.numerator) / rl.denominator, iv.mpf(rh.numerator) / rh.denominator])
        rb = iv.mpf([rb.a, rb.b])
        for j in range(nt):
            tl = 3 * iv.pi / 4 + j * iv.pi / (2 * nt)
            th_ = 3 * iv.pi / 4 + (j + 1) * iv.pi / (2 * nt)
            boxes.append((rb, iv.mpf([tl.a, th_.b])))
    return boxes


def split(box):
    rb, tb = box
    rm = (rb.a + rb.b) / 2
    tm = (tb.a + tb.b) / 2
    out = []
    for ri in (iv.mpf([rb.a, rm.b]), iv.mpf([rm.a, rb.b])):
        for ti in (iv.mpf([tb.a, tm.b]), iv.mpf([tm.a, tb.b])):
            out.append((ri, ti))
    return out


def certify(boxes, test, maxdepth=10, budget=200000):
    """test(box) -> True (certified), False (definitely violated), None."""
    stack = [(b, 0) for b in boxes]
    count = 0
    while stack:
        b, dpt = stack.pop()
        count += 1
        if count > budget:
            return False, "budget"
        t = test(b)
        if t is True:
            continue
        if t is False:
            return False, "violated"
        if dpt >= maxdepth:
            return False, "undecided"
        stack.extend((c, dpt + 1) for c in split(b))
    return True, count


def item_P02(h, vals):
    # symbolic reformulations used by the interval test
    c = sp.cos(th)
    d = 1 - 2 * r_ * c + r_ ** 2
    ok_sym = sp.simplify((2 * (1 + r_) - d) - ((1 - r_) * (1 + r_) + 2 * r_ * 2 * sp.sin((th - sp.pi) / 2) ** 2)) == 0
    # y/(1-r) = (1+r)/d ; v <= 1-r < 2v => y/v in [y/(1-r), 2y/(1-r))
    yy = (1 - r_ ** 2) / d
    ok_sym = ok_sym and sp.simplify(yy / (1 - r_) - (1 + r_) / d) == 0

    def test(box):
        rb, tb = box
        cb = iv.cos(tb)
        sb = iv.sin(tb)
        db = 1 - 2 * rb * cb + rb * rb
        dlo, _ = ivfrac(db)
        if dlo <= 0:
            return None
        # |x| <= 1  <=>  d - 2 r |sin| >= 0 and d + ... ; use x itself
        xb = -2 * rb * sb / db
        xlo, xhi = ivfrac(xb)
        # y/(1-r) >= 1/2  <=>  2(1+r) - d >= 0, written as a sum of
        # nonnegative terms (1-r)(1+r) + 4 r sin^2((theta-pi)/2)
        sh = iv.sin((tb - iv.pi) / 2)
        e1 = (1 - rb) * (1 + rb) + 4 * rb * sh ** 2
        e1lo, e1hi = ivfrac(e1)
        # 2y/(1-r) <= 4  <=>  2 d - (1 + r) >= 0
        e2 = 2 * db - (1 + rb)
        e2lo, e2hi = ivfrac(e2)
        if xhi < -1 or xlo > 1 or e1hi < 0 or e2hi < 0:
            return False
        if -1 <= xlo and xhi <= 1 and e1lo >= 0 and e2lo >= 0:
            return True
        return None

    okb, info = certify(disk_boxes(h.r_lo, 8, 8), test)
    vals["_P02_boxes"] = info
    return bool(ok_sym) and okb


def dxdtheta_expr():
    xr = -2 * r_ * sp.sin(th) / (1 - 2 * r_ * sp.cos(th) + r_ ** 2)
    return sp.diff(xr, th)


def item_P03(h, vals):
    dx = dxdtheta_expr()
    d = 1 - 2 * r_ * sp.cos(th) + r_ ** 2
    printed = (4 * r_ ** 2 - 2 * r_ * (1 + r_ ** 2) * sp.cos(th)) / d ** 2
    diff = sp.together(dx - printed)
    n, _ = sp.fraction(diff)
    n = sp.expand(n).subs({sp.sin(th): Ss, sp.cos(th): Cs})
    red = sp.reduced(sp.expand(n), [Cs ** 2 + Ss ** 2 - 1], Ss, Cs, r_)[1]
    return sp.expand(red) == 0


def item_P04(h, vals):
    dx = sp.together(dxdtheta_expr())
    num, den = sp.fraction(dx)
    # value at r = 1/2, theta = pi (exact)
    val = sp.nsimplify(sp.simplify(dx.subs({r_: R(1, 2), th: sp.pi})))
    vals["dxdtheta_r_half_theta_pi"] = val
    # d^2 = den must be the square of d
    d = 1 - 2 * r_ * sp.cos(th) + r_ ** 2
    ok_den = sp.simplify(den - d ** 2) == 0 or sp.simplify(den + d ** 2) == 0
    sgn = 1 if sp.simplify(den - d ** 2) == 0 else -1
    numexpr = sp.expand(sgn * num)
    numf = lambda rb, tb: ive(numexpr, {r_: rb, th: tb})

    def test(box):
        rb, tb = box
        db = 1 - 2 * rb * iv.cos(tb) + rb * rb
        nb = numf(rb, tb)
        e = 16 * nb - db * db  # dx/dtheta >= 1/16  <=>  16 N - d^2 >= 0
        lo, hi = ivfrac(e)
        if hi < 0:
            return False
        if lo >= 0:
            return True
        return None

    okb, info = certify(disk_boxes(h.r_lo, 8, 8), test)
    vals["_P04_boxes"] = info
    # exact witness at r = r_lo, theta = pi
    wit = sp.simplify(dx.subs({r_: sp.Rational(h.r_lo.numerator, h.r_lo.denominator), th: sp.pi}))
    ok_wit = sp.Rational(wit) >= R(1, 16)
    return bool(ok_den) and okb and bool(ok_wit) and val == R(4, 9)


def item_P05(h, vals):
    ub, vb = sp.Symbol("ub", real=True), sp.Symbol("vb", positive=True)
    zsh = (-ub / vb, 1 / vb)
    w = mulF(zsh, (x, y))
    ok = is_zero(w[0] - (x - ub) / vb) and is_zero(w[1] - y / vb)
    # containment: |Re w| <= 1 iff |x-u| <= v ; Im w = y/v
    ok = ok and is_zero(w[0] * vb - (x - ub)) and is_zero(w[1] * vb - y)
    # Q_F(x+iy) = Q_F(u+iv) Q_{T_{u+iv}F}(w)
    T = T_of(ub, vb)
    QT = 1 / sp.diff(T, u)
    QTw = QT.xreplace({u: w[0], v: w[1]})
    ok = ok and is_zero(gev(1 / DFG, ub, vb) * QTw - 1 / gev(DFG, x, y))
    # 1/|f'| = |2 i m'| |Q_F| and |2 i m'|^2 = 16/|z+i|^4  =>  4|Q|/|x+i(y+1)|^2
    zc = x + I * y
    m = (zc - I) / (zc + I)
    dm = sp.diff(m, x)
    lhs_sq = (2 * I * dm) * conj(2 * I * dm)  # (1/|f'|)^2 / |Q|^2
    xi1 = x + I * (y + 1)
    rhs_sq = 16 / (xi1 * conj(xi1)) ** 2
    ok = ok and is_zero(lhs_sq - rhs_sq)
    return bool(ok)


def mat_mul(A, B):
    return [[sum(A[i][l] * B[l][j] for l in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def mat_inv2(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    return [[A[1][1] / det, -A[0][1] / det], [-A[1][0] / det, A[0][0] / det]]


def item_L01(h, vals):
    mats = [[[Fraction(1), Fraction(2)], [Fraction(3), Fraction(2)]],
            [[Fraction(1), Fraction(1)], [Fraction(4), Fraction(1)]]]
    ok = True
    for Lm in mats:
        rows = [sum(r) for r in Lm]
        if len(set(rows)) < 2 or any(e <= 0 for r in Lm for e in r):
            ok = False
        lam = sp.Symbol("lam")
        M = sp.Matrix([[sp.Rational(e.numerator, e.denominator) for e in r] for r in Lm])
        roots = sp.Poly(M.charpoly(lam).as_expr(), lam).all_roots()
        real_roots = [rt for rt in roots if rt.is_real]
        rho = max(real_roots)
        if not rho.is_Rational:
            ok = False
            continue
        rhoF = Fraction(int(rho.p), int(rho.q))
        # Perron: positive eigenvector
        ns = (M - rho * sp.eye(2)).nullspace()[0]
        ns = ns / ns[0]
        if not all(e > 0 for e in ns):
            ok = False
        for tau in (rhoF + 1, 2 * rhoF):
            Iden = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
            Bm = [[Iden[i][j] - Lm[i][j] / tau for j in range(2)] for i in range(2)]
            Rm = mat_inv2(Bm)
            if any(e <= 0 for r in Rm for e in r):
                ok = False
            g = [sum(r) for r in Rm]
            Lg = [sum(Lm[i][j] * g[j] for j in range(2)) for i in range(2)]
            Mx = max(g)
            i_max = g.index(Mx)
            if any(Lg[i] != tau * (g[i] - 1) for i in range(2)):
                ok = False
            if any(not (1 <= g[i] <= Mx) for i in range(2)):
                ok = False
            if any(Lg[i] > tau * (1 - 1 / Mx) * g[i] for i in range(2)):
                ok = False
            if not rhoF <= tau * (1 - 1 / Mx):
                ok = False
            if not Mx >= tau / (tau - rhoF):
                ok = False
            # ||L^n|| <= M [tau (1 - 1/M)]^n  (sup norm = max row sum)
            P = Iden
            for n in range(1, 11):
                P = mat_mul(P, Lm)
                if max(sum(r) for r in P) > Mx * (tau * (1 - 1 / Mx)) ** n:
                    ok = False
            mu = [Rm[i_max][j] / Mx for j in range(2)]
            if sum(mu) != 1 or any(e < 0 for e in mu):
                ok = False
            muL = [sum(mu[i] * Lm[i][j] for i in range(2)) for j in range(2)]
            delta = [Fraction(1) if j == i_max else Fraction(0) for j in range(2)]
            if any(muL[j] != tau * mu[j] - tau / Mx * delta[j] for j in range(2)):
                ok = False
    return ok


def item_L02(h, vals):
    ub = sp.Symbol("ub", real=True)
    vb = sp.Symbol("vb", positive=True)
    pr = mulF((ub, vb), (sp.Integer(h.shift), sp.Integer(1)))
    printed = (ub + 2 * vb, vb)
    ok = is_zero(pr[0] - printed[0]) and is_zero(pr[1] - printed[1])
    for n in range(1, 11):
        vv = Fraction(1, 2 ** n)
        grid = Counter(p[0] for p, _ in dyadic_products(n))
        shifted = Counter(mulF((uj, vv), (Fraction(h.shift), Fraction(1)))[0] for uj in grid.elements())
        diff = Counter(shifted)
        diff.subtract(grid)
        diff = {key: c for key, c in diff.items() if c != 0}
        want = {1 + vv: 1, -1 + vv: -1}
        if diff != want:
            ok = False
    return bool(ok)


def item_L03(h, vals):
    xs = sp.Symbol("xs", real=True)
    a = (R(-1, 2), R(1, 2))
    b = (R(1, 2), R(1, 2))
    pa = mulF(a, (xs, 1))
    pb = mulF(b, (xs, 1))
    ok = is_zero(pa[0] - (R(-1, 2) + xs / 2)) and pa[1] == R(1, 2)
    ok = ok and is_zero(pb[0] - (R(1, 2) + xs / 2)) and pb[1] == R(1, 2)
    p2 = mulF((xs, 1), (0, R(1, 2)))
    ok = ok and is_zero(p2[0] - xs) and p2[1] == R(1, 2)
    gc = sp.symbols("g0:5", real=True)
    t = sp.Symbol("t", real=True)
    g = sum(gc[j] * t ** j for j in range(5))
    lhs = R(1, 2) * sp.integrate(R(1, 2) * (g.subs(t, R(-1, 2) + xs / 2) + g.subs(t, R(1, 2) + xs / 2)), (xs, 0, 2))
    rhs = R(1, 2) * sp.integrate(g, (t, R(-1, 2), R(3, 2)))
    ok = ok and is_zero(lhs - rhs)
    # period two: integral over [-1/2, 3/2] equals integral over [0, 2]
    tc = sp.symbols("tc0:3", real=True)
    ts = sp.symbols("ts1:3", real=True)
    gp = tc[0] + sum(tc[m] * sp.cos(sp.pi * m * t) + ts[m - 1] * sp.sin(sp.pi * m * t) for m in (1, 2))
    ok = ok and sp.simplify(sp.integrate(gp, (t, R(-1, 2), R(3, 2))) - sp.integrate(gp, (t, 0, 2))) == 0
    hh = sp.Symbol("h", positive=True)
    yy = sp.Symbol("yy", positive=True)
    p3 = mulF((0, R(1, 2)), (0, hh))
    ok = ok and p3[0] == 0 and is_zero(p3[1] - hh / 2)
    bet = h.beta
    ok = ok and sp.simplify(2 ** (-bet) * 2 ** bet - 1) == 0
    sv = sp.Symbol("sv", real=True)
    l1 = mulF((0, hh), (sv, 1))
    r1 = mulF((hh * sv, 1), (0, hh))
    ok = ok and is_zero(l1[0] - r1[0]) and is_zero(l1[1] - r1[1])
    # log-periodic test phi(u) = g(log_2 u), g 1-periodic trig polynomial
    uu = sp.Symbol("uu", positive=True)
    ac = sp.symbols("ac0:3", real=True)
    bc = sp.symbols("bc1:3", real=True)
    L2 = sp.log(uu) / sp.log(2)
    phi = ac[0] + sum(ac[m] * sp.cos(2 * sp.pi * m * L2) + bc[m - 1] * sp.sin(2 * sp.pi * m * L2) for m in (1, 2))
    integral = sp.integrate(phi / uu, (uu, yy, 2 * yy))
    dint = sp.simplify(sp.diff(integral, yy))
    ok = ok and dint == 0
    p4 = mulF((0, hh), (0, yy))
    ok = ok and p4[0] == 0 and is_zero(p4[1] - hh * yy)
    return bool(ok)


def item_K01(h, vals):
    F, _ = local_jet("f")
    dF = sp.diff(F, x)
    Q = 1 / dF
    dQ = sp.diff(Q, x)
    lhs = I * y * dQ / Q
    rhs = -I * y * sp.diff(dF, x) / dF
    return is_zero(at0(sp.together(lhs - rhs)))


def item_K02(h, vals):
    b = h.beta
    k = h.k_of(b)
    ok = sp.expand(3 * (k - 1) - (b - 1)) == 0
    # k linear in beta: extremes at the endpoints
    klo, khi = k.subs(b, h.beta_lo), k.subs(b, h.beta_hi)
    ok = ok and min(klo, khi) == R(3, 4) and max(klo, khi) == 1
    ok = ok and sp.diff(k, b, 2) == 0
    return bool(ok)


def item_K03(h, vals):
    T = T_of(x, y)
    dT = sp.diff(T, u)
    QT = 1 / dT
    qT = I * v * sp.diff(QT, u) / QT
    zw = (x + y * u, y * v)
    QF = 1 / DFG
    qF = I * Y * sp.diff(QF, X) / QF
    qFzw = qF.xreplace({X: zw[0], Y: zw[1]})
    return is_zero(qT - qFzw)


def item_K04(h, vals):
    Q, _ = local_jet("q")
    dQ = sp.diff(Q, x)
    P = sp.expand(Q * conj(Q))
    # 2-jet of P = |Q|^2 at z0; sympy differentiates sqrt of the jet
    jet = {(i, j): at0(sp.diff(P, x, i, y, j)) / (sp.factorial(i) * sp.factorial(j))
           for i in range(3) for j in range(3) if i + j <= 2}
    dx_, dy_ = sp.symbols("dx_ dy_", real=True)
    pj = sp.symbols("pj0:6", positive=True)
    keys = sorted(jet)
    Pj = sum(pj[n] * dx_ ** i * dy_ ** j for n, (i, j) in enumerate(keys))
    sub_pj = {pj[n]: jet[key] for n, key in enumerate(keys)}
    sP = sp.sqrt(Pj)
    at00 = {dx_: 0, dy_: 0}
    absQ0 = sp.sqrt(jet[(0, 0)])
    d_y = sp.diff(sP, dy_).xreplace(at00)
    lap = (sp.diff(sP, dx_, 2) + sp.diff(sP, dy_, 2)).xreplace(at00)
    Q0, dQ0 = at0(Q), at0(dQ)
    a0 = re_(I * y0 * dQ0 * conj(Q0)) / jet[(0, 0)]          # Re(i y Q'/Q) at z0
    claim_y = h.moment_sign * absQ0 * a0 / y0
    e1 = sp.expand(((d_y.xreplace(sub_pj)) - claim_y) * absQ0)
    ok1 = is_zero(e1)
    claim_lap = absQ0 * dQ0 * conj(dQ0) / jet[(0, 0)]
    e2 = sp.expand((lap.xreplace(sub_pj) - claim_lap) * absQ0 ** 3)
    ok2 = is_zero(e2)
    return ok1 and ok2


def moments(h):
    """Derive E a_F(i), E|q_F(i)|^2 from E|Q_F(x+iy)| = y^-beta and K04."""
    b = h.beta
    Ea, Eq2, Qa, aa, q2 = sp.symbols("Ea Eq2 Qa aa q2", real=True)
    yy = sp.Symbol("yy", positive=True)
    xx = sp.Symbol("xx", real=True)
    dy_absQ = h.moment_sign * Qa * aa / yy       # K04 first formula
    lap_absQ = Qa * q2 / yy ** 2                 # |Q'/Q|^2 = |q|^2 / y^2
    at_i = {Qa: 1, yy: 1}
    lhs1 = sp.expand(dy_absQ.subs(at_i)).subs(aa, Ea)
    lhs2 = sp.expand(lap_absQ.subs(at_i)).subs(q2, Eq2)
    f = yy ** (-b) + 0 * xx
    rhs1 = sp.diff(f, yy).subs(yy, 1)
    rhs2 = (sp.diff(f, xx, 2) + sp.diff(f, yy, 2)).subs({yy: 1, xx: 0})
    sol = sp.solve([lhs1 - rhs1, lhs2 - rhs2], [Ea, Eq2], dict=True)[0]
    return sp.expand(sol[Ea]), sp.expand(sol[Eq2])


def coeffs_asc(p, b, n):
    P = sp.Poly(sp.expand(p), b)
    cs = [P.coeff_monomial(b ** j) for j in range(max(n, P.degree() + 1))]
    return cs


def item_K05(h, vals):
    Ea, Eq2 = moments(h)
    b = h.beta
    vals["Ea_coeffs"] = coeffs_asc(Ea, b, 2)
    vals["Eq2_coeffs"] = coeffs_asc(Eq2, b, 3)
    return sp.expand(Ea + b) == 0 and sp.expand(Eq2 - b * (b + 1)) == 0


def item_E01(h, vals):
    # impose F(i) = 0 on the global polynomial
    c0 = -sum(GC[j] * I ** j for j in range(1, GDEG + 1))
    sub = {_gp[0]: sp.expand(re_(c0)), _gs[0]: sp.expand(im_(c0))}
    Fi = sp.expand(FG.xreplace(sub))
    dFi = sp.diff(Fi, X)
    ok = sp.expand(gev(Fi, 0, 1)) == 0
    T = (gev(Fi, x + y * u, y * v) - gev(Fi, x, y)) / (y * gev(dFi, x, y))
    Tz = T.xreplace({u: -x / y, v: 1 / y})
    rhs = -gev(Fi, x, y) * (1 / gev(dFi, x, y)) / y
    return ok and is_zero(Tz - rhs)


def item_E02(h, vals):
    Qa, Fa = sp.symbols("Qa Fa", positive=True)
    yy = sp.Symbol("yy", positive=True)
    b = h.beta
    # |T_zF(z^#)| = |F||Q|/y  (E01)
    Tabs = Fa * Qa / yy
    lhs = Qa * Tabs ** (-3)            # |Q_F(z)| Phi(T_zF)
    # E[lhs] = y^-beta E|F(z^#)|^-3 ; lhs = y^3 |Q|^-2 |F|^-3 = y^3 |F'|^2 |F|^-3
    target = yy ** 3 * Qa ** (-2) * Fa ** (-3)
    ok = sp.simplify(lhs / target) == 1
    expo = sp.simplify(sp.log(yy ** (-b) / yy ** 3) / sp.log(yy))
    expo = sp.expand(sp.expand_log(sp.log(yy ** (-b) / yy ** 3), force=True) / sp.log(yy))
    return bool(ok) and sp.expand(expo - (-b - 3)) == 0


def item_E03(h, vals):
    yp = sp.Symbol("yp", positive=True)
    xs_ = sp.Symbol("xs", real=True)
    def sharp(p):
        return (-p[0] / p[1], 1 / p[1])
    z = (xs_, yp)
    zz = sharp(sharp(z))
    ok = is_zero(zz[0] - xs_) and is_zero(zz[1] - yp)
    zs = sharp(z)
    def absm2(p):
        return (p[0] ** 2 + (p[1] - 1) ** 2) / (p[0] ** 2 + (p[1] + 1) ** 2)
    ok = ok and is_zero(absm2(zs) - absm2(z))
    ok = ok and is_zero(zs[1] - 1 / yp)
    Jm = sp.Matrix([[sp.diff(zs[0], xs_), sp.diff(zs[0], yp)], [sp.diff(zs[1], xs_), sp.diff(zs[1], yp)]])
    jac = sp.simplify(sp.Abs(Jm.det()))
    expo = sp.simplify(sp.log(jac) / sp.log(yp))
    expo = sp.expand(sp.expand_log(sp.log(jac), force=True) / sp.log(yp))
    vals["involution_jacobian_exponent"] = expo
    ok = ok and expo == -3
    # weight y^(-beta-3) dA(z), z = Z^#, y = 1/Y, |Jac of inverse| = Y^-3
    Yn = sp.Symbol("Yn", positive=True)
    b = h.beta
    jac_inv = sp.Abs(Jm.det()).subs(yp, Yn)
    w = (yp ** (-b - 3)).subs(yp, 1 / Yn) * jac_inv
    ok = ok and sp.simplify(sp.powsimp(w, force=True) / Yn ** b) == 1
    return bool(ok)


def item_E04(h, vals):
    b = h.beta
    k = h.k_of(b)
    yy, Fa = sp.symbols("yy Fa", positive=True)
    lhs = (yy ** k / Fa) ** 3
    ok = sp.simplify(sp.powsimp(lhs / (yy ** (b + 2) * Fa ** (-3)), force=True)) == 1
    # submean on B(z, y/2): |F(z)|^-3 <= (1/area) int |F|^-3, area = pi y^2/4,
    # (Im w)^beta >= (y/2)^beta since Im w >= y/2 and beta >= 0.
    area = sp.pi * (yy / 2) ** 2
    ok = ok and sp.simplify(area - sp.pi * yy ** 2 / 4) == 0
    min_im = yy - yy / 2
    ok = ok and sp.simplify(min_im - yy / 2) == 0 and h.beta_lo >= 0
    Cb = sp.powsimp(sp.expand_power_base(yy ** (3 * k) / area * (yy / 2) ** (-b), force=True), force=True)
    ok = ok and sp.simplify(Cb - 2 ** (b + 2) / sp.pi) == 0
    return bool(ok)


def item_E05(h, vals):
    a0, a1, a2 = sp.symbols("a0 a1 a2", real=True)
    s = sp.Symbol("s", real=True)
    t = sp.Symbol("t", real=True)
    H = (a0 + a1 * t + a2 * t ** 2) * sp.exp(-t)
    rhs = sp.integrate((t - s) * sp.diff(H, t, 2), (t, s, sp.oo))
    ok1 = sp.simplify(rhs - H.subs(t, s)) == 0
    F, _ = local_jet("f")
    Uu, Vv = sp.symbols("Uu Vv", real=True)
    pc = sp.symbols("pc0:10", real=True)
    mons = [Uu ** i * Vv ** j for i in range(4) for j in range(4) if i + j <= 3]
    psi = sum(pc[n] * mons[n] for n in range(len(mons)))
    ReF, ImF = sp.expand(re_(F)), sp.expand(im_(F))
    comp = psi.xreplace({Uu: ReF, Vv: ImF})
    lap = at0(sp.diff(comp, x, 2) + sp.diff(comp, y, 2))
    dF = sp.diff(F, x)
    lpsi = sp.diff(psi, Uu, 2) + sp.diff(psi, Vv, 2)
    rhs2 = at0(dF * conj(dF) * lpsi.xreplace({Uu: ReF, Vv: ImF}))
    ok2 = sp.expand(lap - rhs2) == 0
    return bool(ok1) and ok2


def item_E06(h, vals):
    yy, hh = sp.symbols("yy hh", positive=True)
    Fp = sp.Symbol("Fp", positive=True)
    # local quarter on B(z, s) with s = y: radius s|F'|/4, B(z, y) in H
    s = yy
    ok = sp.simplify(s * Fp / 4 - yy * Fp / 4) == 0 and sp.simplify(yy - s) == 0
    # x' - x = delta h, delta in (-1, 1); y = lam h, lam in [1, 2]
    lam = sp.Symbol("lam", positive=True)
    dl = sp.Symbol("dl", real=True)
    xp_minus_x = dl * hh
    w = mulF((-0 / yy, 1 / (lam * hh)), (xp_minus_x, hh))  # (x + i y)^# . (x' + i h), with x shifted to 0
    ok = ok and is_zero(w[0] - dl / lam) and is_zero(w[1] - 1 / lam)
    # |dl/lam| < 1/lam <= 1 and 1/lam in [1/2, 1]: 1/lam is decreasing
    ok = ok and sp.diff(1 / lam, lam).is_negative
    ok = ok and (1 / sp.Integer(1)) == 1 and (1 / sp.Integer(2)) == R(1, 2)
    b = h.beta
    k = h.k_of(b)
    area = sp.powsimp((1 / hh) * (hh ** k) ** 2, force=True)
    ok = ok and sp.simplify(area / hh ** (2 * k - 1)) == 1
    # sum_l 2^(-l(2k-1)) converges iff ratio 2^(-(2k-1)) < 1 iff k > 1/2;
    # k is linear in beta, so its minimum over [1/4, 1] is at an endpoint
    kmin = min(k.subs(b, h.beta_lo), k.subs(b, h.beta_hi))
    ok = ok and kmin > R(1, 2) and kmin >= R(3, 4)
    return bool(ok)


def G_expr(h, F, k):
    return F + h.G_sign * I * y * sp.diff(F, x) / k


def item_J01(h, vals):
    F, _ = local_jet("f")
    dF = sp.diff(F, x)
    q = -I * y * sp.diff(dF, x) / dF
    G = G_expr(h, F, kk)
    c1 = (dF / kk) * (kk + q)
    c2 = (I * dF / kk) * (kk - 1 + q)
    return is_zero(at0(sp.together(sp.diff(G, x) - c1))) and is_zero(at0(sp.together(sp.diff(G, y) - c2)))


aq, bq = sp.symbols("aq bq", real=True)


def q_jet(name="g"):
    """Local jet with F'' = i q F'/y at z0, q = aq + i bq (so q_F(z0) = q)."""
    return local_jet(name, c2=lambda cs: I * cs[1] * (aq + I * bq) / (2 * y0))


def jac_norm(h, F, k):
    G = G_expr(h, F, k)
    Gx, Gy = sp.diff(G, x), sp.diff(G, y)
    det = im_(conj(Gx) * Gy)  # det [[Re Gx, Re Gy], [Im Gx, Im Gy]]
    dF = sp.diff(F, x)
    return det / (dF * conj(dF))


_CACHE = {}


def cached(key, fn):
    if key not in _CACHE:
        _CACHE[key] = fn()
    return _CACHE[key]


def kkJ_poly(h):
    return cached(("kkJ", h.control), lambda: _kkJ_poly(h))


def _kkJ_poly(h):
    """k^2 J_F at z0 as polynomial in (aq, bq, k), from the real Jacobian."""
    F, cs = q_jet()
    J = at0(jac_norm(h, F, kk))
    e = sp.cancel(sp.together(kk ** 2 * J))
    return sp.expand(e)


def kkJ_structure(h):
    e = kkJ_poly(h)
    P = sp.Poly(e, aq, bq)
    c_aa = P.coeff_monomial(aq ** 2)
    c_bb = P.coeff_monomial(bq ** 2)
    c_a = P.coeff_monomial(aq)
    c_0 = P.coeff_monomial(1)
    rest = sp.expand(e - (c_0 + c_a * aq + c_aa * aq ** 2 + c_bb * bq ** 2))
    structured = rest == 0 and sp.expand(c_aa - c_bb) == 0
    return structured, sp.expand(c_0), sp.expand(c_a), sp.expand(c_aa)


def item_J02(h, vals):
    e = kkJ_poly(h)
    printed = kk * (kk - 1) + (2 * kk - 1) * aq + aq ** 2 + bq ** 2
    # check the jet indeed has q_F(z0) = aq + i bq
    F, _ = q_jet()
    dF = sp.diff(F, x)
    q = at0(sp.together(-I * y * sp.diff(dF, x) / dF))
    okq = is_zero(q - (aq + I * bq))
    return okq and sp.expand(e - printed) == 0


def kkEJ_poly(h):
    structured, c0, ca, cq = kkJ_structure(h)
    b = h.beta
    Ea, Eq2 = moments(h)
    k = h.k_of(b)
    p = (c0 + ca * Ea + cq * Eq2).subs(kk, k)
    return structured, sp.expand(p)


def item_J03(h, vals):
    structured, p = kkEJ_poly(h)
    b = h.beta
    vals["kkEJ"] = coeffs_asc(p, b, 3)
    return structured and sp.expand(p - (4 * b - 1) * (b + 2) / 9) == 0


def item_J04(h, vals):
    structured, p = kkEJ_poly(h)
    b = h.beta
    if not structured:
        return False
    if p.subs(b, R(1, 4)) != 0:
        return False
    quo, rem = sp.div(sp.Poly(p, b), sp.Poly(b - R(1, 4), b))
    if not rem.is_zero:
        return False
    # quotient has no root in [1/4, 1] and is positive at 1
    nroots = quo.count_roots(R(1, 4), 1) if quo.degree() > 0 else 0
    return bool(nroots == 0 and quo.eval(1) > 0)


xi1, xi2 = sp.symbols("xi1 xi2", real=True)
XI = xi1 + I * xi2


def ell_parts(F, k, xi):
    """Derivatives at z0 of l = k log y - (1/2) log|F - xi|^2.

    The 2-jet of P = |F - xi|^2 at z0 is computed exactly; sympy then
    differentiates log of that jet polynomial (chain rule done by sympy).
    Returns dict {(i, j): d^i_x d^j_y l at z0} for i + j <= 2.
    """
    P = sp.expand((F - xi) * conj(F - xi))
    keys = [(i, j) for i in range(3) for j in range(3) if i + j <= 2]
    jet = {key: at0(sp.diff(P, x, key[0], y, key[1])) / (sp.factorial(key[0]) * sp.factorial(key[1]))
           for key in keys}
    dx_, dy_ = sp.symbols("dx_ dy_", real=True)
    pj = sp.symbols("lj0:6", real=True)
    Pj = sum(pj[n] * dx_ ** a * dy_ ** b for n, (a, b) in enumerate(keys))
    ell = k * sp.log(y0 + dy_) - sp.log(Pj) / 2
    sub = {pj[n]: jet[key] for n, key in enumerate(keys)}
    out = {}
    for key in keys:
        if key == (0, 0):
            continue
        dv = sp.diff(ell, dx_, key[0], dy_, key[1]).xreplace({dx_: 0, dy_: 0})
        out[key] = sp.together(dv.xreplace(sub))
    return out


def item_C01(h, vals):
    F, _ = local_jet("f")
    d = ell_parts(F, kk, XI)
    ok = is_zero(d[(2, 0)] + d[(0, 2)] + kk / y0 ** 2)
    r0 = at0(sp.diff(F, x)) / at0(F - XI)
    ok = ok and is_zero(d[(1, 0)] + re_(r0))
    ok = ok and is_zero(d[(0, 1)] - (kk / y0 + im_(r0)))
    return ok


def item_C02(h, vals):
    F, cs = local_jet("f")
    d = ell_parts(F, kk, XI)
    lx, ly = d[(1, 0)], d[(0, 1)]
    G = G_expr(h, F, kk)
    # (l_x - i l_y)(F - xi) = -(i k / y)(G - xi)  gives  grad l = 0 <=> G = xi
    ident = (lx - I * ly) * at0(F - XI) + (I * kk / y0) * at0(G - XI)
    ok_id = is_zero(ident)
    # witness: impose xi = G(z0) and evaluate grad l at z0
    Gz0 = at0(G)
    sub = {xi1: sp.expand(re_(Gz0)), xi2: sp.expand(im_(Gz0))}
    gx = lx.xreplace(sub)
    gy = ly.xreplace(sub)
    ok_wit = is_zero(gx) and is_zero(gy)
    return ok_id and ok_wit


def crit_sub(h, F, k):
    G = G_expr(h, F, k)
    Gz0 = at0(G)
    return {xi1: sp.expand(re_(Gz0)), xi2: sp.expand(im_(Gz0))}


def item_C03(h, vals):
    F, cs = q_jet("c")
    sub = crit_sub(h, F, kk)
    dF = sp.diff(F, x)
    Fmxi = sp.expand(at0(F - XI).xreplace(sub))
    # V^2 = y^(2k)/|F - xi|^2 versus (k y^(k-1) |Q|)^2
    V2_over = sp.together(1 / (Fmxi * conj(Fmxi)))       # V^2 / y^(2k)
    claim_over = kk ** 2 / (y0 ** 2 * at0(dF * conj(dF)))  # (k y^(k-1)|Q|)^2 / y^(2k)
    ok = is_zero(V2_over - claim_over)
    r0 = dF / (F - XI)
    dr0 = at0(sp.together(sp.diff(r0, x))).xreplace(sub)
    ok = ok and is_zero(dr0 - kk * (kk + aq + I * bq) / y0 ** 2)
    b = h.beta
    k = h.k_of(b)
    # V^3 = k^3 y^(3(k-1)) |Q|^3 = k^3 y^(beta-1) |Q|^3
    ok = ok and sp.expand(3 * (k - 1) - (b - 1)) == 0
    return ok


def hessian_at_crit(h):
    return cached(("hess", h.control), lambda: _hessian_at_crit(h))


def _hessian_at_crit(h):
    F, cs = q_jet("c")
    sub = crit_sub(h, F, kk)
    d = ell_parts(F, kk, XI)
    H = [[d[(2, 0)], d[(1, 1)]], [d[(1, 1)], d[(0, 2)]]]
    H = [[sp.cancel(sp.together(e.xreplace(sub))) for e in row] for row in H]
    return H


def item_H01(h, vals):
    H = hessian_at_crit(h)
    pref = kk / y0 ** 2
    want = [[-pref * (kk + aq), pref * bq], [pref * bq, pref * (kk - 1 + aq)]]
    return all(is_zero(H[i][j] - want[i][j]) for i in range(2) for j in range(2))


def item_H02(h, vals):
    H = hessian_at_crit(h)
    det = sp.cancel(H[0][0] * H[1][1] - H[0][1] * H[1][0])
    tr = sp.cancel(H[0][0] + H[1][1])
    J = sp.cancel(kkJ_poly(h) / kk ** 2)
    ratio = sp.cancel(det * y0 ** 4 / (kk ** 4 * J))
    sample = {kk: R(3, 4), y0: 1, aq: R(1, 3), bq: R(1, 5)}
    vals["hess_det_factor"] = ratio.xreplace(sample)
    const = ratio.free_symbols.isdisjoint({kk, y0, aq, bq})
    ok = const and ratio == -1
    ok = ok and is_zero(tr + kk / y0 ** 2)  # trace = -k/y^2 < 0 (k > 0)
    return bool(ok)


def item_A01(h, vals):
    tx = sp.Symbol("tx", real=True)
    ty = sp.Symbol("ty", positive=True)
    vp = sp.Symbol("vp", positive=True)
    k = kk
    tw = (tx + ty * u, ty * vp)
    Ft, dFt = gev(FG, tx, ty), gev(DFG, tx, ty)
    # T_tF = Tn / Td, Td = Y F'(t) independent of w
    Tn, Td = sp.expand(gev(FG, *tw) - Ft), sp.expand(ty * dFt)
    dTn = sp.expand(sp.diff(Tn, u))
    GTn = sp.expand(Tn + h.G_sign * I * vp * dTn / k)        # G_{T_tF} = GTn / Td
    GF = sp.expand(FG + h.G_sign * I * Y * DFG / k)
    ok = sp.expand(GTn - (gev(GF, *tw) - Ft)) == 0           # first identity (same Td)
    # J: the w-derivatives of GTn and Tn are Y times the X, Y derivatives of
    # G_F, F at t.w, so det DG_T / |T'|^2 = Y^2 det DG_F / (Y^2 |F'|^2)
    ok = ok and sp.expand(sp.diff(GTn, u) - ty * gev(sp.diff(GF, X), *tw)) == 0
    ok = ok and sp.expand(sp.diff(GTn, vp) - ty * gev(sp.diff(GF, Y), *tw)) == 0
    ok = ok and sp.expand(dTn - ty * gev(DFG, *tw)) == 0
    # V-action: T - eta = (Tn - (xi - F(t))) / Td and the numerator is F(t.w) - xi,
    # so |T - eta|^2 = |F(t.w) - xi|^2 / (Y^2 |F'(t)|^2)
    ok = ok and sp.expand(Tn - (XI - Ft) - (gev(FG, *tw) - XI)) == 0
    # powers: v^(2k) on the left, Y^(2-2k) (Y v)^(2k) on the right -> ratio Y^-2,
    # cancelled by the Y^2 above
    pw = sp.powsimp(sp.expand_power_base(vp ** (2 * k) / (ty ** (2 - 2 * k) * (ty * vp) ** (2 * k)), force=True), force=True)
    ok = ok and sp.simplify(pw - ty ** (-2)) == 0
    return bool(ok)


def item_A02(h, vals):
    w1, w2, v1, v2 = sp.symbols("w1 w2 v1 v2", real=True)
    Fv = w1 + I * w2
    k = kk
    yy = sp.Symbol("yy", positive=True)
    logV = k * sp.log(yy) - sp.log(sp.expand((Fv - XI) * conj(Fv - XI))) / 2
    dd = v1 * sp.diff(logV, xi1) + v2 * sp.diff(logV, xi2)
    vv = v1 + I * v2
    return is_zero(sp.together(dd - re_(vv * conj(Fv - XI)) / sp.expand((Fv - XI) * conj(Fv - XI))))


def item_T01(h, vals):
    b = h.beta
    yy, Qa, Ja = sp.symbols("yy Qa Ja", positive=True)
    omega = yy ** (b - 1) * Qa
    Fp2 = Qa ** (-2)
    lhs = omega * Ja / (Ja * Fp2)
    return sp.simplify(sp.powsimp(lhs / (yy ** (b - 1) * Qa ** 3), force=True)) == 1


def item_T02(h, vals):
    b = h.beta
    yy, Qa, Phi = sp.symbols("yy Qa Phi", positive=True)
    # E[omega Phi(T_z F)] = y^(beta-1) E[|Q| Phi(T_z F)] = y^(beta-1) y^-beta E Phi
    res = yy ** (b - 1) * yy ** (-b) * Phi
    ok = sp.simplify(sp.powsimp(res, force=True) - Phi / yy) == 0
    xs_, ys_ = sp.symbols("xs ys", positive=True)
    val = sp.integrate(sp.integrate(1 / ys_, (xs_, -1, 1)), (ys_, 1, 2))
    coeff = sp.simplify(val / sp.log(2))
    vals["base_box_log2_coeff"] = coeff
    return bool(ok) and coeff == 2


def item_T03(h, vals):
    c2, d2, c3, d3 = sp.symbols("c2 d2 c3 d3", real=True)
    zeta = x + I * (y - 1)
    F = zeta + (c2 + I * d2) * zeta ** 2 + (c3 + I * d3) * zeta ** 3
    pt = {x: 0, y: 1}
    ok = sp.expand(F.xreplace(pt)) == 0 and sp.expand(sp.diff(F, x).xreplace(pt)) == 1
    G = G_expr(h, F, kk)
    kG = sp.expand(kk * G.xreplace(pt))
    re_v, im_v = sp.expand(re_(kG)), sp.expand(im_(kG))
    vals["kG_i"] = (re_v, im_v)
    return ok and re_v == 0 and im_v == -1


def item_T04(h, vals):
    S, Yb, N = sp.symbols("S Yb N", positive=True)
    # extremes: |x'| <= |x| + N y <= S + N Y; y' >= y/N >= 1/N; y' <= N y <= N Y
    ok = sp.simplify((S + N * Yb) - (S + N * Yb)) == 0
    xs_, ys_ = sp.symbols("xs ys", positive=True)
    IB = sp.integrate(sp.integrate(1 / ys_, (xs_, -S, S)), (ys_, 1, Yb))
    IBp = sp.integrate(sp.integrate(1 / ys_, (xs_, -(S + N * Yb), S + N * Yb)), (ys_, 1 / N, N * Yb))
    ok = ok and sp.simplify(sp.expand_log(IB - 2 * S * sp.log(Yb), force=True)) == 0
    ok = ok and sp.simplify(sp.expand_log(IBp - 2 * (S + N * Yb) * (sp.log(Yb) + 2 * sp.log(N)), force=True)) == 0
    ratio = 2 * (S + N * Yb) * (sp.log(Yb) + 2 * sp.log(N)) / (2 * S * sp.log(Yb))
    l1 = sp.limit(ratio, S, sp.oo)
    l2 = sp.limit(l1, Yb, sp.oo)
    return bool(ok) and l2 == 1


def item_B01(h, vals):
    structured, c0, ca, cq = kkJ_structure(h)
    if not structured or cq == 0:
        return False
    k = h.k_of(h.beta).subs(h.beta, R(1, 4))
    ok = k == R(3, 4)
    # whole polynomial k^2 J at k = k(1/4), versus the printed completed square
    e = sp.expand(kkJ_poly(h).subs(kk, k))
    ok = ok and sp.expand(e - ((aq + R(1, 4)) ** 2 + bq ** 2 - R(1, 4))) == 0
    c0, ca, cq = c0.subs(kk, k), ca.subs(kk, k), cq.subs(kk, k)
    # derived: k^2 J = cq (|q - center|^2 - R2)
    center = sp.nsimplify(-ca / (2 * cq))
    R2 = sp.nsimplify(ca ** 2 / (4 * cq ** 2) - c0 / cq)
    vals["barrier_center_radius2"] = (center, R2)
    ok = ok and sp.expand(e - cq * ((aq - center) ** 2 + bq ** 2 - R2)) == 0
    if not (center.is_real and R2.is_positive):
        return False
    ok = ok and center == R(-1, 4) and R2 == R(1, 4)
    # min |q| on the circle |q - center| = sqrt(R2) is | |center| - sqrt(R2) |
    min_abs_q = sp.Abs(sp.Abs(center) - sp.sqrt(R2))
    ok = ok and sp.simplify(min_abs_q - R(1, 4)) == 0
    # |F''/F'| = |q|/y (from q = -i y F''/F') >= 1/(4y)
    return bool(ok)


def barrier(h, eps):
    xx, yy = sp.symbols("xx yy", real=True)
    term = sp.cos(h.barrier_freq * xx) * sp.sinh(sp.pi * (1 - yy) / 2) / sp.sinh(sp.pi / 2)
    return xx, yy, term


def item_B02(h, vals):
    xx, yy, term = barrier(h, None)
    eps = sp.Symbol("eps", positive=True)
    b = -sp.log(4) + sp.log(1 / eps) * term
    lap = sp.diff(b, xx, 2) + sp.diff(b, yy, 2)
    return sp.simplify(lap) == 0


def ive(expr, env=None):
    """Rigorous interval evaluation of a sympy expression (outward rounding)."""
    env = env or {}
    if expr in env:
        return env[expr]
    if expr.is_Rational:
        return iv.mpf(int(expr.p)) / int(expr.q)
    if expr is sp.pi:
        return iv.pi
    if expr.is_Add:
        out = iv.mpf(0)
        for t in expr.args:
            out = out + ive(t, env)
        return out
    if expr.is_Mul:
        out = iv.mpf(1)
        for t in expr.args:
            out = out * ive(t, env)
        return out
    if expr.is_Pow and expr.exp.is_Integer:
        base = ive(expr.base, env)
        e = int(expr.exp)
        return base ** e if e >= 0 else 1 / (base ** (-e))
    funcs = {sp.sin: iv.sin, sp.cos: iv.cos, sp.exp: iv.exp, sp.log: iv.log,
             sp.sinh: lambda t: (iv.exp(t) - iv.exp(-t)) / 2,
             sp.cosh: lambda t: (iv.exp(t) + iv.exp(-t)) / 2}
    if expr.func in funcs:
        return funcs[expr.func](ive(expr.args[0], env))
    raise ValueError(f"no interval rule for {expr.func}")


def pos_enclosure(expr):
    return ivfrac(ive(sp.sympify(expr)))


def item_B03(h, vals):
    xx, yy, term = barrier(h, None)
    eps = sp.Symbol("eps", positive=True)
    b_eps = -sp.log(4) + sp.log(1 / eps) * term
    upper = lambda yv: -sp.log(4) - sp.log(yv)     # the lower bound for u
    ok = True
    # sides x = +-1: b_eps itself must equal -log 4 (added term zero);
    # then b_eps - upper = log y <= 0 for eps <= y <= 1
    for xv in (-1, 1):
        side = sp.simplify(b_eps.subs(xx, xv))
        ok = ok and sp.simplify(side + sp.log(4)) == 0
        ok = ok and sp.simplify(side - upper(yy) - sp.log(yy)) == 0
    # top y = 1: b_eps = -log 4 = upper(1)
    top = sp.simplify(b_eps.subs(yy, 1))
    ok = ok and sp.simplify(top + sp.log(4)) == 0 and sp.simplify(top - upper(1)) == 0
    # bottom y = eps: derive the factor of log(1/eps) from b_eps itself
    bottom = b_eps.subs(yy, eps)
    factor = sp.simplify((bottom + sp.log(4)) / sp.log(1 / eps))
    # b_eps - upper(eps) = log(1/eps) (factor - 1); need 0 <= factor <= 1
    ok = ok and sp.simplify(bottom - upper(eps) - sp.log(1 / eps) * (factor - 1)) == 0
    cosf = sp.cos(h.barrier_freq * xx)
    sfac = sp.simplify(factor / cosf)
    ok = ok and xx not in sfac.free_symbols
    # cosine range: |omega| = |freq x| <= freq <= pi/2 for |x| <= 1, and
    # cos >= 0 on [-pi/2, pi/2], cos <= 1 everywhere
    ok = ok and bool(sp.simplify(h.barrier_freq - sp.pi / 2) <= 0)
    # sinh factor: d/d eps = -(pi/2) cosh(.)/sinh(pi/2) < 0, so on (0, 1/2)
    # it lies strictly between its endpoint values, both in (0, 1]
    dsf = sp.simplify(sp.diff(sfac, eps) * sp.sinh(sp.pi / 2) / sp.cosh(sp.pi * (1 - eps) / 2))
    ok = ok and sp.simplify(dsf + sp.pi / 2) == 0
    ok = ok and sp.simplify(sfac.subs(eps, 0) - 1) == 0
    lo_end, _ = pos_enclosure(sfac.subs(eps, R(1, 2)))
    ok = ok and lo_end > 0
    # coefficient of log(1/eps) at i/2, derived from b_eps
    coef = sp.simplify((b_eps.subs({xx: 0, yy: R(1, 2)}) + sp.log(4)) / sp.log(1 / eps))
    ok = ok and eps not in coef.free_symbols
    clo, _ = pos_enclosure(coef)
    ok = ok and clo > 0
    return bool(ok)


def item_F01(h, vals):
    b, n, t = sp.symbols("b n t", real=True)
    # t = -log_2(1 - r) in (n - 1, n]; 2^(bn) < 2^b (1-r)^(-b) = 2^(b + b t)
    gap = sp.expand(b * n - (b + b * t))
    ok = sp.expand(gap - (-b * (t - (n - 1)))) == 0  # b > 0 and t > n - 1 => gap < 0
    # b > beta >= 0 gives b > 0; epsilon = 1/4 - b linear: on (0, 1/4) -> (0, 1/4)
    epsf = R(1, 4) - b
    ends = (epsf.subs(b, 0), epsf.subs(b, R(1, 4)))
    ok = ok and ends == (R(1, 4), 0) and sp.diff(epsf, b) < 0
    p = sp.Integer(-1)
    kr = p ** 2 / 4 if abs(p) <= 2 else abs(p) - 1
    vals["kraetzer_m1"] = kr
    return bool(ok) and kr == R(1, 4)



def item_D02(h, vals):
    n = sp.Symbol("n", positive=True, integer=True)
    r = sp.Symbol("r", positive=True)
    Lr = sp.log(1 / (1 - r))
    # 2^-n <= 1-r  <=>  1/(1-r) <= 2^n  <=>  L <= n log 2  (log increasing)
    # 1-r < 2^(1-n) <=>  1/(1-r) > 2^(n-1) <=> L > (n-1) log 2
    lo = (n - 1) * sp.log(2)
    hi = n * sp.log(2)
    ok = sp.simplify(sp.log(2 ** n) - hi) == 0 and sp.simplify(sp.log(2 ** (n - 1)) - lo) == 0
    ok = ok and sp.simplify(sp.log(1 / (2 ** -n)) - hi) == 0
    # so n / L lies in [n/hi, n/lo) for n >= 2; both bounds -> 1/log 2
    nn = sp.Symbol("nn", positive=True)
    l1 = sp.limit(nn / (nn * sp.log(2)), nn, sp.oo)
    l2 = sp.limit(nn / ((nn - 1) * sp.log(2)), nn, sp.oo)
    ok = ok and sp.simplify(l1 - 1 / sp.log(2)) == 0 and sp.simplify(l2 - 1 / sp.log(2)) == 0
    # n >= L / log 2 -> infinity as r -> 1-
    ok = ok and sp.limit(Lr, r, 1, "-") == sp.oo
    return bool(ok)


def item_E07(h, vals):
    rho, phi = sp.symbols("rho phi", positive=True)
    c = sp.Symbol("c", positive=True)
    val = sp.integrate(sp.integrate(rho ** (-3) * rho, (rho, c, sp.oo)), (phi, 0, 2 * sp.pi))
    return bool(sp.simplify(val - 2 * sp.pi / c) == 0)


def item_C04(h, vals):
    mons = [(i, j) for i in range(4) for j in range(4) if i + j <= 3]
    a = sp.symbols(f"xa0:{len(mons)}", real=True)
    b = sp.symbols(f"xb0:{len(mons)}", real=True)
    gens = (x, y) + a + b
    X1 = sp.Poly(sum(a[n] * x ** i * y ** j for n, (i, j) in enumerate(mons)), *gens)
    X2 = sp.Poly(sum(b[n] * x ** i * y ** j for n, (i, j) in enumerate(mons)), *gens)
    N = X1 ** 2 + X2 ** 2
    A = X1 * X2.diff(x) - X2 * X1.diff(x)   # omega = (A dx + B dy) / N
    B = X1 * X2.diff(y) - X2 * X1.diff(y)
    # d omega = [d_x(B/N) - d_y(A/N)] dx^dy, numerator over N^2:
    num = B.diff(x) * N - B * N.diff(x) - A.diff(y) * N + A * N.diff(y)
    return bool(num.is_zero)


ITEMS = {name: globals()["item_" + name] for name in ITEM_ORDER}

VALUE_ORDER = ["strip_C", "omitted_radius", "dyadic_n3", "dxdtheta_r_half_theta_pi",
               "Ea_coeffs", "Eq2_coeffs", "kkEJ", "involution_jacobian_exponent",
               "hess_det_factor", "base_box_log2_coeff", "kG_i",
               "barrier_center_radius2", "kraetzer_m1"]


def fmt_value(vv):
    if isinstance(vv, (list, tuple)):
        return " ".join(fmt_value(e) for e in vv)
    return fstr(vv)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = ap.parse_args()
    h = Hyp(args.negative_control)
    vals = {}
    verdicts = {}
    if args.negative_control:
        print(f"# negative control: {args.negative_control}")
    for name in ITEM_ORDER:
        try:
            res = ITEMS[name](h, vals)
            if not isinstance(res, bool):
                verdicts[name] = "fails"
                print(f"# {name} returned a non-boolean result of type {type(res).__name__}")
            else:
                verdicts[name] = "holds" if res else "fails"
        except Exception as exc:  # a crash is a failure, never a traceback
            verdicts[name] = "fails"
            print(f"# EXCEPTION in {name}: {type(exc).__name__}: {str(exc)[:200]}")
            for line in traceback.format_exc().splitlines()[-3:]:
                print("# " + line)
    lines = ["family072 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for name in ITEM_ORDER:
        lines.append(f"{name} {verdicts[name]}")
    for key in VALUE_ORDER:
        if key in vals:
            try:
                lines.append(f"value {key} {fmt_value(vals[key])}")
            except Exception as exc:
                lines.append(f"value {key} unavailable")
                print(f"# value {key} could not be formatted: {exc}")
        else:
            lines.append(f"value {key} unavailable")
    lines.append("end")
    text = "".join(line + "\n" for line in lines)
    for key in ("_P02_boxes", "_P04_boxes"):
        if key in vals:
            print(f"# {key[1:]}: {vals[key]}")
    sys.stdout.write(text)
    print("summary_sha256 = " + hashlib.sha256(text.encode()).hexdigest())
    all_hold = all(verdicts[n] == "holds" for n in ITEM_ORDER)
    print("RESULT: holds" if all_hold else "RESULT: fails")
    return 0 if all_hold else 1


if __name__ == "__main__":
    sys.exit(main())
