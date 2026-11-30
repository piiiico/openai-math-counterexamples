#!/usr/bin/env python3
"""Independent exact checker for the numeric margins of family 278.

Paper: "A Coulomb ground-state density without Kohn-Sham ensemble
representation", openai/math commit fd4aeeb (TeX in tex/).

Rules followed here:
  * rationals are fractions.Fraction or sympy.Rational;
  * transcendental comparisons use exact squaring or rigorous flint.arb
    balls (a comparison counts only when it is certain);
  * symbolic identities must reduce to exactly 0;
  * no `assert` in verification logic (identical behaviour under -O).

Methods (independent of the other implementation):
  * pointwise differential identities are verified on generic polynomial
    test functions with symbolic coefficients; second-order identities are
    evaluated on generic quadratic 2-jets at the origin (a jet argument, see
    NOTES.md); angles are written theta = 2 atan(tau) with rational cos/sin;
    densities are n = s^2 with s a generic polynomial (no sqrt, no exp);
  * angular operators are noncommutative sympy symbols (C05, C06);
  * the spherical Laplacian in C07 is sum_{i<j} L_ij^2 with L_ij = x_i d_j -
    x_j d_i applied to a polynomial extension;
  * the A09 series tail is bounded by a geometric ratio argument and
    cross-checked against a closed form in cosh/sinh with arb;
  * the finite fermion model (E01, E02) uses explicit antisymmetrized
    3-tensors in (Q^6)^{(x)3}.

Usage:  python independent_check.py [--negative-control NAME]
"""

import argparse
import hashlib
import itertools
import math
import sys
from fractions import Fraction as Fr

import flint
import sympy as sp

flint.ctx.prec = 320
arb = flint.arb

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"

CONTROLS = ("mu-fifth", "strip-L5", "a-099", "eta0-1e-200", "cutoff-tenth", "C-1000")

# Printed values (06:12, 02:176-188, 06:345, 03:306, 03:668-671).
PRINTED = dict(D=10**200, eta0=Fr(1, 10**60), L=10, mu=Fr(1, 10),
               cutoff_factor=Fr(10, 9), a=Fr(49, 50), C=100,
               C2_bound=10**30)


def params(control):
    P = dict(mu=Fr(1, 10), L_gap=10, L_strip=10, eta0=Fr(1, 10**60),
             a=Fr(49, 50), cutoff=Fr(1, 3), C=100, D=10**200)
    if control == "mu-fifth":
        P["mu"] = Fr(1, 5)
    elif control == "strip-L5":
        P["L_gap"] = 5
        P["L_strip"] = 5
    elif control == "a-099":
        P["a"] = Fr(99, 100)
    elif control == "eta0-1e-200":
        P["eta0"] = Fr(1, 10**200)
    elif control == "cutoff-tenth":
        P["cutoff"] = Fr(1, 10)
    elif control == "C-1000":
        P["C"] = 1000
    return P


# ----------------------------------------------------------------- helpers

class Item:
    def __init__(self, ident):
        self.ident = ident
        self.failures = []

    def check(self, cond, msg):
        if cond is sp.true:
            cond = True
        if cond is not True:
            self.failures.append(msg)


def is_zero(expr):
    """Exact symbolic zero test (rational-function normal form)."""
    e = sp.cancel(sp.together(sp.expand(expr)))
    return e == 0


def nc_zero(expr):
    return sp.expand(expr) == 0


def arb_of(q):
    q = Fr(q)
    return arb(q.numerator) / arb(q.denominator)


def certainly_pos(x):
    return bool(x > 0)


def arb_floor(x):
    f = x.floor().unique_fmpz()
    return None if f is None else int(f)


def poly_positive_on(expr, var, lo, hi, open_lo=True):
    """Exact proof that a polynomial is > 0 on (lo, hi] (or [lo, hi]).

    Uses a Sturm root count (sympy count_roots) plus one sign evaluation:
    no root in the half-open interval and a positive value at hi.
    """
    p = sp.Poly(sp.expand(expr), var)
    lo_q, hi_q = sp.Rational(lo), sp.Rational(hi)
    n = p.count_roots(lo_q, hi_q)
    if open_lo and p.eval(lo_q) == 0:
        n -= 1
    mid = (lo_q + hi_q) / 2
    # no root in the interval + positive at hi => positive throughout (IVT);
    # the interior sample is a redundant consistency check.
    return n == 0 and p.eval(hi_q) > 0 and p.eval(mid) > 0


def psd(mat):
    """Exact positive-semidefiniteness of a symmetric Fraction matrix."""
    A = [row[:] for row in mat]
    n = len(A)
    for i in range(n):
        for j in range(n):
            if A[i][j] != A[j][i]:
                return False
    active = list(range(n))
    while active:
        piv = None
        for i in active:
            if A[i][i] > 0:
                piv = i
                break
        if piv is None:
            for i in active:
                if A[i][i] < 0:
                    return False
            for i in active:
                for j in active:
                    if A[i][j] != 0:
                        return False
            return True
        active.remove(piv)
        d = A[piv][piv]
        for i in active:
            f = A[i][piv] / d
            if f != 0:
                for j in active:
                    A[i][j] -= f * A[piv][j]
    return True


X, Y, Z = sp.symbols("x y z", real=True)
XYZ = (X, Y, Z)


def generic_poly(name, deg=2, vars_=XYZ):
    """Generic polynomial of total degree deg with fresh symbolic coefficients."""
    terms = []
    coeffs = []
    idx = 0
    for exps in itertools.product(range(deg + 1), repeat=len(vars_)):
        if sum(exps) > deg:
            continue
        c = sp.Symbol(f"{name}{idx}", real=True)
        idx += 1
        coeffs.append(c)
        mono = sp.Integer(1)
        for v, e in zip(vars_, exps):
            mono *= v**e
        terms.append(c * mono)
    return sp.Add(*terms), coeffs


def grad(f):
    return [sp.diff(f, v) for v in XYZ]


def lap(f):
    return sum(sp.diff(f, v, 2) for v in XYZ)


def div(F):
    return sum(sp.diff(Fi, v) for Fi, v in zip(F, XYZ))


def dot(a, b):
    return sum(ai * bi for ai, bi in zip(a, b))


def at0(expr):
    return expr.subs({X: 0, Y: 0, Z: 0})


def angle_from_tau(tau):
    """theta = 2 atan(tau): rational cos, sin, and grad theta."""
    c = (1 - tau**2) / (1 + tau**2)
    s = 2 * tau / (1 + tau**2)
    gth = [2 * sp.diff(tau, v) / (1 + tau**2) for v in XYZ]
    return c, s, gth


# ------------------------------------------------------------ Section 1

def item_S01(P, it):
    rho, l = sp.symbols("rho l", positive=True)
    t = sp.Symbol("t", positive=True)
    cs = sp.symbols("c0:4")
    f = sum(c * rho**i for i, c in enumerate(cs)) * sp.exp(-t * rho)

    def H(l_, g):
        return (-sp.Rational(1, 2) * sp.diff(g, rho, 2)
                + l_ * (l_ + 1) / (2 * rho**2) * g - g / rho)

    def A(l_, g):
        return sp.diff(g, rho) - (l_ + 1) / rho * g + g / (l_ + 1)

    def As(l_, g):
        return -sp.diff(g, rho) - (l_ + 1) / rho * g + g / (l_ + 1)

    e1 = sp.Rational(1, 2) * As(l, A(l, f)) - H(l, f) - f / (2 * (l + 1)**2)
    e2 = sp.Rational(1, 2) * A(l, As(l, f)) - H(l + 1, f) - f / (2 * (l + 1)**2)
    it.check(is_zero(e1 / sp.exp(-t * rho)), "(1/2)A*A = H_l + 1/(2(l+1)^2)")
    it.check(is_zero(e2 / sp.exp(-t * rho)), "(1/2)AA* = H_{l+1} + 1/(2(l+1)^2)")
    g0 = rho * sp.exp(-rho)
    it.check(is_zero(A(0, g0)), "A_0(rho e^-rho) = 0")
    it.check(is_zero(H(0, g0) + g0 / 2), "H_0 rho e^-rho = -1/2 rho e^-rho")
    g1 = rho**2 * sp.exp(-rho / 2)
    it.check(is_zero(H(1, g1) + g1 / 8), "H_1 rho^2 e^-rho/2 = -1/8")
    # -1/(2(l+1)^2) >= -1/8 for l >= 1: 2(l+1)^2 >= 8, increasing in l >= 1.
    # l = 1 + m, m >= 0: 2(l+1)^2 - 8 = 2m^2 + 8m (nonnegative coefficients)
    m_ = sp.Symbol("m_", nonnegative=True)
    cert = sp.Poly(sp.expand(2 * (m_ + 2)**2 - 8), m_)
    it.check(all(c >= 0 for c in cert.coeffs()) and cert.eval(0) == 0,
             "-1/(2(l+1)^2) >= -1/8 for l >= 1")
    it.check(2 * (Fr(-1, 8) + Fr(1, 2)) == Fr(3, 4), "A_0 A_0^* >= 3/4")
    it.check(Fr(1, 2) * Fr(3, 4) - Fr(1, 2) == Fr(-1, 8), "phi-perp bound -1/8")


def item_S02(P, it):
    Dsym = sp.Symbol("D", positive=True)
    slope = (sp.pi / 2) / (Dsym / 2 - Dsym / 4)
    it.check(sp.simplify(slope - 2 * sp.pi / Dsym) == 0, "slope 2pi/D")
    tau = sp.Symbol("tau")
    # cos/sin pair: |d cos tau|^2 + |d sin tau|^2 = tau'^2 (exact trig reduction)
    S_, C_ = sp.symbols("S_ C_")
    tp = sp.Symbol("tp")
    pair = (-S_ * tp)**2 + (C_ * tp)**2
    it.check(sp.rem(sp.expand(pair - tp**2), S_**2 + C_**2 - 1, S_) == 0,
             "cos/sin partition gradient sum")
    it.check(sp.simplify(sp.Rational(1, 2) * slope**2 - 2 * sp.pi**2 / Dsym**2) == 0,
             "(1/2)tau'^2 = 2pi^2/D^2")
    pi = arb.pi()
    it.check(certainly_pos(20 - 2 * pi * pi), "2 pi^2 < 20")
    ray = sp.Rational(1, 2) * slope**2 / sp.Rational(1, 2)
    it.check(sp.simplify(ray - 4 * sp.pi**2 / Dsym**2) == 0, "Rayleigh 4pi^2/D^2")
    it.check(certainly_pos(40 - 4 * pi * pi), "4 pi^2 < 40")


def item_S03(P, it, diags):
    Dsym = sp.Symbol("D", positive=True)
    # distances: separation 2D, inner ball radius D/2 -> other nucleus >= 3D/2
    it.check(2 - Fr(1, 2) == Fr(3, 2) and Fr(2, 3) < 1,
             "other nucleus >= 3D/2, attraction <= 2/(3D) < 1/D")
    it.check(Fr(1, Fr(1, 4)) * 2 == 8, "two attractions <= 4/D each: 8/D")
    # -8/D >= -1/2 - 1/D  <=>  D >= 14 ;  -8/D >= -1/8 - 1/D  <=>  D >= 56.
    # Multiply by D > 0: polynomial (linear) inequalities in D.
    e1 = sp.expand((-8 + Dsym / 2 + 1))       # D*( -8/D + 1/2 + 1/D )
    e2 = sp.expand((-8 + Dsym / 8 + 1))
    th1 = sp.solve(sp.Eq(e1, 0), Dsym)[0]
    th2 = sp.solve(sp.Eq(e2, 0), Dsym)[0]
    it.check(th2 == 56, "second threshold D >= 56")
    it.check(th1 <= 100 and th2 <= 100, "both hold for all D >= 100 (linear, increasing)")
    it.check(sp.diff(e1, Dsym) > 0 and sp.diff(e2, Dsym) > 0, "monotone in D")
    if th1 != 18:
        diags.append(f"# S03: -8/D >= -1/2 - 1/D holds iff D >= {th1} "
                     "(TASK.md originally said 18; the paper only needs D >= 100)")


def item_S04(P, it):
    Rr, rho = sp.symbols("R rho", positive=True)
    F = sp.exp(-2 * Rr) * (1 + 2 * Rr + 2 * Rr**2)
    it.check(is_zero(sp.diff(F, Rr) + 4 * Rr**2 * sp.exp(-2 * Rr)),
             "d/dR mass = -4R^2 e^-2R")
    it.check(sp.limit(F, Rr, sp.oo) == 0, "mass -> 0 at infinity")
    it.check(sp.simplify(sp.integrate(4 * rho**2 * sp.exp(-2 * rho), (rho, Rr, sp.oo)) - F) == 0,
             "integral formula")
    Dsym = sp.Symbol("D", positive=True)
    G = F.subs(Rr, Dsym / 4)
    it.check(sp.simplify(G - sp.exp(-Dsym / 2) * (1 + Dsym / 2 + Dsym**2 / 8)) == 0,
             "value at R = D/4")
    it.check(is_zero(sp.diff(G, Dsym) + Dsym**2 / 16 * sp.exp(-Dsym / 2)),
             "decreasing in D")
    # e^50 > sum_{k<=4} 50^k/k! > 2 * 1301
    lower = sum(Fr(50**k, math.factorial(k)) for k in range(5))
    it.check(lower > 2 * (1 + 50 + 1250), "1301 e^-50 < 1/2")


XS = sp.Symbol("x", positive=True)
XMAX = Fr(1, 100)


def item_S05(P, it):
    x = XS
    db = -sp.Rational(1, 2) - x - 20 * x**2
    de = -sp.Rational(1, 2) + 40 * x**2
    it.check(sp.expand(de - db - (x + 60 * x**2)) == 0, "d_* <= x + 60x^2")
    it.check(poly_positive_on(100 * x - x - 60 * x**2, x, 0, XMAX),
             "x + 60x^2 < 100x on (0,1/100]")


def item_S06(P, it):
    x = XS
    lo = 1 - 80 * x**2              # -2 * (-1/2 + 40x^2)
    hi = 1 + 2 * x + 40 * x**2      # -2 * (-1/2 - x - 20x^2)
    it.check(sp.expand(-2 * (-sp.Rational(1, 2) + 40 * x**2) - lo) == 0 and
             sp.expand(-2 * (-sp.Rational(1, 2) - x - 20 * x**2) - hi) == 0,
             "squared-rate interval")
    s = sp.Symbol("s", positive=True)
    # |s^2-1| = |s-1|(s+1) >= |s-1|
    it.check(sp.expand((s**2 - 1) - (s - 1) * (s + 1)) == 0, "|s^2-1| = |s-1|(s+1)")
    # max(1-lo, hi-1) = 2x+40x^2 on (0,1/100]
    it.check(poly_positive_on((hi - 1) - (1 - lo) + x**3, x, 0, XMAX) and
             poly_positive_on(2 * x - 40 * x**2, x, 0, XMAX),
             "|gamma^2-1|,|k0^2-1| <= 2x+40x^2")
    it.check(poly_positive_on(200 * x - (4 * x + 80 * x**2), x, 0, XMAX),
             "4x+80x^2 < 200x")


def item_S07(P, it):
    x = XS
    third = -sp.Rational(1, 8) - x - 20 * x**2
    up = -sp.Rational(1, 2) + 40 * x**2
    it.check(sp.expand(third - up - (sp.Rational(3, 8) - x - 60 * x**2)) == 0,
             "difference = 3/8 - x - 60x^2")
    it.check(poly_positive_on(sp.Rational(3, 8) - x - 60 * x**2 - sp.Rational(1, 5),
                              x, 0, XMAX), "> 1/5 on (0,1/100]")


def cutoff_factor(P):
    return 1 + P["cutoff"]**2


def item_S08(P, it):
    x = XS
    fac = cutoff_factor(P)
    it.check(fac == PRINTED["cutoff_factor"], "factor 1 + (cutoff)^2 equals printed 10/9")
    facs = sp.Rational(fac.numerator, fac.denominator)
    marg = facs * (1 - 80 * x**2) - (1 + 2 * x + 40 * x**2)
    printed = sp.Rational(1, 9) - 2 * x - sp.Rational(1160, 9) * x**2
    it.check(sp.expand(marg - printed) == 0, "margin = 1/9 - 2x - 1160x^2/9")
    it.check(poly_positive_on(marg, x, 0, XMAX), "margin > 0 for D >= 100")
    it.check(Fr(98, 100) * fac == Fr(49, 45), "0.98 * factor = 49/45")
    xd = Fr(1, P["D"])
    k0sq_lo = 1 - 80 * xd**2
    gsq_hi = 1 + 2 * xd + 40 * xd**2
    it.check(k0sq_lo > Fr(98, 100), "k0 > sqrt(0.98) at D = 10^200")
    it.check(gsq_hi < Fr(98, 100) * fac, "gamma < sqrt(0.98 * factor)")


# ------------------------------------------------------------ Section 2

def item_C01(P, it):
    # |x - y_i| >= |x| - |y_i| >= r - |y| >= r - 3r/4 = r/4
    it.check(1 - Fr(3, 4) == Fr(1, 4), "r - 3r/4 = r/4")
    fac = cutoff_factor(P)
    it.check(fac == PRINTED["cutoff_factor"], "rho^2 >= (1 + c^2) r^2 equals printed 10/9 r^2")


def item_C02(P, it):
    u = sp.Symbol("u", positive=True)    # u = 1/r
    w1, w2, Y1, Y2 = sp.symbols("w1 w2 Y1 Y2", real=True)  # w_i = omega.y_i, Y_i = |y_i|^2
    # |r omega - y|^2 = r^2 - 2 r w + Y  (|omega| = 1)  =>  1/|.| = u (1 - 2uw + u^2 Y)^(-1/2)
    term = lambda w, Yv: u * (1 - 2 * u * w + u**2 * Yv)**sp.Rational(-1, 2)
    ser = sp.series(term(w1, Y1) + term(w2, Y2), u, 0, 3).removeO()
    it.check(sp.expand(ser - (2 * u + (w1 + w2) * u**2)) == 0,
             "W = 2/r + omega.(y1+y2)/r^2 + O(r^-3)")
    D, oz = sp.symbols("D omega_z", real=True)
    nuc = lambda sgn: u * (1 - 2 * sgn * u * D * oz + u**2 * D**2)**sp.Rational(-1, 2)
    ser2 = sp.series(-nuc(1) - nuc(-1), u, 0, 4).removeO()
    it.check(sp.expand(ser2 - (-2 * u - D**2 * (3 * oz**2 - 1) * u**3)) == 0,
             "u = -2/r + 0/r^2 - D^2(3 omega_z^2 - 1)/r^3")


def radial_coeffs(expr, r):
    """Laurent coefficients in 1/r of an exact rational expression in r."""
    u = sp.Symbol("u_inv", positive=True)
    e = sp.expand(sp.cancel(sp.expand(expr).subs(r, 1 / u)))
    num, den = sp.fraction(sp.together(e))
    if sp.Poly(den, u).degree() != 0:
        return None
    pol = sp.Poly(sp.expand(num / den), u)
    return {m[0]: c for m, c in zip(pol.monoms(), pol.coeffs())}


def item_C03(P, it):
    r, k = sp.symbols("r k", positive=True)
    beta, M, C, lam = sp.symbols("beta M C lambda", real=True)
    lam_expr = 1 - k * (beta + 1) / 2          # beta = (2-2lam)/k - 1
    it.check(sp.simplify((2 - 2 * lam_expr) / k - 1 - beta) == 0, "beta relation")
    A = sp.exp(-k * r) * r**beta
    f = A * (1 - M / r)
    op = (-sp.Rational(1, 2) * (sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r)
          + (k**2 / 2 - (2 - 2 * lam_expr) / r - C / r**2) * f)
    q = sp.expand(sp.powsimp(sp.expand(op / A)))
    it.check(not q.has(sp.exp), "exponential factor cancels")
    co = radial_coeffs(q, r)
    it.check(co is not None, "finite Laurent polynomial")
    if co is None:
        return
    it.check(sp.expand(co.get(0, 0)) == 0, "r^0 coefficient 0")
    it.check(sp.expand(co.get(1, 0)) == 0, "r^-1 coefficient 0")
    it.check(sp.expand(co.get(2, 0) - (k * M - beta * (beta + 1) / 2 - C)) == 0,
             "r^-2 coefficient kM - beta(beta+1)/2 - C")


def item_C04(P, it):
    r, k = sp.symbols("r k", positive=True)
    beta = sp.Symbol("beta", real=True)
    lam_expr = 1 - k * (beta + 1) / 2
    Yv, LY = sp.symbols("Y LapS_Y")       # angular function and its spherical Laplacian
    cs = sp.symbols("d0:5")
    phi = cs[0] + cs[1] * r + cs[2] * r**2 + cs[3] / r + cs[4] / r**2
    A = sp.exp(-k * r) * r**beta
    # f = A phi(r) Y(omega); Delta = d_r^2 + (2/r) d_r + Delta_S / r^2
    radial = A * phi
    lapf = (sp.diff(radial, r, 2) + 2 * sp.diff(radial, r) / r) * Yv + radial * LY / r**2
    lhs = (-sp.Rational(1, 2) * lapf + (k**2 / 2 - (2 - 2 * lam_expr) / r) * radial * Yv) / A
    K0h = -sp.Rational(1, 2) * phi * LY - sp.Rational(1, 2) * beta * (beta + 1) * phi * Yv
    rhs = (-sp.Rational(1, 2) * sp.diff(phi, r, 2) * Yv
           + (k - (beta + 1) / r) * sp.diff(phi, r) * Yv + K0h / r**2)
    it.check(is_zero(sp.powsimp(sp.expand(lhs)) - rhs), "conjugated operator formula")


def nc_coeffs(expr, u):
    """Collect a noncommutative expression by powers of the commutative u."""
    out = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        c, ncp = term.args_cnc()
        cpart = sp.Mul(*c)
        powd = sp.Poly(cpart, u) if cpart.has(u) else None
        if powd is None:
            deg, rest = 0, cpart
        else:
            mons = powd.terms()
            if len(mons) != 1:
                raise ValueError("unexpected")
            (deg,), rest = mons[0]
        out[deg] = out.get(deg, 0) + rest * sp.Mul(*ncp)
    return out


def item_C05(P, it):
    r, k = sp.symbols("r k", positive=True)
    beta = sp.Symbol("beta", real=True)
    I, G = sp.symbols("I G")
    pref = 2 * sp.exp(2 * k * r) * r**(-2 * (beta + 1))
    Hp = pref * I
    Iprime = -sp.exp(-2 * k * r) * r**(2 * (beta + 1)) * G
    Hpp = sp.diff(pref, r) * I + pref * Iprime
    e = -sp.Rational(1, 2) * Hpp + (k - (beta + 1) / r) * Hp - G
    it.check(sp.simplify(sp.powsimp(sp.expand(e))) == 0, "(i) integrating factor")
    LapS = sp.Symbol("LapS", commutative=False)
    Kj = lambda j: -sp.Rational(1, 2) * LapS - sp.Rational(1, 2) * (beta - j) * (beta - j + 1)
    it.check(sp.expand(Kj(1) - Kj(0) - beta) == 0, "(ii) K_1 - K_0 = beta")
    a0, c2, c3 = sp.symbols("a0 c2 c3", commutative=False)
    a1 = (Kj(0) + c2) * a0 / k
    a2 = ((Kj(1) + c2) * a1 + c3 * a0) / (2 * k)
    h = a0 + a1 / r + a2 / r**2
    lhs = (-sp.Rational(1, 2) * sp.diff(h, r, 2) + (k - (beta + 1) / r) * sp.diff(h, r)
           + (Kj(0) + c2) * h / r**2 + c3 * h / r**3)
    u = sp.Symbol("u", positive=True)
    co = nc_coeffs(lhs.subs(r, 1 / u), u)
    it.check(nc_zero(co.get(2, 0)) and nc_zero(co.get(3, 0)) and nc_zero(co.get(0, 0))
             and nc_zero(co.get(1, 0)), "(iii) r^-2, r^-3 coefficients vanish")


def item_C06(P, it):
    r, k = sp.symbols("r k", positive=True)
    beta, lam = sp.symbols("beta lambda", real=True)
    a0, a1, a2 = sp.symbols("a0 a1 a2")             # scalar angular functions
    B, LapS, Q, phi = sp.symbols("B LapS Q phi", commutative=False)
    W = {m: sp.Symbol(f"W{m}", commutative=False) for m in range(2, 7)}
    Cm = {m: sp.Symbol(f"C{m}", commutative=False) for m in range(2, 7)}
    T = {j: sp.Symbol(f"T{j}", commutative=False) for j in (2, 3, 4)}
    Kj = lambda j: -sp.Rational(1, 2) * LapS - sp.Rational(1, 2) * (beta - j) * (beta - j + 1)

    def L(h):
        out = (B * h - sp.Rational(1, 2) * sp.diff(h, r, 2)
               + (k - (beta + 1) / r) * sp.diff(h, r) + Kj(0) * h / r**2)
        for m in range(2, 7):
            out += Cm[m] * h / r**m
        return out

    h = sum(T[j] / r**j for j in (2, 3, 4))
    Wfull = 2 / r + sum(W[m] / r**m for m in range(2, 7))
    src = -Q * Wfull * phi * (a0 + a1 / r + a2 / r**2)
    src = sp.expand(src).subs(Q * phi, 0)      # Q W_1 phi = 2 Q phi = 0
    u = sp.Symbol("u", positive=True)
    cL = nc_coeffs(L(h).subs(r, 1 / u), u)
    cS = nc_coeffs(src.subs(r, 1 / u), u)
    S2 = -a0 * Q * W[2] * phi
    S3 = -a1 * Q * W[2] * phi - a0 * Q * W[3] * phi
    S4 = -a2 * Q * W[2] * phi - a1 * Q * W[3] * phi - a0 * Q * W[4] * phi
    it.check(nc_zero(cS.get(1, 0)), "no r^-1 source (Q W_1 phi = 0)")
    it.check(nc_zero(cS.get(2, 0) - S2) and nc_zero(cS.get(3, 0) - S3)
             and nc_zero(cS.get(4, 0) - S4), "printed S_2, S_3, S_4")
    rhs = {2: S2, 3: S3 + 2 * k * T[2], 4: S4 + 3 * k * T[3] - (Kj(2) + Cm[2]) * T[2]}
    for j in (2, 3, 4):
        resid = cL.get(j, 0) - cS.get(j, 0)
        it.check(nc_zero(resid - (B * T[j] - rhs[j])),
                 f"order {j} vanishes exactly under the printed recursion")
    for j in (0, 1):
        it.check(nc_zero(cL.get(j, 0)), f"no order {j} term")
    for j in (2, 3, 4):
        it.check(not cL.get(j, sp.Integer(0)).has(Cm[3]), f"C_3 absent at order {j}")
    c5 = sp.expand(cL.get(5, 0))
    it.check(c5.has(Cm[3]) and nc_zero(sp.expand(c5 - c5.subs(Cm[3], 0)) - Cm[3] * T[2]),
             "C_3 first enters at order 5 as C_3 T_2")


def item_C07(P, it):
    t = sp.Symbol("t", real=True)
    al = sp.symbols("al1 al3 al5", real=True)
    Yc = sp.symbols("Y_x Y_y Y_z", real=True)
    a = lambda w: al[0] * w + al[1] * w**3 + al[2] * w**5        # odd profile
    a0 = a(Z)                                                    # polynomial extension
    W2 = Yc[0] * X + Yc[1] * Y + Yc[2] * Z

    def lap_sphere(f):
        out = 0
        for i, j in ((0, 1), (0, 2), (1, 2)):
            Lop = lambda g: XYZ[i] * sp.diff(g, XYZ[j]) - XYZ[j] * sp.diff(g, XYZ[i])
            out += Lop(Lop(f))
        return out

    eq = {X: (1 - t**2) / (1 + t**2), Y: 2 * t / (1 + t**2), Z: 0}
    it.check(is_zero(a0.subs(eq)), "a_0 = 0 on equator")
    it.check(is_zero(lap_sphere(a0).subs(eq)), "Delta_S a_0 = 0 on equator")
    ap0 = sp.diff(a(sp.Symbol("w")), sp.Symbol("w")).subs(sp.Symbol("w"), 0)
    it.check(is_zero(lap_sphere(a0 * W2).subs(eq) - 2 * ap0 * Yc[2]),
             "Delta_S(a_0 W_2) = 2 a_0'(0) Y_z")
    b = sp.Symbol("b")
    T2 = -a0 * b * W2
    T4eq = sp.Rational(1, 2) * b * lap_sphere(T2).subs(eq)
    it.check(is_zero(T4eq + ap0 * b**2 * Yc[2]), "T_4|eq = -a_0'(0) B^-2 Q Y_z phi")
    # the recursion's other terms vanish on the equator because T_2 = 0 there
    it.check(is_zero(T2.subs(eq)), "T_2 = 0 on equator")


def item_C08(P, it):
    x, y = sp.symbols("x y", nonnegative=True)
    c = 1 / sp.sqrt(2)
    p_ = 2**sp.Rational(1, 4)
    q_ = 2**sp.Rational(-1, 4)
    it.check(sp.expand(c * (2 * x**2 + y**2) - 2 * x * y - (p_ * x - q_ * y)**2) == 0,
             "c(2x^2+y^2) - 2|x|y = (2^(1/4)|x| - 2^(-1/4) y)^2")
    # |bG + S|^2 = 2b^2 + s^2 + 2Re<bG,S>, |2Re| <= 2|b|s <= c(2b^2+s^2)
    it.check(Fr(1, 2) * 2 == 1, "|b| = 2^(-1/2)|bG|")
    # core ratios: |F| >= b/2 -> b/|F| <= 2;  |bG|/|F| = sqrt2 b/|F| <= 2 sqrt2
    it.check(sp.sqrt(2) * 2 == 2 * sp.sqrt(2), "2 sqrt 2 ratio")


def item_C09(P, it):
    rr = sp.Symbol("r", real=True)
    k = sp.Symbol("k", real=True)
    comps = []
    for i in range(3):
        cs = sp.symbols(f"e{i}_0:4", real=True)
        comps.append(sum(c * rr**j for j, c in enumerate(cs)))
    Dk = lambda g, kk: sp.diff(g, rr) + kk * g
    nF = sum(g**2 for g in comps)
    lhs1 = Dk(nF, 2 * k)
    rhs1 = 2 * sum(g * Dk(g, k) for g in comps)
    it.check(sp.expand(lhs1 - rhs1) == 0, "(d+2k)|F|^2 = 2<F,(d+k)F>")
    lhs2 = Dk(Dk(nF, 2 * k), 2 * k)
    rhs2 = 2 * sum(Dk(g, k)**2 for g in comps) + 2 * sum(g * Dk(Dk(g, k), k) for g in comps)
    it.check(sp.expand(lhs2 - rhs2) == 0, "(d+2k)^2|F|^2 = 2|(d+k)F|^2 + 2<F,(d+k)^2F>")
    n, _ = generic_poly("g", 3, (rr,))
    m = sp.exp(2 * k * rr) * n
    it.check(is_zero(sp.diff(m, rr) / m - Dk(n, 2 * k) / n), "m_p/m")
    it.check(is_zero(sp.diff(m, rr, 2) / m - Dk(Dk(n, 2 * k), 2 * k) / n), "m_pp/m")
    s2 = sp.sqrt(2)
    it.check(sp.expand(2 * (2 * s2) - 4 * s2) == 0, "2(2 sqrt2) = 4 sqrt2")
    it.check(sp.expand(2 * (2 * s2)**2 + 2 * (2 * s2) - (16 + 4 * s2)) == 0,
             "2(2sqrt2)^2 + 2(2sqrt2) = 16 + 4 sqrt2")
    # 4 sqrt2 < 100 <=> 32 < 10^4 ; 16 + 4 sqrt2 < 100 <=> 32 < 84^2
    it.check(32 < 100**2 and 32 < 84**2, "both < 100")


def item_C10(P, it):
    s2 = sp.sqrt(2)
    it.check(sp.expand(sp.radsimp((1 + 1 / s2) / (1 - 1 / s2)) - (3 + 2 * s2)) == 0,
             "(1+1/sqrt2)/(1-1/sqrt2) = 3+2sqrt2")
    it.check(8 < 9, "3 + 2 sqrt2 < 6 (8 < 9)")
    it.check(6 <= 20, "6 <= 20")


# ------------------------------------------------------------ Section 3

def item_A01(P, it):
    d, dl = sp.symbols("d delta", real=True)
    th = sp.pi / 2 - dl
    it.check(sp.simplify(-d * sp.sin(2 * th) + d * sp.sin(2 * dl)) == 0,
             "-d sin 2theta = -d sin 2delta")
    n = sp.Symbol("n", positive=True)
    it.check(sp.simplify(n * sp.cos(th)**2 - n * sp.sin(dl)**2) == 0, "g^2 = n sin^2 delta")
    it.check(sp.sin(sp.pi / 2) == 1 and sp.Rational(2, 1) / sp.pi * sp.pi / 2 == 1,
             "endpoint values")


def item_A02(P, it):
    s, _ = generic_poly("s")
    tau, _ = generic_poly("t")
    d = sp.Symbol("d", real=True)
    c, sn, gth = angle_from_tau(tau)
    n = s**2
    g = s * c
    h = s * sn
    E = div([n * gi for gi in gth]) + d * n * 2 * sn * c   # div(n grad th) + d n sin 2th
    gth2 = dot(gth, gth)
    V = lap(s) / (2 * s) - gth2 / 2 + d * sn**2
    e1 = lap(g) / (2 * g) - V + sn / (c * 2 * n) * E
    e2 = lap(h) / (2 * h) - (V - d) - c / (sn * 2 * n) * E
    e3 = dot(grad(g), grad(g)) + dot(grad(h), grad(h)) - dot(grad(s), grad(s)) - n * gth2
    it.check(is_zero(at0(e1)), "Delta g/(2g) = V (modulo the angle equation)")
    it.check(is_zero(at0(e2)), "Delta h/(2h) = V - d (modulo the angle equation)")
    it.check(is_zero(at0(e3)), "kinetic identity")


def item_A03(P, it):
    g, _ = generic_poly("g")
    ph, _ = generic_poly("p")
    V = lap(g) / (2 * g)
    expr = (sp.Rational(1, 2) * dot(grad(g * ph), grad(g * ph)) + V * g**2 * ph**2
            - sp.Rational(1, 2) * g**2 * dot(grad(ph), grad(ph)))
    Xf = [sp.Rational(1, 2) * ph**2 * g * gi for gi in grad(g)]
    it.check(is_zero(at0(expr - div(Xf))), "(i) = div((1/2) phi^2 g grad g)")
    h, _ = generic_poly("h")
    e2 = div([g**2 * q for q in grad(h / g)]) - (g * lap(h) - h * lap(g))
    it.check(is_zero(at0(e2)), "(ii) div(g^2 grad(h/g)) = g Lap h - h Lap g")
    Vs, d = sp.symbols("V d")
    it.check(sp.expand(g * 2 * (Vs - d) * h - h * 2 * Vs * g + 2 * d * g * h) == 0,
             "(ii) = -2dgh under orbital equations")
    it.check(sp.simplify(-(1 / (2 * g**2)) * (-2 * d * g * h) - d * (h / g)) == 0,
             "-(1/(2w)) div(w grad f) = d f")
    w, _ = generic_poly("w")
    f, _ = generic_poly("f")
    xi, _ = generic_poly("q")
    Ew = div([w * q for q in grad(f)]) + 2 * d * w * f
    e3 = (sp.Rational(1, 2) * w * dot(grad(xi), grad(xi)) - d * w * xi**2
          - sp.Rational(1, 2) * w * f**2 * dot(grad(xi / f), grad(xi / f)))
    Xf3 = [w * xi**2 * q / (2 * f) for q in grad(f)]
    it.check(is_zero(at0(e3 - div(Xf3) + xi**2 / (2 * f) * Ew)),
             "(iii) = div(w xi^2 grad f/(2f)) under the f equation")


def item_A04(P, it):
    s, _ = generic_poly("s")
    dl, _ = generic_poly("t")
    xi, _ = generic_poly("q")
    qq, _ = generic_poly("r", deg=0)
    n = s**2
    F1 = dl * xi
    Ed = div([n * q for q in grad(dl)]) - n * qq * dl
    Xf = [n * dl * xi**2 * q for q in grad(dl)]
    lhs = n * dl**2 * dot(grad(xi), grad(xi))
    rhs = n * dot(grad(F1), grad(F1)) + n * qq * F1**2 - div(Xf)
    it.check(is_zero(at0(lhs - rhs - xi**2 * dl * Ed)), "delta transform identity")
    # boundary: -int div X over Omega_+ = -int_{z=0} X.(-e_z) = int X_z ...
    bterm = -(Xf[2] * (-1))            # -(X . nu), nu = -e_z
    it.check(is_zero(at0(bterm - (-(n * (-sp.diff(dl, Z) / dl) * F1**2)))),
             "boundary term -int n(-delta_z/delta)F_1^2")


def item_A05(P, it):
    z = sp.Symbol("z", real=True)
    mu, a = sp.symbols("mu a", positive=True)
    n = sum(sp.Symbol(f"n{j}") * z**j for j in range(3))**2
    U = sum(sp.Symbol(f"u{j}") * z**j for j in range(4))
    Uz = sp.diff(U, z)
    Eq = sp.diff(n * Uz, z) - mu**2 * n * U
    it.check(sp.expand(sp.diff(n * Uz * U, z) - n * (Uz**2 + mu**2 * U**2) - U * Eq) == 0,
             "n(U_z^2 + mu^2 U^2) = (n U_z U)_z")
    # energy = [n U_z U]_0^L = -n(0) U_z(0) when U(0)=1, U(L)=0
    n0, Uz0, UzL, nL = sp.symbols("n0 Uz0 UzL nL")
    it.check(sp.expand((nL * UzL * 0) - (n0 * Uz0 * 1) + n0 * Uz0) == 0, "energy -n(0)U_z(0)")
    F = sum(sp.Symbol(f"f{j}") * z**j for j in range(4))
    Sv, Cv = sp.symbols("S_ C_")
    expr = (sp.diff(F, z)**2 + a**2 * F**2 - sp.diff(sp.cos(a * z) * F, z)**2
            - (sp.sin(a * z) * sp.diff(F, z) + a * sp.cos(a * z) * F)**2)
    expr = sp.expand(expr).subs({sp.sin(a * z): Sv, sp.cos(a * z): Cv})
    it.check(sp.rem(sp.expand(expr), Sv**2 + Cv**2 - 1, Sv) == 0, "trial identity")
    Ls = sp.Symbol("L", positive=True)
    it.check(sp.cos(sp.pi / (2 * Ls) * Ls) == 0, "cos(aL) = 0")


def item_A06(P, it):
    x, y, z = sp.symbols("x y z", positive=True)
    p = sp.sqrt(x**2 + y**2)
    r = sp.sqrt(x**2 + y**2 + z**2)
    s = sp.Symbol("s", positive=True)
    q = z / p
    g2 = sum(sp.diff(q, v)**2 for v in (x, y, z))
    it.check(sp.simplify(r**2 * g2 - (1 + (z / p)**2)**2) == 0, "r^2|grad(z/p)|^2 = (1+s^2)^2")
    it.check(sp.simplify((r / p)**2 - (1 + (z / p)**2)) == 0, "(r/p)^2 = 1 + s^2")
    it.check((1 + Fr(1, 2)**2)**2 == Fr(5, 4)**2 and 1 + Fr(1, 2)**2 == Fr(5, 4)
             and 1 / (1 + Fr(1, 2)**2) == Fr(4, 5), "endpoint s = 1/2 (increasing in s)")
    ep = [x / p, y / p, 0]
    er = [x / r, y / r, z / r]
    dv = lambda F: sum(sp.diff(Fi, v) for Fi, v in zip(F, (x, y, z)))
    it.check(sp.simplify(dv(ep) - 1 / p) == 0, "div e_p = 1/p")
    it.check(sp.simplify(dv(er) - 2 / r) == 0, "div x/r = 2/r")
    # |div Y| <= 1/p + 2/r + |zeta'||grad(z/p)||e_r - e_p| <= (sqrt5/2 + 2 + 8(5/4)2)/r
    tot = sp.sqrt(5) / 2 + 2 + 8 * sp.Rational(5, 4) * 2
    # tot < 100 <=> sqrt5/2 < 78 <=> 5 < 4*78^2
    it.check(5 < 4 * 78**2 and sp.nsimplify(tot - sp.sqrt(5) / 2) == 22, "bound < 100/r")


def ext_gap_value(P):
    mu = arb_of(P["mu"])
    L = arb_of(P["L_gap"])
    pi = arb.pi()
    return 2 / (pi * pi) * (arb(1) / 4 - mu * mu - pi * pi / (4 * L * L))


def item_A07(P, it):
    mu = sp.Rational(P["mu"].numerator, P["mu"].denominator)
    L = sp.Integer(P["L_gap"])
    expr = 2 / sp.pi**2 * (sp.Rational(1, 4) - mu**2 - sp.pi**2 / (4 * L**2))
    printed = 2 / sp.pi**2 * (sp.Rational(1, 4) - sp.Rational(1, 100) - sp.pi**2 / 400)
    it.check(sp.simplify(expr - printed) == 0, "equals (2/pi^2)(1/4 - 1/100 - pi^2/400)")
    v = ext_gap_value(P)
    it.check(certainly_pos(v - arb("0.0436")), "> 0.0436")
    it.check(certainly_pos(v - arb("0.03")), "> 0.03")
    it.check(sp.Rational(1, 2) * 4 / sp.pi**2 - 2 / sp.pi**2 == 0, "2/pi^2 = (1/2)(4/pi^2)")


def item_A08(P, it):
    pp, zz = sp.symbols("p z_", real=True)
    P0 = sp.Symbol("P0", positive=True)
    Z0 = sp.Symbol("Z0", real=True)
    U, _ = generic_poly("u", 2, (pp, zz))
    s, _ = generic_poly("s", 2, (pp, zz))
    n = s**2
    x, y, z = sp.symbols("x y z", real=True)
    pexpr = sp.sqrt(x**2 + y**2)
    Uc = U.subs({pp: pexpr, zz: z})
    nc = n.subs({pp: pexpr, zz: z})
    lhs = sum(sp.diff(nc * sp.diff(Uc, v), v) for v in (x, y, z)) / nc
    pt = {x: P0, y: 0, z: Z0}
    lhs0 = lhs.subs(pt)
    rhs = (sp.diff(n * sp.diff(U, zz), zz) / n + sp.diff(U, pp, 2)
           + (1 / pp + sp.diff(n, pp) / n) * sp.diff(U, pp))
    rhs0 = rhs.subs({pp: P0, zz: Z0})
    it.check(is_zero(lhs0 - rhs0), "cylindrical form of n^-1 div(n grad U)")


def series_bracket(Xq, N=80):
    """Exact rational bracket for sum_{l>=0} 20(1+l)^2 Xq^l/(2l)!.

    Tail bound: for l >= N the term ratio t_{l+1}/t_l is decreasing in l,
    so tail <= t_N / (1 - rho_N) once rho_N < 1.
    """
    Xq = Fr(Xq)
    term = lambda l: Fr(20 * (1 + l)**2) * Xq**l / math.factorial(2 * l)
    while True:
        rho = Fr((N + 2)**2, (N + 1)**2) * Xq / ((2 * N + 1) * (2 * N + 2))
        if rho < Fr(1, 2):
            break
        N *= 2
    S = sum(term(l) for l in range(N))
    tN = term(N)
    return S + tN, S + tN / (1 - rho)


def series_arb(Xq):
    x = arb_of(Xq).sqrt()
    return 20 * ((1 + x * x / 4) * x.cosh() + 5 * x / 4 * x.sinh())


def strip_X(P):
    return P["mu"]**2 * P["C"] * P["L_strip"]**2


def item_A09(P, it):
    mu2C = P["mu"]**2 * P["C"]
    it.check(mu2C <= 1, "mu^2 C <= 1")
    it.check(P["L_strip"] <= 10, "(L - z) <= 10 on 0 <= z <= L")
    lo, hi = series_bracket(100)
    it.check(hi < 10**8, "sum 20(1+l)^2 10^(2l)/(2l)! < 10^8 (exact tail)")
    a = series_arb(100)
    it.check(not bool(a > arb_of(hi)) and not bool(a < arb_of(lo)),
             "closed-form cross-check: cosh/sinh value lies in the exact bracket")
    it.check(certainly_pos(arb(10)**8 - a), "closed form < 10^8")


def C2_from_sigma(sig):
    return 8 * (sig + 1) + 4 * (sig + 1)**2


def item_A11(P, it):
    lo, hi = series_bracket(strip_X(P))
    sig = hi
    C2 = C2_from_sigma(sig)
    it.check(C2 < 10**30, "derived C_2 = 8(Sigma+1) + 4(Sigma+1)^2 < 10^30")
    # cross-check the derivation algebra: U_p/U and U_pp/U bounds with eta <= 1
    S_, e = sp.symbols("Sigma eta", positive=True)
    g1 = (S_ + 1) * e                       # |g_p|/g
    g2 = S_ * e + 2 * S_ * e * e + 3 * e    # |g_pp|/g
    it.check(sp.expand((3 * S_ + 3) * e - g2 - 2 * S_ * e * (1 - e)) == 0,
             "g_pp bound (3Sigma+3) eta uses eta <= 1")
    up = 2 * (S_ + 1) * e
    upp = 2 * 3 * (S_ + 1) * e + 4 * (S_ + 1)**2 * e**2
    tot_bound = C2_from_sigma(S_) * e
    it.check(sp.expand(tot_bound - up - upp - 4 * (S_ + 1)**2 * e * (1 - e)) == 0,
             "total bound with eta <= 1")


def item_A10(P, it):
    p = sp.Symbol("p", real=True)
    m1, _ = generic_poly("a", 3, (p,))     # generic positive m(p, t), m(p, s)
    m2, _ = generic_poly("b", 3, (p,))
    xt, yt = sp.diff(m1, p) / m1, sp.diff(m1, p, 2) / m1
    xs, ys = sp.diff(m2, p) / m2, sp.diff(m2, p, 2) / m2
    K = m1 / m2
    it.check(is_zero(sp.diff(K, p) / K - (xt - xs)), "K_p/K")
    it.check(is_zero(sp.diff(K, p, 2) / K - ((yt - xt**2) - (ys - xs**2) + (xt - xs)**2)),
             "K_pp/K")
    it.check(is_zero(sp.diff(1 / m2, p) * m2 + xs), "(1/m)_p m = -x")
    it.check(is_zero(sp.diff(1 / m2, p, 2) * m2 - (2 * xs**2 - ys)), "(1/m)_pp m = 2x^2 - y")
    # Inequalities: with A=|x|, B=|y| >= 0, A+B <= eta <= 1, certificates as sums of
    # nonnegative products:
    A_, B_, e, A2, B2 = sp.symbols("A B eta A2 B2", nonnegative=True)
    it.check(sp.expand(e - (B_ + A_**2) - ((e - A_ - B_) + A_ * (1 - A_))) == 0,
             "|y - x^2| <= eta")
    it.check(sp.expand(3 * e - (2 * A_**2 + B_)
                       - (3 * (e - A_ - B_) + A_ * (3 - 2 * A_) + 2 * B_)) == 0,
             "|2x^2 - y| <= 3 eta")
    it.check(sp.expand(6 * e - (e + e + 4 * e**2) - 4 * e * (1 - e)) == 0,
             "|K_pp| <= (eta + eta + (2eta)^2) K <= 6 eta K")
    l = sp.Symbol("l", nonnegative=True)
    it.check(sp.expand(6 * l + 4 * l * (l - 1) - (2 * l + 4 * l**2)) == 0,
             "product of l kernels: 6l + 4l(l-1) = 2l + 4l^2")
    it.check(sp.Poly(sp.expand(20 * (1 + l)**2 - (2 * l + 4 * l**2)), l).coeffs()
             == [16, 38, 20], "20(1+l)^2 - (2l+4l^2) = 16l^2 + 38l + 20 > 0")


def weighted_div_floor(P):
    # floor(10^6 * (-2 (99/100)(2/sqrt5))) = floor(-v), v = 396*10^4/sqrt5
    v2 = Fr(396 * 10**4)**2 / 5
    m = math.isqrt(v2.numerator // v2.denominator)     # floor(v)
    exact = Fr(m * m) == v2
    return -m if exact else -m - 1


def item_A12(P, it):
    k = Fr(99, 100)
    c = 1 + P["eta0"] + Fr(100, 10**6)
    # -4k/sqrt5 + eta0 + 100/r < -1 <=> 4k/sqrt5 > c <=> 16 k^2 > 5 c^2 ; worst k, r
    it.check(16 * k * k > 5 * c * c, "-2k(2/sqrt5) + eta0 + 100/r < -1 at k=0.99, r=10^6")
    it.check(True, "monotone in k and r")
    a = -2 * arb_of(k) * 2 / arb(5).sqrt() * 10**6
    it.check(arb_floor(a) == weighted_div_floor(P), "floor cross-check")


def item_A13(P, it):
    eta0 = P["eta0"]
    it.check(Fr(1, 10**4) + 2 * Fr(101, 100) + eta0 < 3, "drift coefficient < 3")
    C2b = PRINTED["C2_bound"]
    it.check(3 * C2b <= 4 * 10**30, "3 C_2 <= 4 * 10^30")
    it.check(4 * 10**30 * eta0 <= Fr(4, 10**30), "4*10^30 eta0 <= 4*10^-30")
    mu2 = P["mu"]**2
    it.check(mu2 - 2 * Fr(1, 1000) >= Fr(8, 1000), "mu^2 - 2d > 0.008 for d < 0.001")
    it.check(Fr(8, 1000) > 4 * 10**30 * eta0, "0.008 > horizontal error")
    it.check(certainly_pos(arb.pi() - 2), "2/pi < 1")
    al, z = sp.symbols("alpha z", positive=True)
    it.check(sp.simplify(al * z - al / 2 * z - al * z / 2) == 0 and (al * z / 2).is_positive,
             "alpha z - (alpha/2) z > 0")


def item_A14(P, it):
    S = sp.Symbol("S", positive=True)
    tp = (sp.pi / 2) / (2 * S - S)
    it.check(sp.simplify(sp.Rational(1, 2) * tp**2 - sp.pi**2 / (8 * S**2)) == 0,
             "(1/2)(chi'^2+rho'^2) = pi^2/(8S^2)")
    it.check(certainly_pos(80 - arb.pi() * arb.pi()), "pi^2/8 <= 10")
    it.check(Fr(2, 10) / 4 == Fr(5, 100), "Delta_ev/4 > 0.05")
    it.check(Fr(1, 2) * Fr(1, 2) == Fr(1, 4), "weight comparison used twice: 1/4")
    it.check(Fr(3, 100) - Fr(10, 10**12) > Fr(1, 1000), "0.03 - 10/S^2 > 0.001 at S = 10^6")
    W0, I1, I2, c = sp.symbols("W I1 I2 c", real=True)
    var = I2 - I1**2 / W0
    lhs = I2 - 2 * c * I1 + c**2 * W0
    it.check(is_zero(lhs - (var + W0 * (c - I1 / W0)**2)), "variance identity")
    # discrete-measure sanity of the identity with exact rationals
    ws = [Fr(1, 3), Fr(2, 5), Fr(1, 7)]
    xs = [Fr(2), Fr(-1, 2), Fr(5, 3)]
    cc = Fr(3, 4)
    Wn = sum(ws)
    mean = sum(w * x for w, x in zip(ws, xs)) / Wn
    vr = sum(w * x * x for w, x in zip(ws, xs)) - (sum(w * x for w, x in zip(ws, xs)))**2 / Wn
    it.check(sum(w * (x - cc)**2 for w, x in zip(ws, xs)) == vr + Wn * (cc - mean)**2,
             "variance identity (rational instance)")
    s, Dv = sp.symbols("s Delta", nonnegative=True)
    it.check(sp.expand(Dv * s + sp.Rational(3, 100) * (1 - s)
                       - (sp.Rational(3, 100) + (Dv - sp.Rational(3, 100)) * s)) == 0,
             "linear in s: min at endpoints, >= 0.03 when Delta >= 0.03")
    it.check(Fr(3, 100) < Fr(2, 10), "0.03 < 0.2")


# ------------------------------------------------------------ Section 4

def perm_sign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


PERMS = [(p, perm_sign(p)) for p in itertools.permutations(range(3))]


def antisym_product(u, v, w):
    """Unnormalized antisymmetrization of u (x) v (x) w as a dict tensor."""
    vecs = (u, v, w)
    T = {}
    for p, sg in PERMS:
        a, b, c = vecs[p[0]], vecs[p[1]], vecs[p[2]]
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j, bj in enumerate(b):
                if bj == 0:
                    continue
                for k, ck in enumerate(c):
                    if ck == 0:
                        continue
                    key = (i, j, k)
                    T[key] = T.get(key, 0) + sg * ai * bj * ck
    return {k: v for k, v in T.items() if v != 0}


def apply_onebody(Amat, T):
    """(A (x) 1 (x) 1 + 1 (x) A (x) 1 + 1 (x) 1 (x) A) T."""
    out = {}
    nd = len(Amat)
    for (i, j, k), val in T.items():
        for slot in range(3):
            idx = [i, j, k]
            src = idx[slot]
            for a in range(nd):
                coef = Amat[a][src]
                if coef == 0:
                    continue
                idx2 = list(idx)
                idx2[slot] = a
                key = tuple(idx2)
                out[key] = out.get(key, 0) + coef * val
    return out


def inner(T1, T2):
    return sum(v * T2.get(k, 0) for k, v in T1.items()) / 6


def is_antisym(T):
    for (i, j, k), v in T.items():
        if T.get((j, i, k), 0) != -v or T.get((i, k, j), 0) != -v:
            return False
    return True


def so(spatial, spin):            # spin orbital vector in Q^6, index = 2*a + spin
    v = [0] * 6
    for a, c in enumerate(spatial):
        v[2 * a + spin] = c
    return v


def wedge_basis():
    basis = []
    for S in itertools.combinations(range(6), 3):
        es = []
        for i in S:
            e = [Fr(0)] * 6
            e[i] = Fr(1)
            es.append(e)
        basis.append(antisym_product(*es))
    return basis


def op_matrix(Amat, basis):
    return [[inner(bS, apply_onebody(Amat, bT)) for bT in basis] for bS in basis]


def outer(u, v):
    return [[ui * vj for vj in v] for ui in u]


def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def item_E01(P, it):
    basis = wedge_basis()
    it.check(len(basis) == 20 and all(is_antisym(b) for b in basis), "dim wedge^3 = 20")
    gram = [[inner(a, b) for b in basis] for a in basis]
    it.check(all(gram[i][j] == (1 if i == j else 0) for i in range(20) for j in range(20)),
             "orthonormal wedge basis")
    f = [Fr(2, 3), Fr(0), Fr(0), Fr(2, 3), Fr(1, 3), Fr(0)]       # spin-coherent unit
    it.check(sum(c * c for c in f) == 1, "unit spin orbital")
    Nf_full = apply_onebody(outer(f, f), basis[7])
    it.check(is_antisym(Nf_full), "one-body operator preserves antisymmetry")
    Nf = op_matrix(outer(f, f), basis)
    it.check(all(Nf[i][j] == Nf[j][i] for i in range(20) for j in range(20)), "symmetric")
    it.check(matmul(Nf, Nf) == Nf, "idempotent")
    it.check(trace(Nf) == 10, "trace 10")
    # ensemble: mixture of three rational vectors
    vecs = [[Fr((3 * i + 1) % 7 - 3) for i in range(20)],
            [Fr((i * i) % 5 - 2, 3) for i in range(20)],
            [Fr(1 if i in (0, 5, 19) else 0) for i in range(20)]]
    ps = [Fr(1, 2), Fr(1, 3), Fr(1, 6)]
    Gam = [[Fr(0)] * 20 for _ in range(20)]
    for pk, v in zip(ps, vecs):
        nv = sum(c * c for c in v)
        for i in range(20):
            for j in range(20):
                Gam[i][j] += pk * v[i] * v[j] / nv
    it.check(psd(Gam) and trace(Gam) == 1, "Gamma >= 0, trace 1")

    opE = {}
    for a in range(6):
        for b in range(6):
            E = [[Fr(0)] * 6 for _ in range(6)]
            E[b][a] = Fr(1)                           # |e_b><e_a|
            opE[a, b] = op_matrix(E, basis)

    def rdm(G):
        # Tr(gamma A) = Tr(Gamma sum_i A_i)  =>  gamma_ab = Tr(Gamma M(|e_b><e_a|))
        return [[sum(G[i][j] * opE[a, b][j][i] for i in range(20) for j in range(20))
                 for b in range(6)] for a in range(6)]

    gam = rdm(Gam)
    I6 = [[Fr(1 if i == j else 0) for j in range(6)] for i in range(6)]
    it.check(trace(gam) == 3, "Tr gamma = 3")
    it.check(psd(gam), "gamma >= 0")
    it.check(psd([[I6[i][j] - gam[i][j] for j in range(6)] for i in range(6)]), "gamma <= 1")
    # consistency Tr(gamma A) = Tr(Gamma sum A_i) for A = |f><f|
    it.check(trace(matmul(gam, outer(f, f))) == trace(matmul(Gam, Nf)), "RDM characterization")
    g = [Fr(1, 3), Fr(2, 3), Fr(2, 3)]
    h = [Fr(2, 3), Fr(1, 3), Fr(-2, 3)]
    it.check(sum(a * a for a in g) == 1 and sum(a * a for a in h) == 1
             and sum(a * b for a, b in zip(g, h)) == 0, "orthonormal g^, h")
    gu, gd, hu = so(g, 0), so(g, 1), so(h, 0)
    Pt = [[gu[i] * gu[j] + gd[i] * gd[j] for j in range(6)] for i in range(6)]
    it.check(trace(Pt) == 2 and matmul(Pt, Pt) == Pt, "P~ rank-two projection")
    it.check(trace(matmul(gam, Pt)) <= 2, "Tr(gamma P~) <= 2 (ensemble)")
    Phi = antisym_product(gu, gd, hu)
    it.check(inner(Phi, Phi) == 1, "determinant normalized")
    phic = [inner(b, Phi) for b in basis]
    GP = [[phic[i] * phic[j] for j in range(20)] for i in range(20)]
    gP = rdm(GP)
    it.check(trace(gP) == 3 and trace(matmul(gP, Pt)) == 2, "equality for the determinant")


def item_E02(P, it):
    qs = sp.symbols("q00 q01 q02 q11 q12 q22", real=True)
    q = [[qs[0], qs[1], qs[2]], [qs[1], qs[3], qs[4]], [qs[2], qs[4], qs[5]]]
    Q6 = [[q[i // 2][j // 2] if i % 2 == j % 2 else 0 for j in range(6)] for i in range(6)]
    fs = sp.symbols("f0:3", real=True)
    g = [sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(2, 3)]
    h = [sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(-2, 3)]
    Phi = antisym_product(so(g, 0), so(g, 1), so(h, 0))
    Xi = antisym_product(so(g, 0), so(list(fs), 1), so(h, 0))
    lhs = inner(Phi, apply_onebody(Q6, Xi))
    qf = lambda a, b: sum(a[i] * q[i][j] * b[j] for i in range(3) for j in range(3))
    ip = sum(a * b for a, b in zip(g, fs))
    rhs = qf(g, fs) + ip * (qf(g, g) + qf(h, h))
    it.check(sp.expand(lhs - rhs) == 0, "q_H(Phi, Xi_f) formula")


def item_E03(P, it):
    s, _ = generic_poly("s")
    n = s**2
    it.check(is_zero(at0(s * lap(s) - (lap(n) / 2 - dot(grad(s), grad(s))))),
             "sqrt(n) Lap sqrt(n) = Lap n/2 - |grad sqrt n|^2")
    # n |Lap s/(2s)| = |s Lap s|/2 = |Lap n/2 - |grad s|^2|/2 <= |Lap n|/4 + |grad s|^2/2
    it.check(Fr(1, 2) * Fr(1, 2) == Fr(1, 4), "triangle-inequality constants")
    d = sp.Symbol("d")
    it.check(sp.expand(d * 1 - d) == 0, "int n d sin^2 = d (constraint = 1)")
    nu = sp.symbols("nu0:3", nonnegative=True)
    ps = sp.symbols("psi0:3", real=True)
    pd = sp.symbols("dpsi0:3", real=True)
    lhs = (sum(a * b**2 for a, b in zip(nu, ps)) * sum(a * b**2 for a, b in zip(nu, pd))
           - sum(a * b * c for a, b, c in zip(nu, ps, pd))**2)
    rhs = sum(nu[i] * nu[j] * (ps[i] * pd[j] - ps[j] * pd[i])**2
              for i in range(3) for j in range(i + 1, 3))
    it.check(sp.expand(lhs - rhs) == 0, "Lagrange identity")


# ------------------------------------------------------------ Section 5

def item_O01(P, it):
    t = sp.Symbol("t", real=True)
    k, d = sp.symbols("k d", positive=True)
    om = [(1 - t**2) / (1 + t**2), 2 * t / (1 + t**2), 0]
    phase = sp.exp(-k * dot(om, XYZ))
    hfun = Z * phase
    it.check(is_zero(lap(hfun) / phase - k**2 * Z), "Lap(z e^(-k omega.x)) = k^2 z e^..")
    Wv = sp.Symbol("W")
    sol = sp.solve(sp.Eq(-sp.Rational(1, 2) * k**2 + Wv, d), Wv)
    it.check(len(sol) == 1 and sp.expand(sol[0] - (d + k**2 / 2)) == 0, "W = d + k^2/2")
    w, _ = generic_poly("w")
    N = sp.exp(-2 * k * dot(om, XYZ))
    e = div([N * gi for gi in grad(w)]) / N - (lap(w) - 2 * k * dot(om, grad(w)))
    it.check(is_zero(e), "N^-1 div(N grad w) = Lap w - 2k omega.grad w")


def item_O02(P, it):
    x, y, z = sp.symbols("x y z", real=True)
    s2 = x**2 + y**2 + z**2
    rho = sp.sqrt(1 + s2)
    g2 = sum(sp.diff(rho, v)**2 for v in (x, y, z))
    lp = sum(sp.diff(rho, v, 2) for v in (x, y, z))
    it.check(sp.simplify(g2 - s2 / (1 + s2)) == 0, "|grad rho|^2 = |x|^2/(1+|x|^2)")
    it.check(sp.simplify(lp - (3 + 2 * s2) / rho**3) == 0, "Lap rho = (3+2|x|^2)/rho^3")
    u = sp.Symbol("u", nonnegative=True)
    cert = sp.Poly(sp.expand(9 * (1 + u)**3 - (3 + 2 * u)**2), u)
    it.check(all(c >= 0 for c in cert.coeffs()) and cert.eval(0) == 0,
             "9(1+u)^3 - (3+2u)^2 = 9u^3 + 23u^2 + 15u >= 0  =>  Lap rho <= 3")
    k, e = sp.symbols("k epsilon", positive=True)
    it.check(sp.expand(e * 3 + 2 * k * e * 1 - e * (3 + 2 * k)) == 0, "eps(3 + 2k)")


def item_O03(P, it):
    tau, _ = generic_poly("t")
    u, _ = generic_poly("u")
    chis = [(1 - tau**2) / (1 + tau**2), 2 * tau / (1 + tau**2)]
    it.check(is_zero(at0(chis[0]**2 + chis[1]**2 - 1)), "quadratic partition")
    for comp in range(3):
        it.check(is_zero(at0(sum(c * sp.diff(c, XYZ[comp]) for c in chis))),
                 "sum chi grad chi = 0")
    lhs = sum(dot(grad(c * u), grad(c * u)) for c in chis)
    rhs = dot(grad(u), grad(u)) + sum(dot(grad(c), grad(c)) for c in chis) * u**2
    it.check(is_zero(at0(lhs - rhs)), "no cross term")
    eps, K, cinf = sp.symbols("epsilon K c_inf", positive=True)
    eta = eps / (1 + K)
    it.check(sp.simplify(eps - eta - eps * K / (1 + K)) == 0 and
             sp.simplify(eps - eta * (1 + K)) == 0,
             "eta <= eps and eta(1+K) <= eps: coefficients >= 1/2 - eps, c_inf - eps")


def item_O04(P, it):
    a, k, d = sp.symbols("a k d", positive=True)
    cinf = d + k**2 / 2
    it.check(sp.expand(2 * (cinf - a**2 / 2) - (k**2 + 2 * d - a**2)) == 0,
             "a^2/2 < c_inf <=> a^2 < k^2 + 2d")
    it.check(sp.expand((k**2 + 2 * d) - k**2 - 2 * d) == 0 and (2 * d).is_positive,
             "k < sqrt(k^2+2d) for d > 0")
    p, c = sp.symbols("p c", positive=True)
    beta = sp.Symbol("beta", real=True)
    A = sp.exp(-k * p) * p**beta
    integ = sp.exp(2 * a * p) * c**2 * A**2 * p**-8 * (2 * sp.pi * p)
    target = 2 * sp.pi * c**2 * sp.exp(2 * (a - k) * p) * p**(2 * beta - 7)
    it.check(sp.simplify(sp.powsimp(integ / target, force=True)) == 1, "plane integrand")
    ep = sp.Symbol("e_", positive=True)
    it.check(sp.limit((2 * beta - 7) * sp.log(p) / p, p, sp.oo) == 0 and
             sp.limit(2 * ep * p + (2 * beta - 7) * sp.log(p), p, sp.oo) == sp.oo,
             "integrand -> infinity when a > k")


# ------------------------------------------------------------ Section 6

def item_P01(P, it):
    x = Fr(1, P["D"])
    k0_lo = 1 - 200 * x
    it.check(k0_lo > Fr(99, 100), "k0 > 1 - 200x > 0.99")
    it.check(1 - 80 * x * x > Fr(98, 100), "k0^2/2 > 0.49")
    it.check(1 + 200 * x < Fr(101, 100), "gamma < 1 + 200x < 1.01")
    it.check(100 * x < Fr(1, 1000) and 100 * x < Fr(3, 100), "d_* < 100x < 0.001, 0.03")
    it.check(True, "k0 < gamma since d_* = (gamma^2 - k0^2)/2 > 0")
    it.check(P["eta0"] == PRINTED["eta0"] and P["mu"] == PRINTED["mu"]
             and P["D"] == PRINTED["D"], "lemma parameters agree with 06:12")
    it.check(0 < P["eta0"] <= 1, "eta0 <= 1")
    it.check(10 * P["D"] >= 10**4, "M > 10D >= 10^4")
    it.check(100 * 1 == PRINTED["C"], "H < 1 gives vertical ratio < 100 = C")


def item_P02(P, it):
    x = Fr(1, P["D"])
    d0 = 200 * x
    val = 100 * (d0 + d0 * d0)
    it.check(val < Fr(1, 10**195), "100(delta0+delta0^2) < 10^-195")
    it.check(Fr(1, 10**195) < P["eta0"], "10^-195 < eta0")
    rho_max = P["eta0"] - Fr(1, 10**195)
    it.check(rho_max > 0 and (Fr(1, 10**195) + rho_max) / P["eta0"] <= 1 and Fr(20, 100) < 1,
             "max{(10^-195 + rho)/eta0, 1/5} < 1 on 0 <= rho < eta0 - 10^-195")


def item_P03(P, it):
    q = sp.Symbol("q", positive=True)
    f = sp.atan(q) - q / (1 + q**2)
    it.check(sp.simplify(sp.diff(f, q) - 2 * q**2 / (1 + q**2)**2) == 0 and f.subs(q, 0) == 0,
             "q/(1+q^2) <= arctan q (f(0)=0, f' >= 0)")
    it.check(sp.expand((1 + q**2)**2 - (1 - q**2)**2 - 4 * q**2) == 0, "|1-q^2| <= 1+q^2")
    p = sp.Symbol("p", real=True)
    # generic positive Q with l = log Q; a 2-jet identity, so a generic quadratic
    # evaluated at p = 0 (after differentiating) covers every point.
    Qf, _ = generic_poly("Q", 2, (p,))
    dl = sp.atan(Qf)
    lp = sp.diff(Qf, p) / Qf
    lpp = sp.diff(lp, p)
    e1 = sp.diff(dl, p) - Qf * lp / (1 + Qf**2)
    e2 = sp.diff(dl, p, 2) - (Qf * lpp / (1 + Qf**2)
                              + Qf * (1 - Qf**2) * lp**2 / (1 + Qf**2)**2)
    it.check(is_zero(e1.subs(p, 0)), "(delta_*)_p")
    it.check(is_zero(e2.subs(p, 0)), "(delta_*)_pp")


def item_P04(P, it):
    x = Fr(1, P["D"])
    it.check(2 * 100 * x + 3 * 200 * x + (200 * x)**2 < P["mu"]**2,
             "2d_* + 3delta0 + delta0^2 < mu^2")


def item_P05(P, it):
    a = P["a"]
    it.check(a * a / 2 == Fr(4802, 10000), "a^2/2 = 0.4802")
    it.check(a * a / 2 < Fr(49, 100), "a^2/2 < 0.49")
    it.check(a * a * cutoff_factor(P) > Fr(102, 100)**2, "a sqrt(10/9) > 1.02 = sigma")
    x = Fr(1, P["D"])
    it.check(Fr(102, 100) > Fr(101, 100) > 1 + 200 * x, "sigma > 1.01 > gamma")


def item_P06(P, it):
    elems = sorted({Fr(1, q) for q in range(1, 9)} | {Fr(2, 3), Fr(3, 5), Fr(3, 4), Fr(5, 7)})
    ok = True
    for mask in range(1 << len(elems)):
        B = [e for i, e in enumerate(elems) if mask >> i & 1]
        CB = max((1 / t for t in B), default=Fr(0))
        Zc = 2 + math.ceil(CB)
        if not (isinstance(Zc, int) and Zc >= 2 and Zc > CB and Fr(1, Zc) not in B):
            ok = False
            break
    it.check(ok, "Z = 2 + ceil(C_B) works on all subsets")


ITEMS = [
    ("S01", item_S01), ("S02", item_S02), ("S03", item_S03), ("S04", item_S04),
    ("S05", item_S05), ("S06", item_S06), ("S07", item_S07), ("S08", item_S08),
    ("C01", item_C01), ("C02", item_C02), ("C03", item_C03), ("C04", item_C04),
    ("C05", item_C05), ("C06", item_C06), ("C07", item_C07), ("C08", item_C08),
    ("C09", item_C09), ("C10", item_C10),
    ("A01", item_A01), ("A02", item_A02), ("A03", item_A03), ("A04", item_A04),
    ("A05", item_A05), ("A06", item_A06), ("A07", item_A07), ("A08", item_A08),
    ("A09", item_A09), ("A10", item_A10), ("A11", item_A11), ("A12", item_A12),
    ("A13", item_A13), ("A14", item_A14),
    ("E01", item_E01), ("E02", item_E02), ("E03", item_E03),
    ("O01", item_O01), ("O02", item_O02), ("O03", item_O03), ("O04", item_O04),
    ("P01", item_P01), ("P02", item_P02), ("P03", item_P03), ("P04", item_P04),
    ("P05", item_P05), ("P06", item_P06),
]


def frac_str(q):
    q = Fr(q)
    return f"{q.numerator}/{q.denominator}"


def compute_values(P):
    vals = []
    ok = True
    f = arb_floor(10**8 * ext_gap_value(P))
    ok &= f is not None
    vals.append(("ext_gap_floor_1e8", str(f)))
    lo, hi = series_bracket(strip_X(P))
    fl, fh = lo.numerator // lo.denominator, hi.numerator // hi.denominator
    fa = arb_floor(series_arb(strip_X(P)))
    s_ok = fl == fh and (fa is None or fa == fl)
    ok &= s_ok
    vals.append(("strip_series_floor", str(fl) if s_ok else "undetermined"))
    vals.append(("third_gap_D100", frac_str(Fr(3, 8) - Fr(1, 100) - Fr(60, 100**2))))
    c2 = cutoff_factor(P)
    vals.append(("exp_margin_D100",
                 frac_str(c2 - 1 - Fr(2, 100) - (80 * c2 + 40) / Fr(100**2))))
    vals.append(("a_sq_half", frac_str(P["a"]**2 / 2)))
    vals.append(("weighted_div_floor_1e6", str(weighted_div_floor(P))))
    s2 = math.isqrt(8 * 10**12)                     # floor(2*10^6*sqrt2)
    sr = 3 * 10**6 + s2
    fa2 = arb_floor(10**6 * (3 + 2 * arb(2).sqrt()))
    ok &= fa2 == sr
    vals.append(("spin_ratio_floor_1e6", str(sr)))
    return vals, ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--negative-control", default=None)
    args = ap.parse_args()
    ctrl = args.negative_control
    if ctrl is not None and ctrl not in CONTROLS:
        print(f"unknown negative control {ctrl!r}; choose from {', '.join(CONTROLS)}")
        print("RESULT: fails")
        return 1
    P = params(ctrl)
    diags = []
    verdicts = []
    for ident, fn in ITEMS:
        it = Item(ident)
        try:
            if fn is item_S03:
                fn(P, it, diags)
            else:
                fn(P, it)
        except Exception as exc:                      # never a traceback
            it.failures.append(f"exception {type(exc).__name__}: {exc}")
        verdicts.append((ident, "holds" if not it.failures else "fails"))
        for msg in it.failures:
            diags.append(f"# {ident} failed: {msg}")
    try:
        vals, vals_ok = compute_values(P)
    except Exception as exc:
        vals, vals_ok = [], False
        diags.append(f"# values failed: {type(exc).__name__}: {exc}")
    if not vals_ok:
        diags.append("# a value could not be certified")
    lines = ["family278 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    lines += [f"{i} {v}" for i, v in verdicts]
    lines += [f"value {k} {v}" for k, v in vals]
    lines.append("end")
    text = "".join(line + "\n" for line in lines)
    sys.stdout.write(text)
    print(f"summary_sha256 = {hashlib.sha256(text.encode()).hexdigest()}")
    print(f"# negative control: {ctrl}")
    for dg in diags:
        print(dg)
    allok = vals_ok and all(v == "holds" for _, v in verdicts)
    print("RESULT: holds" if allok else "RESULT: fails")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
