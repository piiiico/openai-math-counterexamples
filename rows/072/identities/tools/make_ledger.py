#!/usr/bin/env python3
"""Write ../identities.json: the family 072 ledger (checked and not-checked items).

Run from the packet directory: python3 tools/make_ledger.py
Item ids and order must equal check.ITEMS; the script refuses otherwise.
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PACKET = os.path.dirname(HERE)
sys.path.insert(0, PACKET)

import check  # noqa: E402

FUNC = "sympy Function calculus: F0, F1 = F0', ... with declared derivatives (formal complex chain rule), arguments expanded, difference cancelled to 0"
JET = "generic cubic jet sum c_j (z - z0)^j with symbolic real and imaginary parts, real partial derivatives at z0, rational cancellation to 0"
POS = "sympy with positive symbols (powsimp, cancellation to 0 or ratio 1)"
CERT = "explicit certificate: target = sum of nonnegative rational multiples of products of factors that are >= 0 on the box (polynomials with nonnegative coefficients in r, t >= 0, or 1 - r, 1 - t, r - r_min), checked by exact expansion"
TRIG = "sympy; cos, sin replaced by c, s and the numerator reduced modulo c^2 + s^2 - 1"
GAUSS = "exact Gaussian rationals as Fraction pairs; multisets compared with collections.Counter"

ITEMS = {
    "M01": ("01:35-36", "the maps of K are exactly F = 2i f o m, m(z) = (z-i)/(z+i)",
            "m(i) = 0 and 2i m'(i) = 1, so f(0) = 0, f'(0) = 1 give F(i) = 0, F'(i) = 1 (the converse direction is not checked)",
            "sympy, exact cancellation"),
    "M02": ("01:61-62", "1-|m(z)|^2 = 4y/|z+i|^2, |Q_F(z)| = |z+i|^2/(4|f'(m(z))|)",
            "1 - |m|^2 - 4y/(x^2+(y+1)^2) = 0 and |2i m'(z)|^2 = 16/|z+i|^4 in real coordinates",
            "sympy, real and imaginary parts in real symbols, cancellation to 0"),
    "M03": ("01:43-45, 01:63-67", "strip estimate |Q_F| <= C/y (|x| <= 2, 0 < y <= 1); c = 1/4",
            "from |f'| >= (1-rho)/(1+rho)^3 and M02: |Q_F| <= |z+i|^4 (1+rho)^4/(16y); 8 - |z+i|^2 = (2-|x|)(2+|x|) + (1-y)(3+y) >= 0 on the strip, so C = 64 works; local quarter radius s|f'(0)|/4 = 1/8 at s = 1/2, c = 2 * 1/8 = 1/4",
            "sympy identity with positive symbols plus an exact certificate; the explicit C = 64 is our derivation (the paper gives no value). The second assertion is |F| >= c = 1/4 on |m(z)| >= 1/2 (by injectivity); only the arithmetic of c is checked"),
    "G01": ("01:72-76", "z.w = x + y w is a group on H with identity i and inverse z^# = (-x+i)/y",
            "closure Im(z.w) = y Im w, associativity, two-sided identity and inverse", "sympy, componentwise cancellation"),
    "G02": ("01:79-84", "T_zF in K; eq:action: T_w(T_zF) = T_{z.w}F, Q_{T_zF}(w) = Q_F(z.w)/Q_F(z)",
            "(T_zF)(i) = 0, (T_zF)'(i) = 1, and both identities for a generic holomorphic F", FUNC),
    "D01": ("01:94-104", "eq:dyadic: L^n = v sum_j A_{u_j+iv}, abscissae sums of +-2^-l; F = z - i gives ||L^n|| >= 1",
            "for n = 1..10, the weighted products obtained by composing L = (A_a + A_b)/2 with itself n times (A_pA_c = A_{p.c}) are exactly weight v at each u_j + iv; the sign sums give the same abscissae; Q_{z-i} = 1 so (L^n 1)(z - i) = total weight = 1; every n by induction (PROOF.md section 1)",
            GAUSS),
    "D02": ("01:149-150", "n/log(1/(1-r)) -> 1/log 2",
            "v = 2^-n <= 1 - r < 2v gives (n-1) log 2 < log(1/(1-r)) <= n log 2, and n/(n log 2), n/((n-1) log 2) both tend to 1/log 2",
            "sympy exact logarithms and limits"),
    "P01": ("01:123-129", "m^{-1}(re^{i theta}) = x + iy, x = -2r sin(theta)/d, y = (1-r^2)/d, d = 1 - 2r cos(theta) + r^2",
            "m(m^{-1}(zeta)) = zeta for m^{-1}(zeta) = i(1+zeta)/(1-zeta), and the real and imaginary parts equal the printed x, y", TRIG),
    "P02": ("01:130", "|x| <= 1, 1/2 <= y/v <= 4",
            "with t = -cos(theta) in [0, 1] (contains the arc, t >= 1/sqrt2) and r in [1/2, 1]: d^2 - 4r^2 sin^2 >= 0; 2(1-r^2) - (1-r)d >= 0 (y >= (1-r)/2 >= v/2); 2(1-r)d - (1-r^2) >= 0 (y <= 2(1-r) < 4v)",
            CERT),
    "P03": ("01:131-133", "dx/dtheta = (4r^2 - 2r(1+r^2) cos theta)/d^2",
            "the theta-derivative of the P01 expression for x minus the printed quotient reduces to 0", TRIG),
    "P04": ("01:133", "dx/dtheta >= 1/16",
            "16(4r^2 + 2r(1+r^2)t) - d^2 >= 0 on r in [1/2, 1], t in [0, 1] by an explicit certificate; the value 4/9 at r = 1/2, theta = pi is recorded",
            CERT + "; the bound is far from tight (dx/dtheta = 4/9 at r = 1/2, theta = pi); no minimum is certified"),
    "P05": ("01:135-143", "the rebased point lies in a fixed rectangle; |Q_F(x+iy)| <= C|Q_F(u_j+iv)|; |f'|^{-1} = 4|Q_F|/|x+i(y+1)|^2",
            "(u+iv)^#.(x+iy) = (x-u)/v + iy/v, which lies in [-1,1] x [1/2,4] under the hypothesis |x - u_j| <= v and P02; and Q_F(x+iy) = Q_F(u+iv) Q_{T_{u+iv}F}(w); the |f'|^{-1} identity is M02 at z + i = x + i(y+1)",
            FUNC + "; the constant C itself (compactness) is not checked"),
    "L01": ("02:32-50", "L g = tau(g-1) <= tau(1-1/M) g, ||L^n|| <= M[tau(1-1/M)]^n, M >= tau/(tau-rho), mu_tau L = tau mu_tau - (tau/M) delta",
            "all relations in two exact 2x2 positive models (L = [[2,1],[2,3]], rho = 4; L = [[1,1],[4,1]], rho = 3; tau = rho + 1, rho + 1/2; n = 1..8), with R_tau = (I - L/tau)^-1",
            "sympy rational matrices; a finite model of the operator algebra, not the operator on C(K)"),
    "L02": ("02:53-60", "A_{u+iv}A_{2+i} = A_{u+2v+iv}; the telescoped difference mu A_{2+i} - mu = rho^-n v(mu A_{1+v+iv} - mu A_{-1+v+iv})",
            "(u+iv).(2+i) = u+2v+iv, and for n = 1..10 the right-translated grid minus the grid is exactly {1+v+iv} minus {-1+v+iv}",
            GAUSS),
    "L03": ("02:71-89", "rho mubar = (1/2) int_{-1/2}^{3/2} mu A_{t+i/2} dt = mubar A_{i/2}; multiplicative 2-periodicity; A_{ih}A_{s+i} = A_{hs+i}A_{ih}; nu A_{iy} = y^-beta nu",
            "the four affine products, the change of variables for a generic quartic test g, 2^-beta rho = 1 (definitional: rho = 2^beta, recorded as exponent bookkeeping only), and int over one period of a log-periodic trigonometric test is independent of the start",
            "sympy exact integration; the test functions are finite-dimensional families, so the change of variables is checked on them, not for every continuous test"),
    "K01": ("02:99-101", "q_F = iy Q_F'/Q_F = -iy F''/F'", "difference cancels for Q = 1/F'", FUNC),
    "K02": ("02:102-104", "k = (beta+2)/3, 3(k-1) = beta - 1, 3/4 <= k <= 1",
            "identity, and k(1/4) = 3/4, k(1) = 1 with dk/dbeta > 0", "sympy"),
    "K03": ("02:105-106", "q_{T_zF}(w) = q_F(z.w)", "difference cancels for generic F", FUNC),
    "K04": ("02:118-122", "d_y|Q_F| = |Q_F| a_F / y, Laplacian |Q_F| = |Q_F| |Q_F'/Q_F|^2",
            "both identities at the base point for Q = exp(g), g a generic cubic jet", JET),
    "K05": ("02:110-123", "eq:moments: E a_F(i) = -beta, E|q_F(i)|^2 = beta(beta+1)",
            "the y-derivative and the Laplacian of E|Q_F(x+iy)| = y^-beta at i, read through K04 with Q_F(i) = 1",
            "sympy; differentiation under E is assumed (not-checked N05)"),
    "E01": ("03:36-37", "(T_zF)(z^#) = -F(z)Q_F(z)/y", "difference cancels using z.z^# = i and F(i) = 0", FUNC),
    "E02": ("03:34-40", "for fixed z != i, E[|F'(z)|^2|F(z)|^-3] = y^(-beta-3) E|F(z^#)|^-3",
            "|Q_F| |T_zF(z^#)|^-3 = y^3 |F'|^2 |F|^-3 from E01, and y^-beta / y^3 = y^(-beta-3)", POS),
    "E03": ("03:45-47", "z -> z^# preserves |m(z)|, inverts the height, absolute Jacobian y^-3; the weight becomes y^beta",
            "(z^#)^# = z, |m(z^#)|^2 = |m(z)|^2, Im z^# = 1/y, det D(z^#) = y^-3, and Y^(beta+3) Y^-3 = Y^beta", "sympy"),
    "E04": ("03:70-74", "submean with 3k = beta + 2: (y^k/|F(z)|)^3 <= C_beta int_{B(z,y/2)} (Im w)^beta |F|^-3",
            "y^(3k) = y^(beta+2), and with (Im w)^beta >= (y/2)^beta and area pi y^2/4 the constant C_beta = 2^(beta+2)/pi works",
            POS + "; subharmonicity of |1/F|^3 is classical (not re-proved)"),
    "E05": ("03:85-90", "H(s) = int_s^inf (y-s) H''(y) dy; Laplacian(psi o F) = |F'|^2 (Laplacian psi) o F",
            "the integration by parts for H = (a0 + a1 y + a2 y^2) e^-y, and the chain rule for a generic quadratic F and a generic cubic psi(u, v)",
            "sympy exact integration and polynomial expansion"),
    "E06": ("03:112-130", "witness bound y|F'(z)| <= 4|F(z)-xi|; rebased point in [-1,1] + i[1/2,1]; summed area O(h^(2k-1)), finite because k > 1/2",
            "the quarter radius y|F'|/4 on B(z, y) (definitional; B(z, y) lies in H); with h = e + g, y = h + e and |x' - x| = h - f (e, g, f >= 0), the slacks 1 - |x'-x|/y, 1 - h/y and h/y - 1/2 are ratios of polynomials with nonnegative coefficients; (C/h)(C h^k)^2 = C^3 h^(2k-1); 2k - 1 >= 1/2 on beta in [1/4, 1]",
            POS),
    "E07": ("03:43-44", "int_{|omega| >= c} |omega|^-3 dA(omega) is finite",
            "in polar coordinates the integral equals 2 pi/c", "sympy exact integration"),
    "J01": ("04:15-16", "real derivative columns (F'/k)(k + q_F) and (iF'/k)(k - 1 + q_F)",
            "d_x G_F and d_y G_F of G_F = F - iyF'/k minus the printed columns cancel", FUNC),
    "J02": ("04:19", "k^2 J_F = k(k-1) + (2k-1) a_F + |q_F|^2",
            "k^2 times the determinant of the real 2x2 matrix of the J01 columns (F' = p1 + i p2, F'' = i q F'/y, q = a + ib), divided by |F'|^2, minus the printed right side, cancels",
            "sympy, real symbols, cancellation to 0"),
    "J03": ("04:20", "k^2 E J_F(i) = (4 beta - 1)(beta + 2)/9",
            "the J02 polynomial with E a(i), E|q(i)|^2 from K05 and k = (beta+2)/3 (J02 is affine in a and |q|^2, so expectation is linear)", "sympy"),
    "J04": ("00:135-136, 04:20", "the expected Jacobian is positive for beta > 1/4 and zero at beta = 1/4",
            "the J03 polynomial vanishes at 1/4, has exactly one root in [1/4, 1] (Sturm count) and is positive at 1", "sympy Poly.count_roots (exact)"),
    "C01": ("04:24-28", "Laplacian l = -k/y^2, (l_x, l_y) = (-Re r_0, k/y + Im r_0)",
            "for l = k log y - (1/2) log|F - xi|^2 with F a generic cubic jet and xi symbolic, at the base point", JET),
    "C02": ("04:30-31", "critical points are exactly G_F(z) = xi; a pole is not a preimage",
            "solving r_0 = -ik/y for xi gives xi = F - iyF'/k = G_F (computed); that a pole is not a preimage is the written remark F - xi = iyF'/k != 0 (not computed)", "sympy solve, cancellation"),
    "C03": ("04:32-39, 05:22-24", "eq:critical-value V = k y^(k-1)|Q_F|, r_0' = k(k+q_F)/y^2; V^3 = k^3 y^(beta-1)|Q_F|^3; eq:target-weight",
            "r_0' at G_F(z) = xi cancels against k(k+q)/y^2 for generic F (computed); V = k y^(k-1)/|F'| from |F - xi| = y|F'|/k, which is the C02 relation written in moduli (entered by hand); 3k - 3 = beta - 1 gives the cube, and eq:target-weight is the same cube identity rearranged",
            FUNC + "; " + POS),
    "C04": ("04:180-185", "the angle form (X1 dX2 - X2 dX1)/|X|^2 used with Stokes is closed",
            "d of the form vanishes identically off X = 0 for generic smooth X1(x, y), X2(x, y)", "sympy undefined functions, cancellation of the numerator"),
    "H01": ("04:41-44", "Hess l = (k/y^2)[[-(k+a), b], [b, k-1+a]] at a critical point",
            "second derivatives of l at z0 for a generic cubic jet with xi = G_F(z0); the gradient vanishes there and each entry matches with q = -iy0 F''(z0)/F'(z0)", JET),
    "H02": ("04:46-49", "det Hess l = -(k^4/y^4) J_F; trace negative; J > 0 saddle, J < 0 maximum",
            "det of the H01 Hessian plus (k^4/y^4) J_F cancels with J_F from J02; trace = -k/y^2; the classification follows from the signs", JET),
    "A01": ("04:107-114", "eq:G-action and eq:V-action",
            "G_{T_tF}(w) = (G_F(t.w) - F(t))/(Y F'(t)) for generic F; J_{T_tF}(w) = J_F(t.w) since the J02 polynomial has free symbols only a, b, k (q alone) and K03 gives q_{T_tF}(w) = q_F(t.w); T_tF(w) - eta = (F(t.w) - xi)/(Y F'(t)) and the power bookkeeping Y^(1-k)",
            FUNC + "; " + POS),
    "A02": ("04:79-81", "d_xi[log V_xi(z_j(xi))](v) = Re(v/(F(z_j(xi)) - xi))",
            "directional derivative in xi of -(1/2) log|F - xi|^2 at fixed source point (the source derivative vanishes by criticality)", "sympy, real symbols"),
    "T01": ("05:12-21", "area formula: omega_F J_{F,+-} on the source equals y^(beta-1)|Q_F|^3 per preimage on the target",
            "omega_F |J| / (|J| |F'|^2) = y^(beta-1) |Q_F|^3", POS + "; the measure-theoretic area formula itself is not-checked N12"),
    "T02": ("05:38-46", "spatial density dx dy/y; integral 2 log 2 on the box",
            "y^(beta-1) y^-beta = 1/y, and int_{|x|<=1, 1<=y<=2} dx dy/y = 2 log 2", "sympy exact integration"),
    "T03": ("05:49", "G_F(i) = -i/k for every F", "F(i) = 0, F'(i) = 1, y = 1 in G_F", "sympy"),
    "T04": ("05:62-104", "B and B' boxes, 2S log Y and 2(S+NY)(log Y + 2 log N), the limits",
            "the containment B -> B' with the ordered hypotheses as nonnegative slack parameters (each slack is a polynomial with nonnegative coefficients), both box integrals, and lim_{Y->inf} lim_{S->inf} of the ratio of the computed integrals = 1",
            "sympy exact integration and limits"),
    "B01": ("06:12-17", "J_F = 0 at k = 3/4 means |q + 1/4|^2 = 1/4, so |q| >= 1/4, |F''/F'| >= 1/(4y)",
            "the whole J02 polynomial at k = k(1/4) equals |q - c|^2 - R^2 with c = -1/4, R^2 = 1/4 (compared as polynomials); |q| >= 1/2 - 1/4", "sympy Poly"),
    "B02": ("06:21-24", "b_eps is harmonic", "Laplacian of b_eps is 0", "sympy simplification of an exact expression"),
    "B03": ("06:26-32", "b_eps <= u on the boundary of [-1,1] x [eps,1]; positive coefficient at i/2",
            "b_eps itself equals -log 4 on the sides and the top; on the bottom b_eps = -log 4 + log(1/eps) phi with phi derived from b_eps, phi = cos(omega x) sinh(pi(1-eps)/2)/sinh(pi/2), cos(omega x) in [0,1] since |omega| = pi/2, and the sinh ratio in (0,1) (sinh increasing, cosh = 1 + 2 sinh^2(u/2)); the coefficient at i/2, derived from b_eps, equals 1/(2 cosh(pi/4)) > 0",
            "sympy exact identities (rewrite in exp)"),
    "F01": ("06:46-52, 00:31-37, 00:44-52", "M_{-1} <= C(1-r)^-b with eps = 1/4 - b; Kraetzer's value at p = -1 is 1/4",
            "after the contradiction is resolved (beta < 1/4, so this item does not use the convention beta >= 1/4): 2^b (2^(1-n))^-b = 2^(bn) and t^-b decreasing, so 2^(bn) < 2^b (1-r)^-b; the image of b in (0, 1/4) under b -> 1/4 - b is exactly (0, 1/4); p^2/4 = 1/4 at p = -1 and the two branches agree at |p| = 2",
            POS),
}

NOT_CHECKED = [
    ("N01", "01:10-23", "the classical Koebe distortion and quarter theorems (eq:koebe, eq:local-quarter)", "cited classical results (Duren); used as inputs by M03, E06"),
    ("N02", "01:38-67", "lem:compact: compactness and metrizability of K, joint continuity, uniform bounds", "Montel and Hurwitz arguments; analytic, not an identity"),
    ("N03", "01:86-111", "boundedness and positivity of A_z and L on C(K), the norm identity, submultiplicativity and the limit rho, 0 <= beta <= 1", "functional analysis; only the group and dyadic algebra (D01) is checked"),
    ("N04", "01:113-151", "prop:disk: the compactness constant in |Q_F(x+iy)| <= C|Q_F(u_j+iv)|, the four-arc cover, the limit n/log(1/(1-r)) -> 1/log 2", "analytic; the arc geometry (P01-P05) is checked"),
    ("N05", "02:22-95, 02:123-126", "prop:law: eigenmeasure by weak limits, Riesz representation, horizontal and scale averaging as measures; differentiating under expectation in lem:moments", "measure theory; only the algebra of each display (L01-L03, K05) is checked"),
    ("N06", "03:27-49", "lem:area-tail: Tonelli, the injectivity area bound int_{|omega|>=c} |omega|^-3 dA < inf", "analytic; the identities E01-E03 are checked"),
    ("N07", "03:51-99", "lem:infinity: escape at infinity and the horizontal-length bound", "analytic; the exponent bookkeeping E04 and the identities E05 are checked"),
    ("N08", "03:101-149", "prop:compact-levels: marked-cell covering, the limsup null set, omitted and attained targets", "analytic; E06 checks the displayed inequalities and exponents"),
    ("N09", "04:52-105", "lem:good: Sard in the plane, null tie sets, Borel measurability of goodness", "measure theory and differential topology; A02 checks the target differential"),
    ("N10", "04:117-199", "lem:count: the superlevel index count, Jordan curves, Hopf's tangent-turning argument, Stokes", "topological proof (Jordan curves, Hopf, Stokes), not computed; the displayed eq:index-count is its conclusion, and C04 checks only that the angle form is closed"),
    ("N11", "04:201-268", "prop:pair: rank pairing, Borel branch enumeration, equivariance", "descriptive set theory; the equivariance identity eq:V-action is A01"),
    ("N12", "05:10-21", "eq:area-formula as an integral identity (countable charts, disjointification)", "measure theory; T01 checks the weight"),
    ("N13", "05:27-118", "lem:base-good and prop:strict-transport: Tonelli, monotone convergence, the inequalities b <= A <= d", "measure theory; T02-T04 check the displayed integrals and limits"),
    ("N14", "06:8-53", "the minimum principle in lem:no-zero-J, a.s. vanishing at every point, the countable dense set, the root-limit constant C_b", "analytic; B01-B03 and F01 check the displayed algebra"),
    ("N15", "00:27-110", "literature statements (Kraetzer, Beliaev, Makarov, Hedenmalm-Shimorin 0.403, Sola 0.388, Beliaev-Smirnov) and the companion article", "citations, not computations"),
    ("N16", "04:270", "figures/rank-pairing (not pinned)", "illustration only"),
]


SECTIONS = os.path.join(PACKET, "source", "build", "sections")


def section_lengths():
    out = {}
    for name in sorted(os.listdir(SECTIONS)):
        if name.endswith(".tex"):
            with open(os.path.join(SECTIONS, name)) as fh:
                out[name[:2]] = sum(1 for _ in fh)
    return out


def bad_locations(entries):
    """Every 'SS:a' or 'SS:a-b' range must lie inside the pinned section file."""
    import re
    lengths = section_lengths()
    bad = []
    for ident, loc in entries:
        for sec, a, b in re.findall(r"\b(0[0-6]):(\d+)(?:-(\d+))?", loc):
            lo, hi = int(a), int(b or a)
            if not (1 <= lo <= hi <= lengths[sec]):
                bad.append((ident, loc))
    return bad


def run_verdicts():
    import contextlib
    import io
    check.CONTROL = None
    with contextlib.redirect_stdout(io.StringIO()):
        return dict(check.run_items())


def main():
    ids = [i for i, _ in check.ITEMS]
    if ids != list(ITEMS):
        print("item ids differ from check.ITEMS", file=sys.stderr)
        return 1
    bad = bad_locations([(i, v[0]) for i, v in ITEMS.items()] +
                        [(i, loc) for i, loc, _, _ in NOT_CHECKED])
    if bad:
        print(f"locations outside the pinned files: {bad}", file=sys.stderr)
        return 1
    verdicts = run_verdicts()
    ledger = {
        "schema": "family072-ledger-v1",
        "source_commit": check.SOURCE_COMMIT,
        "paper_dir": "preprints/A-strict-inverse-first-power-bound-for-univalent-functions-September-24-2026/build/sections",
        "row_pin": {"file": "00-introduction.tex",
                    "source_sha256": "d3b4c9ea6d03c59f1d402860c20e38923c2cdb922d0948530a6b8bed8229aed0"},
        "conventions": "Locations are <section>:<line> (01 = 01-compact-model.tex). z = x+iy in H, z.w = x + y w, z^# = (-x+i)/y, T_zF(w) = (F(z.w)-F(z))/(yF'(z)), Q_F = 1/F', m(z) = (z-i)/(z+i), k = (beta+2)/3, q_F = iyQ_F'/Q_F = a_F + i b_F, G_F = F - iyF'/k, J_F = det DG_F/|F'|^2, l = log(y^k/|F-xi|); beta in [1/4, 1] under eq:contrary (sections 02-05 and B01-B03); F01 uses beta < b < 1/4 after the contradiction.",
        "second_implementation": "independently re-derived by independent/independent_check.py (see independent/NOTES.md)",
        "checked": [
            {"id": i, "location": loc, "statement": st, "verified_form": vf,
             "method": me, "result": verdicts[i]}
            for i, (loc, st, vf, me) in ITEMS.items()
        ],
        "not_checked": [
            {"id": i, "location": loc, "statement": st, "result": "not-checked", "reason": why}
            for i, loc, st, why in NOT_CHECKED
        ],
    }
    with open(os.path.join(PACKET, "identities.json"), "w") as fh:
        json.dump(ledger, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    print(f"wrote identities.json: {len(ITEMS)} checked, {len(NOT_CHECKED)} not checked")
    return 0


if __name__ == "__main__":
    sys.exit(main())
