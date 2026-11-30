#!/usr/bin/env python3
"""Write identities.json, the itemized ledger (hand-curated data).

Run from the packet directory:  python3 tools/make_ledger.py
"""
import json
import pathlib

S = "main.tex:"
JETSYM = ("sympy Function differentiation in standard coordinates on R^m x R, "
          "jets substituted afterwards, u = sqrt(F^2+t^2) as a symbol U reduced "
          "mod U^2 - F^2 - t^2, at m = 1, 2, 3 (check.py); general m by the "
          "entry-type and block argument in PROOF.md section 1")
SYM = "sympy exact symbolic identity for symbolic m, gamma, k (check.py)"
RAD = ("radial Function profiles differentiated in x, |x| as a symbol R reduced "
       "mod R^2 - |x|^2, at m = 1, 2, 3, 9 (check.py); general m in PROOF.md "
       "section 2")
ODE = ("Function profiles F(r), y(r), P(r), derivatives replaced by eq. (radial), "
       "symbolic m, gamma, k (check.py)")
POLY = "sympy polynomials over QQ, exact rational arithmetic (check.py)"
CERT = ("exact identity: difference = nonnegative combination of factors whose "
        "signs are hypotheses (check.py)")
STURM = ("exact univariate nonnegativity on an interval: square-free "
         "decomposition and Sturm root counts (sympy count_roots), endpoint and "
         "rational sample signs (check.py)")
WRIT = "written argument (PROOF.md)"
IND = "independently re-derived by independent/independent_check.py (see independent/NOTES.md)"

L = [
 ("R01", S + "141-143", "D^2u = (F/u) H + (F^2/u^3)(dt - (t/F) dF)^2",
  "every entry of the Hessian of u = sqrt(F(x)^2 + t^2) equals the entry of the right side, F generic", JETSYM, "holds"),
 ("R02", S + "145-153", "pointwise basis X_i = e_i + zeta F_i e_t, e_t; change-of-basis determinant one; D^2u has diagonal blocks (F/u)H and F^2/u^3 (so D^2u > 0)",
  "S = [X_1..X_m, e_t]: det S = 1 and S^T D^2u S = diag((F/u)H, F^2/u^3) with zero off-diagonal blocks; positivity then follows for F > 0, H > 0", JETSYM, "holds"),
 ("R03", S + "154-156", "det D^2u = F^(m+2) u^(-(m+3)) det H",
  "direct determinant of the Hessian of u minus F^(m+2) U^(-(m+3)) det H reduces to 0", JETSYM, "holds"),
 ("R04", S + "157-158", "det H = F P^(-gamma) is equivalent to P = (F/det H)^((m+2)/(m+3))",
  "gamma = (m+3)/(m+2): F P^(-gamma) at P = (F/det H)^((m+2)/(m+3)) has log-coefficients (0, 0, 1) in (F, P, det H), and 1/gamma = (m+2)/(m+3); positive reals", SYM, "holds"),
 ("R05", S + "159-161", "w = (det D^2u)^(-(m+2)/(m+3)) = P h(zeta), h = (1+zeta^2)^(k/2)",
  "with det D^2u = F^(m+2) u^(-(m+3)) F P^(-gamma), w and P (u/F)^k have equal log-coefficients in (F, P, u) for k = m+2; 1 + zeta^2 = (u/F)^2; -(m+2)/(m+3) = -(n+1)/(n+2) at n = m+1 (line 42)", SYM, "holds"),
 ("R06", S + "165-167", "d zeta(X_i) = 0; D^2 zeta(X_i, X_j) = -(zeta/F) F_ij",
  "Hessian of zeta = t/F(x) evaluated on the X_i", JETSYM, "holds"),
 ("R07", S + "169-172", "D^2w(X_i,X_j) = h P_ij - (P/F) zeta h' F_ij, w_tt = (P/F^2) h''",
  "w = P(x) h(t/F(x)) with h an arbitrary function (h, h', h'' as symbols)", JETSYM, "holds"),
 ("R08", S + "174-179", "eq. trace: (F/u) tr((D^2u)^(-1) D^2w) = h tr(H^(-1) D_x^2 P) + (P/F)((1+zeta^2) h'' - m zeta h')",
  "traces via adjugates (tr(adj(M) W)/det M), h arbitrary", JETSYM, "holds"),
 ("R09", S + "180-186", "(1+zeta^2)h'' - m zeta h' = k(1+zeta^2)^(k/2-1)(1 + (k-1-m)zeta^2) = k h, because k = m+2",
  "first equality for symbolic k, m; k h minus it equals k (1+zeta^2)^(k/2-1) zeta^2 (m+2-k), so the second equality holds identically iff k = m+2 (k != 0)", SYM, "holds"),
 ("R10", S + "40-42, 57-60, 186-188", "eq. trace zero, times the positive determinant, gives eq. affine; exponent (det D^2u)^(-11/12) for n = 10",
  "with U = adj(D^2u) and the true w = P (F^2+t^2)^((m+2)/2) F^(-(m+2)) differentiated directly: sum_ij U^ij w_ij = det(D^2u) (u/F) h (tr(H^(-1) D^2P) + k P/F); (n+1)/(n+2) = 11/12 at n = 10", JETSYM, "holds"),
 ("Q01", S + "191-200", "radial F: eigenvalues y' (radial) and y/r (m-1 tangential); det D_x^2F = y'(y/r)^(m-1); tr((D_x^2F)^(-1) D_x^2P) = P''/y' + (m-1)P'/y",
  "D^2F = y' Pi + (y/r)(I - Pi), D^2P = P'' Pi + (P'/r)(I - Pi), Pi = x x^T/r^2; eigenvectors x and x_1 e_j - x_j e_1; explicit inverse; trace; det directly for m <= 3", RAD, "holds"),
 ("Q02", S + "201-206", "substituting into eq. reduced and multiplying the second equation by y' y^(m-1) gives the equivalent system eq. radial",
  "r^(m-1)(det H - F P^(-gamma)) = y^(m-1) y' - r^(m-1) F P^(-gamma); (y^(m-1)P')' + k y' y^(m-1) P/F = y' y^(m-1)(second equation); k y' y^(m-1) P/F = k r^(m-1) P^(1-gamma) under the first equation (r, y, y' > 0)", ODE, "holds"),
 ("Q03", S + "211-214", "m = 9, k = 11, gamma = 12/11",
  "k = m+2 = 11 and gamma = (m+3)/(m+2) = 12/11 at m = 9", POLY, "holds"),
 ("Q04", S + "307-315", "eq. regular: F' = y, P' = Z, y' = G = r^8 F P^(-12/11)/y^8, Z' = -8 (G/y) Z - 11 r^8 P^(-1/11)/y^8",
  "eq. radial at m = 9 solved for y' and P''", ODE, "holds"),
 ("L01", S + "232-234, 281-290", "q = y/r, j = -y^(m-1)P'/(k r^m); the fixed point equations give y = r q; rho = r v turns eq. q, eq. j into eq. integral; differentiation proves eq. radial",
  "F = f(r^2/2), P = p(r^2/2): F'(r) = r f_s(r^2/2) = r q, and p_s = -k j q^(1-m) gives y^(m-1) P' = -k r^m j (the flux of line 234); the actual kernels m int_0^1 v^(m-1) f(v^2 s) p(v^2 s)^(-gamma) dv and int_0^1 v^(m-1) p(v^2 s)^(1-gamma) dv at s = r^2/2 become, under v = rho/r (Integral.transform), the two integrals of eq. integral; d/dr of both integral equations gives both equations of eq. radial (symbolic m, gamma, k). The contraction and smoothness of the fixed point are not checked (N01)", SYM, "holds"),
 ("L02", S + "226-227, 291-295", "q(0) = 1, j(0) = 1/m, f_s(0) = 1, p_s(0) = -k/m = -11/9; these are the claimed Hessians D^2F(0) = I, D^2P(0) = -(11/9) I",
  "averages at f = p = 1 (m = 9, k = 11); Hessian at 0 of g(|x|^2/2) equals g'(0) I for m = 1, 2, 3, 9", POLY + "; " + SYM, "holds"),
 ("T01", S + "342-346", "A, B > 0 from F, y, y' > 0; B = r^m F P^(-gamma)/y^m",
  "B = r y'/y with y' from eq. radial", ODE, "holds"),
 ("T02", S + "347-351", "Adot = A(1+B-A), Bdot = B(m + A + gamma C - m B)",
  "r d/dr of A = r y/F and of B = r^m F P^(-gamma)/y^m, derivatives from eq. radial", ODE, "holds"),
 ("T03", S + "352-356", "Cdot = C(1 + C - (m-1)B) + k A B, using Cdot = C + C^2 - r^2 P''/P and AB = r^(m+1) P^(-gamma)/y^(m-1)",
  "the first auxiliary identity without the system; AB and Cdot with P'' from eq. radial", ODE, "holds"),
 ("T04", S + "357-359", "Ddot = (k-D)A - (m-1)D + B D(1 + (1-gamma)D)",
  "r d/dr of D = C/B with B = r^m F P^(-gamma)/y^m", ODE, "holds"),
 ("T05", S + "331-337, 361", "eq. autonomous (substituting eq. constants)",
  "the general-m system at m = 9, k = 11, gamma = 12/11 equals the printed polynomials", POLY, "holds"),
 ("T06", S + "338-339, 363-368", "F = 1+O(r^2), y = r+O(r^3), y' = 1+O(r^2), P' = -(11/9)r+O(r^3); (A,B,D) -> (0,1,0); A, B, D > 0 for small r",
  "f = 1 + s + f2 s^2 + f3 s^3, p = 1 - (11/9)s + p2 s^2 + p3 s^3 (f2, f3, p2, p3 symbolic), s = r^2/2: A = r^2 + O(r^4), B = 1 + O(r^2), D = (11/9) r^2 + O(r^4). Smoothness of f, p is lem:local (N01)", SYM, "holds"),
 ("S01", S + "97-98, 371-375", "F = r^(9/2): A = 9/2, B = 7/2; P = (F/det D_x^2F)^(11/12) is a positive constant times r^(-33/2): C = 33/2, D = 33/7",
  "exact exponents at m = 9; additionally this (F, P) satisfies both equations of eq. radial (not stated in the paper) and F^2 = |x|^9 matches eq. singular", SYM, "holds"),
 ("B01", S + "389-390", "the upper corner a* = (9/2, 7/2, 33/7) satisfies V(a*) = 0",
  "exact substitution", POLY, "holds"),
 ("B02", S + "391-399", "each V_i is nondecreasing in the other two coordinates on the box; nonzero cross derivatives A, B, (12/11)B^2, 11-D, D(1-D/11), all >= 0 because 0 <= D <= 33/7 < 11",
  "the off-diagonal Jacobian is exactly these five entries plus dV1/dD = 0; each univariate entry is >= 0 on its box interval", STURM, "holds"),
 ("B03", S + "400-401", "on each upper face, comparison with a* gives the corresponding V_i <= 0",
  "exact affine face forms V1|A=9/2 = -(9/2)(7/2-B); V2|B=7/2 = -(7/2)(9/2-A) - (147/11)(33/7-D); V3|D=33/7 = -(44/7)(9/2-A) - (132/49)(7/2-B), nonnegative coefficients", CERT, "holds"),
 ("B04", S + "402-403", "on the lower faces A = 0, B = 0, D = 0 the components are 0, 0 and 11A",
  "exact restriction; the D = 0 coefficient must be the printed 11", POLY, "holds"),
 ("B05", S + "406-409", "(z - Pi z) . V(Pi z) <= 0",
  "coordinatewise over the 27 below/inside/above patterns: each face restriction is affine in the other two coordinates and has the required sign (<= 0 upper, >= 0 lower) at the four vertices of its closed face (Pi z lies on that face)", POLY + "; " + WRIT, "holds"),
 ("B06", S + "423-426", "coordinates tending to (0,1,0) lie below all three upper bounds for small r",
  "0 < 9/2, 1 < 7/2, 0 < 33/7 with positivity from T06", POLY, "holds"),
 ("G01", S + "437-439", "0 <= C = B D <= 33/2",
  "33/2 - B D = (7/2)(33/7 - D) + D (7/2 - B) on the box; equality at a*", CERT, "holds"),
 ("G02", S + "441-448", "d log F, d log y, d log P / d log r are A, B, -C; the three integrated two-sided bounds",
  "log-derivatives symbolic; the integrated exponents are derived from the box bounds (u_A, u_B, max B D = u_B u_D) and must equal the printed 9/2, 7/2, 33/2; widening from r to R exact; the integration of a bounded log-derivative is written", SYM + "; " + WRIT, "holds"),
 ("G03", S + "449", "|P'(r)| = C(r)P(r)/r <= (33/2) P(r_0)/r_0",
  "(33/2)P0/r0 - CP/r = (33/2 - C)P0/r0 + C(P0 - P)/r0 + C P (r - r0)/(r r0), each term >= 0", CERT, "holds"),
 ("G04", S + "458-459", "Hessian eigenvalues y' > 0 and y/r > 0 for r > 0; at the origin the Hessian is I",
  "from Q01 (eigenvalues) and the D^2F(0) part of L02 (f_s(0) = 1 and the Hessian of g(|x|^2/2) at 0); positivity of y' and y/r is the continuation hypothesis (Q04, N05)", POLY, "holds"),
 ("G05", S + "473-474", "u(0,t) = sqrt(1+t^2), so u is not a quadratic polynomial",
  "d^3/dt^3 sqrt(1+t^2) at t = 1 is -3/(4 sqrt 2) != 0 (its square is 9/32), while a quadratic polynomial restricted to a line has zero third derivative", SYM, "holds"),
 ("X01", "observation (not a claim of the paper), " + S + "350-359", "stationary points of the general-m system with A, B != 0",
  "A = 1+B and the B-coordinates are the roots of a monic quadratic with discriminant (m-9)(m-1)(m+3)^2/64 (checked at each integer m scanned; the independent implementation derives it symbolically); for m = 2..8 there is no real stationary point with A, B != 0 (the origin is stationary for every m); at m = 9, B = 7/2 is a double root and a* is the only stationary point with A, B, D > 0; the least m >= 1 with such a point is 9", POLY, "holds"),
]

N = [
 ("N01", S + "220-280, 296", "lem:local: existence of the fixed point (contraction in K), smoothness of f, p, and the extension across s = 0",
  "analysis (contraction mapping, induction on derivatives); outside scope. Only the substitutions (L01) and the values at 0 (L02) are checked"),
 ("N02", S + "405-421", "invariance of the box: Lipschitz bound, C^1 squared distance, d/dlog r d^2 <= 2 L d^2, Gronwall",
  "analysis; outside scope. Only the input inequality (z - Pi z) . V(Pi z) <= 0 (B05) is checked"),
 ("N03", S + "450-454", "prop:global continuation: compactness of the state set and extension past R",
  "ODE continuation theory; outside scope. The bounds it uses (G01-G03) are checked"),
 ("N04", S + "432, 456-457, 463-472", "smoothness of the radial extensions and of u on R^10, entire-ness, and the extension of eq. reduced to x = 0 by continuity",
  "analysis; outside scope"),
 ("N05", S + "305-306, 316", "maximal continuation exists and is a regular smooth ODE for r > 0; y' > 0 throughout",
  "qualitative ODE statements; outside scope (y' = G > 0 is immediate from Q04 when F, P, y > 0)"),
 ("N06", S + "27-110", "abstract and introduction: literature statements (Trudinger-Wang, Calabi, Chern, Du, Sun-Xing-Xu) and the description of the singular example's regularity",
  "not mathematical identities of the construction; outside scope (only F^2 = |x|^9 in S01)"),
 ("N07", "openai/math lean/docs/353.md; The affine Bernstein theorem in dimensions three through nine", "the n <= 9 rigidity companion",
  "a different paper; outside scope"),
]


def main():
    out = {
        "schema": "family353-ledger-v1",
        "source_commit": "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb",
        "paper_file": "preprints/Smooth-Nonquadratic-Affine-Maximal-Graph-in-Dimension-Ten-October-5-2026/build/source/main.tex",
        "source_sha256": "72593e7c344863b0eb11abbf06b982c11b33f3b9a94c0b8d8aa66e931068ee4b",
        "conventions": ("Section 2: m >= 1, k = m+2, gamma = (m+3)/(m+2), n = m+1, H = D_x^2 F, "
                        "zeta = t/F, h = (1+zeta^2)^(k/2), w = (det D^2u)^(-(n+1)/(n+2)). From line 211: "
                        "m = 9, k = 11, gamma = 12/11. V = right side of eq. autonomous in (A, B, D); "
                        "box [0,9/2] x [0,7/2] x [0,33/7]; a* = (9/2, 7/2, 33/7)."),
        "second_implementation": IND,
        "checked": [dict(id=i, location=loc, statement=st, verified_form=vf,
                         method=me, result=res) for i, loc, st, vf, me, res in L],
        "not_checked": [dict(id=i, location=loc, statement=st, reason=re)
                        for i, loc, st, re in N],
    }
    res = [x[5] for x in L]
    out["counts"] = {"checked": len(L), "holds": res.count("holds"),
                     "fails": res.count("fails"), "corrected": res.count("corrected"),
                     "not_checked": len(N)}
    path = pathlib.Path(__file__).resolve().parent.parent / "identities.json"
    path.write_text(json.dumps(out, indent=1, ensure_ascii=True) + "\n")
    print(out["counts"])


if __name__ == "__main__":
    main()
