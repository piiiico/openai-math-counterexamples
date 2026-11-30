#!/usr/bin/env python3
"""Write identities.json, the itemized ledger (hand-curated data).

Run from the packet directory:  python3 tools/make_ledger.py
"""
import json
import pathlib

S7 = "07-hartogs-metric.tex:"
S8 = "08-curvature.tex:"
S9 = "09-pinching.tex:"
WIRT = ("sympy, Wirtinger symbols (z, zbar independent), generic sympy Function "
        "phi(z, zbar); exact cancellation (check.py)")
TAY = ("exact degree-4 truncated Taylor model of lam psi + F(s) at the gauged "
       "point: Wirtinger symbols, generic jet symbols h, A, Abar, B and pure "
       "cubic terms with no reality constraint, F(s0 + delta) = sum F_k "
       "delta^k/k! with the printed F_k; derivatives read off as coefficients; "
       "curvature from eq. (curv:coordinate-formula); vertical normalization "
       "with a symbol sqrt_q reduced mod sqrt_q^2 - q (check.py)")
CPX = ("sympy complex expressions in real symbols (generic complex vectors, "
       "generic Hermitian forms), exact expansion (check.py)")
SYM = "sympy exact identity (check.py)"
CERT = ("exact certificate: the difference, after an explicit substitution "
        "making every variable positive, is a quotient of polynomials with "
        "nonnegative rational coefficients (check.py)")
IND = ("independently re-derived by independent/independent_check.py, which "
       "differentiates -log(1 - t0 exp(V + Vbar + phit)) directly and computes "
       "the Gram and Xi items in real arithmetic (see independent/NOTES.md)")

L = [
 ("M01", S7 + "35-48", "hatg = G + e^phi/(1-t)^2 theta (x) thetabar, G = lam I + x h, theta = dw + w partial phi",
  "every entry of the complex Hessian of lam psi - log(1 - e^phi |w|^2), phi generic, minus the right side cancels to 0", WIRT, "holds"),
 ("M02", S7 + "67-73", "q = x(1+x) = t/(1-t)^2; partial s = theta/w; hatg = lam I + x h + q partial s (x) conj(partial s)",
  "x(1+x) - t/(1-t)^2 = 0; partial s - theta/w = 0 in the holomorphic slots; every Hessian entry minus the log form cancels", WIRT, "holds"),
 ("M03", S7 + "59-64", "hatg at (z, 0) = lam I(z) + e^phi dw (x) dwbar; mixed blocks vanish",
  "the Hessian at w = wbar = 0 equals diag(lam I, e^phi) entrywise", WIRT, "holds"),
 ("M04", S7 + "89-100", "partial[-log(1-t)] = e^phi wbar/(1-t) theta, and |partial[-log(1-t)]|^2_{hatg^{-1}} = t",
  "covector identity from Function differentiation; norm alphabar^T hatg^{-1} alpha computed with a generic horizontal block G and the polynomial adjugate equals t", WIRT, "holds"),
 ("M05", S7 + "101-103", "|partial psi|^2_{I^{-1}} = |z|^2 for psi = -log(1 - |z|^2) on the unit ball of C^2",
  "alphabar^T I^{-1} alpha with I the Hessian of psi, via the adjugate of the polynomial matrix (1-r)^2 I, cancels to z1 zb1 + z2 zb2", WIRT, "holds"),
 ("M06", S7 + "79-87", "|grad f|_g^2 = 2 |partial f|^2_{hatg^{-1}} for g = 2 Re hatg",
  "for n = 1, 2, 3 (n = 3 is the ambient dimension), generic Hermitian hatg (independent/ checks n = 1, 2), real Gram matrix of 2 Re hatg(u,u), gradient gam = Greal xi: xi^T Greal xi = 2 alphabar^T hatg^{-1} alpha", CPX, "holds"),
 ("C01", S8 + "109-112", "F(s) = -log(1-e^s): F' = x, F'' = q, F''' = q(1+2x), F'''' = q(1+6x+6x^2)",
  "with T = e^s and d/ds = T d/dT, each derivative minus the printed value at x = T/(1-T) cancels to 0", SYM, "holds"),
 ("C02", S8 + "114-117", "psi at the center: Hessian I, (2,1) derivatives 0, (2,2) derivatives S_I",
  "direct derivatives of -log(1 - |z|^2) at z = 0", SYM, "holds"),
 ("C03", S8 + "124-132, 149-151", "K_{ik jbar} = x A, K_{iv jbar} = q h, K_{vv vbar} = q(1+2x); K_{ik vbar} = K_{vv jbar} = 0",
  "all 18 (2,1) and 18 (1,2) third derivatives of the model at the point against the printed table and its conjugate types", TAY, "holds"),
 ("C04", S8 + "133-153", "K_{ik jbar lbar} = lam S_I + x B + q S_h; K_{ik jbar vbar} = q A; K_{iv jbar vbar} = q(1+2x) h; K_{vv vbar vbar} = q(1+6x+6x^2); K_{ik vbar vbar} = 0; one-horizontal-three-vertical = 0",
  "all 36 (2,2) fourth derivatives of the model against the printed table", TAY, "holds"),
 ("C05", S8 + "170-174", "-q(1+6x+6x^2) + q(1+2x)^2 = -2 q^2",
  "-F4 + F3^2/F2 + 2 q^2 = 0 with the printed table (F2 = q is the vertical metric entry)", SYM, "holds"),
 ("C06", S8 + "160-169", "R_{i jbar 0 0bar} = -(1+2x) h + q h G^{-1} h = -D; R_{i 0bar k 0bar} = R_{i 0bar 0 0bar} = 0; R_{0 0bar 0 0bar} = -2",
  "components of eq. (curv:coordinate-formula) computed from the model, normalized by q^{-1/2} per vertical index", TAY, "holds"),
 ("C07", S8 + "80-90", "four-horizontal block: -lam S_I - q S_h + T_4, (T_4)_{i jbar k lbar} = -x h_{i jbar,k lbar} + x^2 G^{p ebar} h_{i ebar,k} h_{p jbar,lbar}",
  "all 16 four-horizontal components of the computed curvature against the formula, with G^{p ebar} = (G^{-1})[e, p] (08:67-70)", TAY, "holds"),
 ("C08", S8 + "91-94", "(T_3)_{i jbar k 0bar} = sqrt(q)(-h_{i jbar,k} + x G^{p ebar} h_{i ebar,k} h_{p jbar}) and its conjugate type",
  "16 of the 32 components with one vertical index (types i jbar k 0bar and i jbar 0 kbar; the other 16 are their Kahler-symmetric images) against the formula and its conjugate; C09 compares all 32", TAY, "holds"),
 ("C09", S8 + "74-82", "R = -lam S_I - q S_h - S_V - (S_{D+V} - S_D - S_V) + T_4 + T_3",
  "all 81 normalized components of the computed curvature against the right side, D = (1+2x) h - q h G^{-1} h", TAY, "holds"),
 ("C10", S8 + "101-105, 192-199", "(1+x) h <= D <= (1+2x) h when lam >= eigenvalues of h; eigen-ratio 1 + 2x - x(1+x) d/(lam + x d)",
  "the eigen-ratio of the D formula; the fraction is >= 0 and x - fraction = x(lam - d)/(lam + x d) >= 0 for lam = d + e (certificate); matrix identities D - (1+x) h = x h G^{-1}(lam I - h) and (1+2x) h - D = q h G^{-1} h for generic 2x2 h", SYM + "; " + CERT, "holds"),
 ("C11", S8 + "181-185", "||G^{-1}|| <= 1/(lam + c x), x^2 ||G^{-1}|| <= x/c",
  "x/c - x^2/(lam + c x) = lam x/(c(lam + c x)) >= 0; 1/(lam + c x) - 1/(lam + x d) >= 0 for d = c + e (eigenvalues of G^{-1} are 1/(lam + x d), d >= c)", CERT, "holds"),
 ("C12", S8 + "262-272, 295-296", "H_T = -(1/2) T_{a bbar c dbar} Xi^{a bbar} Xi^{c dbar}",
  "a generic tensor on C^3 with the Kahler and Hermitian symmetries (a generic Hermitian 6x6 matrix on symmetric index pairs, 36 real parameters) and generic u1, u2 in C^3", CPX, "holds"),
 ("C13", S8 + "273-275, 297-303", "H_{S_P} = P(u1,u1) P(u2,u2) + |c_P|^2 - 2 Re(c_P^2) = a_P + 3 b_P^2",
  "both equalities for a generic Hermitian P on C^3", CPX, "holds"),
 ("C14", S8 + "312-314, 326-329", "a_P >= b_P^2 for positive semidefinite P; a_V = b_V^2",
  "a_V - b_V^2 = 0, and a_P - b_P^2 = P(u1,u1) P(u2,u2) - |P(u1,u2)|^2 (so the inequality is Cauchy-Schwarz for P >= 0; it fails for indefinite P, e.g. P = diag(1,-1,1), u1 = e1, u2 = e2)", CPX, "holds"),
 ("C15", S8 + "330-346", "a_P = det A, a_V = det B, m_P = tr(adj(A) B); tr C >= 2 sqrt(det C) for positive semidefinite C",
  "the three Gram identities for generic horizontal P; (tr C)^2 - 4 det C = (C11 - C22)^2 + 4 C12^2; det(A) tr(A^{-1} B) = tr(adj(A) B). The sign of tr C (C >= 0) is a hypothesis, not checked; the inequality m_P >= 2 sqrt(a_P a_V) itself is N05", CPX, "holds"),
 ("C16", S8 + "359-372", "||Xi_HH||^2 = 2(a_I + b_I^2) <= 4 a_I; ||Xi_{H 0bar}||^2 = m_I + 2 b_I b_V; ||Xi_mix||^2 = 2(m_I + 2 b_I b_V)",
  "the three norms for generic u1, u2 in C^3, and a_I - b_I^2 = |u1_1 u2_2 - u1_2 u2_1|^2 (Lagrange), which gives the first inequality", CPX, "holds"),
 ("C17", S8 + "399-403", "H_{S_V} = 4 a_V; H_{S_{D+V} - S_D - S_V} = m_D + 6 b_D b_V",
  "both for a generic horizontal Hermitian D", CPX, "holds"),
 ("C18", S8 + "405-412", "-H_R = lam(a_I + 3b_I^2) + q(a_h + 3b_h^2) + 4a_V + m_D + 6 b_D b_V - H_{T4} - H_{T3}",
  "H of the explicit part -lam S_I - q S_h - S_V - (S_{D+V} - S_D - S_V) for generic horizontal h, D equals minus the displayed sum (the T terms enter linearly)", CPX, "holds"),
 ("C19", S8 + "202-226", "zero section: metric diag(lam I, 1); R_{i jbar k lbar} = -lam S_I, R_{i jbar 0 0bar} = -h, R_{0 0bar 0 0bar} = -2, all other types 0",
  "curvature at the origin of the truncated lam psi - log(1 - e^{phit} |W|^2) with the full gauged jets (h, A, Abar, B, pure cubic), all 81 components", TAY, "holds"),
 ("C20", S8 + "306-310", "the disk potential has normalized component -2 and real sectional curvature -2",
  "Gaussian curvature -(1/(2 Lam)) Laplacian(log Lam) of g = Lam(dX^2 + dY^2), Lam = 2/(1-|w|^2)^2, equals -2; R = -2 g^2 for -log(1 - w wbar) from eq. (curv:coordinate-formula); H/(2a) = R/g^2 for u2 = i u1", SYM, "holds"),
 ("P01", S9 + "19-31", "h = I, E = 2I, u1 = (e1, 1), u2 = (i e1, -i): a_h + 3b_h^2 + 4a_V + m_E + 6 b_E b_V = 4 + 4 + 4 - 12 = 0, Xi_mix = 0",
  "each of the four printed terms, their sum and the mixed blocks", CPX, "holds"),
 ("P02", S9 + "82-87", "((2-beta)(1+tau) - (1-tau))/2 = (1+3tau)/2 - beta(1+tau)/2",
  "exact identity in beta, tau", SYM, "holds"),
 ("P03", S9 + "90-95", "1 + 3tau^2 - ((1+3tau)/2)^2 = (3/4)(1-tau)^2, strict unless tau = 1",
  "identity, and the only root is tau = 1", SYM, "holds"),
 ("P04", S9 + "73-80", "for an h-orthonormal real pair the squared h-norms of u_H +- i v_H are 2(1 +- tau) (in some order), and the squared E-norms differ by 4|b_E|",
  "|u +- i v|_P^2 = P(u,u) + P(v,v) +- 2 b_P(u,v) for generic Hermitian h, E on C^2; with h(u,u) = h(v,v) = 1, Re h(u,v) = 0 this is 2(1 +- b_h) and a_h = 1", CPX, "holds"),
 ("P05", S9 + "73-76, 154-156", "|b_h|/sqrt(a_h), |b_E|/sqrt(a_h) invariant under a real basis change; Xi is multiplied by its determinant",
  "a_P -> det^2 a_P, b_P -> det b_P, Xi -> det Xi for a generic real 2x2 change, generic Hermitian P on C^3", CPX, "holds"),
 ("P06", S9 + "98-113", "the square-completion identity behind eq. (pinch:square): A + 3b_h^2 + 4U - 4 sqrt(U) sqrt(A)(sqrt(1+3tau^2) - beta(1+tau)/2) = (sqrt(A + 3b_h^2) - 2 sqrt(U))^2 + 2 beta(1+tau) sqrt(AU) (the inequalities of the chain are N11)",
  "the square completion A + 3tau^2 A + 4U - 4 sqrt(U) sqrt(A)(sqrt(1+3tau^2) - beta(1+tau)/2) = (s - 2 sqrt U)^2 + 2 beta(1+tau) sqrt(AU), s = sqrt(A) sqrt(1+3tau^2), as a polynomial identity mod w^2 = 1 + 3tau^2; and the arithmetic 2B sqrt U - 6B sqrt U = -4B sqrt U of the mixed-term step", SYM, "holds"),
 ("P07", S9 + "115-121", "the rearrangement A + 3b_h^2 + 4U - 4B sqrt U = (s - 2 sqrt U)^2 + 4 sqrt U (s - B) behind P_h(E) >= (s - 2 sqrt U)^2 + 4 sqrt U (s - B) (the inequality B <= s is N11)",
  "A + 3b_h^2 + 4U - 4B sqrt U = (s - 2 sqrt U)^2 + 4 sqrt U (s - B) mod s^2 = A + 3 b_h^2", SYM, "holds"),
 ("P08", S9 + "135-153", "sufficiency of the equality configuration u_H, sigma i u_H; y, -sigma i y at E = 2h: a_h = a_V > 0, |b_h| = sqrt(a_h), b_E b_V < 0, mixed blocks of Xi vanish (the necessity direction used by the proof, from P_h(E) = 0 to Xi_mix = 0, is N12)",
  "for generic Hermitian h on C^2, E = 2h, sigma = +-1 and |y|^2 = h(u,u) (polynomial reduction): P_h(E) = 0, a_h = a_V = h(u,u)^2, b_h^2 = a_h, b_E b_V = -2 h(u,u)^2, Xi_mix = 0; with the same orientation, P_h(E) is a positive multiple of h(u,u)^2 and ||Xi_mix||^2 = 8 |u_H|^2 |y|^2 > 0", CPX, "holds"),
 ("P09", S9 + "214-224", "absorption of C'(1+x) sqrt(a_I a_V) into 2a_V and of C' sqrt(q) sqrt(a_I m_I) into (c/2)(1+x) m_I, using q/(1+x) = x",
  "2a_V + (K^2/8) a_I - K sqrt(a_I a_V) = 2(sqrt(a_V) - (K/4) sqrt(a_I))^2; (c/2)(1+x) m_I + K^2 x a_I/(2c) - K sqrt(q) sqrt(a_I m_I) = (c(1+x) sqrt(m_I) - K sqrt(q) sqrt(a_I))^2/(2c(1+x)); q/(1+x) = x", SYM, "holds"),
 ("P10", S9 + "261-266", "E/h = (1+2x)/sqrt(q) - sqrt(q) d/(lam + x d) for E = D/sqrt(q)",
  "the D eigen-ratio divided by sqrt q, as an identity mod sqrt_q^2 = q; and E >= h via D >= (1+x) h (C10) and (1+x)^2 - q = 1 + x > 0", SYM, "holds"),
 ("P11", S9 + "268-270", "(1+2x)/sqrt(q) = sqrt(4 + 1/q)",
  "(1+2x)^2 = 4q + 1 (both sides positive)", SYM, "holds"),
 ("P12", S9 + "269-270, 281", "sqrt(4 + 1/q) <= 2 + C1/x^2",
  "with the explicit constant C1 = 1/4 (not named in the TeX): (2 + 1/(4x^2))^2 - (4 + 1/q) > 0 for x > 0", CERT, "holds"),
 ("P13", S9 + "271-273, 281", "sqrt(q) d/(lam + x d) >= c1 x/(lam + x), d in [c, C]",
  "with the explicit constant c1 = min(c, 1) (not named in the TeX): q - x^2 >= 0; d/(lam + x d) is increasing in d; c/(lam + x c) >= 1/(lam + x) for c >= 1 and >= c/(lam + x) for c <= 1", CERT, "holds"),
 ("P14", S9 + "333-344", "for x >= 1: lam >= x^{3/2} gives lam/q >= x^{3/2}/(2x^2) = 1/(2 sqrt x); lam <= x^{3/2} gives x/(lam + x) >= 1/(sqrt x + 1) >= 1/(2 sqrt x)",
  "with x = y^2, y = 1 + f: q <= 2x^2; (y^3 + g)/q - 1/(2y) >= 0; x/(lam + x) is decreasing in lam; y^2/(y^3 + y^2) = 1/(y+1); 1/(y+1) - 1/(2y) >= 0", CERT, "holds"),
 ("P15", S9 + "255-258, 397-404", "G/sqrt(q) - h = (lam/sqrt q) I + (x/sqrt q - 1) h = O_lam(1/x); x/q = O(1/x)",
  "the matrix identity; (sqrt q - x)(sqrt q + x) = x; 1 - x/sqrt q = x/(sqrt q (sqrt q + x)) <= 1/(2x) (certificate with sqrt q = x + e); x/q = 1/(1+x)", SYM + "; " + CERT, "holds"),
 ("P16", S9 + "405-415", "D = x h + lam(1+x) h G^{-1}; D/sqrt(q) - h = (x/sqrt q - 1) h + lam(1+x)/sqrt(q) h G^{-1}",
  "both matrix identities for generic 2x2 h", SYM, "holds"),
 ("P17", S9 + "426-431", "K = -(1/2)(1 + 3 b_{h+V}^2/a_{h+V}) in [-2, -1/2] for the limit metric h + V and tensor -S_{h+V}",
  "the formula from H_{S_P} = a_P + 3 b_P^2 (C13), the computed K = -2 on (e1, i e1) and K = -1/2 on (e1, e2) for h = I, and monotonicity in b^2/a in [0, 1] (C14)", CPX, "holds"),
 ("P18", S9 + "439-442", "interval containment [-2, -1/2] inside [-3, -1/4] behind -3 <= K_g <= -1/4 for x >= X_lambda (the bound on K_g itself, via uniform convergence, is N09)",
  "[-2, -1/2] lies inside [-3, -1/4] with positive margins 1 and 1/4, the room that the uniform convergence argument uses", SYM, "holds"),
]

N = [
 ("N01", S7 + "23-33, 114-167", "Lemma metric:complete: contractibility, compact containment of metric balls and sublevel sets, geodesic completeness, the exhaustion",
  "topology and ODE analysis; outside scope. Only the explicit metric and gradient identities (M01-M06) are checked"),
 ("N02", S8 + "96-100, 186-190", "component bounds ||T_4|| <= C_4 x, ||T_3|| <= C_3 sqrt(q), uniform in lam >= 1",
  "depend on the chart bounds of Proposition metric:transfer for h and its derivatives; analysis, outside scope. The bound on G^{-1} that they use is C11"),
 ("N03", S8 + "374-397", "Lemma curv:errors: Cauchy-Schwarz bounds |H_T4| <= C x a_I and |H_T3| <= C sqrt(q) sqrt(a_I m_I)",
  "norm estimates with unspecified constants; outside scope. The norm identities they use are C16"),
 ("N04", S8 + "288-294", "the real numerator R^R(U1, U2, U2, U1) = 2 H_R and eq. (curv:sectional) for general Kahler metrics",
  "a convention statement relating the complex tensor to the real Riemann tensor; not checked in general. The normalization is checked on the disk (C20); the Lean comparator challenge defines sectional curvature by this formula"),
 ("N05", S8 + "315-322, 337-346", "the mixed Gram inequality m_P >= 2 sqrt(a_P a_V) for horizontal P >= 0 (including singular inputs), linearity and monotonicity of m_P, and, when a_P a_V > 0, equality exactly for proportional real Gram matrices",
  "not checked as inequalities; the identities behind them (C15: a_P = det A, m_P = tr(adj(A) B), the discriminant of C) are checked. The AI review suggests a certificate via A = X X^T, B = Y Y^T, Z = adj(X) Y"),
 ("N06", S9 + "57-69", "the zero-area case of Lemma pinch:algebra: a_h a_V = 0 implies b_E b_V = 0 and P_h(E) >= a_{h+V} > 0",
  "a short case argument using real dependence of the projections; not checked exactly"),
 ("N07", S9 + "189-354", "Lemma pinch:positivity: the contradiction sequences, the two regimes, compactness of the normalized pairs, the rescaled error bounds and the o(x^{-1/2}) comparison",
  "analysis with limits and unspecified constants c2, C2, C', C''; outside scope. The algebra it uses (P06-P16) is checked"),
 ("N08", S9 + "293-297", "c^2 a_I <= a_h <= C^2 a_I from cI <= h <= CI",
  "monotonicity of the 2x2 real Gram determinant; standard, not checked"),
 ("N09", S9 + "358-453", "proof of Proposition metric:transfer: compactness on [0, X], uniform convergence of the sectional quotients for x >= X_lambda, existence of X_lambda, extension to the zero section",
  "analysis; outside scope. The limiting range (P17) and the margins in -3 <= K <= -1/4 (P18) are checked"),
 ("N10", "01-introduction.tex:39-49, 57-59; 02-reduction.tex:60-68; sections 02-06", "the main theorem (01:39-49), the Stein consequence (01:57-59), the controlled-potential statement (02:60-68), the base potential with no minorant and the obstruction to bounded holomorphic coordinates",
  "outside scope; the main theorem, the controlled potential and the metric transfer are formalized as OAI.PinchedHartogs.main_theorem, controlled_potential and metric_transfer in the Lean comparator challenge PinchedKahler"),
 ("N11", S9 + "79-89, 98-112, 117-123", "the inequalities of the chain in Lemma pinch:algebra: the form bounds on u_H +- i v_H in both orders that give eq. (pinch:imaginary-bound), m_E + 6 b_E b_V >= -4|b_E| sqrt(U), and B <= s at beta = 0",
  "not certified as inequalities; the identities they combine (P02-P04, P06, P07, C14, C15) are checked. AI review finding 1"),
 ("N12", S9 + "49-54, 122-153, 288-292", "the necessity direction of the equality case: P_h(E) = 0 with h <= E <= 2h implies tau = 1, a_E = B^2, proportional Gram matrices and Xi_mix = 0",
  "not checked; P08 checks only that the stated configuration attains equality. Example from the AI review: h = I, E = diag(2,1) with the P01 vectors also gives 4 + 4 + 4 - 12 = 0, consistent with the claim (only the e1 direction of E enters)"),
 ("N13", S7 + "56-58, 105-111", "G >= lam I, the inverse-form comparison and the gradient inequalities |grad psi|_g^2 <= 2|z|^2/lam <= 2/lam",
  "operator inequalities, not checked; the norms they compare (M04, M05) and the gradient convention (M06) are checked"),
 ("N14", S8 + "24-49, 202-215, 222-226", "the gauge construction: the holomorphic fiber change removes the first and pure second weight derivatives, giving the metric diag(G, q) at the point, and the unit vector e^{-phi/2} partial_w on the axis",
  "the models start from the gauged jets; the gauged metric block is computed in test_check.py and in independent/; the coordinate change itself is not checked (see PROOF.md section 6 for the invariance under pure second-order terms)"),
 ("N15", S8 + "244-245, 279-282, 351-371", "real squared area 4 a_hatg, the negative-conjugate-transpose relation of the mixed blocks of Xi, and ||Xi_mix||^2 <= 4 m_I",
  "not checked in check.py (the inequality needs |b_I b_V| <= sqrt(a_I a_V) <= m_I/2, i.e. N05); the norm identities are C16"),
 ("N16", S9 + "209-212, 226-228", "m_D >= c(1+x) m_I, |b_D| <= sqrt(a_D) <= C'(1+x) sqrt(a_I), (1+x)^2 + x = O(1+q), and a_I + a_V + m_I = a_{I+V} > 0",
  "inequalities with unspecified constants inside Lemma pinch:positivity; not checked. a_{I+V} = a_I + a_V + m_I is the definition of m_I"),
 ("N17", S9 + "234-261, 275-280, 393-395, 416-424, 432-434", "the horizontal rescaling by q^{1/4} giving L_x, G/sqrt(q) + V and the per-slot tensor factors, the limiting tensor -S_{h+V}, and a_{h+V} >= min(c,1)^2 for (I+V)-orthonormal pairs",
  "not checked as rescaling statements; the identities they use (P10, P15, P16, P17) are checked"),
]


def main():
    out = {
        "schema": "family359-ledger-v1",
        "source_commit": "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb",
        "paper_dir": "preprints/A-negatively-pinched-Kahler-threefold-without-bounded-holomorphic-coordinates-September-25-2026/build/sections/",
        "row_pin": {"file": "01-introduction.tex",
                    "source_sha256": "010d21cc8fb34821b3b681180a7b4b35f11c07c95666ed07a364f423187f7bf9"},
        "conventions": ("Base dimension two. x = t/(1-t), q = x(1+x), G = lam I + x h, "
                        "D = (1+2x) h - q h G^{-1} h, V the vertical form with V_{0 0bar} = 1. "
                        "P(u,v) = sum P_{a bbar} u^a conj(v^b); a_P, b_P, m_P as in 08:233-240; "
                        "(S_P)_{a bbar c dbar} = P_{a bbar} P_{c dbar} + P_{a dbar} P_{c bbar}; "
                        "H_T = T_{u1 u1bar u2 u2bar} - Re T_{u1 u2bar u1 u2bar}; "
                        "R_{a bbar c dbar} = -K_{a c bbar dbar} + g^{p ebar} K_{a c ebar} K_{p bbar dbar} "
                        "with sum_p g^{p ebar} g_{p jbar} = delta_{ej}."),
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
