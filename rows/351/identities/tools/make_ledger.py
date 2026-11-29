#!/usr/bin/env python3
"""Write identities.json, the itemized ledger (hand-curated data)."""
import json, pathlib

S = "build/sections/"
SYM = "sympy exact cancellation (check.py)"
JET = "x-coordinate jet calculus, d/dt from d/dt g = -2 Ric (check.py)"
COORD = "coordinate Christoffel/Riemann/Ricci in stereographic sphere coordinates at (p,q) in {(1,1),(1,2),(2,1),(2,2),(2,3),(3,2),(3,3),(2,4)} (check.py); general (p,q) by the Cartan computation in PROOF.md section 1"
CERT = "exact identity: difference = sum of products of factors whose signs are hypotheses (check.py nonneg_certificate)"
INT = "exact integer/rational arithmetic after an exact algebraic reduction (check.py), argument in PROOF.md"

L = [
 ("C01", "02-construction.tex:22", "nu/d = sigma - 1/2", "nu = k - d/2, sigma = k/d: nu/d - sigma + 1/2 = 0", SYM, "holds"),
 ("C02", "02-construction.tex:23,135", "sqrt(delta) delta^(nu/d) = theta; sqrt(delta) Y_i e^(-alpha_k tau) = Y_i theta", "exponent 1/2 + nu/d - sigma = 0; alpha_k = nu/d, tau = -log delta", SYM, "holds"),
 ("C03", "02-construction.tex:11,15; 06-barriers.tex:24-25", "d = (m-1-sqrt((m-1)(m-9)))/2; choose q large enough that 2 < d < a = 5/2 (paper also says q >= 10)", "p = 2, m = q+2, integer q: d real iff q >= 7; d > 2 for all q >= 7 since (m-5)^2 - (m-1)(m-9) = 16; d < 5/2 iff 2m - 27 > 0 iff q >= 12; d = 4/(1 + sqrt((m-9)/(m-1))) decreases strictly to 2. So q = 10, 11 (allowed by 02:15) have d > 5/2 and are not usable with a = 5/2", INT, "holds"),
 ("C04", "06-barriers.tex:286", "d_q = (q+1-sqrt((q+1)(q-7)))/2", "equals d at m = q+2; d^2 - (m-1)d + 2(m-1) = 0", SYM, "holds"),
 ("C05", "02-construction.tex:136-141", "f = 1 + gamma Ut_gamma, f_r = (gamma/sqrt delta)(Ut_gg + Ut_g/gamma)", "u = log((A/B) r) + Ut(r/sqrt delta), Ut arbitrary", SYM, "holds"),
 ("G01", "03-geometry.tex:14-24", "sectional curvatures h, h_q, j, l, mu of the five plane types", "every coordinate component R_abcd equals K_ab (g_ac g_bd - g_ad g_bc) (pure curvature tensor) with K from eq. sectional, chi, phi, r arbitrary functions of x", COORD, "holds"),
 ("G02", "03-geometry.tex:26-30", "Ricci eigenvalues lambda_0 = p h + q h_q, lambda_p = h + (p-1) j + q mu, lambda_q = h_q + (q-1) l + p mu", "coordinate Ric_ab = lambda_type(a) g_ab, off-diagonal 0; scalar curvature = lambda_0 + p lambda_p + q lambda_q; the jet eigenvalues used by the flow in Part B, mapped back to derivatives of chi, phi, r, equal the coordinate Ricci at every sample", COORD, "holds"),
 ("G03", "03-geometry.tex:32-38; 04-cap.tex:49", "warping flow for d/dt|_x r, d/dt|_x phi; [d/dt|_x, d_s] = lambda_0 d_s; d/dt r^2 = -2 lambda_q r^2", "from d/dt chi = -lambda_0 chi, d/dt phi = -lambda_p phi, d/dt r = -lambda_q r; commutator tested on a generic F(x,t)", JET, "holds"),
 ("G04", "03-geometry.tex:56-63", "eq. slope-flow for d/dt|_x r_s", "exact jet identity", JET, "holds"),
 ("G05", "03-geometry.tex:86", "u_t = z u_rr + (q-1+z)/r u_r - (p-1) e^(-2u)", "u = log phi as a function of (r,t): u_r = u_s/r_s, u_t|_r = u_t|_x - u_r r_t|_x", JET, "holds"),
 ("G06", "03-geometry.tex:87-88", "v_t = z v_rr + (q-1-z)/r v_r + (q-1) v (1-v^2)/r^2 - p v^3 u_r^2", "v = r_s as a function of (r,t)", JET, "holds"),
 ("G07", "03-geometry.tex:93-98", "Delta r = r_ss + q r_s^2/r + p phi_s r_s/phi; r_t - Delta r = -(q-1+z)/r; (d_t - Delta) F(r,t) = F_t - z F_rr - (q-1+z)/r F_r", "Laplacian of radial functions from coordinates (samples); operator identity on a generic composed function F(r(x,t),t)", COORD + "; " + JET, "holds"),
 ("G08", "03-geometry.tex:103-105", "(d_t - Delta) log(phi/r) = (q-1)/r^2 - (p-1)/phi^2", "exact jet identity", JET, "holds"),
 ("G09", "03-geometry.tex:126-137", "delta^nu gamma_1^(-d) = Y_1^(-d); d_(log r) log(phi/r) = f - 1; eps_1 below (A/B)(exp(c_1 Y_1^(-d)/2) - 1)", "exponent identity; jet identity; (A/B)e^c = A/B + (A/B)(e^c - 1) (one-line algebra; the use of Ut >= c_1 Y_1^(-d)/2 and the monotonicity of exp are written)", SYM + "; " + JET, "holds"),
 ("G10", "03-geometry.tex:162-168", "1 - B^2 = 2/(q+1); r u_r = 1 + gamma Ut_gamma; (p-1) r^2 e^(-2u) = (q-1) e^(-2Ut); |z-1| <= 3/q; r|u_r| <= 1 + 1/q; e^(2/q) <= 1 + 4/q for large q; C_0 = 4", "p = 2 for 1 - B^2; 3/q - 1/q - 2/(q+1) = 2/(q(q+1)); e^(2/q) <= 1 + 4/q holds exactly for integer q >= 2 (convexity, e < 3) and fails at q = 1 (e^2 > 5). The slope bound also uses the split into the profile range (|gamma Ut_gamma| <= 1/q) and the inner range (0 <= f <= 1) of 03-geometry.tex:152-161, which is analysis and is taken as given", SYM + "; " + INT, "holds"),
 ("G11", "03-geometry.tex:208-216", "delta^(-1) g = d gamma^2/z + (A/B)^2 gamma^2 e^(2Ut) g_Sp + gamma^2 g_Sq; at z = B^2, Ut = 0 it is the Ricci-flat cone with link A^2 g_Sp + B^2 g_Sq", "coefficients after r = sqrt(delta) gamma, ds = dr/sqrt z (substitution); s = gamma/B; Ricci-flatness for symbolic p, q by putting chi = 1, phi = A x, r = B x into the jet eigenvalues, and by coordinates at (2,2), (2,3), (3,2), (2,4)", SYM + "; " + COORD, "holds"),
 ("G12", "03-geometry.tex:74; 06-barriers.tex:183", "(d_t - Delta) R = 2|Ric|^2", "R = lambda_0 + p lambda_p + q lambda_q, |Ric|^2 = lambda_0^2 + p lambda_p^2 + q lambda_q^2, symbolic p, q, under the warping flow (added after the AI review)", JET, "holds"),
 ("K01", "04-cap.tex:88-91", "|Rm|^2 = 4(p h^2 + q h_q^2 + p(p-1)/2 j^2 + q(q-1)/2 l^2 + pq mu^2)", "full contraction sum_{abcd} R_abcd R^abcd from coordinates; plane count", COORD, "holds"),
 ("K02", "04-cap.tex:121-130", "eq. scalar-f; phi_ss/phi = z(u_rr + u_r^2) + z_r u_r/2; r_ss = z_r/2", "R = lambda_0 + p lambda_p + q lambda_q, f = r u_r, as functions of r", JET, "holds"),
 ("K03", "04-cap.tex:151-166", "at f = 1 the terms reduce to p(p-1)/(phi/r)^2 + q(q-1) - m(m-1) z, vanish at phi/r = A/B, z = B^2, are <= -kappa under the strict gap; pf + q <= m", "identity; exact value -kappa = p(p-1)(1/(A/B+eps_1)^2 - B^2/A^2), positivity by factorisation; m - (pf+q) = p(1-f)", SYM + "; " + CERT, "holds"),
 ("K04", "04-cap.tex:181-188", "eq. w-operator (the equality) for w = 1 - v; u_r = phi_s/(phi v)", "exact jet identity", JET, "holds"),
 ("K05", "04-cap.tex:189-192", "operator applied to r/theta = sigma r/(delta theta) + ((q-1)[v(1+v)-1] + z)/(r theta)", "symbolic, theta = (T-t)^sigma", SYM, "holds"),
 ("K06", "04-cap.tex:194", "for large q, B(1+B) > 1", "p = 2: B(1+B) > 1 iff (q-1)(q+1) > 4 iff q^2 > 5 iff integer q >= 3", INT, "holds"),
 ("R01", "05-reaction.tex:50-56", "eq. cutoff-heat expansion for V = zeta H", "a, b, F, zeta, H arbitrary functions of (y, rho), H_rho = a H_yy + b H_y + F", SYM, "holds"),
 ("R02", "05-reaction.tex:74-78", "R_j = 7/4 - 2^(-j)/4; error factors grow as 4^j, iteration contributes 16^(-j)", "d_j = R_(j+1) - R_j = 2^(-j-3); sum_j 16^(-j) d_j^(-2) = 256/3", SYM, "holds"),
 ("R03", "05-reaction.tex:98-113", "on P_2: 1 <= R_c/r_c <= 3; for q >= 16: r_c/2 <= r <= 7r_c/2, r^2 <= (49/256) delta_c < delta(t); earliest time >= t_c - delta_c/(16q)", "(R_c/r_c)^2 = 1 - 2(q-1)rho/q in [1, 9 - 8/q]; r/r_c = R_c/r_c + y/sqrt q; q >= 16 is exactly the threshold for the lower bound on the closed cylinder (q = 15 fails at y = -2, rho = 0)", SYM + "; " + INT, "holds"),
 ("R04", "05-reaction.tex:126,131", "R_c'(t) = -(q-1)/R_c(t)", "differentiate R_c = sqrt(r_c^2 + 2(q-1)(t_c - t))", SYM, "holds"),
 ("R05", "05-reaction.tex:131-139", "H = q(v-1) pulled back satisfies H_rho = a H_yy + b H_y + F with a = z, b, F as printed", "chain rule with t = t_c + h_c^2 rho, r = R_c(t) + h_c y and v_t from G06", SYM, "holds"),
 ("R06", "05-reaction.tex:140-148", "q|v-1| = q|z-1|/(v+1); |h_c(q-1)(1/r - 1/R_c)| = (q-1)h_c^2|y|/(r R_c) <= C; q h_c^2 = r_c^2", "identities; bound 4(q-1)/q < 4 on P_2 for q >= 16", SYM, "holds"),
 ("R07", "05-reaction.tex:152-155", "z_r = 2v H_y/(q h_c)", "chain rule on H = q(v(R_c + h_c y, t) - 1) and z = v^2", SYM, "holds"),
 ("R08", "05-reaction.tex:157-162", "eq. ur-equation for w = u_r", "exact jet identity", JET, "holds"),
 ("R09", "05-reaction.tex:163-178", "b_W, c_W for W = r_c u_r pulled back; W_y(0,0) = r_c h_c u_rr(r_c,t_c)", "chain rule with the u_r equation", SYM, "holds"),
 ("R10", "05-reaction.tex:227-240", "the 3x3 reaction matrix in coordinates (alpha, sqrt p beta, sqrt q chi); mixed terms 2ph alpha beta, 2q h_q alpha chi, 2pq mu beta chi", "symbolic p, q, plus literal enumeration of ordered frame pairs at (2,3), (3,4), (2,10)", SYM, "holds"),
 ("R11", "05-reaction.tex:242-249", "eq. curv-sideways", "exact jet identity", JET, "holds"),
 ("R12", "05-reaction.tex:250-255", "r^2 times the entries: diagonal at most 0, q-1+C_0, C_0; off-diagonal O(sqrt q), O(1), O(sqrt q); largest eigenvalue at most q-1+C sqrt q", "scaled-entry identities in z, r u_r, r^2 u_rr, r z_r, r^2 e^(-2u) (jets); diagonal bounds by exact identities; Gershgorin with an explicit C in PROOF.md section 4", JET + "; written proof", "holds"),
 ("B01", "06-barriers.tex:23-35", "a = 5/2; 2 < d < a; L = k-1, e = a - L/sigma = a - d + d/k; large even k gives 0 < e < 1, nu > 1, sigma > 1/2; m_frak = (a-2)(q-1) - C sqrt q - 2a^2 - 1 > 0", "e identity; for q >= 12 every even k >= 4 works and k = 2 never does; m_frak = (q-28)/2 - C sqrt q, positive iff sqrt q > C + sqrt(C^2+28), so q >= 29 is necessary for any C >= 0", SYM + "; " + CERT + "; " + INT, "holds"),
 ("B02", "06-barriers.tex:88-95", "eq. inner-barrier-computation (equality and inequality)", "D H/H for H = delta^L (r^2 + b_0 theta^2)^(-a/2); difference of the two lines = a sigma b_0 theta^2/(delta D_0) + a(a+2) z (D_0 - r^2)/D_0^2", SYM + "; " + CERT, "holds"),
 ("B03", "06-barriers.tex:100-103", "L D_0/delta <= L xi^2 + L b_0 delta^(2 sigma - 1) <= 1 at late times", "identity at r = xi sqrt delta; L xi^2 <= 1/4 for xi <= 1/(2 sqrt L). The bound on the whole cap also uses that D_0 increases with r and that delta^(2 sigma - 1) -> 0 (sigma > 1/2, B01); written only", SYM, "holds"),
 ("B04", "06-barriers.tex:105-117", "c D_0 <= 2(q-1) + C sqrt q + b_0 C_*; D H/H - c >= (-1 + a(q-1) - 2a^2 - 2(q-1) - C sqrt q - b_0 C_*)/D_0 > 0", "numerator = m_frak - b_0 C_*; certificate from L/delta <= 1/D_0, z <= 2 and the c D_0 bound", SYM + "; " + CERT, "holds"),
 ("B05", "06-barriers.tex:119-129", "H = delta^(L-a/2)(xi^2 + b_0 delta^(2 sigma - 1))^(-a/2) at r = xi sqrt delta; |Ric|/H <= C delta^(nu-1-(L-a/2)) = C delta^((a-d)/2)", "power identity; exponent nu - 1 - (L - a/2) = (a-d)/2. The ratio bound itself uses lem:annuli (analysis, N02)", SYM, "holds"),
 ("B06", "06-barriers.tex:143-152", "delta^L = theta^(a-e); H <= r^(-e) (r >= theta); H <= b_0^(-a/2) r^(-e) (r <= theta)", "L/sigma = a - e; power identities; monotonicity steps in PROOF.md section 3", SYM + "; written proof", "holds"),
 ("B07", "06-barriers.tex:163-172", "D(r^alpha) = -alpha(q-1+alpha z) r^(alpha-2); D(-r^l0) = l0(q-1+l0 z) r^(-2e); D(r^-1) = (q-1-z) r^-3", "symbolic", SYM, "holds"),
 ("B08", "06-barriers.tex:173-184", "D S_eps >= 2|Ric|^2 for S_eps = C_1 - C_2 r^l0 + eps/r, given |Ric| <= K_R r^(-e) (prop:ricci-barrier), 0 <= z <= 2 < q-1, C_2 >= 2K_R^2/(l0(q-1))", "D S_eps - 2K_R^2 r^(-2e) = (C_2 l0 (q-1) - 2K_R^2) r^(-2e) + C_2 l0^2 z r^(-2e) + eps (q-1-z) r^(-3); 2 < q-1 iff q >= 4", CERT + "; " + INT, "holds"),
 ("B09", "06-barriers.tex:230-243", "D H_o = (b_1/r^2)[1 - (2(q-1) - 4z) delta/r^2] >= b_1/(2r^2) > D_1 H_o/r^2; 1/2 <= H_o <= 1", "equality symbolic; with w = delta/r^2 <= 1/Gamma^2: 1/2 - (2(q-1)-4z)w = 2(q-1)(1/(4(q-1)) - w) + 4zw; H_o - 1/2 = b_1(1/(2b_1) - w); b_1/2 - D_1 H_o = (b_1 - 2D_1 - 1)/2 + 1/2 + D_1 b_1 w", SYM + "; " + CERT, "holds"),
 ("B10", "06-barriers.tex:268-280,310-318", "j(0,t) = phi(0,t)^(-2) where phi_s = 0; theta = (T-t)^(k/d_q); 2k/d_q > 1; dimension q+3 >= 4", "symbolic; 2k - d = 2(k-4) + (5/2 - d) + 11/2", SYM, "holds"),
]

NOT = [
 ("N01", "02-construction.tex:25-147", "Proposition prop:input (Stolarski's construction, profile bounds, inner inputs)", "external existence input; outside scope"),
 ("N02", "03-geometry.tex:52-78,115-222", "maximum-principle and profile arguments in lem:gradients, lem:gap, lem:uniform, lem:annuli (only their algebra is in G04, G09, G10, G11)", "analysis, not algebra"),
 ("N03", "04-cap.tex:35-247", "curvature point-picking, Shi estimates, pole-size and cap-slope comparison arguments (only their algebra is in K01-K06)", "analysis, not algebra"),
 ("N04", "05-reaction.tex:15-83", "Lemma heat-perturbation: Calderon-Zygmund, interpolation, parabolic Sobolev embedding (only the expansion R01 and the series R02)", "analysis, not algebra"),
 ("N05", "05-reaction.tex:193-204", "(d_t - Delta)|Ric|^2 = -2|nabla Ric|^2 + 4<Rm(Ric),Ric> and Kato's inequality", "standard Ricci-flow identity; not recomputed"),
 ("N06", "05-reaction.tex:257-260; 06-barriers.tex:190", "|<Rm(Ric),Ric>| <= C_m |Rm||Ric|^2 and |R| <= sqrt(m+1)|Ric|", "Cauchy-Schwarz type bounds; written only"),
 ("N07", "06-barriers.tex:130-141,186-219,246-266", "first-contact / comparison arguments and the assembly of thm:main", "analysis, not algebra"),
 ("N08", "02-construction.tex:87", "0 < beta < nu/(2 nu + 1) <= beta_init < 1/2", "ranges imported from the construction"),
]

out = {
 "schema": "family351-ledger-v1",
 "source_commit": "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb",
 "paper_dir": "preprints/A-closed-Ricci-flow-with-bounded-scalar-curvature-and-finite-time-curvature-blowup-September-24-2026/build/sections/",
 "conventions": "p = 2 where the paper fixes it (02-construction.tex:7); otherwise p, q symbolic. m = p+q, A^2 = (p-1)/(m-1), B^2 = (q-1)/(m-1), z = r_s^2, v = r_s, u = log phi, D F = F_t|_r - z F_rr - (q-1+z)/r F_r.",
 "checked": [dict(id=i, location=loc, statement=st, verified_form=vf, method=me, result=re) for i, loc, st, vf, me, re in L],
 "not_checked": [dict(id=i, location=loc, statement=st, reason=re) for i, loc, st, re in NOT],
}
counts = {}
for row in out["checked"]:
    counts[row["result"]] = counts.get(row["result"], 0) + 1
out["counts"] = dict(checked=len(L), **counts, not_checked=len(NOT))
path = pathlib.Path(__file__).resolve().parent.parent / "identities.json"
path.write_text(json.dumps(out, indent=2) + "\n")
print(out["counts"])
