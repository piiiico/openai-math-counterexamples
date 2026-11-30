#!/usr/bin/env python3
"""Write identities.json (run from the packet root: python3 tools/make_ledger.py identities.json)."""
import json, sys
C = []
def c(i, loc, st, vf, method, result="holds", **kw):
    d = {"id": i, "location": loc, "statement": st, "verified_form": vf, "method": method, "result": result}
    d.update(kw); C.append(d)
EX = "exact integer/Fraction computation (check.py)"
c("P01","05-quot.tex:21-22","chi=(b-1)^2, s_K=8chi, d=3, t_0=chi+d(d-1)s_K/2-1=25chi-1, m=3t_0",
  "chi + 3*8chi - 1 = 25chi - 1 (affine in chi; checked at chi=0..11); s_K = 8chi, d = 3 and m = 3t_0 are definitions", EX + "; PROOF.md section 1")
c("P02","05-quot.tex:93,736; 06-coefficient.tex:9","nu=t_0-1; N=r+s=nu+ds_K; N=t-1+ds_K",
  "N = t_0 - 1 + d s_K, so N - t = d s_K - 1 = 24chi - 1; the identification N = r+s with the surviving branch (05-quot.tex:721-736) is a Section 5 input, not checked", EX + "; PROOF.md section 1")
c("P03","05-quot.tex:737","dim(|D|/S)=chi+d(d-1)s_K/2-1=t_0",
  "Riemann-Roch arithmetic chi + D.(D-K)/2 - 1, with D.(D-K) from the pairing (aK).(bK) = ab s_K, equals chi + d(d-1)s_K/2 - 1 (grid over d, s_K, chi); Riemann-Roch itself and the cohomology vanishing that makes this dim|D| are not checked",
  EX + "; PROOF.md section 1")
c("H01","06-coefficient.tex:313-314,326-332","after the Euler restrictions, the one-body factors including their signs (313-314); applying 'two line classes at one position multiply to zero' to the low ratio of eq:moving-ratio reduces its factor at position i to 1/(1+delta_i-(A_0+2D)_i), which gives the first term in eq:curve-one-body",
  "under the paragraph's stated reading: the position-i factor of e_1(((K+A_0)^[r])^v)/(e_1(((K-B)^[r])^v) e_{-1}((-B)^[r])) times the per-position factor -1 of the restriction sign (-1)^r of 06:296, with roots M_i-delta_i, B=-A_0-D, in Q[alpha,1/alpha]+span(K,A_0,D) with line products zero, equals 1/(1+delta_i-(A_0+2D)_i)",
  "exact ring computation (check.py); PROOF.md section 2", "holds",
  reading_note="Holds under the paragraph's stated reading: 06:313-314 opens with 'After the Euler restrictions, the one-body factors ... including their signs', so 06:330 is the per-position factor of the signed first term of eq:curve-one-body, which is what 06:332 says it gives. Under a literal reading of 'the low ratio' at 06:327-328 alone, the factor is -1/(1+delta_i-(A_0+2D)_i), since e_{-1}((-B)^[r]) contributes -1 per position; that (-1)^r is absorbed by the restriction sign (-1)^r of 06:296, and eq:curve-one-body (06:315-318) holds as printed either way. Wording only; no effect downstream. Relabelled from 'corrected' to 'holds' at the coordinator's request after the Codex review.",
  reproducer="python3 -c \"import check; print(check.low_ratio_factor() == check.rg_neg(check.printed_one_body()))\" prints True (the raw low-ratio factor is minus the printed one)")
c("H02","06-coefficient.tex:296,313-318","after the Euler restrictions the one-body factors, including their signs, are c_{-1}((A_0+2D)^[r])^{-1} (-1)^s c_{+1}(B^[s])^{-1}",
  "restriction sign (-1) per position times the H01 factor equals 1/(1+delta-(A_0+2D)) = position factor of c_{-1}((A_0+2D)^[r])^{-1}; s side e_1 = c_{+1} on roots",
  "exact ring computation (check.py); PROOF.md section 2")
c("H03","06-coefficient.tex:339-346","class e^{x'}(1-e^{-x'})(1-e^{-y'}); its Euler class at weight one is (1+x')(1-y')/(1+x'-y')",
  "expand into signed exponentials e^x - 1 - e^{x-y} + e^{-y}; weight-one Euler class = prod (1+root)^mult; rank 0",
  "exact root-multiset computation (check.py)")
c("H04","06-coefficient.tex:363-366,373-381","c_a(line^[r])=(1-ax')^{r-d_1-1+h} exp(a theta/(1-ax')), from ch=d_1+1-h+(r-d_1-1+h+theta)exp(-x')",
  "log c = sum (-1)^{k-1}(k-1)! ch_k, exponentiated to total degree 7, equals the printed c_a for n=r-d_1-1+h in -4..8; rank of ch is r",
  "exact bivariate truncated series (check.py); PROOF.md section 3")
c("H05","06-coefficient.tex:387-398","eq:curve-integration: low-curve integration of c_{-1}((A_0+2D)^[r])^{-1} times any series f(x') is coefficient extraction against [(x')^r](1+x')^{d_1+1-2h_1-r}(1+2x')^{h_1}, that is [(x')^r] f(x')(1+x')^{d_1+1-2h_1-r}(1+2x')^{h_1}",
  "integration rule of 06:368 applied to x^k (1+x)^{-n} exp(theta/(1+x)) equals the printed extraction, for h=0..5, d_1=-5..8, r=0..8, k=0..r+1 (monomial basis; linear in the series)",
  EX + "; PROOF.md section 4")
c("H06","06-coefficient.tex:399-406","high-curve integration: same expression after y' -> -y', which absorbs (-1)^s; cross factor ((1+x')(1+y')/(1+x'+y'))^{2I}; incidence exp(p tau(ZL x'-ZH y'))",
  "integration of y^k (-1)^s c_{+1}(line^[s])^{-1} equals [Y^s](-Y)^k(1+Y)^{d_2+1-2h_2-s}(1+2Y)^{h_2} on the same grid; y -> -y applied to the root vectors of the cross factor and to the linear form ZL x + ZH y of the incidence exponential (the sign it yields is used by H08)",
  EX + "; PROOF.md section 4")
c("H07","06-coefficient.tex:408-419","eq:lagrange-hilbert: sum_r Q^r [x^r] F(x)/(1+x)^r = F(w)(1+w)/(1+2w), w(1+w)=Q, w(0)=0",
  "F = x^k for k=0..40, both sides to Q^40; w(1+w)=Q as a series; residue form of the proof",
  EX + " (w from w = Q - w^2); PROOF.md section 5")
c("H08","06-coefficient.tex:420-430","eq:theta-curves: log Theta(q,p,0,0) = (d_1+d_2+4-2h_1-2h_2+4I) log(1+w) + (h_1+h_2-2-2I) log(1+2w) + p tau (ZL-ZH) w, Q = q exp(pu)",
  "coefficient of alpha^a beta^b (alpha = p tau ZL, beta = p tau ZH): the double sum over r,s of Q^{r+s}[x^r y^s](1+x)^{-r}(1+y)^{-s} G0(x,y) x^a (sign y)^b/(a!b!), sign from the H06 substitution and G0 the curve-integration and cross factors, equals C(a+b,a)(-1)^b w^{a+b}(1+w)^{E1}(1+2w)^{E2}/(a+b)! to Q^7, all a+b<=7, eight tuples (d_1,d_2,h_1,h_2,I)",
  EX + "; PROOF.md section 5")
c("H09","06-coefficient.tex:444-446","[u^2 tau] M_3(H) = 3ZH",
  "expand (u+tau Z)^3 in Q[u,tau,Z]; its Z-degree-one part is 3u^2 tau Z, and int_X Z H = ZH", "arithmetic (check.py); PROOF.md section 6")
c("H10","06-coefficient.tex:453-458","coefficient of p^3 u^2 tau(ZH) in the last term of eq:theta-curves is -D^2 w_0/2; c_H(q) = -D^2 w_0",
  "compose w(Q) with Q = q e^s as bivariate series (q^12, s^3) and compare [s^2] with D^2 w_0/2 (q d/dq applied twice); c_H * 3/3! = -D^2 w_0/2",
  EX + "; PROOF.md section 6")
c("H11","06-coefficient.tex:459-467","eq:first-c-coefficient: [x]c(q,x,x) = D^2 w_0 = q(1+2q)/(1+4q)^{3/2}",
  "n^2 w_n equals the coefficients of q(1+2q)(1+4q)^{-3/2} to q^300; closed form for all orders; [x]c = -c_H given eq:shift-derivative and eq:zero-unshifted-c (inputs)",
  EX + "; PROOF.md section 6")
c("H12","06-coefficient.tex:469-486","eq:unmarked-theta: E(Theta(q,0,0,0))|_{L=K,H=K-D} = (1+w_0)^{ds_K}(1+2w_0)^{d(d+1)s_K/2}",
  "exponents of eq:theta-curves at L=K, H=K-D, A_0=K, D=dK, B=-A_0-D are d s_K and d(d+1)s_K/2 (polynomial identity; 7 x 5 grid in d, s_K exceeds the degree)",
  EX + "; PROOF.md section 7")
c("H13","06-coefficient.tex:491-507","eq:scalar-final-series: a_{N,t_0} = (6^t t!)^{-1}[q^{ds_K-1}](1+w_0)^{ds_K}(1+2q)^t(1+4q)^E, E = d(d+1)s_K/4 - 3t/2",
  "[p^{3t}]exp(cp^3/3!) = c^t/(6^t t!) (exp by its series recurrence, toy c); [x^t]c^tG = c_1^tG(0) (toy series); [q^N](D^2w_0)^t(1+w_0)^{ds_K}(1+2w_0)^{d(d+1)s_K/2} (from the w_0 series) equals the printed coefficient (from a first-order recurrence for (1+2q)^t(1+4q)^E) for chi in {1..30, 36, 49}",
  EX + "; PROOF.md section 8")
c("H14","06-coefficient.tex:509-515","eq:scalar-residue: with v=1+2w_0, q=(v^2-1)/4, the coefficient is 2^{ds_K-t-1} Res_{v=1} (1+v^2)^t v^{2E+1}/(v-1)^{ds_K} dv",
  "the H13 coefficient equals 2^{ds_K-t-1}[eps^{ds_K-1}](2+2eps+eps^2)^t(1+eps)^{2E+1} for chi in {1..30, 36, 49}; symbolic change of variables",
  EX + "; PROOF.md section 8")
c("H15","06-coefficient.tex:516-521","ds_K = 24chi, t = 25chi-1, E = (3-27chi)/2, chi = (b-1)^2 >= 16",
  "affine identities in chi; b >= 5 (05-quot.tex:31) gives chi >= 16", EX + "; PROOF.md section 1")
c("H16","06-coefficient.tex:523-526","finite poles only at zero and one; degree 2-chi <= -14 at infinity; residue at infinity zero",
  "Res_inf computed at infinity as -[u^{2t+2E+2-ds_K}](1+u^2)^t(1-u)^{-ds_K}; for chi = 1..200 the residue theorem Res_0+Res_1+Res_inf = 0 holds exactly and Res_inf = 0 exactly when the degree is <= -2, i.e. chi >= 4; for chi in 16..200: pole orders, degree 2t+2E+1-ds_K = 2-chi <= -14, Res_inf = 0",
  EX + "; PROOF.md section 9", observation="for chi = 1, 2, 3 (excluded by b >= 5) the residue at infinity is nonzero")
c("H17","06-coefficient.tex:527-531","residue at zero is [v^{27chi-5}](1+v^2)^{25chi-1}(1-v)^{-24chi}",
  "direct Res_{v=0} of the differential, from (1+v^2)^t by the power recurrence and (-1+v)^{-ds_K} by the generalized binomial theorem, equals the printed coefficient [v^{27chi-5}](1+v^2)^{25chi-1}(1-v)^{-24chi} (separate positive-binomial convolution) for chi = 1..200",
  EX + "; PROOF.md section 9")
c("H18","06-coefficient.tex:532-534","strictly positive: (1-v)^{-24chi} has positive coefficients, (1+v^2)^{25chi-1} nonnegative with constant term one, 27chi-5 >= 0",
  "Res_0 >= C(51chi-6, 27chi-5) > 0 exactly for chi = 1..200; all-chi argument in PROOF.md",
  EX + "; PROOF.md section 9")
c("H19","06-coefficient.tex:535-538","the residue at one is its negative and nonzero; both prefactors nonzero; a_{N,t_0} != 0",
  "Res_1 = -Res_0 != 0, prefactor (6^t t!)^{-1} 2^{-chi} != 0, and a(chi) from the series equals -2^{-chi}Res_0/(6^t t!) < 0 for chi in {16..30, 36, 49}",
  EX + "; PROOF.md section 9", observation="a_{N,t_0} is negative for all 32 chi in the series range, including chi = 1, 2, 3")
c("H20","06-coefficient.tex:540-545","a_{N,t_0} T_gamma^{t_0} = 0 and a_{N,t_0} invertible give T_gamma^{t_0} = 0",
  "logic: a is a nonzero rational", "written (PROOF.md section 10)")
N = []
def n(i, loc, st, reason):
    N.append({"id": i, "location": loc, "statement": st, "reason": reason})
G = "geometric input; outside the scope of an algebraic ledger"
n("N01","06-coefficient.tex:48-108","the fixed component, eq:moving-ratio and its derivation from the virtual tangent, the fixed obstruction Euler classes", G)
n("N02","06-coefficient.tex:110-179","eq:theta-series, the evaluation E of eq:bare-moments and the normalization eq:scalar-coefficient (bare triples, (3t)!, Koszul sign) relative to prop:localization", "definition interface with Section 5; not computable here")
n("N03","06-coefficient.tex:185-285","lem:moment-additivity: eq:theta-exponential and eq:shift-derivative (disjoint-union additivity, interpolation, the base-line twist H -> H - x_e)", "structural argument; used as an input of H11 and H13")
n("N04","06-coefficient.tex:289-305","eq:zero-unshifted-c, c(q,0,x_m) = 0", "geometric argument (regular zero loci, point-class perturbation); used as an input of H11")
n("N05","06-coefficient.tex:293-299","restriction of the Euler classes to L^(r) x H^(s) with sign (-1)^{r+s}", G + "; its sign is used in H02")
n("N06","06-coefficient.tex:320-325","tautological filtration with roots M_i - delta_i on the ordered cover", "classical input; used in H01-H02")
n("N07","06-coefficient.tex:334-354","the derived Hom of the two universal subschemes at the I intersections has class e^{x'}(1-e^{-x'})(1-e^{-y'}); two cross Hom terms give the power 2I", G + "; H03 checks only the Euler-class conversion")
n("N08","06-coefficient.tex:355-358","eq:curve-incidence exp(pu(r+s)+p tau(ZL x'+ZH y'))", G)
n("N09","06-coefficient.tex:368,382-385","int (x')^{r-j} theta^j/j! = C(h,j) on the symmetric power", "classical (Poincare formula); used as the integration rule in H05-H06")
n("N10","06-coefficient.tex:373-379","ch(line^[r]) by the universal divisor sequence and GRR, int ell^2/2 = -theta", "classical input; H04 checks only the conversion to the Chern class")
n("N11","06-coefficient.tex:444-452","identifying c_H by varying very ample H with the other classes fixed, and the claim that only degree-one decorations reach u^2 tau", "structural argument; H09-H10 check the coefficient arithmetic")
n("N12","06-coefficient.tex:469-478","polynomial continuation of the p = 0 formula from very ample L, H to L = K, H = K - D", "structural argument; H12 checks the substituted exponents")
n("N13","05-quot.tex:926-956","prop:localization (a_{N,t_0} T_gamma^{t_0} = 0), with the Quot-scheme virtual class, localization, lem:marked-universality and the codimension budget of 05-quot.tex:855-897", G)
n("N14","05-quot.tex:29-52; 01-introduction.tex:76-88","thm:surface as a statement and its use in thm:main (q(Y) = 0, Y not in the Pixton span), including the Section 8 colour budget re-checked by acprk/openai-math-remarks R12", "outside this chain; the genus g = 10^60 enters only there")
out = {
  "schema": "family053-ledger-v1",
  "source_commit": "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb",
  "paper_dir": "preprints/A-high-arity-counterexample-to-Pixton-completeness-in-Chow-September-24-2026/build/sections/",
  "conventions": "chi=(b-1)^2, s_K=8chi, d=3, t=t_0=25chi-1, N=t-1+ds_K, A_0=K, D=dK, B=-A_0-D, K^2=s_K; w_0(1+w_0)=q, D = q d/dq; E = d(d+1)s_K/4 - 3t/2. Series range SERIES = {1..30, 36, 49}; sign range SIGN = {1..200}. chi need not be a square for the algebraic items.",
  "checked": C,
  "not_checked": N,
}
counts = {"checked": len(C), "holds": sum(x["result"]=="holds" for x in C), "corrected": sum(x["result"]=="corrected" for x in C), "fails": sum(x["result"]=="fails" for x in C), "not_checked": len(N)}
out["counts"] = counts
json.dump(out, open(sys.argv[1], "w"), indent=2, ensure_ascii=True)
open(sys.argv[1], "a").write("\n")
print(counts)
