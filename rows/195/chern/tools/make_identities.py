"""Write identities.json, the row 195 ledger.  Run from the packet directory:

    python3 tools/make_identities.py identities.json

Each checked item: id, location, statement (as printed), verified_form (what
check.py executes), method, result, kind, executed (symbolic identity, exact
finite check, ...), premises (what is taken from the source and not
computed), depends_on (ledger items whose checked results or data the
check uses), scope (where the printed statement says more than is executed)
and printed_fragments (text that check.py finds in the cited lines of
source/).
"""
import json
import sys

out = sys.argv[1]
PA, SU = "paper.tex", "surface.tex"

LAT = "exact lattice computation"
CHN = "Chern number from the stated formulas"
ALG = "algebraic step"
ADD = "consistency check (added)"

SYM_N = "symbolic identity in n (sympy), evaluated at n = 7 where a number is printed"
SYM = "symbolic identity (sympy)"
FIN = "exact finite check"

P_LAT = ("The intersection form of B in the basis (l, e_1..e_4) and K_B = -3l + sum e_i "
         "(surface.tex:30-34) are the standard description of the blow-up of P^2 at four points; "
         "they are inputs, not derived.")
P_STRICT = ("The strict transform of the line through p_i, p_j has class l - e_i - e_j because each "
            "p_k lies on it with multiplicity one exactly when k is an endpoint (no three of the "
            "points collinear, B05); that the curves are smooth and irreducible is the source's.")
P_MEET = ("Two distinct irreducible curves with intersection number 0 are disjoint, and with "
          "intersection number 1 they meet transversely in one point (standard). The intersection "
          "numbers are computed; these readings are premises.")
P_PROJ = ("The coordinates are one choice of four points with no three collinear; every such "
          "four-tuple is projectively equivalent to it (PGL_3 acts simply transitively on "
          "projective frames), so incidence statements carry over. That is a premise.")
P_RAM = ("The ramification formula K_X ~_Q pi^*(K_B + (1 - 1/n) Delta) (the Jacobian of the "
         "coordinate power map, from Lemma lem:cover-smooth, surface.tex:117-133 and 228-231; N01, N02).")
P_PROJF = ("The projection formula (pi^* D).(pi^* D') = deg(pi) D.D' for the finite map pi of "
           "degree d = n^5 (N02).")
P_EC = ("e(P^2) = 3 and each point blow-up adds 1; each component of Delta is a smooth rational "
        "curve (e = 2, from the genus formula and B02); additivity and multiplicativity of e_c "
        "and Chern-Gauss-Bonnet (surface.tex:248-253, N03).")
P_LOCAL = ("Lemma lem:cover-smooth (surface.tex:117-133): over the s-branch stratum the reduced "
           "inverse image is finite etale of degree d/n^s (N01).")
P_Q = ("A Q-divisor (1/n) pi^* D on X is represented by D/n in Pic(B) (x) Q. That the pullbacks "
       "of the branch components are divisible by n as integral divisors, and that the y_a, z_a "
       "are rational functions and sections, is the source's (surface.tex:268-285, N05).")
P_RR = ("Hirzebruch-Riemann-Roch on P^2 and on X with td(P^2) = 1 + (3/2)eta + eta^2 (eta the "
        "hyperplane class, distinct from the scalar h = H^2) and td(X) = 1 - K_X/2 + chi(O_X)[pt]; "
        "H = f^*O(1); chi(X, G(tH)) = chi(P^2, (f_*G)(t)) by finite pushforward and the projection "
        "formula; rank f_*G = u h; u > 0 and h > 0 to divide (paper.tex:543-579, N09).")

items = [
 # ------------------------------------------------------------- the base B
 dict(id="B01", loc=(SU, 28, 62), kind=LAT, executed=FIN,
      statement="l^2 = 1, l.e_i = 0, e_i.e_j = -delta_ij, K_B = -3l + sum e_i, K_B^2 = 5",
      form="with the form diag(1,-1,-1,-1,-1): K_B^2 = 9 - 4 = 5; e_i^2 = -1, K_B.e_i = -1, so e_i^2 + K_B.e_i = -2 (rational); K_B is characteristic (D^2 and K_B.D have the same parity on a basis)",
      method="exact integer lattice arithmetic (sympy matrices)",
      premises=P_LAT + " Reading e_i^2 + K_B.e_i = -2 as rationality uses smoothness of e_i and adjunction. The parity test on a basis extends to all of Pic(B) because D^2 - K_B.D mod 2 is additive.",
      frags=[(SU, 31, 31, "\\ell^2=1,\\qquad \\ell\\cdot e_i=0,\\qquad"),
             (SU, 32, 32, "e_i\\cdot e_j=-\\delta_{ij},"),
             (SU, 33, 33, "K_B=-3\\ell+\\sum_{i=1}^4 e_i."),
             (SU, 62, 62, "K_B^2=5.")]),
 dict(id="B02", loc=(SU, 35, 59), kind=LAT, executed=FIN,
      statement="T_a = L_a + e_i + e_j ~ l; three opposite pairs; each point belongs to three joining lines",
      form="lines numbered 1={1,2}, 2={1,3}, 3={1,4}, 4={2,3}, 5={2,4}, 6={3,4}; L_a = l - e_i - e_j gives T_a = l; each p_i is on exactly 3 lines; the opposite pairs are exactly (1,6), (2,5), (3,4); L_a^2 = -1 and K_B.L_a = -1, so each L_a is rational",
      method="exact integer lattice arithmetic",
      premises=P_LAT + " " + P_STRICT + " Reading L_a^2 + K_B.L_a = -2 as rationality uses smoothness of L_a and adjunction.",
      frags=[(SU, 39, 39, "T_a=L_a+e_i+e_j\\sim\\ell."),
             (SU, 42, 42, "disjoint.  There are three opposite pairs."),
             (SU, 59, 59, "Since each point belongs to three joining lines,")]),
 dict(id="B03", loc=(SU, 44, 100), kind=LAT, executed=FIN,
      statement="Delta has ten rational components, each meeting the others in three points, and fifteen nodes in total; twelve join e_i to an incident L_ij and three join opposite line transforms",
      form="all 45 pairwise intersection numbers of the ten component classes: L_a.e_i = [i endpoint of a], L_a.L_b = 0 (common endpoint) or 1 (opposite), e_i.e_j = 0; every component has three meeting partners; 15 meeting pairs = 12 (e-L) + 3 (L-L)",
      method="exact integer lattice arithmetic",
      premises=P_STRICT + " " + P_MEET + " That the three points on each e_i and the three opposite-pair points are distinct is checked in coordinates (B05).",
      frags=[(SU, 49, 49, "meets the three incident strict transforms in three distinct points."),
             (SU, 50, 50, "Strict transforms of lines with a common endpoint are disjoint, whereas"),
             (SU, 51, 51, "each opposite pair meets transversely in one point away from the"),
             (SU, 54, 55, "Consequently $\\Delta$ has ten rational components,\neach meeting the others in three points, and fifteen nodes in total."),
             (SU, 97, 98, "edges represent its fifteen branch nodes. Twelve edges join\n$e_i$ to an incident $L_{ij}$, and three join opposite line transforms.")]),
 dict(id="B04", loc=(SU, 65, 102), kind=LAT, executed=FIN,
      statement="Figure fig:branch-incidence: the branch-incidence graph on the ten components; every vertex has degree three",
      form="the ten node labels and fifteen drawn edges, transcribed by hand from the TikZ code (outer 5-cycle, five spokes, inner 5-cycle), equal the meeting graph computed in B03; every vertex has degree 3",
      method="hand transcription of the figure; set comparison with the computed graph",
      premises="The transcription of the TikZ code (surface.tex:69-93) is by hand; the printed fragments anchor it.",
      frags=[(SU, 79, 79, "\\draw (outerone)--(outertwo)--(outerthree)--(outerfour)--(outerfive)--cycle;"),
             (SU, 80, 80, "\\draw (outerone)--(innerone) (outertwo)--(innertwo)"),
             (SU, 83, 83, "\\draw (innerone)--(innerthree)--(innerfive)--(innertwo)--(innerfour)--cycle;"),
             (SU, 85, 85, "\\node at (outertwo) {$L_{12}$};"),
             (SU, 99, 99, "Every vertex has degree three.")]),
 dict(id="B05", loc=(SU, 27, 292), kind=LAT, executed=FIN,
      statement="four points, no three collinear; the three opposite-pair points are distinct; no point lies on all six joining lines",
      form="p1 = (1:0:0), p2 = (0:1:0), p3 = (0:0:1), p4 = (1:1:1): all four 3x3 determinants nonzero; each line form (cross product) vanishes at exactly its two endpoints; the three lines through each p_i are pairwise distinct; lines with a common endpoint meet only there; opposite pairs meet at (1:1:0), (1:0:1), (0:1:1), pairwise distinct and none a p_k; the 6x3 matrix of line forms has rank 3",
      method="exact integer cross products and determinants",
      premises=P_PROJ + " The paper prints the incidences and uses an arbitrary admissible frame; this frame, the explicit diagonal points and the rank test are a verification route, not the paper's. The passage from points of P^2 to points of B (distinct tangent directions at p_i give distinct points of e_i) is the standard description of the blow-up.",
      frags=[(SU, 27, 28, "no three\ncollinear"),
             (SU, 52, 52, "The three latter points are distinct: an equality"),
             (SU, 288, 288, "no point of $B$ lies on all six joining lines")]),
 dict(id="B06", loc=(SU, 44, 63), kind=LAT, executed=FIN,
      statement="Delta = sum L_a + sum e_i ~ 6l - 2 sum e_i = -2K_B",
      form="the sum of the ten component classes is (6,-2,-2,-2,-2) = -2K_B",
      method="exact integer lattice arithmetic", premises=P_STRICT,
      frags=[(SU, 46, 46, "\\Delta=\\sum_{a=1}^6 L_a+\\sum_{i=1}^4e_i."),
             (SU, 61, 61, "\\Delta\\sim6\\ell-2\\sum_{i=1}^4e_i=-2K_B,")]),
 # ---------------------------------------------------------- the Kummer cover
 dict(id="K01", loc=(SU, 117, 250), kind=CHN, executed="exact finite check; symbolic identity in n",
      statement="deg pi = d = n^5; [K':K] = n^5; near a point on s branches the cover is n^(5-s) copies of a degree n^s map; the s-branch stratum has reduced inverse image of degree d/n^s",
      form="the valuation matrix of r_b = l_b/l_6 (b = 1..5) along L_1..L_5 is I_5 (so a product of the r_b^(c_b) that is an n-th power has n | c_b); n^(5-s) n^s = n^5 and d/n^s = n^(5-s) for s = 0, 1, 2",
      method="exact integer matrix; sympy identities",
      premises="Kummer theory with n prime and mu_n in C(B) (the Galois group embeds in (Z/n)^5 and equals it under independence), the etale-local normal form and the normalization (Lemma lem:cover-smooth, N01). The valuation rule of K02 (ord along L_a of l_b is [a = b]). d = n^5 is supplied, not derived.",
      frags=[(SU, 118, 118, "The surface $X$ is smooth and $\\deg\\pi=d=n^5$."),
             (SU, 122, 122, "disjoint union of $n^{5-s}$ copies of"),
             (SU, 140, 140, "Taking valuations along $L_a$ shows that $n$ divides $c_a$ for every $a$."),
             (SU, 147, 147, "This gives $[K':K]=n^5$."),
             (SU, 249, 249, "finite \\'{e}tale cover of degree $d/n^s$.")]),
 dict(id="K02", loc=(SU, 149, 171), kind=LAT, executed="exact finite check (all 720 numberings)",
      statement="the valuation vector along L_a is epsilon_a, along e_i it is w_i = sum_{a in I_i} epsilon_a; all are nonzero; at every node the two vectors are independent",
      form="valuation vectors of (r_1..r_5) computed from the incidences equal epsilon_a (epsilon_6 = -(1,1,1,1,1)) and w_i as integer vectors; each has entries with gcd 1; at each of the 15 nodes the 2x2 minors of the two vectors have gcd 1, so they are independent over F_n for every prime n; for all 720 numberings of the six lines",
      method="exact integer vectors and 2x2 minors",
      premises="The order of vanishing of l_b along L_a is [a = b] and along e_i it is [p_i on line b] (strict and total transforms). The node list is the simple-normal-crossing meeting graph of B03 and B05. That independence at the nodes gives the smooth normal form is the source's argument (surface.tex:172-216, N01).",
      frags=[(SU, 157, 158, "the valuation vector along $L_a$ is\n$\\varepsilon_a$"),
             (SU, 159, 159, "$\\varepsilon_6=-\\sum_{a=1}^5\\varepsilon_a$."),
             (SU, 162, 162, "w_i=\\sum_{a\\in I_i}\\varepsilon_a."),
             (SU, 164, 164, "All these vectors are nonzero."),
             (SU, 167, 167, "$\\varepsilon_a,w_i$ are independent as well.")]),
 # ---------------------------------------------------------- Chern numbers
 dict(id="C01", loc=(SU, 228, 233), kind=CHN, executed=SYM_N,
      statement="K_X ~_Q pi^*(K_B + (1 - 1/n) Delta) ~_Q (1 - 2/n) pi^*(-K_B)",
      form="in Pic(B) (x) Q(n), with Delta the sum of the ten component classes: K_B + (1 - 1/n) Delta = (1 - 2/n)(-K_B)",
      method="sympy, componentwise identity in n", premises=P_RAM,
      frags=[(SU, 231, 231, "\\pi^*\\bigl(K_B+(1-1/n)\\Delta\\bigr)"),
             (SU, 232, 232, "\\sim_{\\mathbb Q}(1-2/n)\\pi^*(-K_B).")]),
 dict(id="C02", loc=(SU, 234, 237), kind=CHN, executed=SYM_N,
      statement="K_X^2 = 5d(1 - 2/n)^2",
      form="d (K_B + (1 - 1/n) Delta)^2, computed with the intersection form, equals 5d(1 - 2/n)^2",
      method="sympy identity in n", premises=P_RAM + " " + P_PROJF,
      frags=[(SU, 236, 236, "K_X^2=5d(1-2/n)^2.")]),
 dict(id="C03", loc=(SU, 239, 247), kind=CHN, executed=FIN,
      statement="e(B) = 3 + 4 = 7; the one-branch stratum has Euler characteristic 10(2 - 3) = -10; fifteen nodes; e_c(B minus Delta) = 7 - (-10) - 15 = 2",
      form="e(B) = 3 + 4; each component has genus 0 (adjunction, B01/B02) and three nodes (B03), so the one-branch stratum has e_c = sum (2 - 3) = -10; 15 nodes; 7 - (-10) - 15 = 2",
      method="exact integer arithmetic from the lattice",
      premises=P_EC + " e_c(point) = 1; the 15 nodes are distinct points (B03, B05).",
      frags=[(SU, 240, 241, "The surface $B$ has Euler\ncharacteristic $3+4=7$."),
             (SU, 243, 243, "whose Euler characteristic is $10(2-3)=-10$.  The node set has fifteen"),
             (SU, 246, 246, "e_c(B\\setminus\\Delta)=7-(-10)-15=2.")]),
 dict(id="C04", loc=(SU, 248, 255), kind=CHN, executed=SYM_N,
      statement="c_2(X) = e_c(X) = d(2 - 10/n + 15/n^2)",
      form="d e_c(B minus Delta) + (d/n) e_c(one-branch) + (d/n^2) 15, with the C03 values, equals d(2 - 10/n + 15/n^2)",
      method="sympy identity in n", premises=P_EC + " " + P_LOCAL,
      frags=[(SU, 253, 254, "c_2(X)=e_c(X)\n =d\\left(2-\\frac{10}{n}+\\frac{15}{n^2}\\right).")]),
 dict(id="C05", loc=(SU, 256, 260), kind=CHN, executed=SYM_N,
      statement="K_X^2 - 2c_2(X) = d(1 - 10/n^2)",
      form="C02 minus twice C04, as computed, equals d(1 - 10/n^2)",
      method="sympy identity in n", premises="The premises of C02 and C04.",
      frags=[(SU, 259, 259, "K_X^2-2c_2(X)=d\\left(1-\\frac{10}{n^2}\\right).")]),
 # ---------------------------------------------------------- the polarization
 dict(id="H01", loc=(SU, 264, 328), kind=LAT, executed="exact formal-divisor and lattice computation",
      statement="R_a = pi^*L_a/n, F_i = pi^*e_i/n, E = sum F_i, J = pi^*T_6/n; J_a = R_a + F_i + F_j; div(y_a) = J_a - J; all J_a ~ J; J_a + J_b = R_a + R_b + E for an opposite pair; H = 3J - E with nH ~ pi^*(3l - sum e_i) = pi^*(-K_B)",
      form="as formal sums of the ten components divided by n: J_a = R_a + F_i + F_j; T_a - T_6 has class 0; for each opposite pair J_a + J_b = R_a + R_b + E; n(3J - E) = 3T_6 - sum e_i has class 3l - sum e_i = -K_B",
      method="formal divisors over the ten components; exact lattice classes", premises=P_Q,
      frags=[(SU, 278, 278, "J_a=\\frac1n\\pi^*T_a=R_a+F_i+F_j."),
             (SU, 282, 282, "\\operatorname{div}(y_a)=J_a-J."),
             (SU, 284, 284, "all six $J_a$ are linearly equivalent to $J$."),
             (SU, 297, 297, "J_a+J_b=R_a+R_b+E."),
             (SU, 307, 307, "H=3J-E"),
             (SU, 327, 327, "nH\\sim\\pi^*\\left(3\\ell-\\sum_i e_i\\right)=\\pi^*(-K_B),")]),
 dict(id="H02", loc=(SU, 287, 304), kind=LAT, executed=FIN,
      statement="the total transform of any line not incident with p_i is disjoint from e_i; the unions L_a + L_b of different opposite pairs are disjoint, since a line in one pair shares an endpoint with every line in either other pair",
      form="each p_i lies off exactly three lines, and each component of the total transform T_a of such a line has intersection 0 with e_i; for different opposite pairs (L_a + L_b).(L_c + L_d) = 0, and every line of one pair shares exactly one endpoint with every line of the other",
      method="exact incidence counts and lattice arithmetic",
      premises=P_MEET + " That no point away from the exceptional curves lies on all six lines is B05. That the z_a and the quotients z_a z_b / s_E are sections with the stated zero divisors, and that global generation follows, is the source's (N05).",
      frags=[(SU, 289, 290, "the total transform of any line not incident\nwith $p_i$ is disjoint from $e_i$."),
             (SU, 302, 303, "belonging to different opposite pairs are disjoint on $B$: a line in\none pair shares an endpoint with every line in either other pair")]),
 dict(id="H03", loc=(SU, 311, 325), kind=LAT, executed=FIN,
      statement="(2l - sum e_i).e_j = 1; -K_B = l + (2l - sum e_i); its square is 5",
      form="the class of L_a + L_b for each opposite pair is 2l - sum e_i; (2l - sum e).e_j = 1 and l.e_j = 0; -K_B = l + (2l - sum e); (-K_B)^2 = 5; (-K_B).C = 1 for each of the ten components",
      method="exact integer lattice arithmetic",
      premises="l is positive on nonexceptional curves, 2l - sum e_i is nef (globally generated by the opposite-pair conics), the Nakai-Moishezon criterion, and ampleness of H by finite pullback and tensor root (surface.tex:311-331, N04). Only the intersection numbers are computed.",
      frags=[(SU, 317, 317, "$(2\\ell-\\sum_i e_i)\\cdot e_j=1$ for every exceptional curve."),
             (SU, 320, 320, "-K_B=\\ell+\\left(2\\ell-\\sum_i e_i\\right)"),
             (SU, 322, 323, "Its square is\n$5$")]),
 dict(id="H04", loc=(SU, 12, 337), kind=CHN, executed=SYM_N,
      statement="H^2 = 5d/n^2; with d = n^5, H^2 = 5n^3 and K_X^2 - 2c_2(X) = n^3(n^2 - 10) (Proposition prop:surface)",
      form="H^2 = d (class of H from H01)^2 = d (-K_B)^2/n^2 = 5d/n^2 = 5n^3; C05 with d = n^5 equals n^3(n^2 - 10)",
      method="sympy identities in n", premises=P_PROJF + " " + P_Q,
      frags=[(SU, 16, 16, "H^2=5n^3,\\qquad K_X^2-2c_2(X)=n^3(n^2-10)."),
             (SU, 265, 266, "Such a divisor has\nsquare $5d/n^2$"),
             (SU, 333, 333, "H^2=\\frac{5d}{n^2}."),
             (SU, 337, 337, "with $d=n^5$, prove Proposition~\\ref{prop:surface}.")]),
 # ---------------------------------------------------------- the counterexample
 dict(id="P01", loc=(PA, 633, 637), kind=CHN, executed="symbolic formulas of C02, C04, H04 evaluated at n = 7",
      statement="with n = 7: H^2 = 5*7^3 = 1715, K_X^2 - 2c_2(X) = 39*7^3 = 13377 > 10290 = 6H^2",
      form="H^2(7) = 1715, K_X^2(7) = 42875, c_2(7) = 14749, K^2 - 2c_2 = 13377 = 39*7^3 with 39 = 7^2 - 10, 6H^2 = 10290, 13377 > 10290",
      method="exact integer evaluation", premises="The premises of C02, C04 and H04; n = 7 is prime and >= 3, as Proposition prop:surface requires.",
      frags=[(PA, 634, 634, "with $n=7$."),
             (PA, 636, 636, "H^2=5\\cdot7^3=1715,\\qquad"),
             (PA, 637, 637, "K_X^2-2c_2(X)=39\\cdot7^3=13377>10290=6H^2.")]),
 dict(id="P02", loc=(PA, 161, 163), kind=CHN, executed=SYM_N,
      statement="the exponent-seven polarization has K_X == 5H",
      form="the C01 class of K_X is (n - 2) times the H01 class of H in Pic(B) (x) Q(n), so K_X ~_Q (n - 2)H; at n = 7, K_X ~_Q 5H, which implies the printed numerical equivalence K_X == 5H",
      method="sympy identity in n", premises=P_RAM + " " + P_Q + " Numerical equivalence follows from the Q-linear equivalence.",
      frags=[(PA, 162, 163, "the exponent-seven polarization used below has\n$K_X\\equiv5H$.")]),
 # ---------------------------------------------------------- the obstruction
 dict(id="O01", loc=(PA, 457, 465), kind=ALG, executed=SYM + "; one explicit example",
      statement="v(F) = 2ch_2(F)/N - (c_1(F)/N)^2; for F = sum O(a_i) it is the ordinary variance of the a_i; it need not be nonnegative; it is unchanged by twisting by O(b)",
      form="for N = 1..6, with c_1 = sum a_i and ch_2 = sum a_i^2/2, v equals (1/N) sum (a_i - mean)^2; with c_1 -> c_1 + Nb and ch_2 -> ch_2 + b c_1 + Nb^2/2, N^2 (v(F(b)) - v(F)) = 0; the ideal sheaf of a point (rank 1, c_1 = 0, ch_2 = -1) has v = -2",
      method="sympy identities",
      premises="ch(O(a)) = e^(a eta) and ch(F(b)) = ch(F) e^(b eta) on P^2, with eta the hyperplane class and eta^2 = 1 (distinct from the scalar h = H^2 used later); additivity of ch; N > 0; ch(I_p) = 1 - [pt].",
      frags=[(PA, 461, 461, "v(F)=\\frac{2\\ch_2(F)}N-\\left(\\frac{c_1(F)}N\\right)^2."),
             (PA, 463, 463, "this is the ordinary variance"),
             (PA, 464, 464, "It need not be nonnegative for arbitrary sheaves."),
             (PA, 465, 465, "The expression is unchanged by twisting $F$ by $\\cO_D(b)$.")]),
 dict(id="O02", loc=(PA, 493, 522), kind=ALG, executed=SYM + "; exhaustive finite check",
      statement="c_1(F) = sum n_j, 2ch_2(F) = sum (2c_1(Q_j) + n_j) >= sum (2j+1) n_j, and N sum (2j+1) n_j - (sum n_j)^2 = sum n_j (N - n_j) + 2 sum_{j>l} n_j (N - n_l) >= 0",
      form="for J = 1..6 layers, ch(F) = N + sum (ch(Q_j) e^h - ch(Q_j)) gives c_1 = sum n_j and 2ch_2 = sum (2c_j + n_j) (the ch_2(Q_j) cancel); the elementary identity for J = 1..8; exhaustively for N = 1..4, J = 1..3, n_j in 0..N, c_j in {j n_j, j n_j + 1}: 2ch_2 >= sum (2j+1) n_j and v(F) >= 0",
      method="sympy identities; exact rational enumeration",
      premises="Additivity of ch, eta^2 = 1 on P^2 and N > 0. The Grothendieck-group identity eq:Tor (derived restriction, no higher Tor), ch(Q(1)) = ch(Q) e^h, and the layer bounds 0 <= n_j <= N, c_1(Q_j) >= j n_j (global generation of Q_j(-j)) are the source's (paper.tex:488-509, N08). The identity holds for every J by the same expansion (PROOF.md section 4); the openai/math Lean file Arithmetic.lean proves the inequality form (layer_square_le).",
      frags=[(PA, 496, 496, "0\\leq n_j\\leq N,\\qquad c_1(Q_j)\\geq jn_j."),
             (PA, 505, 505, "[F]=[\\cO_D^N]+\\sum_{j\\geq0}\\bigl([Q_j(1)]-[Q_j]\\bigr)."),
             (PA, 512, 514, "c_1(F)=\\sum_j n_j,\\qquad\n 2\\ch_2(F)=\\sum_j\\bigl(2c_1(Q_j)+n_j\\bigr)\n \\geq\\sum_j(2j+1)n_j."),
             (PA, 518, 520, "N\\sum_j(2j+1)n_j-\\left(\\sum_jn_j\\right)^2"),
             (PA, 519, 520, "&=\\sum_jn_j(N-n_j)\n   +2\\sum_{j>\\ell}n_j(N-n_\\ell)\\geq0,")]),
 dict(id="O03", loc=(PA, 380, 441), kind=ALG, executed=SYM,
      statement="tensoring with O_X(H) increases slope by one; mu(E'|_X) = mu(P) + rk G/r >= mu(P) + 1/r",
      form="with mu = c_1.H/(rank h): c_1(G(H)).H = c_1(G).H + rk(G) h gives mu(G(H)) = mu(G) + 1; additivity of rank and c_1 in the two exact sequences gives mu(E'|_X) - mu(P) = rk G/r, and rk G/r - 1/r = (rk G - 1)/r",
      method="sympy identities",
      premises="Additivity of rank and c_1 on short exact sequences, c_1(G(H)) = c_1(G) + rk(G) H, the exact sequence eq:transform and that the maximal slope does not increase (paper.tex:413-443, N07); rk G >= 1, r > 0 and h > 0 for the lower bound. The equality tests do not establish termination, which is the source's argument.",
      frags=[(PA, 381, 381, "Tensoring with $\\cO_X(H)$ increases slope by one."),
             (PA, 420, 420, "0\\longrightarrow G(H)\\longrightarrow \\cE'|_X"),
             (PA, 437, 437, "\\mu(\\cE'|_X)=\\mu(P)+\\frac{\\rk G}{r}\\geq\\mu(P)+\\frac1r.")]),
 dict(id="O04", loc=(PA, 563, 580), kind=ALG, executed=SYM,
      statement="surface Riemann-Roch, divided by uh: t^2/2 + (3/2 + m)t + 1 + (3/2)m + q = t^2/2 + (mu(G) - k/(2h))t + chi(O_X)/h + ch_2(G)/(uh) - c_1(G).K_X/(2uh); hence c_1(f_*G)/rk = mu(G) - K_X.H/(2h) - 3/2",
      form="chi(P^2, F(t))/R from ch(F) e^(th) td(P^2) with R = uh, c_1 = mR, ch_2 = qR equals the printed left side; chi(X, G(tH))/(uh) from ch(G) e^(tH) td(X) in a graded model with a symbolic pairing (c_1(G).H = uh mu, c_1(G).K_X = s, K_X.H = k, H^2 = h) equals the printed right side; solving the linear coefficients gives m = mu - k/(2h) - 3/2",
      method="sympy, truncated products in a graded ring", premises=P_RR,
      frags=[(PA, 575, 575, "\\frac{t^2}{2}+\\left(\\frac32+m\\right)t+1+\\frac32m+q"),
             (PA, 576, 576, "=\\frac{t^2}{2}+\\left(\\mu(G)-\\frac{k}{2h}\\right)t"),
             (PA, 577, 578, "+\\frac{\\chi(\\cO_X)}h\n +\\frac{\\ch_2(G)}{uh}-\\frac{c_1(G)\\cdot K_X}{2uh}."),
             (PA, 563, 564, "=\\mu(G)-\\frac{K_X\\cdot H}{2h}-\\frac32$.")]),
 dict(id="O05", loc=(PA, 580, 586), kind=ALG, executed=SYM,
      statement="eq:RR-variance: 2q - m^2 = 1/4 + 2chi(O_X)/h + (2ch_2(G)/u - c_1(G).K_X/u)/h - (mu(G) - k/(2h))^2",
      form="solving the constant terms of O04 for q and substituting m from O04 gives the printed right side",
      method="sympy identity", premises="The premises of O04.",
      frags=[(PA, 583, 583, "2q-m^2=\\frac14+\\frac{2\\chi(\\cO_X)}h"),
             (PA, 584, 584, "+\\frac{2\\ch_2(G)/u-c_1(G)\\cdot K_X/u}{h}"),
             (PA, 585, 585, "-\\left(\\mu(G)-\\frac{k}{2h}\\right)^2.")]),
 dict(id="O06", loc=(PA, 588, 601), kind=ALG, executed=SYM,
      statement="with C = c_1(G)/u - K_X/2 the last two terms of eq:RR-variance are at most (C^2 - K_X^2/4)/h - (C.H)^2/h^2 <= -K_X^2/(4h)",
      form="with a symbolic Gram matrix on (c_1(G), K_X, H): c_1^2/u^2 - c_1.K/u = C^2 - K^2/4 and mu - k/(2h) = C.H/h (identities); (C^2 - K^2/4)/h - (C.H)^2/h^2 minus the last two terms of eq:RR-variance equals (c_1^2 - 2u ch_2)/(u^2 h); and (C^2 - K^2/4)/h - (C.H)^2/h^2 - (-K^2/(4h)) = (C^2 h - (C.H)^2)/h^2",
      method="sympy identities",
      premises="Bogomolov's inequality 2u ch_2(G) <= c_1(G)^2 for torsion-free slope-semistable G and the Hodge index theorem C^2 H^2 <= (C.H)^2 (paper.tex:588-601, N09). The identities reduce the printed inequality to exactly these two; they are not computed. u > 0 and h = H^2 > 0; the other Gram entries and ch_2(G) are unrestricted real symbols.",
      frags=[(PA, 591, 591, "2u\\ch_2(G)\\leq c_1(G)^2"),
             (PA, 595, 595, "Set $C=c_1(G)/u-K_X/2$."),
             (PA, 598, 599, "\\frac{C^2-K_X^2/4}{h}-\\frac{(C\\cdot H)^2}{h^2}\n \\leq-\\frac{K_X^2}{4h},")]),
 dict(id="O07", loc=(PA, 555, 602), kind=ALG, executed=SYM,
      statement="v(f_*G) <= 1/4 - (K_X^2 - 2c_2(X))/(12h), using Noether's formula 12chi(O_X) = K_X^2 + c_2(X)",
      form="1/4 + 2chi/h - K^2/(4h) with chi = (K^2 + c_2)/12 equals 1/4 - (K^2 - 2c_2)/(12h)",
      method="sympy identity", premises="Noether's formula (N09); O05 and O06.",
      frags=[(PA, 560, 560, "v(f_*G)\\leq\\frac14-\\frac{K_X^2-2c_2(X)}{12h}."),
             (PA, 602, 602, "Using Noether's formula $12\\chi(\\cO_X)=K_X^2+c_2(X)$ now gives the result.")]),
 dict(id="O08", loc=(PA, 609, 615), kind=ALG, executed=SYM,
      statement="eq:mixture: v(F) = sum w_i v(f_*G_i) + sum w_i (m_i - mbar)^2, the normalized Chern characters of F being the weighted averages",
      form="for k = 1..6 factors with w_k = 1 - (w_1 + ... + w_(k-1)): 2 sum w_i q_i - mbar^2 = sum w_i (2q_i - m_i^2) + sum w_i (m_i - mbar)^2; and c_1(F)/(rh) = sum (u_i/r) m_i and ch_2(F)/(rh) = sum (u_i/r) q_i for ranks u_i h",
      method="sympy identities",
      premises="Exactness of finite pushforward and additivity of ch on the Harder-Narasimhan filtration (paper.tex:610-612); rk f_*G_i = u_i h and r = sum u_i > 0. The openai/math Lean file Arithmetic.lean proves the identity (mixture_identity).",
      frags=[(PA, 612, 612, "weighted averages of those of $f_*G_i$."),
             (PA, 615, 615, "v(F)=\\sum_iw_i v(f_*G_i)+\\sum_iw_i(m_i-\\overline m)^2.")]),
 dict(id="O09", loc=(PA, 616, 621), kind=ALG, executed=SYM + "; exhaustive finite check",
      statement="the m_i lie in an interval of length at most one, so their weighted variance is at most 1/4",
      form="for k = 1..6: sum w_i (x_i - xbar)^2 = sum w_i (x_i - c)^2 - (xbar - c)^2 (so the mean minimizes), and (x - c)^2 <= 1/4 for |x - c| <= 1/2; on the grid x_i in {0, 1/4, ..., 1}, weights with denominator 4, k = 1..3, the maximum is exactly 1/4 (attained at two endpoints with weights 1/2), so the constant 1/4 cannot be lowered",
      method="sympy identities; exact rational enumeration",
      premises="That the m_i differ from the mu(G_i) by a common constant (O04) and that the mu(G_i) lie in an interval of length at most one (Lemma lem:balance, N07). The weights satisfy w_i >= 0 and sum w_i = 1 (the paper has w_i > 0; the grid uses the closed simplex, and the extremal case has positive weights 1/2, 1/2). The bound for every k is the written deduction of PROOF.md section 4; the identity is executed for k <= 6 and the grid for k <= 3. Sharpness refers to the uniform constant under the interval hypothesis: for slopes in [A, B] the variance is at most (B - mbar)(mbar - A), which is below 1/4 unless mbar is the midpoint. The openai/math Lean file Arithmetic.lean proves the bound (weighted_variance_le_quarter).",
      frags=[(PA, 619, 619, "Their weighted variance is at most $1/4$"),
             (PA, 620, 621, "every point is within $1/2$ of the interval\nmidpoint.")]),
 dict(id="O10", loc=(PA, 123, 626), kind=ALG, executed=SYM + "; exact sample evaluations",
      statement="0 <= v(F) <= 1/2 - (K_X^2 - 2c_2(X))/(12h), which is precisely eq:obstruction K_X^2 - 2c_2(X) <= 6H^2",
      form="1/4 + (1/4 - X/(12h)) = 1/2 - X/(12h); 12h (1/2 - X/(12h)) = 6h - X, so for h > 0 the bound is >= 0 exactly when X <= 6h; the unique root is X = 6h; checked at sample rationals on both sides of 6h",
      method="sympy identities; exact rational evaluation",
      premises="eq:lower v(f_*P) >= 0 (Lemma lem:lattice, O02) and the reduction to the factors (O07 to O09): every factor obeys the same bound of O07 and the weights are nonnegative with sum one, so the weighted sum obeys it; h = H^2 > 0. O10 starts from these scalar bounds.",
      frags=[(PA, 124, 124, "K_X^2-2c_2(X)\\leq 6H^2."),
             (PA, 198, 198, "\\leq\\frac12-\\frac{K_X^2-2c_2(X)}{12H^2}."),
             (PA, 624, 624, "0\\leq v(F)\\leq\\frac12-\\frac{K_X^2-2c_2(X)}{12h}."),
             (PA, 626, 626, "This is precisely \\eqref{eq:obstruction}.")]),
 # ---------------------------------------------------------- added
 dict(id="A01", loc=(SU, 240, 241), kind=ADD, executed=FIN,
      statement="(added) Noether's formula on B: 12chi(O_B) - K_B^2 = 12 - 5 = 7 = e(B)",
      form="with chi(O_B) = 1, 12 - K_B^2 = 7, equal to e(B) = 3 + 4 of C03",
      method="exact integer arithmetic",
      premises="chi(O_B) = 1 for the rational surface B, Noether's formula on B, and Chern-Gauss-Bonnet (c_2(B) = e(B)) to compare with C03.",
      frags=[(SU, 241, 241, "characteristic $3+4=7$."), (SU, 62, 62, "K_B^2=5.")]),
 dict(id="A02", loc=(SU, 239, 247), kind=ADD, executed=FIN,
      statement="(added) e(P^2 minus the six lines) = 2 = e_c(B minus Delta), computed in P^2",
      form="with the B05 coordinates the 15 pairwise intersections give 7 points: 4 of multiplicity 3 and 3 of multiplicity 2; e(union of lines) = 6*2 - sum (m - 1) = 12 - 11 = 1; e(P^2 minus lines) = 3 - 1 = 2",
      method="exact integer cross products",
      premises="B minus Delta is isomorphic to P^2 minus the six lines (all four blown-up points lie on the lines); e(P^1) = 2, e(P^2) = 3, additivity of e_c and inclusion-exclusion for a union of lines. " + P_PROJ,
      frags=[(SU, 246, 246, "e_c(B\\setminus\\Delta)=7-(-10)-15=2.")]),
 dict(id="A03", loc=(SU, 12, 260), kind=ADD, executed=SYM_N + "; exact finite check for odd n < 200",
      statement="(added) chi(O_X) = (K^2 + c_2)/12 = n^3(7n^2 - 30n + 35)/12 and tau = (K^2 - 2c_2)/3 = n^3(n^2 - 10)/3 are integers; H^2 - H.K_X = 5n^3(3 - n) is even",
      form="the polynomial forms are identities; integrality and parity hold for every odd n in 3..199; at n = 7, chi = 4802 and tau = 4459",
      method="sympy identities; exact integer evaluation",
      premises="Noether's formula, the signature formula tau = (K^2 - 2c_2)/3 and Riemann-Roch integrality for H (standard). H.K_X is computed from the H01 class and the C01 class. The general argument (every positive integer n) is PROOF.md section 5; the executed range is odd n < 200.",
      frags=[(SU, 16, 16, "K_X^2-2c_2(X)=n^3(n^2-10).")]),
 dict(id="A04", loc=(SU, 234, 255), kind=ADD, executed=SYM_N + "; exact finite check for n < 200",
      statement="(added) Miyaoka-Yau: 3c_2(X) - K_X^2 = d(1 - 5/n)^2 >= 0, with equality only at n = 5",
      form="3c_2 - K^2 from C02 and C04 equals d(1 - 5/n)^2; on 3 <= n < 200 it is 0 only at n = 5, and K^2 > 0",
      method="sympy identity; exact evaluation",
      premises="The Miyaoka-Yau inequality for surfaces of general type is standard; K_X = (n - 2)H is ample for n >= 3 (P02, H ample). The factorization n^3 (n - 5)^2 proves the sign for every positive n; Miyaoka-Yau is the geometric requirement the numbers are compared with. The n = 5 equality K^2 = 3c_2 is already noted in the mathvis.net exposition (README, prior work).",
      frags=[(SU, 236, 236, "K_X^2=5d(1-2/n)^2."),
             (SU, 254, 254, "=d\\left(2-\\frac{10}{n}+\\frac{15}{n^2}\\right).")]),
 dict(id="A05", loc=(PA, 633, 637), kind=ADD, executed=SYM_N + "; exact finite check for n < 200",
      statement="(added) K_X^2 - 2c_2(X) - 6H^2 = n^3(n^2 - 40), so n = 7 is the least exponent n >= 3 (and the least prime) for which this strict inequality holds",
      form="the margin from C05 and H04 equals n^3(n^2 - 40); on 3 <= n < 200 it is positive exactly for n >= 7; at n = 7 it is 3087 = 9*7^3",
      method="sympy identity; exact evaluation",
      premises="The premises of C02, C04 and H04. Reading the sign as 'the obstruction applies' uses O10 and the smooth polarized surface of Proposition prop:surface; for n < 7 the inequality K^2 - 2c_2 <= 6H^2 holds, so this criterion decides nothing there. The threshold n >= 7 for this family is already in Anghel, arXiv:2610.30027, Table 4 and the proof of Corollary 9.3, and in the AI Proved What? and mathvis.net expositions (README, prior work); A05 re-derives it, it is not new.",
      frags=[(PA, 637, 637, "13377>10290=6H^2.")]),
]

nc = [
 ("N01", SU, (104, 217), "Lemma lem:cover-smooth: the Galois group (Z/n)^5 from Kummer theory, the etale-local normal form, normalization, smoothness and the local structure of pi. Only the valuation matrix, the valuation vectors, their independence and the degree bookkeeping are checked (K01, K02)."),
 ("N02", SU, (219, 237), "The ramification formula for K_X (the Jacobian of the coordinate power map) and the projection formula for pi. They are premises of C01, C02, P02."),
 ("N03", SU, (239, 255), "Additivity and multiplicativity of e_c, the finite etale covers of the strata and Chern-Gauss-Bonnet. Only the arithmetic is checked (C03, C04)."),
 ("N04", SU, (311, 331), "Ampleness of -K_B and of H: positivity of l on nonexceptional curves, nefness of 2l - sum e_i, the Nakai-Moishezon criterion, finite pullback and tensor root. Only the intersection numbers are checked (H03)."),
 ("N05", SU, (262, 309), "Divisibility of the pullbacks of the branch components by n, the sections z_a and z_a z_b / s_E, and global generation of J, 2J - E and H. Only the formal divisor identities, the classes and the incidences are checked (H01, H02)."),
 ("N06", PA, (210, 375), "Section sec:cone: the finite map f, the completed ring R, the regular model W, normality, the extension of a module and its A-freeness, local freeness on the puncture."),
 ("N07", PA, (377, 451), "Lemma lem:balance: existence of the Harder-Narasimhan filtration, that the maximal slope does not increase, torsion-freeness of the modified sheaf and termination. Only the slope arithmetic is checked (O03)."),
 ("N08", PA, (453, 540), "Lemma lem:lattice: clearing denominators, the Grothendieck-group identity eq:Tor, the layer bounds 0 <= n_j <= N and c_1(Q_j) >= j n_j, and L'|_D = f_*P with N = rh. Only the Chern-character algebra and the elementary inequality are checked (O02)."),
 ("N09", PA, (542, 603), "Lemma lem:factor: Hirzebruch-Riemann-Roch, finite pushforward and the projection formula, Bogomolov's inequality, the Hodge index theorem and Noether's formula. Only the algebra around them is checked (O04 to O07)."),
 ("N10", PA, (631, 694), "Theorem thm:main and Corollary cor:affine-local: the ring properties of R(X, H) and T_n, and the faithful-flatness argument. The Lean formalization covers the ring-theoretic candidate (lean/docs/195.md); this ledger checks only the numbers 1715, 13377, 10290 (P01)."),
 ("N11", PA, (128, 166), "Statements about other work: Anghel's inequality K^2 - 2c_2 > 3H^2 and his graded results, Chen's hypotheses K_X == 4H and 15H^2/8 - chi(O_X) > 0 for the exponent-six cover, Hirzebruch's equations (5) and (7) (surface.tex:224-226), Beauville and Eisenbud-Schreyer. Not checked. The paper's own relation K_X == (n - 2)H gives 4H at n = 6; whether Chen's cover and polarization are these is not checked."),
 ("N12", PA, (244, 437), "Printed formulas not ledgered: the a-adic filtration inclusions (paper.tex:247-250), the completion identity eq:completion (paper.tex:253-256), T[1/s_i] (paper.tex:278), the conormal identities eq:conormal (paper.tex:286-289), eq:global-sections (paper.tex:320-322), the depth localization inequality (paper.tex:348-351), the Tor computation (paper.tex:423-427), and in surface.tex the local maps (surface.tex:123-130), the reduced equations Y_j^n = u_j (surface.tex:186-189) and the local algebra (surface.tex:203)."),
 ("N13", PA, (54, 58), "Theorem thm:main itself: that R(X, H) at n = 7 has no small Cohen-Macaulay module rests on the paper's proofs (N01 to N10). This ledger checks the numbers and the algebra. Row status stays not-finite."),
]

DEPS = {
 "B01": [], "B02": ["B01"], "B03": ["B01", "B02", "B05"], "B04": ["B03"], "B05": [],
 "B06": ["B01", "B02"], "K01": ["K02"], "K02": ["B03", "B05"],
 "C01": ["B01", "B06"], "C02": ["C01"], "C03": ["B01", "B02", "B03", "B05"],
 "C04": ["K01", "C03"], "C05": ["C02", "C04"],
 "H01": ["B01", "B02"], "H02": ["B02", "B03", "B05"], "H03": ["B01", "B02"],
 "H04": ["H01", "C05"], "P01": ["C02", "C04", "C05", "H04"], "P02": ["C01", "H01"],
 "O01": [], "O02": [], "O03": [], "O04": [], "O05": ["O04"], "O06": ["O05"],
 "O07": ["O05", "O06"], "O08": [], "O09": ["O04"], "O10": ["O02", "O07", "O08", "O09"],
 "A01": ["B01", "C03"], "A02": ["B05", "C03"], "A03": ["C01", "C02", "C04", "H01", "P02"],
 "A04": ["C02", "C04"], "A05": ["C05", "H04", "O10"],
}
SCOPE = {
 "K01": "Only the valuation matrix and the degree bookkeeping, with d = n^5 supplied, are executed. The extension degree [K':K] = n^5, the local maps and their sheet counts are the source's (N01).",
 "C01": "Only the second equivalence, on B, is executed. The first is the ramification formula, a premise (N02).",
 "C04": "The weighted sum is executed. c_2(X) = e_c(X) and the degrees of the stratum covers are premises (N01, N03).",
 "H01": "The formal decompositions and the zero class of T_a - T_6 are executed. div(y_a) = J_a - J also uses y_a^n = l_a/l_6, the divisor of that ratio and the pullback of principal divisors; integral effectivity, Cartierness and global generation are the source's (N05).",
 "H02": "The intersection numbers and incidences are executed. Their reading as disjointness, and the sections built from them, are the source's (N05).",
 "H03": "The intersection numbers are executed; ampleness is the source's (N04).",
 "B05": "Executed in one admissible frame; the transfer to every frame is the written argument of PROOF.md section 1.",
 "O09": "The identity (k <= 6) and the grid (k <= 3) are executed; the bound for every k is written (PROOF.md section 4).",
}

doc = {
 "schema": "family195-ledger-v1",
 "source_commit": "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb",
 "paper_dir": "preprints/A-Complete-Local-Domain-Without-a-Small-Cohen-Macaulay-Module-September-23-2026/build/ (paper.tex, surface.tex)",
 "row_pin": {"file": "paper.tex", "sha256": "76d8de92a9ef5850d2f6f185812051aeedfa100885f96fe93ef9cd7b5d94dea0"},
 "conventions": "Pic(B) has basis (l, e_1, ..., e_4) with the form diag(1,-1,-1,-1,-1). The six joining lines are numbered by endpoint pairs in lexicographic order: 1 = {1,2}, 2 = {1,3}, 3 = {1,4}, 4 = {2,3}, 5 = {2,4}, 6 = {3,4} (the paper fixes no numbering; K02 checks all 720). Coordinates p1 = (1:0:0), p2 = (0:1:0), p3 = (0:0:1), p4 = (1:1:1). d = n^5. A Q-divisor (1/n) pi^* D on X is represented by D/n in Pic(B) (x) Q, with (pi^* D).(pi^* D') = d D.D'. Items marked (added) are consistency checks not printed as such in the paper.",
 "kinds": {
   LAT: "exact computation in the Picard lattice of B, with the incidences of the complete quadrangle, or in explicit coordinates",
   CHN: "a Chern number or class computed symbolically in n from the lattice data with the stated ramification, projection and Euler-characteristic formulas; the formulas themselves are premises",
   ALG: "the identity, inequality or rearrangement inside a printed step of the obstruction; the geometric premises (Riemann-Roch, Bogomolov, Hodge index, the K-group identity) are named and not computed",
   ADD: "a consistency check that the paper does not print in this form",
 },
 "second_implementation": "independently re-derived by independent/independent_check.py from independent/TASK.md and the TeX (see independent/NOTES.md); both print the same canonical summary hash",
 "checked": [
   {"id": it["id"], "location": f"{it['loc'][0]}:{it['loc'][1]}-{it['loc'][2]}",
    "statement": it["statement"], "verified_form": it["form"],
    "method": it["method"], "result": "holds", "kind": it["kind"],
    "executed": it["executed"],
    "depends_on": DEPS[it["id"]],
    **({"scope": SCOPE[it["id"]]} if it["id"] in SCOPE else {}),
    **({"premises": it["premises"]} if it["premises"] else {}),
    "printed_fragments": [{"file": f, "lines": [lo, hi], "text": t}
                          for (f, lo, hi, t) in it["frags"]]}
   for it in items],
 "not_checked": [{"id": i, "location": f"{fl}:{lo}-{hi}", "reason": rs}
                 for (i, fl, (lo, hi), rs) in nc],
}
with open(out, "w", encoding="utf-8") as fh:
    json.dump(doc, fh, indent=1, ensure_ascii=False)
    fh.write("\n")
print(len(items), len(nc))
