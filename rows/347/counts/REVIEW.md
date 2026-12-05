# AI review record (OpenAI Codex), row 347

This is an **AI review**, not a human review.

One complete read-only OpenAI Codex session (OpenAI Codex CLI 0.173.0,
configured model `gpt-6.2-sol`, reasoning effort xhigh, sandbox
`read-only`, run from the worktree root) reviewed the packet on 2026-12-05,
after `reproduce.sh` had passed:

    codex exec -s read-only -o <answer file> "<logs/codex-review-prompt.md>" < /dev/null

The prompt is `logs/codex-review-prompt.md`, and Codex's answer, verbatim as
written to its output file, is `logs/codex-review-answer.txt` (plain text,
so its punctuation is unchanged). The session log is not included and was
not read. Codex found the numerical ledger sound on its stated inputs,
reran the controls in both implementations and modes, and confirmed that
the two canonical blocks are byte-identical with SHA-256
`21c26c03eca07911f2a248cb84b0032e39a3193daa990c4fd96e69d6355fe10b`. It
found no wrong printed homology group, count or deficit formula. It made 13
findings (0 blocking, 11 minor, 2 nits), all on scope, premise and method
descriptions, two small code points and one driver condition. Each was
checked against the source and the code before acting. None changed a
verdict, a value line or the summary hash.

| # | severity | finding | verified? | disposition |
| --- | --- | --- | --- | --- |
| 1 | minor | K01's "diag(p^a, q^b)" reads as a two-entry matrix of prime powers; the same-prime check covers only p = 2, a = b = 1..5 | yes. The code builds a entries p and b entries q; only the wording was wrong | fixed. K01's verified form now says "a entries equal to p and b entries equal to q" and scopes the single-prime check to the tested cases; the premises say the general result is the CRT argument (PROOF.md section 2) |
| 2 | minor | the blanket "SNF in each degree at m = 1..5" overstates what `check.py` executes: X01 compares total ranks, X03 multiplicities, K02 Tor terms, R02 parity aggregates | yes | fixed. Each item's `executed` field now says which comparison it makes at m = 1..5. README reserves the invariant-factor wording for the generator counts, and describes the independent checker's general SNF separately |
| 3 | minor | the premises understate how the groups are built: name H_*(CP^n) as an input, link X01 to X04 to S06 and the blow-up decomposition, link K02 to R02 to the rows they consume, state the closed connected oriented hypothesis for "top degree = dimension" in S06 and T01, and drop the projection lemma from Y02 | yes. Y02 blows up four given points, so Lemma geo:projection is irrelevant there | fixed. The blow-up premise is split into the formula (N05) and the embedding (N04); Y02 now cites only the formula. H_*(CP^n), the S06 centers, the K02 groups and the upstream rows are named in each item's premises; S06 and T01 state the manifold hypothesis |
| 4 | minor | make the surface bridges explicit: H_1 = pi_1^ab in S03, the endpoint ranks in S04, the gluing convention of the mapping torus in S05, and why the SNF of a boundary matrix gives the torsion of homology | yes. Under the convention (1, w) ~ (0, f(w)) the quotient is the mapping torus of zeta_p^{-1}; 1 - Z^{-1} = -Z^{-1}(1 - Z) has the same Smith factors | fixed. PROOF.md section 1 now gives the Hurewicz and connectedness bridges, the convention and its harmlessness, and the direct-summand argument (ker d_n is a summand of C_n because im d_n is free). S03, S04 and S05 premises cite these |
| 5 | minor | P01 calls the displayed dimension that of the secant variety, while the source gives the dimension of the projective bundle parametrizing secants (the image can be smaller); cite geometry.tex:374; B01 needs the general reindexing argument | yes (geometry.tex:180-204) | fixed. P01 now speaks of the parameter spaces and notes that a smaller image only helps; it cites geometry.tex:374. PROOF.md section 6 gives the general B01 argument, and B01's form separates the symbolic identity from the finite loops |
| 6 | minor | Y01 should name the local blow-up model, the equivariant isomorphism and the identification of the -1 eigenspace with the symplectic normal; T03 uses these to get four fixed components; T06's existence, nondegeneracy and contractible-orbit clauses are outside the check; `(-1)**a` at a negative weight gives the float -1.0 | yes. Python's `(-1) ** -1` is `-1.0`, exact here but contrary to the packet's no-float rule | fixed. Y01 now uses an integer parity function; its premises name the three geometric facts; T03 cites them; T06 marks the outside clauses (N13). Output unchanged |
| 7 | minor | T02 needs Smale's index-by-index realization, not only SM = lambda; T05 should cite K06 and SM = lambda; R01's characteristic-5 sample extends to every other characteristic because the torsion is only 2- and 3-primary; R02 should name the sphere {x} x E and the tangent-bundle restriction | yes | fixed in the premises and verified forms of T02, T05, R01 and R02. The Bai-Xu bound stays a premise (N11) |
| 8 | minor | T08 compared Euler characteristics of the computed groups and did not use T02's index counts; state the premises of the signed-count reading; Y03 assumes the four fixed lines | yes | fixed. T08 now computes the alternating sum of the T02 index counts r_i + t_i + t_{i-1}, checks that it equals chi(C_m) = 20, and that four times it equals chi(M_m) = 80. Its premises name the fixed-point correspondence, the local index argument (PROOF.md section 5) and the Lefschetz theorem; Y03 names the fixed lines. The value line `lefschetz 80 80` is unchanged |
| 9 | minor | distinguish the general algebra from its finite checks in M01, H01, M02, M03 and D01; M03 omits ||dh|| <= L, the annulus and the reverse triangle inequality | yes | fixed. New PROOF.md section 8 gives the index-shift proof (M01, H01), the argument for every signature including an empty block and the matching squared-norm drop (M02), the M03 estimate with its omitted premises, and the general D01 implication. The ledger forms point to it |
| 10 | minor | "the deficit is the only printed bound with slack" is too broad: in D01 periodicity gives m <= LTm/4, so tau = min(eta, 4/L) would do; the H02 inequalities hold for D >= 7 | yes. The integral of min(s, T - s) over a period is T^2/4 (dynamics.tex:52-66); the H02 observation was already in `independent/NOTES.md` | fixed. README's finding now lists three "valid but loose" observations (delta, the short-period constant, the H02 dimension margin), scoped to the checked arithmetic. D01 also checks the T^2/4 integral. Neither is a correction |
| 11 | nit | make the delta quantifiers explicit: 1/128 is the maximum for a bound at every m >= 1; 1/123 is the unattained supremum for the existential conclusion; add m >= ceil(5 delta/(1 - 123 delta)) | yes | fixed in README and PROOF.md section 7. T07 now checks the smallest such m for delta = 1/124, 1/125, 1/127, 1/128, 1/200 (verdict and value line unchanged) |
| 12 | minor | the zeta6-action explanation should say the mutated action has order six and its cube has fixed points; describe sum-primes and mod2-grading as counting-rule changes; the independent driver accepted an exception or skip as the intended rejection | yes. With zeta_6, sigma^3 = (z + 1, -w) = (z, -w) has fixed points. The driver condition was `status != "holds"` | fixed. README's control descriptions are corrected. In `independent/independent_check.py` the coordinating agent changed one condition so that the intended rejection needs a recorded mathematical mismatch; this is disclosed in `independent/NOTES.md`. All outputs are byte-identical. In `check.py` an item fails only through `CheckFailure`; any other exception is a traceback, which `reproduce.sh` rejects |
| 13 | nit | clarify that the TeX copies were inputs to writing the independent checker, which compares with transcribed targets at run time; document or enforce the nonzero precondition of the gcd/lcm reduction | yes. A zero entry would be returned as a factor or divide by zero; the callers pass only positive orders | fixed. README says how the TeX copies were used. `diag_invariant_factors` now rejects a zero entry, and a unit-test assertion covers it |

Not acted on: none.

After the changes `reproduce.sh` passed again, and the summary hash,
`output.txt` and the independent outputs are unchanged. Of the control
records, only `logs/controls/check-blowup-c-shifts.txt` changed (the T08
diagnostic line).
