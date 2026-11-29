# AI review record (not human review)

One read-only OpenAI Codex review (`codex exec -s read-only`), run on
2026-11-29 at about 23:02-23:10 UTC with the prompt in
`logs/codex-review-prompt.md`. The raw log is `logs/codex-review-raw.txt`.
The packet was still being written while the review ran, so some findings
refer to an earlier snapshot (Codex says so; its line numbers are for
`check.py` SHA-256 `fd0dc5f1...`). Each finding was checked against the code
and the tex by Claude before acting on it. This is AI review, not human peer
review.

| # | Codex finding | Verified? | Disposition |
| --- | --- | --- | --- |
| 1 [major] | The snapshot accepted the placeholder hash `PENDING`, and `output.txt`, `independent/` and `logs/controls/` were missing; the ledger test checks only IDs, labels and the source pin. | Yes, for that snapshot. | The packet was incomplete when Codex read it. The hash is now pinned and must match exactly (`check.py` main), and the outputs, the independent implementation and the 12 control records are committed. `reproduce.sh` passes end to end. The ledger test is structural by design: the mathematical statements are tested by the items themselves, not by the ledger file. |
| 2 [minor] | G02's comparison of jet eigenvalues with "the same function specialised" is circular. | Yes. | Fixed. G02 now maps the jet eigenvalues used by the flow back to derivatives of chi, phi, r and compares them with the coordinate Ricci tensor at all eight samples. |
| 3 [minor] | Some subchecks assume what they verify: G09's gap formula, G11's prewritten coefficients and cone curvatures, R07's hand-inserted H_y, B06's first equality, B10's substitutions and its dimension scan to q = 99. | Yes. | G11's cone is now checked by putting chi = 1, phi = A x, r = B x into the jet eigenvalues for symbolic p, q (plus the four coordinate cone checks). R07 now applies the chain rule to H = q(v(R_c + h_c y, t) - 1). B10's dimension statement is symbolic. G09, B06 and B10's remaining parts are one-line or definitional algebra; the ledger now says so. |
| 4 [minor] | The certificates verify decompositions; the factor signs are hypotheses a reader must check. B04 declares c positive though c may be negative. B08's statement should include |Ric| <= K_R r^(-e). | Yes. | By design: the factor signs are the paper's stated hypotheses and are listed in PROOF.md section 5, which Codex checked against the tex. In B04, c and c D_0 are now real symbols, not positive ones. B08's ledger statement now includes the premise. |
| 5 [minor] | G10, B03 and B05 check only the algebraic part of their bounds; B06 cites the wrong PROOF.md section; R02's verdict accepts any rational total. | Yes. | The ledger now says which analytic step each of G10, B03, B05 and G09 takes as given. B06 now cites PROOF.md section 3. R02 now requires the series to equal 64/(1 - 1/4) = 256/3. |
| 6 [note] | The coordinate conventions, the Cartan signs and the jet time derivatives are correct. | n/a | None needed. |
| 7 [note] | All integer thresholds (7, 12, 29 at C = 0, 3, 2, 4, 16, even k >= 4) are correct. An interior witness for q = 15 on the open cylinder is y = -39/20, rho = 0. | Yes. | None needed. PROOF.md states the closed-cylinder threshold; the open-cylinder remark is noted here. |
| 8 [note] | The Gershgorin constant in PROOF.md section 4 works; the reaction quotient doubles it, which the paper's renaming of C allows. | Yes. | None needed. |
| 9 [note] | Each control fails for an identifiable reason; `q-eleven` is a boundary test of the radical sign calculation rather than a change propagated through the barriers. | Yes. | None needed. |
| 10 [note] | The omitted identities (d_t - Delta) R = 2|Ric|^2 and the |Ric|^2 evolution hold when tested with the packet's jets; no algebra error in the paper's reviewed sections. | (d_t - Delta) R = 2|Ric|^2: yes. | Added as ledger item G12 in both implementations (the summary hash changed to `f399d886...3682`). The |Ric|^2 evolution and Kato's inequality stay out of scope (N05). |
