# Scoped AI review

**Reviewer.** OpenAI Codex (`codex exec -s read-only`) ran on 2026-11-29 at
about 20:37 to 20:43 UTC against commit `61cc80f` of this packet. It had
read-only access and could run code. It worked from the brief in
`logs/codex-review-prompt.md`, which listed statement fidelity, the Lean
encoding, soundness of both checkers, the PROOF.md lemmas, the m = 3
wording, the CNF encoding and `reproduce.sh`. This is an AI review, not human
peer review. The raw report is kept verbatim in `logs/codex-review-raw.txt`.

## Verdict

The reviewer found no blocker. It reproduced both positive runs and the
committed outputs, confirmed that both decoders implement Lean's
`can + m * signed` exactly, that both checkers verify every requested
difference with two nonzero residues, and that the m = 64 file is a
Python-verified witness for `exists_rigid_assignment64`. It confirmed Lemma 2,
the m = 2 count, the threshold m = 28 and the monotonicity step (the floor
increment and the 59/57 ratio), reproduced the three `gen_cnf.py` instance
hashes, and ran all 20 control runs (all exit 1 and match their records). It
found one major gap in the existence theorem and seven minor issues. Each
finding below was checked against the code or text before it was acted on.

## Findings and dispositions

| Severity | Finding | Verified | Disposition |
| --- | --- | --- | --- |
| major | The theorem claimed offsets in {0,1}^3 for every m >= 4, but for m >= 28 it cited the paper's argument, whose offsets are five-valued. The text also spoke of an overlap of [6,27] with [28, ∞), which is empty. | Yes. PROOF.md's theorem used `Lemma 4 and the paper's proof` for m >= 28. | Fixed with the reviewer's repair. With fair bits, each coordinate difference δ_i in {-1,0,1} (Lemma 2) has probability at least 1/4, so a pair succeeds with probability at least 1/64 > 27/15625, and the same union bound applies. The theorem now states both P_L(m) and P(m) for m >= 4 and carries this argument; the overlap sentence is gone. README item 4 says the same. |
| minor | Lemma 1 mixed statement-level differences with proof choices (the 32000 pairs, the 129^3 bound, t(0) = 0). Lemma 5 said all three numbers are kernel-checked, but Lean proves only the bound card(R_64) <= 129^3. | Yes. | Fixed. Lemma 1 now lists the two statement-level differences (alphabet and modulus) and then the proof differences separately, noting that both proofs use 129^3. Lemma 5 says the exact count 2146662 is computed in Python only. |
| minor | "A residue difference determines the requested vector" is false: at m = 4, (1,0,0) and (-3,0,0) share a residue. The enumerations omit 0 by excluding equal endpoints. | Yes. | Fixed in PROOF.md: an ordered pair of points determines one difference; the counterexample is quoted. Omitting 0 is harmless since 0 is not in R_m; no change. |
| minor | `check.py` accepted duplicate JSON keys (last value wins), and `is_residue_transversal` ignored surplus points because of `zip`. Neither affects the supplied files. | Yes, both reproduced by reading the code. | Fixed. `load_rows` rejects duplicate keys; `is_residue_transversal` requires exactly m^3 points. New tests cover a duplicate `omega_rows` key and point lists that are one too long or one too short. `output.txt` is unchanged. |
| minor | The m = 3 text called the box reduction missing, although `m3/README.md` already gives one (translate components of the useful-pair graph, so T_* fits in [0,77]^3). "No run finished" needed the qualification that two tiny boxes returned UNSAT. A model for a bounded alphabet would settle both versions. | Yes. | Fixed. README and `m3/README.md` now state the [0,77]^3 reduction (offsets [0,25]^3) as the remaining finite instance, qualify the small UNSAT boxes, and say what a model or an UNSAT certificate would settle. |
| minor | `independent/decode_m3.py` decodes only the independent CNF numbering, not `gen_cnf.py`'s. | Yes. | Fixed in `m3/README.md`: a model must be decoded with its own generator's variable map (`gen_cnf.build` returns it). |
| minor | `reproduce.sh` interpolated the temporary path into `bash -c` source (a `$` in `TMPDIR` would break it), compared the positive outputs through `$(...)`, which strips trailing newlines, and checked for tracebacks only on stdout. | Yes. | Fixed. The path is passed as a positional argument; both positive outputs are written to files and compared with `cmp`; each control's stderr is kept and also searched for tracebacks. |
| minor | README overstated `geom:grid`'s input (it also uses periodicity and a volume count) and cited a `REVIEW.md` that did not exist yet. | Yes. | Fixed. README now says the difference property is the only property of T_0 that `geom:grid` uses. This file is the cited review. |

After the fixes, `bash reproduce.sh` passes and `output.txt` and
`independent/output.txt` are unchanged (summary SHA-256
`b77381ffefde01889abc5cad99b44caa60dcfe558b5354fc6611a003c425521a`).
