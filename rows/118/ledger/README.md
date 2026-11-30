# Family 118: exact ledger of the bin-packing parameter chain

Row 118 of `piiiico/openai-math-counterexamples` records "Additive hardness
and unbounded configuration gaps in bin packing" (openai/math
`fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`, 24 September 2026) as
`not-finite`. Theorem `thm:unbounded-gap` (`introduction.tex:87-96`) gives,
for every c >= 0, a rational instance with LP(I) = B and OPT(I) > B + c. The
instance is built from the four-vertex clique (`consequences.tex:9-23`), and
its parameters (P_0 = 100^11, K = 25(c+1)(1+5P_0), d >= 960K) make a
direct computation of LP or OPT infeasible, although the instance is finite. This packet does not try to. It checks the
printed constants and the arithmetic chain of the reduction, item by item,
against the TeX. Filed as a supplement under `rows/118/ledger/` following claim
[#72](https://github.com/piiiico/openai-math-counterexamples/issues/72).

## What is checked

`identities.json` has 46 checked items and 9 not-checked items. Each checked
item gives the file:line, the statement as printed, the exact form checked,
the method and the verdict. Everything is exact: integers,
`fractions.Fraction`, sympy cancellation to 0, and nonnegative-coefficient
certificates for inequalities. No verdict uses floating point.

- **Parameters and geometry** (`instance.tex:33-141`, G01-G09): P_0, K, the
  threshold max{72K, 120K/rho}, the child-cell bounds (4D_*+1 < 100(D_*+1),
  g/25 < 1/10), the coordinate steps (R+1)^(e-1) and H_{e,R}+1, the
  coordinate-order bounds (exhaustive for R <= 5, m <= 4), b_r in
  [1/2, 9/16), the chain lambda_1 + 2 Delta <= (6/5) lambda_1 <= 3g/500 < g,
  and lem:geometry on an 81-point toy grid of embeddings.
- **Counts and B** (`instance.tex:196-271, 391`, C01-C03): the inventory of
  all 13 subclasses with symbolic d, R, tree sizes and P, for four graphs;
  role totals equal B, labelled roles agree per label, B = nt + 4dmR.
- **Encoding** (`instance.tex:290-384`, E01-E09): the ten count equations and
  their coefficients (|delta| <= 4, |p| < P_0); an **exhaustive check over all
  6188 five-multisets** of the 13 subclasses: total ranges [-5, 20] and
  [-5, 5], the radix argument, and exactly 4 zero-score multisets, which are
  the table patterns; the perturbation bound < 1/30; the scale ratios
  1/100 + 3/(100000 Q_n) and 3/100; sum p = sum q = 0 on the inventory; the
  label order forced by Q_v = 3^v.
- **Denominators** (`instance.tex:393-402`, N01-N02): symbolically and on the
  toy grid.
- **Primary loss and conservation** (`instance.tex:420-457`, L01-L02):
  25c(1+5P_0) < K for all c >= 0; the prefix conservation identity over all
  1657 admissible matchings of a small model.
- **Key feasibility** (`instance.tex:476-534`, F01-F04): both coordinate sums,
  the completion-prefix identity, and the order and permit conclusions over
  18144 toy cases.
- **Trees** (`trees.tex:56-156`, T01-T05): the quotas and the spine budget
  2^i - 1 = M_i - 1, the continuation counts, and the auxiliary tree built
  explicitly for d = 1 and d = 2 (1629083 vertices, L = 13), with its colour
  counts, path counts and pruning properties; the combined-quota obstruction
  exhaustively at d = 1.
- **Soundness** (`soundness.tex:59-349`, S01-S07): the d - 6K and 9K chains,
  d - d/8 - 9K >= 3d/4 iff d >= 72K, the excess identity
  (97d/2)P + (50d-3)nK + 50d > 0, and the cover-size chain
  dk/(d-6K) + 48Kn/d <= k + 60Kn/d <= k + rho n.
- **Consequences** (`consequences.tex:9-78`, K01-K04): tau(K4) = 3 >
  5/2 = k + rho n, R = 100(P+4K+1), d_min = 960K(0) at c = 0, the eta and rho
  constants, and alpha = MAXSAT for all 4160 slot graphs with at most two
  clauses over two variables.
- **Row text** (X01): see the finding.

## Finding

All 45 paper items hold as printed. No statement of the paper needed
correction.

One item (X01) concerns the destination row text, not the paper. The row's
`claim_checked` says "d >= 72K (instance.tex:33-37)". The paper's condition
is d >= max{72K, 120K/rho} (`instance.tex:35`), and the gap theorem sets
rho = 1/8 (`consequences.tex:10`). The binding bound is then
d >= 120K/rho = 960K. 72K binds only for rho >= 5/3. The row's 72K is implied
by the paper's condition and is a true lower bound; it is one of the two
prescribed bounds, but not the binding one for this instance. At c = 0,
d_min = 960K = 1200000000000000000000024000. The row's own wording is left
unchanged here (MAINTAINERS.md: nobody edits another contributor's row); the
supplement sentence records the binding bound, and any rewording is the row
author's call.

Two side observations, neither a correction:
- The cover-size chain (`soundness.tex:308-349`) needs only
  d >= max{72K, 60K/rho}, which is 480K at rho = 1/8. The printed
  120K/rho is twice the 60K/rho that the last step needs (S07). For other
  rho the two maxima need not differ by a factor of 2.
- The exhaustive enumeration shows that, for five-item tuples, the
  zero-score set is exactly the four table patterns for every radix from 2
  to 29 as well as 100 (this was a probe while choosing controls; it is not a
  ledger item). The paper's radix 100 is a sufficient choice, which is all it
  claims.

## Relation to the Lean formalization

openai/math ships a Lean formalization (`lean/docs/118.md`; comparator
statement `BinPackingGap`). The mathcommunity comparator replay of
2026-10-26
([log](https://github.com/mathcommunity/oai-math-revised/blob/main/checks/comparator-2026-10-26/logs/BinPackingGap.log))
reports that the Lean kernel accepts `OAI.BinPackingGap.main_results`. Its
`PackingScalar.lean` uses the same constants (`primaryBound := 100 ^ 11`,
gamma, mu, nu, label weights 3^(v+1) on `Fin n`) and `PrimaryLoss.lean`
proves the 25c(1+5P_0) loss bound. The accepted statement gives the final
gap and hardness conclusions. So this ledger checks the printed intermediate
text and its arithmetic; it does not add certainty to the final theorem
beyond the kernel check. What it adds:
- a line-by-line correspondence between the printed TeX and exact
  computations, so a reader can check a specific displayed constant without
  reading Lean;
- an executable exhaustive enumeration of the encoding lemma's zero-score
  clause (6188 multisets) and an explicit build of the d = 2 auxiliary tree;
- the row-text threshold clarification and the factor-2 margin observation.

We did not read the Lean beyond those two files and the comparator log, and
we make no claim about how closely it follows each printed lemma.

## Reproduce

```sh
bash reproduce.sh            # about a minute with JOBS=6; needs uv
uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
```

Expected: `RESULT: holds` and `summary_sha256 =
2a63a0ade73da43209eade0901c24f576aec844c17c66da39cb86f55e46771a3`.
`reproduce.sh` checks the source hashes (including the two row pins), runs
the unit tests under normal and `-O` Python, both implementations, their
hash agreement, and every negative control in both modes, comparing stdout
byte for byte with `logs/controls/`.

Negative controls (`--negative-control NAME`, each exits 1):
- `drop-Tm-Um-equation`: drop N_Tm - N_Um = 0; seven five-multisets then
  score zero (E04).
- `row-threshold-72K`: take d >= 72K as the whole bound; the cover-size
  chain fails at rho = 1/8 (G03, S07, K02), and X01 changes verdict.
- `K-without-c-plus-one`: K = 25c(1+5P_0); the strict loss bound fails at
  c = 0 (G02, L01).
- `mu-scale-ten`: mu = gamma/(10 Q_n); the scale separation fails (E06,
  E07, N01, N02).
- `R-factor-one`: R = P + nK + 1; the excess identity fails (S04, K02).

## Two implementations

`check.py` (sympy 1.14.0) is implementation 1.
`independent/independent_check.py` was written by a separate Claude agent
from the TeX and `independent/TASK.md` only, without seeing `check.py`
(see `independent/NOTES.md`). Both print the same canonical summary, whose
SHA-256 `check.py` pins.

## Sources

`source/` holds the six TeX files from openai/math `fd4aeeb`
(`preprints/Additive-hardness-and-unbounded-configuration-gaps-in-bin-packing-September-24-2026/build/source/`)
and the openai/math Apache-2.0 `LICENSE`, with `SHA256SUMS`.
`introduction.tex` and `instance.tex` hash to the row's two `source_sha256`
values. All six files have the same blobs at openai/math HEAD `3344da5`, and
the preprint directory has only its initial commit `adc7f1241b`.

## Prior work

- The Lean formalization and the mathcommunity comparator logs (above).
- MColbrook/AIM problem 341 (Modified Integer Round-Up), status review of
  2026-10-13
  ([file](https://github.com/MColbrook/AIM/blob/b2ec0fac559f532fc0ed04fce81deea0ce07c68b/problems/341-modified-integer-round-up.md)):
  an AI statement-level cross-check of `thm:unbounded-gap` against the AIM
  problem statement. It is not a proof audit and runs no code.
- JJardine919/openai-math-audit (hand read-throughs), kusasyu36/openai-math-audit
  and acprk/openai-math-remarks: none covers family 118 as of 2026-11-30.

## Scope and limitations

This is finite exact computation plus the paper's own written arguments. It
is not a proof of the theorem and not a kernel check. The 9 not-checked items
are: completeness and the fractional LP value; the tree obstruction for
general d; the combinatorial reasoning of lem:coverage, lem:side-choice,
lem:job-matches and the Waux capacity count; the polynomial running time;
the 3K union bound prose; Hastad's theorem; and geometry beyond the toy grid.
The toy grid and the d <= 2 trees are finite instances of statements about
all parameters; the symbolic items cover all parameters. **Row 118 stays
`not-finite`.** No novelty is claimed. The AI review in `REVIEW.md` is not
human review.

## Attribution

Alexander Richard Towell (ORCID 0000-0001-6443-9897), with Anthropic Claude
(Claude Code) for the implementation, the independent implementation and the
prose, and one OpenAI Codex review. Credit OpenAI for the paper and its
Lean formalization, mathcommunity for the comparator replay, MColbrook/AIM
for the catalogue cross-check, and Pico/Hakon Amdal for the row 118 census
entry. Code and prose: MIT (`LICENSE`); the source files keep Apache-2.0.
