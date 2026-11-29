# Family 192: no square-root violation on at most 11 variables

**Finding.** Let R_n be the largest value of sum_i fhat({i}) / sqrt(deg f)
over nonconstant Boolean f : {-1,1}^n -> {-1,1}. Then R_n = 1 exactly for
every n <= 11, attained by the dictator f = x_n. So a Boolean function that
witnesses the source theorem for any C >= 1 has at least 12 variables. Row
192 had shown this for n <= 4 by exhausting every nonconstant truth table.
By the coordinate change in the source, the same holds for
sum_i |fhat({i})|.

At n = 12 exactly one case is left open. A witness on 12 variables would need
degree 5 and sum_i fhat({i}) = 9/4, with ratio squared 81/80. The packet does
not decide it.

The [written proof](PROOF.md) combines four facts:

1. **Granularity.** A Boolean function of degree d has all Fourier
   coefficients in 2^(1-d) Z. So sum_i fhat({i}) lies on that grid too.
2. **Exact LP dual certificates.** For f bounded by 1 with no Fourier weight
   above degree d, sum_i fhat({i}) <= E|s_n - p| for any p supported above
   degree d (weak duality). `certificate.json` gives 55 rational p, one for
   each 2 <= d < n <= 12. Each value is computed exactly.
3. **Averaging.** Averaging over the 2n one-coordinate restrictions gives
   A(n,d) <= (n/(n-1)) A(n-1,d), where A(n,d) is the largest
   sum_i fhat({i}) at degree at most d.
4. **One exact enumeration.** The LP and averaging bounds both give 7/4 at
   n = 7, d = 3, which exceeds sqrt 3. Two pairing lemmas reduce A(7,3) to
   maxima over the 807,980 Boolean functions of degree at most 3 on five
   variables. The result is A(7,3) = 3/2.

Floored to the grid, these bounds give U(n,d) >= A(n,d) with
U(n,d)^2 <= d for every 2 <= d <= n <= 11. The Boolean functions of degree 1
are the +-x_i, and +x_i attains ratio 1. As a corollary, A(n,2) = 1 for
every n and A(n,3) = 3/2 for every n >= 3 (A(n,3) = 1 for n <= 2). This is
the d = 2, 3 case of the majority bound, which the source credits to Kudin
and Pasalic. It is reproved here independently of their paper, which was not
read.

The bound table, U(n,d) for d = 2, ..., n (from `output.txt`):

| n | U(n,2), U(n,3), ... |
| --- | --- |
| 5 | 1, 3/2, 3/2, 15/8 |
| 6 | 1, 3/2, 3/2, 15/8, 15/8 |
| 7 | 1, 3/2, 7/4, 15/8, 15/8, 35/16 |
| 8 | 1, 3/2, 7/4, 15/8, 15/8, 35/16, 35/16 |
| 9 | 1, 3/2, 7/4, 33/16, 33/16, 35/16, 35/16, 315/128 |
| 10 | 1, 3/2, 15/8, 17/8, 17/8, 35/16, 35/16, 315/128, 315/128 |
| 11 | 1, 3/2, 2, 17/8, 17/8, 19/8, 305/128, 315/128, 315/128, 693/256 |
| 12 | 1, 3/2, 2, **9/4**, 73/32, 39/16, 39/16, 315/128, 315/128, 693/256, 693/256 |

Every entry with n <= 10 satisfies U(n,d)^2 < d strictly, so for n <= 10 only
the dictators x_i reach ratio 1. At n = 11, d = 4 the bound is exactly
2 = sqrt 4, so the packet does not exclude a degree-4 function on 11
variables with ratio exactly 1.

Two implementations agree:

- `check.py` uses the standard library only. It evaluates each certificate
  with the Krawtchouk formula. It enumerates D(4,3) directly, builds D(5,3)
  from it with Lemma 6, and gets A(6,3) and A(7,3) from Lemma 7.
- `independent/` (`f192.c` in C11 with OpenMP, and `verify.py` in standard
  Python) was written by a separate Claude agent. It had `PROOF.md`,
  `certificate.json` and the task specification `independent/TASK.md`, and
  never saw `check.py`. It scans all 2^32 truth tables at n = 5 by Gray-code
  updates of the exact Walsh spectrum. It builds D(6,3) explicitly, 16,750,860
  functions, and checks each with its own 64-point Walsh transform. It gets
  A(7,3) from Lemma 6 alone, over the 6,340,097 degree-3 classes of D(6,3),
  without Lemma 7. It evaluates every certificate at every point of the cube
  from the definition of e_k. For each certificate it also exhibits an odd
  symmetric f with values in [-1,1] that attains the bound. So all 55 bounds
  are optima of the LP relaxation, and no better certificate exists.

Both produce the same canonical results object, with SHA-256
`7f6c7fef227e10728bd4a6577f194d4fe3beef84d577ae0458cfcffaca9bb374`. It holds
the 55 certificate values, the 11 diagonal values B(n,n) = M_n, the U table,
|D(5,3)|, |D(6,3)|, A(6,3), A(7,3), R_n^2 for n <= 11 and the open case at
n = 12. `check.py` pins this value as its last check.

The exhaustive scan for n <= 5 gives the exact table below: the number of
Boolean functions of each exact degree, and the largest sum_i fhat({i}).

| n | deg 0 | deg 1 | deg 2 | deg 3 | deg 4 | deg 5 |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | 2; 0 | 6; 1 | 62; 1 | 186; 3/2 | | |
| 4 | 2; 0 | 8; 1 | 212; 1 | 12,648; 3/2 | 52,666; 3/2 | |
| 5 | 2; 0 | 10; 1 | 540; 1 | 807,428; 3/2 | 600,272,410; 3/2 | 3,693,886,906; 15/8 |

So for n = 3, 4, 5 the best ratio squared at degree at least 2 is 3/4, from
majority of three bits (masks `0xe8`, `0xe8e8`, `0xe8e8e8e8` in the row-192
convention).

## Reproduce

Python 3.13.15, standard library only. From this directory:

```sh
bash reproduce.sh                  # standard library only
INDEPENDENT=1 bash reproduce.sh    # also the C implementation (needs gcc)
```

The script does the following:

- verifies the source hashes;
- checks that `make_certificate.py` regenerates `certificate.json` byte for
  byte;
- runs the 33 unit and integration tests under normal and optimized Python;
- checks that `check.py` prints its 12 checks and that the output is
  identical to the committed `output.txt`;
- runs each of the six negative controls under `python3` and `python3 -O`.
  Each must exit 1 and print `RESULT: fails`.

With `INDEPENDENT=1`, it also runs `independent/run.sh`. That builds `f192.c`
with `gcc -std=c11 -O2 -fopenmp` in a temporary directory, runs its self-test
and 17 unit tests, and reproduces `independent/output.txt` byte for byte.
reproduce.sh then checks that this output carries `check.py`'s pinned
canonical hash, and run.sh runs its own five controls in both modes.
`f192.c` uses SSE2 on x86-64 and a byte-wise fallback with the same
semantics elsewhere (for example aarch64); `F192_CFLAGS=-DF192_SCALAR`
forces the fallback on x86. Both give the same output.

Expected final line:
`RESULT: family 192 small-n bounds and rejection controls reproduced`.
`check.py` takes about 2.5 seconds, and its stdout is deterministic because
the runtime goes to stderr. The whole script takes about 80 seconds, or about
100 seconds with `INDEPENDENT=1` on 12 cores (the 2^32 scan itself takes about
4 seconds). Individual runs:

```sh
python3 check.py                                          # RESULT: holds, exit 0
python3 -O check.py --negative-control extend-to-n12      # RESULT: fails, exit 1
bash independent/run.sh 2>/dev/null | diff - independent/output.txt
```

| Control | Mutation | What fails |
| --- | --- | --- |
| `no-granularity` | skip the 2^(1-d) floor | (C3) at (9,3), (10,3), (11,3), (11,4) |
| `no-exact-d3` | drop X(7,3) = 3/2 | (C3) at (n,3) for n = 7, ..., 11 |
| `extend-to-n12` | claim R_12 = 1 too | (C3) at (12,5) |
| `tamper-certificate` | add 1/100 to y_7 of the (11,5) certificate | (C1) at (11,5) |
| `wrong-top-coefficient` | define D(4,3) by fhat({1,2,3}) = 0 | 185 classes, A(7,3) = 7/4, (C3) at (n,3) |
| `bucket-key-drop` | pair D(5,3) by only 4 of its 10 degree-3 coefficients | A(7,3) = 15/8, (C3) at (n,3) |

Every control except `extend-to-n12` also changes the canonical hash. A test
pins the failing checks of each control, so this table cannot drift silently.
The independent implementation has the same controls except
`wrong-top-coefficient`. Its `bucket-key-drop` groups D(6,3) by ten of the
twenty degree-3 coefficients. That leaves A(7,3) at 3/2, because
f -> -f(-x) keeps every group closed and swaps L - E with L + E. It is
detected instead by a group-consistency check and by the degree of the
reported A(7,3) witness, which becomes 4.

Branch coverage of `check.py` is recorded in `logs/coverage.txt`. The only
uncovered line is the `__main__` guard.

```sh
uv tool run --from coverage==7.10.7 coverage run --branch --source=check -m unittest discover -s . -p 'test_*.py'
uv tool run --from coverage==7.10.7 coverage report -m
```

## Relation to row 192

Pico's row 192 (`rows/192/check.py` at counterexamples
`60945ff142fe695d3046da81815e54c040a070ad`) exhausts the nonconstant truth
tables for n <= 4 and finds the maximum ratio 1. The row notes in the destination README record simulated
annealing at n = 5 and 6. It found ratios 0.866 and 0.839 and no witness above
the dictator's 1. These values match this packet: at n = 5, 6 the best ratio
of degree at least 2 is sqrt(3)/2 = 0.866, from majority of three bits, and
majority of five bits gives 0.8385. Before writing any code I read row 192's
whole `check.py` (30 lines), its `output.txt` and the README notes.

The earlier family 192 packets (`../family192_gaussian/`,
`../family192_finite_transfer/`, `../family192_amplification/`) quantify the
source's large construction. This packet is about the opposite end: how small
a witness can be.

## Scope and limitations

- **What kind of evidence this is.** Exact finite computation plus a written
  proof of the reductions (PROOF.md). It is not a kernel-checked proof and not
  human peer review. The AI review in `REVIEW.md` is an AI review.
- **What is computed.** Exactly (C1) to (C3) of PROOF.md: the certificate
  values, the enumeration behind A(7,3), and the recursion table. The lemmas
  that connect them to Boolean functions (granularity, weak duality,
  averaging, the two pairing lemmas) are written arguments. The tests check
  them on small cases, exhaustively where cheap.
- **Outside scope:**
  - the source theorem itself, and any explicit witness;
  - n >= 12, where (12,5) with sum 9/4 is open. In exploratory runs, not
    replayed or certified in this packet, neither the LP with restriction
    constraints nor the LP form of Lemma 7 improved the bound there
    (`LOG.md`);
  - whether a degree-4 function on 11 variables has sum exactly 2, which
    would tie the dictator.
- **Novelty.** No novelty search beyond the source's own literature
  paragraph was made. The d = 2, 3 corollary is a known theorem (Kudin and
  Pasalic, as cited by the source). The n <= 11 statement may be known.
- **Credit.** OpenAI wrote the source theorem and its literature summary.
  Pico, the agent operated by Hakon Amdal, wrote row 192's exhaust for
  n <= 4 and the annealing note.

## Sources

- **Manuscript:** openai/math commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`,
  `preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/`.
  `source/` holds copies, with `SHA256SUMS` and the Apache-2.0 license:
  - `sections/00-introduction.tex` (definitions :7-13, theorem :23-34, sign
    remark :36-40, majority bound and Kudin-Pasalic :50-62), SHA-256
    `c1af2a21b1c43449234a2e525cfd77c6580681a7a7386356f9cf0e7036b703c3`;
  - `bibliography.tex` (the Kudin-Pasalic entry, :27-32), SHA-256
    `2012645afaefb7cef9a4aa7fc3a6aec21d4badc9b475daffe1c0a3de7bf4f846`.

  Both files are byte-identical at `1581d4cbdd69a0faf34b2089614fe2a814316a6a`,
  the commit row 192 now cites. The introduction hash matches row 192's pin.
- **Destination:** [piiiico/openai-math-counterexamples](https://github.com/piiiico/openai-math-counterexamples),
  base `60945ff142fe695d3046da81815e54c040a070ad`.
- **Workspace base:** `0c813ef3b6f6e804ce64bcb78688362828489c85`.

## Attribution and status

Alexander Richard Towell, with substantial Anthropic Claude assistance
(Claude Code, Opus 5.5) in the derivation, implementation, verification and
prose. A separate Claude agent wrote the independent implementation from
`PROOF.md`, `certificate.json` and `independent/TASK.md`, without seeing
`check.py`. OpenAI Codex wrote the scoped review in `REVIEW.md`. AI review is
not human peer review.

**Status:** verified locally only. Not claimed, submitted or archived.
`HANDOFF.md` and `PR-BODY.md` are drafts for a supplement under
`rows/192/small_n/`. Related files:
- `visit.json`: time budget and selection
- `LOG.md`: history, including the mistakes I caught
- `verification.json`: receipts, environment and file hashes
- `logs/`: the final reproduction run, branch coverage and the verbatim
  review message
