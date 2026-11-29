# Independent checker notes (row 155, residue transversals)

Written with Anthropic Claude (Claude Code) from `TASK.md` (including UPDATE and
UPDATE 2) and `07-three-dimensions.tex` only. No other checker was read.

## Method

`independent_check.py` (Python 3.13.15, standard library, exact integers and
`Fraction`, no `assert`):

- Lifts: `transversals/m4.json`, `m5.json`, `m64.json`, plus the SHA-256 rule
  for m = 6..27. Each lift is validated strictly (exact key set, schema, m,
  m^2 rows of length 3m, digits 0-4, duplicate JSON keys rejected) and decoded
  to points t(v).
- `residue_transversal` reduces the points mod m and checks that the m^3
  reductions are distinct. A separate check line tests t(v) = v (mod m).
  `lean_alphabet` and `offsets` use exact rationals (t(v)_i - v_i)/m.
- Least-witness table: for each (d1, d2), residues u are visited in
  lexicographic order. Each row of v residues has a precomputed dictionary keyed by
  (t1, t2, (t3 - v3) mod m) with a bitmask of t3 values. One lookup per u
  gives every d3 that u witnesses, and the first u that witnesses a d3 is
  recorded. The key encodes v3 = (u3 + d3) mod m, so the method stays exact
  for corrupted lifts.
- Cross-checks: every recorded witness is re-verified from the definition. A
  plain lexicographic scan recomputes w(d) for every d when m <= 8, and for
  every 1021st requested vector otherwise (2103 vectors at m = 64). For
  m <= 8, the full set of ordered differences of T_* is enumerated and must
  agree with the table on coverage and on the exact covered set.
- Union bound: exact for m = 2..40 (first_m = 28). The bound for all larger m
  holds because f(m+1)/f(m) <= g(m) = ((2m+3)/(2m+1))^3 (1-c)^(m^2+m). This
  uses k_(m+1) - k_m >= m^2 + m (floor is superadditive). g is decreasing,
  so g(28) < 1 and f(28) < 1 give f(m) < 1 for all m >= 28. Both
  inequalities are checked exactly.

`cnf_m3.py` uses one-hot variables x[v,i,a] for h(v)_i = a, and pair
variables y[d,u] for "(u, (u+d) mod 3) realizes d". The clauses are
exactly-one constraints, one at-least-one-pair clause per d, and implications
y and x[u,i,a] -> x[v,i,a+q_i]. The docstring gives the soundness and
completeness argument. `decode_m3.py` rebuilds the numbering, checks the model
against every clause, decodes h and checks the property directly from the
points.

## Results

- `summary_sha256 = b77381ffefde01889abc5cad99b44caa60dcfe558b5354fc6611a003c425521a`
  (identical under `python3 -O`; stdout is byte-identical).
- All lifts m = 4, 5, 6..27, 64 cover R_m (uncovered = 0). The offsets are
  {0, 1} throughout. m64.json equals the SHA-256 rule. m4 and m5 do not
  (they come from local search).
- Runtime: about 21-26 s for one run on this machine (m = 64 takes about 14 s
  of that). It takes about 45 s per run when all 12 runs execute in parallel.
- Negative controls all print `RESULT: fails` and exit 1, both normally and
  under `-O`. The checks that fail:
  - `moved-lift`: coverage (4 of 702 uncovered).
  - `wrong-residue`: residue_transversal, congruence and lean_alphabet.
  - `lean-alphabet`: lean_alphabet only.
  - `m2`: coverage (74 of 98 uncovered; the full enumeration agrees).
  - `union-27`: the bound at m = 27.
- Part B was tested without a SAT solver. For 90 random lifts h, the
  canonical assignment violates exactly as many clauses as there are uncovered
  vectors. The decoder exit codes were also checked (1 for an invalid model, 2
  for UNSAT or partial input). No solver was run, so I did not decide
  satisfiability at m = 3. A 60 s simulated-annealing search found no valid h
  (best: 20 uncovered for {0,1} and {-1..1}, 32 for {-2..2}). This is
  consistent with UNSAT but does not prove it.

## Ambiguities and remarks

- The original `lean-alphabet` control ("add m") left the offset at 1,
  because h((1,2,3))_1 = 0 in m4.json, so it stayed inside the alphabet.
  UPDATE 2 fixed this, and the control now sets t((1,2,3))_1 = 1 + 3m.
- The summary format for a non-integral offset (only in `wrong-residue`) is not
  specified. I report exact rationals, with non-integers as "p/q" strings. The
  summary shape for a structurally invalid file is not specified either; I use
  nulls, and this never happens here.
- `full_enumeration` treats T_0 as a set of points, as the paper defines it.
  This matters only if points coincide, which happens only in controls.
- Paper, proof of Lemma `geom:random-representatives`: the coordinates of
  (d - (v - u))/m have absolute value at most 1, not just at most 2, because
  |d_i - (v_i - u_i)| <= 2m - 1. The stated probability 3/25 is therefore
  valid but loose (4/25 would also hold). This does not affect the lemma.
- With all offsets 0 at m = 2, only 24 (not 26) vectors of {-1,0,1}^3 are
  differences, since (1,1,1) and (-1,-1,-1) need t(0), which is not in T_*.
