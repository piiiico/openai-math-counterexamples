# Independent checker task: rigid residue transversals (row 155)

You are writing an independent verification program. Work only in this
directory. Read only `07-three-dimensions.tex` (the paper section; the target is
Lemma `geom:random-representatives`, lines 33-92, and its use in Lemma
`geom:grid`) and this file. Do not look for or read any other checker.

Write `independent_check.py`: Python 3.13, **standard library only**, exact
integer and `fractions.Fraction` arithmetic only, and **no `assert`** in any
verification logic (it must behave identically under `python -O`).

## Objects

For an integer m >= 2, a residue v is a triple in {0,...,m-1}^3 (its canonical
representative). A lift assignment gives each residue v an offset vector
h(v) in Z^3 and the point t(v) = v + m*h(v). T_0 = {t(v)}, and
T_* = T_0 minus {t(0)}. The requested set is
R_m = {d in Z^3 : max|d_i| <= m, d not in mZ^3}. The difference property
(paper eq. `geom:difference-property`) is: R_m is a subset of T_* - T_*.
Equivalently, for each d in R_m there are nonzero residues u, v with
t(v) - t(u) = d.

The "Lean alphabet" restriction is h(v) in {-2,-1,0,1,2}^3; in that case the
lift is stored as digits omega(v)_i = h(v)_i + 2 in {0,...,4}.

## Input files

`transversals/m4.json` and `transversals/m64.json`. Each has keys `schema`,
`m`, `encoding`, `method`, `omega_rows`. `omega_rows` is a list of m^2
strings, each of length 3m. Row index k = v1*m + v2; characters
3*v3, 3*v3+1, 3*v3+2 of row k are the digits omega(v)_1, omega(v)_2,
omega(v)_3 of residue v = (v1, v2, v3). So t(v)_i = v_i + m*(digit - 2).
Validate the structure strictly (row count, row lengths, digits '0'-'4').

## What to compute and check

For each file (m ascending: 4, then 64):

1. `residue_transversal`: the m^3 points t(v), reduced mod m coordinatewise,
   hit every residue exactly once (compute from the points, do not assume).
2. `lean_alphabet`: every (t(v)_i - v_i)/m is an integer in [-2, 2].
3. `offsets`: the sorted list of distinct values h(v)_i over all v and i.
4. `requested_count`: |R_m|.
5. The canonical **least-witness table**. For each d in R_m in lexicographic
   order (d1 major, each coordinate increasing from -m to m), let w(d) be the
   lexicographically least nonzero residue u (u1 major) such that
   v = (u + d) mod m (coordinatewise) is nonzero and t(v) - t(u) = d.
   If none exists, d is uncovered. `uncovered` is the number of uncovered d.
   `witness_sha256` is the SHA-256 hex digest of the ASCII text made of one
   line per covered d, in the order above, of the form
   `"{d1} {d2} {d3} {u1} {u2} {u3}\n"` (decimal integers, single spaces).
6. `full_enumeration`, only when m <= 8 (else JSON null): compute the set
   S = {x - y : x, y in T_*, x != y} by enumerating all ordered pairs, and
   report `{"distinct_differences": |S|, "requested_covered": |S ∩ R_m|}`.
   The two methods (5 and 6) must agree on whether R_m is covered.
7. `omega_sha256`: SHA-256 hex digest of `"".join(omega_rows)` (ASCII).

Global items:

8. `m2_counting`: at m = 2, |T_*| = 7 gives at most 7*6 = 42 ordered
   differences while |R_2| = 98, so no lift (of any size) works. Report
   `{"m": 2, "ordered_pairs": 42, "requested": 98, "impossible": true}`,
   computing the numbers, not hardcoding them.
9. `union_bound`: the paper's bound (2m+1)^3 (1-c)^(k_m) with c = 27/15625
   and k_m = floor(m^3/3) - 1. Report `"c": "27/15625"`,
   `"values": [[m, holds], ...]` for m = 2..40 where holds is the exact
   truth value of (2m+1)^3 (1-c)^(k_m) < 1, and `"first_m"`: the least such m.
   Also prove (by an exact finite check that you explain in a comment) that the
   inequality then holds for every larger m, and report that as
   `"holds_for_all_m_from_first": true`.
   Also `"lean_64": {"requested_bound": 129**3, "exponent": 32000,
   "holds": <exact truth of 129^3 (15598/15625)^32000 < 1>, "k64": k_64,
   "exponent_le_k64": <32000 <= k_64>}`.

## Canonical summary and output

Build the dict

```
{"schema": "family155-residue-transversal-summary/1",
 "m2_counting": {...},
 "union_bound": {"c": ..., "first_m": ..., "holds_for_all_m_from_first": ..., "lean_64": {...}, "values": [...]},
 "transversals": [ {"m": 4, "omega_sha256": ..., "residue_transversal": ..., "lean_alphabet": ...,
                    "offsets": [...], "requested_count": ..., "uncovered": ..., "witness_sha256": ...,
                    "full_enumeration": {...} or null}, {"m": 64, ...} ]}
```

and print, on stdout, one line per check of the form `ok: <description>` or
`FAIL: <description>`, then `summary_sha256 = <hex>` where the hex is the
SHA-256 of `json.dumps(summary, sort_keys=True, separators=(",", ":")).encode()`,
then a last line `RESULT: holds` (exit 0) if every check passed or
`RESULT: fails` (exit 1) otherwise. Timing or diagnostics go to stderr only, so
stdout is deterministic. Use exactly the key names above.

## Negative controls

`--negative-control NAME` mutates one hypothesis, runs the same checks, prints
the same kind of output and must end with `RESULT: fails` and exit 1 (also
under `python -O`). Implement:

- `moved-lift`: in m = 4, replace residue (0,0,1)'s digits by `000`.
  (Some requested vectors then have no witness.)
- `wrong-residue`: in m = 4, after decoding, add 1 to t((1,2,3))_1 (the point
  no longer represents its residue).
- `lean-alphabet`: in m = 4, after decoding, add m to t((1,2,3))_1 (offset 3,
  outside the Lean alphabet; the residue is still right).
- `m2`: also check the property for m = 2 with all offsets 0, which must fail.
- `union-27`: assert that the union bound already holds at m = 27, which is
  false.

## Part B (separate script): an independent CNF for m = 3

Write `cnf_m3.py LO HI OUT.cnf` that writes a DIMACS CNF which is satisfiable
if and only if there is an assignment h: (nonzero residues mod 3) -> {LO..HI}^3
with the difference property at m = 3. Design your own encoding; document it
in a docstring with a short soundness and completeness argument (why every
satisfying assignment gives a valid h and every valid h gives a satisfying
assignment). Also write `decode_m3.py` that turns a solver model (DIMACS `v`
lines) back into h and checks the property directly. Standard library only.

## Deliverables

`independent_check.py`, `cnf_m3.py`, `decode_m3.py`, `output.txt` (the stdout of
`python3 independent_check.py`), and a short `NOTES.md` (method, how long it ran,
anything in the paper you found ambiguous). Do not use em-dashes in NOTES.md.

## UPDATE (supersedes the transversal list above)

The input set changed. `transversals/` now holds `m4.json`, `m5.json` and
`m64.json` (m64.json was regenerated). In addition, for every m in 6..27 the
lift is defined by the **SHA-256 rule**, with no file: residue 0 has offsets
(0,0,0); a nonzero residue v = (v1,v2,v3) has offsets
h(v)_i = (b >> i) & 1 for i = 0, 1, 2 (i = 0 is the first coordinate), where
b is the first byte of SHA-256 of the ASCII string `f"{m},{v1},{v2},{v3}"`.
Its `omega_rows` are the digit rows that this h gives (digit = h + 2), and
`omega_sha256` is computed from those rows exactly as for a file.

The `transversals` list in the summary now has one entry per m in
4, 5, 6, ..., 27, 64 (ascending), each with the keys listed before plus
`"matches_sha_rule"`: whether the lift equals the SHA-256 rule at that m
(true for 6..27 by construction; compute it for 4, 5 and 64 from the files).
Add a check that m64.json equals the SHA-256 rule at m = 64.
`full_enumeration` is computed for every m <= 8 (that is m = 4..8).
Everything else is unchanged.

## UPDATE 2 (control fix)

The `lean-alphabet` control is redefined: in m = 4, after decoding, set
t((1,2,3))_1 = 1 + 3*m (so that offset is exactly 3, outside {-2..2}; the
residue is still right). "Add m" was wrong because the offset could stay
inside the alphabet.
