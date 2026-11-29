# m = 3: SAT exploration (no certificate)

This directory records an attempt to decide whether a rigid residue
transversal exists at m = 3. **No run finished, so nothing is claimed about
m = 3.** The CNF files are not committed; the generators below rebuild them
byte for byte, and the table gives their SHA-256.

## Encodings

- `gen_cnf.py m lo hi OUT` (Claude): one-hot variables for each nonzero
  residue's offsets h(v)_i in [lo, hi]; for each requested d and each nonzero
  u with v = (u + d) mod m nonzero, a literal "the pair (u, v) realizes d",
  which implies per-coordinate difference literals
  h(v)_i - h(u)_i = δ_i (PROOF.md, Lemma 2); one clause per requested d.
  Standard library only.
- `gen_cnf2.py`: `gen_cnf.py` plus constraints implied by it (at most one
  realized d per ordered pair, and, for each residue class r, at least
  |class r| pairs of that class realizing some d), for propagation.
- `gen_box.py L H OUT`: the general-lift sub-case "every point of T_* lies in
  the box [L, H]^3", with the same implied constraints.
- `independent/cnf_m3.py lo hi OUT` (the separate agent's own encoding).

## Runs (CaDiCaL 2.1.3, `rel-2.1.3`, commit f13d744)

"timeout" means the run was stopped with no answer.

| Instance | SHA-256 of the CNF | Runs | Result |
| --- | --- | --- | --- |
| `gen_cnf.py 3 -2 2` (Lean alphabet) | `30087c62405a1c429c7bda4fced5ea11490cec0c98817f1aed7f29cf9dbe5837` | python-sat: CaDiCaL 1.5.3 300 s and Glucose 4 about 7 min; CaDiCaL 2.1.3 locally 150 s; cluster portfolio (8 configurations) | timeout; portfolio had no answer at 20:51 |
| `gen_cnf.py 3 -1 1` | `1aff76c603a57662c64b2ff07b608af8b55d0e41aeed82a9077fe45b46e9a36c` | python-sat (CaDiCaL 1.5.3, stopped after about 7 min); CaDiCaL 2.1.3 locally 140 s; cluster portfolio | timeout; portfolio had no answer at 20:51 |
| `gen_cnf.py 3 0 1` | `8e875542b1ecc602312d0b2f2501d1fbcd387b576600a98e4456d95853b298bd` | python-sat 120 s; CaDiCaL 2.1.3 locally with DRAT output, 1573 s; cluster portfolio | timeout; portfolio had no answer at 20:51 |
| `gen_cnf2.py 3 0 1` | `447e452b15e8302b916d69c6e9801a8d31ed0a7d5bf6a6fe1a97c44d6ab97bcc` | CaDiCaL 2.1.3, 600 s | timeout |
| `gen_cnf2.py 3 -2 2` | `a11c691df7e2bc34d482060056c427466bcc88136a193acbc71f17a751d44b9c` | CaDiCaL 2.1.3, 600 s | timeout |
| `gen_box.py -4 4` | `dc13b667bc8263a1dd05ef94fdb0f007fdcea7c0530526c9b587e34227a7b57d` | CaDiCaL 2.1.3, 2400 s limit | no answer when stopped at 20:51 (about 2100 s) |
| `independent/cnf_m3.py -2 2` | `f34767c4d63816b32ce6adaa2b47183e0963b3dc53816a746700ebd78f38cbf0` | CaDiCaL 2.1.3, 1500 s | timeout |
| `independent/cnf_m3.py 0 1` | `3f4223994da88a71e4484d6c0bda65858cdef20e3a0fbe0336e1ef7b23ace1e5` | CaDiCaL 2.1.3, 1500 s | timeout |

`portfolio.sh` is the cluster script (it builds CaDiCaL from the
`rel-2.1.3` source on the node). It ran as `clab` job `j-f31bcd15` on
`siue-an21-7215` (24 CPUs, 3200 s limit per run, from 20:05 UTC). No run had
reported an answer when this packet was committed; the job was left to
finish, and its result (`clab logs j-f31bcd15`) is not recorded here.

No run of the instances above finished. Small boxes close at once: with every point of T_* in [0, 3]^3 or
[0, 4]^3, the instance is UNSAT in under 0.1 s (python-sat, CaDiCaL 1.5.3,
no certificate kept). These sub-cases are far too small to matter.

Seeded local search (`make_transversals.py`'s method, 300000 moves) never
got below 14 uncovered vectors for offsets in {0,1}^3, 16 for {-1,0,1}^3, 20
for {-2..2}^3 and 28 for {-4..4}^3. This suggests, but does not show, that no
transversal exists at m = 3.

## What a decision would need

1. For Lean's alphabet: an UNSAT run of `gen_cnf.py 3 -2 2` with a DRAT
   proof checked by drat-trim. A model would instead settle m = 3
   positively for both versions; it must be decoded with the variable map of
   the generator that produced the CNF (`gen_cnf.build` returns it;
   `independent/decode_m3.py` decodes only `independent/cnf_m3.py`), and then
   checked by `check.py`.
2. For the paper's statement (any lift): the box [0, 77]^3. Translating each
   component of the "useful pair" graph (pairs of T_* whose difference is in
   R_3) by a vector in 3Z^3 keeps every realized request and every residue,
   so we may put each component's coordinate minima in {0, 1, 2}. A
   component of size s spans at most 3(s - 1) <= 75 in each coordinate, so
   all of T_* lies in [0, 77]^3 (offsets h in [0, 25]^3). An UNSAT
   certificate for `gen_cnf.py 3 0 25` would settle m = 3 negatively. That
   instance is much larger than anything solved here.
