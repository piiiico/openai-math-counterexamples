# Family 156 · A shorter certificate from adjacent tetrahedra

Alexander Richard Towell, with substantial OpenAI Codex assistance.
December 11, 2026. [Upstream check request](https://github.com/piiiico/openai-math-counterexamples/issues/97)

The five-field ten-label obstruction without downward closure has a new
refutation with **130 RUP additions** after relabeling. Two replay methods
accept it using 1,126 clauses from the normalized formula. The original
unrestricted certificate had 18,302 additions. The fields and nonemptiness
condition are the same as in the accepted Lean encoding. This packet supplies
the relabeling proof, a checked cycle classification, and the exact finite
replay. An end-to-end theorem for the new certificate in Lean remains open.
[Accepted source bridge](https://github.com/piiiico/openai-math-counterexamples/pull/12)

## Why the normalization is valid

1. Choose a tetrahedron in Q. Permute the ten labels to make it {0,1,2,3}.
   Its face {0,1,2} lies in another tetrahedron by the full boundary condition.
   This condition applies whether or not the face belongs to T. The second
   tetrahedron has one new label. A swap fixing the first tetrahedron can
   make that label 4. Thus Q contains both {0,1,2,3} and {0,1,2,4}.
   [Lean relabeling proof](lean/Normalize.lean)
2. Define a simple graph on {5,6,7,8,9}. Join a and b when {4,a,b} belongs
   to T. The pair-count condition for {4,a} in the complement of the first
   tetrahedron gives degree two at every vertex. Each connected component
   of a finite simple degree-two graph is a cycle of length at least three.
   Five vertices allow only one component. Permute labels 5 through 9 to
   put this cycle in the order 5,6,8,9,7. This permutation fixes both
   tetrahedra. Lean also checks the separate finite statement that all
   ten-bit masks of degree two are encoded by a listed five-cycle.
   [Lean enumeration](lean/CycleMask.lean)
3. The complementary condition for the first tetrahedron determines
   each complementary triple lacking 4 by negating the membership of its
   partner containing 4. The normalized model must therefore satisfy both
   tetrahedron units and all 20 triangle units. Keep all original clauses
   besides the nonempty disjunction, which the first unit implies.
4. The saved certificate uses a subset of those normalized clauses. The
   proof checker verifies each RUP addition and ends at the empty clause.
   Any model of the normalized formula would satisfy the subset, and the
   normal form of any original model would satisfy the normalized formula.

The Python enumeration independently checks all 1,024
complement-compatible patterns, finding 12 that obey every pair count.
The 12 are exactly the orbit of the displayed cycle. The ordinary Python
check uses the existing sequential hint replay. The other replay ignores
those hints and derives propagation conflicts with watched literals.

## Replay and verification

Run from this directory with Python 3.10 or later. Tested with Python 3.13.15.

```sh
python3 replay.py
python3 -O replay.py --negative-control
python3 -m pytest -q test_replay.py
```

The first command prints the count of patterns, selected clauses and
additions. The second removes the final hint list and exits 1. Tests also
check tampered clause IDs and a damaged source clause. The default replay
uses only the standard library. To regenerate with the pinned Python SAT
package, provide a new output path and compare it with the saved file.

```sh
uv run --no-project --with python-sat==1.9.dev6 python generate.py /tmp/family156-certificate-new.json
cmp /tmp/family156-certificate-new.json certificate.json
```

The generator uses CaDiCaL 1.9.5. Regeneration matched the saved file byte
for byte on Python 3.13.15. The solver's verdict alone does not establish
any proof step. The output is accepted only after both RUP replays.

For Lean, use the Mathlib environment pinned in the parent bridge’s
`../lean/` directory (Lean 4.33.1 and Mathlib
`0df444a360eaa60ab8c11dca51a86af692955474`). After the package cache is
available, run in that directory. The checker imports the existing `Family156Bridge.lean` unchanged.

```sh
export LEAN_PATH="$(pwd):$(lake env printenv LEAN_PATH)"
lake env lean -o Family156Bridge.olean Family156Bridge.lean
lake env lean -o Normalize.olean ../adjacent_refutation/lean/Normalize.lean
lake env lean -o CycleMask.olean ../adjacent_refutation/lean/CycleMask.lean
lake env lean ../adjacent_refutation/lean/Controls.lean
```

To reuse a cached environment from another checkout, set `LEAN_PATH` to
the same locked packages plus a fresh directory for the three generated
olean files, then use that environment's Lean binary. Checks in this
workspace used the pinned binary and fresh olean files. The audits of the
relabeling and cycle lemmas report only `propext`, `Classical.choice`, and
`Quot.sound`. The Lean consumers confirm distinct adjacent tetrahedra,
the cycle mask and the exclusion of an empty graph. They also confirm that
all five fields can hold when Q is empty, preserving the need for nonemptiness.

## Publication scope

The written proof above links the original model to the reduced formula.
The Lean files verify the two-tetrahedron relabeling and the finite
classification of degree-two graph masks. The remaining formal work is to
derive the normalized triangle literals from those lemmas, bind each of
the 1,126 source clauses to its generated Lean obligation, and check the
130 refutation steps in the kernel. The geometric conclusion of
the original Borsuk counterexample is outside this packet.

The five fields come from [the pinned TenSystem source, lines 13–22](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/lean/OAI/Geometry/Borsuk/TenLabels/Labels.lean#L13-L22), where the boundary field applies to every three-subset of a selected tetrahedron. See `verification.json` for the source and exported formula hashes.

Credit OpenAI for the source definitions, Pico (operated by Håkon Åmdal)
for the down-omission observation, the earlier encoding and proof authors,
and the CaDiCaL and Lean contributors. This packet is an exact
verification of a smaller certificate and partial Lean formalization.
The new Lean code uses Apache-2.0. The Python and certificate use MIT.

The MIT-licensed `hints.py` is copied unmodified from the [public LRAT predecessor](https://github.com/queelius/openai-math-counterexamples/blob/490073286e3bc2c23729ae5eb65282968d04c5bc/rows/156/finite_obstruction/lean_bridge/lrat_probe/hints.py).
