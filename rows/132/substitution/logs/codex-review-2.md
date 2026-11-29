**No blocker.** The \(t=h+2\) substitution holds under the stated assumptions. The read-only reproduction passed. Several claims need narrower wording before handoff.

**Findings**

- **Minor · `PR-BODY.md:8`, `README.md:57`, `PROOF.md:193`.** At \(M=91\), Lemma A stops guaranteeing the strict exclusion. At \(M=128\), it also stops guaranteeing \(|T|\le16\). Neither threshold demonstrates an actual failure of the recurrence. `PR-BODY.md:9` and `README.md:64` also cite \(M=5\) for failure at \(t=h+1\). That witness proves sharpness outside the admissible range \(M\ge81\).
- **Minor · `README.md:41`, `PR-BODY.md:5`, `PR-BODY.md:10`.** The “only numeric use” of 16 needs the qualifier *after replacing the random proof*. The original proof also uses 16 at `source/01-construction.tex:42`. The PR’s first-failure list omits the earlier numerical failure at `03:55–56` for \(d=1,M=9\), where \(100>36\).
- **Minor · `README.md:77`, `PR-BODY.md:12`, `PR-BODY.md:14`.** The sensitivity estimate also uses `lem:base`. The block count comes from `lem:blocks`. The PR reports two gate edges at \(M=81\), but `check.py:489` specifies one each at \(M=3\) and \(M=81\).
- **Minor · `check.py:319`.** The summary’s `t_rule` is fixed, but the printed control diagnostic still hardcodes \(h+2\). Running `t-h-plus-1` reports 48 as the largest failure for \((h+2)^2\), although \(M=56\) gives \(225>224\).
- **Minor · `check.py:452`.** The empty-copy fix allocates one set per copy even for \(f(0)\). At the corollary seed that means 3,486,784,401 empty sets. Grouping occupied copies and consulting the cached zero value once when any copy is absent preserves sparse evaluation.

**Confirmed dispositions**

1. The smallest-instance lower bound is \(13123/84681<1\). The revised conclusion correctly leaves the actual ratio open.
2. Both recurrence uses need only \(|T|\le t\). By hand, \(h=15\iff2^{14}\le2M^2<2^{15}\iff8192\le M^2<16384\), exactly \(91\le M\le127\).
3. For \(M=9^d\), both rules give \(r\ge3^d\), so the claimed epsilon bound fails at every depth.
4. The evaluator checks coordinate bounds, empty copies, individual block sizes and disjointness. The cyclic offsets \(4\le9\) and \(4096\le6561\) establish both directed edges. XOR with zero gives bit lengths 3 and 13. The constant-label mutation is detected.
5. S1 identifies both uses of 16. All 23 source anchors pass.
6. The missing files exist. Both summary labels are correct. All 42 tests passed and all ten controls rejected in both modes. The pinned hashes matched.
7. Lemma 2 now states \(c\ge1\), as its squaring step requires. `HANDOFF.md` preserves the proof’s inherited assumptions.
