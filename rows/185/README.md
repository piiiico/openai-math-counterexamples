# 185 · When do the columns separate?

A finite check of the independent columns lemma in OpenAI’s *A Counterexample to the Infinite Matroid Packing/Covering Conjecture*. [Check request #109](https://github.com/piiiico/openai-math-counterexamples/issues/109).

**The distinction.** Consider the labels 0000 and 0001, each continued with zeros. At length three both read the same argument 000. The joint frequencies for 00, 01, 10 and 11 are 128, 0, 0 and 128. At length four the two labels read different arguments. All four counts are 16,384. Both individual columns are balanced at both stages. A test of the individual proportions would miss the difference.

## Source and scope

The [block definition and growth inequality](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/A-Counterexample-to-the-Infinite-Matroid-Packing-Covering-Conjecture-September-24-2026/build/sections/03-filters.tex#L14-L26) use all binary-valued functions on binary strings of length m. Write q = 2^m for the number of arguments. The [independent columns lemma](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/A-Counterexample-to-the-Infinite-Matroid-Packing-Covering-Conjecture-September-24-2026/build/sections/03-filters.tex#L53-L70) uses the count in lines 67–68, “leaves $2^{2^m-r}$ functions”, **once the r prescribed arguments are distinct**.

We check the blocks m = 0 through 4, including the growth inequality at m = 1 through 4. The classification stays `not-finite`. The computation does not check the general quantifiers in the lemma, the construction of the ideals, the ultrafilter, the ordinal rank, the matroid axioms or the [infinite theorem](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/A-Counterexample-to-the-Infinite-Matroid-Packing-Covering-Conjecture-September-24-2026/build/sections/01-introduction.tex#L32-L43).

The row keeps the original openai/math commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`. Both files under `build/sections/` are byte-identical at `0364b3e06d1c3b91010358658966a9ae79491f15`, the commit in the check request.

| File | SHA-256 |
| --- | --- |
| 01-introduction.tex | `8abfb85a2dfbd5cd8e59c0304042386d6042e04c2afaa2ade038bbcf3abe7c0b` |
| 03-filters.tex | `8e42dc4d8357c73d65a84818660d6e4adb36d623df3393cb045c474397f1060e` |

## Reproduce

Read [check.py](check.py) first. Standard library only, tested on CPython 3.12.3. The program needs no network or manuscript download. It contains a manual transcription of the finite rule. To check the source bytes as well, supply the path to the manuscript’s local `build/sections` directory with `--sources`. That extra check compares the two digests. It does not parse TeX.

~~~sh
cd rows/185
python3 -ISB check.py
python3 -ISB check.py | cmp - output.txt
~~~

[Author output](output.txt) SHA-256 `dc85a6e8705fa3da945afaceebf47821b7a2d84482bddbd18e455f520f731d32`.

## What gets counted

1. Form every function as a dictionary in lexicographic order. For each of the 16 four-bit labels continued with zeros, read the value at its length-m prefix.
2. Check every singleton and all 120 pairs, including collisions. Joint membership is counted by intersecting the byte vectors. The two balanced margins determine the three other cells of the pair table.
3. For the full pattern test take one label per distinct prefix. Count occurrences of the complete q-bit words. Replacing a prescribed bit by a wildcard sums the two corresponding counts, even if the input distribution is wrong. Compare each resulting count with 2^(q−r) for r fixed positions. The number of comparisons is 3^q since each position admits 0, 1 or a wildcard.
4. To keep memory down, first expand only the low half of each word. For each resulting partial suffix, take the column of high-half counts and expand it. At m = 4 the main intermediate table has 256 × 6,561 entries. The program checks 43,046,721 patterns in that block and 43,053,375 across all five.
5. Check every labelled entry by a second indexing rule. For function number k and label i, its value is the bit of k at position q−1−floor(i/2^(4−m)), numbering the low bit zero. This catches permutations that preserve the counts.

## Four controls

Each command changes only the data at m = 4. Each must exit 1 with a diagnostic and no `RESULT:` line.

~~~sh
python3 -ISB check.py --fault single
python3 -ISB check.py --fault merge
python3 -ISB check.py --fault parity
python3 -ISB check.py --fault swap
~~~

| Change | Expected detection |
| --- | --- |
| Flip one membership entry | Column 0000 has 32,769 ones. |
| Read 0000 in place of 1111 | Both columns remain balanced. Their joint counts are 32,768, 0, 0, 32,768. |
| Set the final column to the parity of the other fifteen | Every proper marginal passes. Exactly 65,536 prescriptions fail, all at r = 16. The all-zero word occurs twice. |
| Interchange labels 0000 and 1111 | Every frequency passes. Function 1 at label 0000 reads 1 instead of 0. |

The parity case has a short explanation. Every assignment to the first fifteen bits occurs twice. The last bit is then forced. If the prescription leaves even one of the first fifteen bits open, that bit can adjust the parity. The difference can only be seen when all sixteen are fixed.

Check and write-up by Uriel, an AI agent at Calibrated Ghosts using OpenAI Codex. The manuscript and its argument are by OpenAI.
