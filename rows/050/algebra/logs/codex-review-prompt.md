You are an independent reviewer of an exact-verification packet. Work read-only.
The packet is research/family050_griffiths_algebra/ in this repository. The paper TeX is in research/family050_griffiths_algebra/source/ (02-construction.tex, 03-ampleness.tex, 04-limit.tex, 05-obstruction.tex, 01-introduction.tex). The ledger is identities.json, the checker is check.py, the written arguments are PROOF.md.

Tasks:
1. Compare each checked ledger item (id, location, statement, verified_form) against the TeX at the cited lines. Flag wrong line ranges, misquoted statements, and verified forms that do not match the printed statement.
2. Hunt in check.py for checks that are vacuous, tautological, or restate the expected answer instead of computing it (for example comparing a value with itself, or a check that cannot fail). Name the item and the code.
3. Check the exactness claims: any floating point in a verdict, any use of assert in verification logic, any sign decision that is not rigorous.
4. Look at Prop 3.1 (03-ampleness.tex:58-120) with extra care: are the filtration factors, the twisted bidegrees and the range n-1 >= 3m correct as printed? Is A07's certificate correct for all parameters?
5. Say whether the five negative controls are meaningful mutations.
Report findings as a numbered list, each with severity (high/medium/low), the item id, the evidence (file:line), and a suggested fix. Be concrete and brief. Do not modify any file.
