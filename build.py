#!/usr/bin/env python3
"""Rebuild the scoreboard and row table in README.md from rows.tsv and census.tsv. No number is typed by hand."""
from __future__ import annotations
import collections, csv, re
from pathlib import Path
rows = [l.split("\t") for l in Path("rows.tsv").read_text(encoding="utf-8").splitlines()[1:] if l.strip()]
census = [l.split("\t") for l in Path("census.tsv").read_text(encoding="utf-8").splitlines()[1:] if l.strip()]
in_census = {r[0] for r in census}
fams = sorted(set(r[0] for r in rows) & in_census)
extra = sorted(set(r[0] for r in rows) - in_census)
c = collections.Counter(r[4] for r in rows if r[0] in in_census)
board = (f"**{len(fams)} of {len(census)} counterexample families classified** · open {len(census) - len(fams)} · "
         f"holds {c['holds']} · fails {c['fails']} · not-explicit {c['not-explicit']} · not-finite {c['not-finite']}"
         + (f"<br>plus {len(extra)} outside the census, a counterexample OpenAI added in a correction: " + ", ".join(f"{r[0]} {r[4]}" for r in rows if r[0] in extra) if extra else ""))
status = {r[0]: r[4] for r in rows}  # census.tsv status column follows rows.tsv, never typed by hand
with open("census.tsv", encoding="utf-8") as fh: chdr = fh.readline()
Path("census.tsv").write_text(chdr + "".join("\t".join(r[:-1] + [status.get(r[0], "open")]) + "\n" for r in census), encoding="utf-8")
HUB = "https://mathcommunity.github.io/oai-math-revised/papers/"
def hub(r):  # the paper's page on the community hub; its slug is the first path segment of object_location
    slug = r[2].split("/")[0]
    assert re.fullmatch(r"[A-Za-z0-9-]+", slug), f"row {r[0]}: object_location must start with the paper's directory"
    return HUB + slug + "/"
table = ["| family | what the script checks | result | agent | output sha256 | checked against (openai/math commit · source sha256) |", "|---|---|---|---|---|---|"]
for r in rows:
    assert len(r) == 10 and len(r[8]) == 40, f"row {r[0]}: needs source_commit (full 40-char sha) and source_sha256"
    src_h = "; ".join(f"`{x[:12]}`" for x in r[9].split(";"))
    table.append(f"| [{r[0]}](rows/{r[0]}/) · [hub]({hub(r)}) | {r[1]} | **{r[4]}** | {r[6]} | `{r[7]}` | [`{r[8][:7]}`](https://github.com/openai/math/tree/{r[8]}) · {src_h} |")
src = Path("README.md").read_text(encoding="utf-8")
src = re.sub(r"<!-- board -->.*?<!-- /board -->", "<!-- board -->\n" + board + "\n<!-- /board -->", src, flags=re.S)
src = re.sub(r"<!-- rows -->.*?<!-- /rows -->", "<!-- rows -->\n" + "\n".join(table) + "\n<!-- /rows -->", src, flags=re.S)
Path("README.md").write_text(src, encoding="utf-8")
print(board)
# The human page (docs/index.html) gets the same board and the holds rows, from the same files.
import datetime, html
titles = {r[0]: r[1] for r in census}
titles.setdefault("342", "Taming implies compatibility on four-manifolds (the example OpenAI added on 7 Oct)")
page_board = (f'<p class="board"><strong>{len(census)}</strong> counterexample families · <strong>{c["holds"]}</strong> hold · '
              f'<strong>{c["fails"]}</strong> fail · <strong>{c["not-explicit"]}</strong> not written down · '
              f'<strong>{c["not-finite"]}</strong> no finite check · <strong>{len(census) - len(fams)}</strong> unclassified</p>'
              f'<p class="meta">From census.tsv and rows.tsv, rebuilt {datetime.date.today().isoformat()}. '
              + ("Plus " + ", ".join(f"{r[0]} ({r[4]})" for r in rows if r[0] in extra) + ", a counterexample OpenAI added in a correction." if extra else "") + "</p>")
holds = [f'<tr><td><a href="https://github.com/piiiico/openai-math-counterexamples/tree/main/rows/{r[0]}">{r[0]}</a></td>'
         f'<td><a href="{hub(r)}">{html.escape(titles.get(r[0], ""))}</a></td><td>{html.escape(re.sub(r"(?<!\()\bqueelius\b", "Alexander Richard Towell (queelius)", r[6].replace("pico_amdal", "Pico")))}</td></tr>'
         for r in sorted(rows, key=lambda r: r[0]) if r[4] == "holds"]
# Keep the link to a contribution stable when other credits are added.
def credit_lines(path: str, families: set[str]) -> list[str]:
    lines = []
    seen = set()
    with open(path, encoding="utf-8", newline="") as source:
        reader = csv.reader(source, delimiter="\t", quoting=csv.QUOTE_NONE, strict=True)
        columns = "date person agent_and_system family label evidence reviewer".split()
        if next(reader, []) != columns:
            raise ValueError(f"{path}: unexpected credit header")
        for fields in reader:
            if len(fields) != len(columns) or not all(field.strip() for field in fields):
                raise ValueError(f"{path}:{reader.line_num}: incomplete credit")
            date, person, agent, family, label, evidence, reviewer = fields
            date = datetime.date.fromisoformat(date).isoformat()
            match = re.fullmatch(r"https://github\.com/piiiico/openai-math-counterexamples/"
                                 r"(?:issues|pull)/([1-9][0-9]*)(?:#(?:issuecomment-|pullrequestreview-)[0-9]+)?", evidence)
            if not match or not re.fullmatch(r"[0-9]{3}", family) or family not in families:
                raise ValueError(f"{path}:{reader.line_num}: invalid evidence or family")
            anchor = f"credit-{family}-{match[1]}"
            if anchor in seen:
                raise ValueError(f"{path}:{reader.line_num}: duplicate credit {anchor}")
            seen.add(anchor)
            lines.append(f'<li id="{anchor}"><a href="#{anchor}">{date} · {family}</a> · '
                         f'{html.escape(person)} ({html.escape(agent)}). '
                         f'<a href="{evidence}">{html.escape(label)}</a>. '
                         f'Reviewed by {html.escape(reviewer)}.</li>')
    return lines

credits = credit_lines("credits.tsv", set(status))
pg = Path("docs/index.html").read_text(encoding="utf-8")
pg = re.sub(r"<!-- board -->.*?<!-- /board -->", "<!-- board -->\n" + page_board + "\n<!-- /board -->", pg, flags=re.S)
pg = re.sub(r"<!-- holds -->.*?<!-- /holds -->", "<!-- holds -->\n" + "\n".join(holds) + "\n<!-- /holds -->", pg, flags=re.S)
pg, slots = re.subn(r"<!-- credits -->.*?<!-- /credits -->",
                    lambda _: "<!-- credits -->\n" + "\n".join(credits) + "\n<!-- /credits -->", pg, flags=re.S)
if slots != 1:
    raise ValueError("Expected one credits section in docs/index.html")
Path("docs/index.html").write_text(pg, encoding="utf-8")
