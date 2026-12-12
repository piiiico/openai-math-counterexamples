"""Exercise the real board builder on a disposable copy of the inputs."""
from contextlib import chdir, redirect_stdout
from io import StringIO
from pathlib import Path
import runpy
import shutil
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class CreditsTest(unittest.TestCase):
    def setUp(self):
        work = Path(self.enterContext(tempfile.TemporaryDirectory()))
        (work / "docs").mkdir()
        for name in ("README.md", "census.tsv", "rows.tsv", "docs/index.html"):
            shutil.copyfile(ROOT / name, work / name)
        self.enterContext(chdir(work))
        self.enterContext(redirect_stdout(StringIO()))
        self.page = Path("docs/index.html")
        self.header = (ROOT / "credits.tsv").read_text(encoding="utf-8").splitlines()[0]
        self.row = ("2026-10-24\tContributor\tAI assistance\t088\tSecond check\t"
                    "https://github.com/piiiico/openai-math-counterexamples/pull/34\tReviewer")

    def build(self, *rows):
        Path("credits.tsv").write_text("\n".join((self.header, *rows)) + "\n", encoding="utf-8")
        runpy.run_path(str(ROOT / "build.py"))
        return self.page.read_text(encoding="utf-8")

    def test_link_escape_and_rebuild(self):
        fields = self.row.split("\t")
        fields[1] = r"A & <B> \1"
        row = "\t".join(fields)
        page = self.build(row)
        self.assertIn(r"A &amp; &lt;B&gt; \1", page)
        self.assertIn('href="#credit-088-34"', page)
        self.assertIn('id="credit-088-34"', page)
        self.assertEqual(page, self.build(row))
        self.assertNotIn('id="credit-088-34"', self.build())

    def test_literal_quotes_in_label(self):
        for suffix in (" audit", ""):
            with self.subTest(suffix=suffix):
                row = self.row.replace("Second check", '"no finite check"' + suffix)
                self.assertIn(f'>&quot;no finite check&quot;{suffix}</a>', self.build(row))
        with self.assertRaisesRegex(ValueError, "incomplete credit"):
            self.build(self.row.replace("Second check", '"no\tfinite check"'))

    def test_reject_invalid_records(self):
        for index, bad in [(0, "2026-02-30"), (1, ""), (3, "999"), (5, "javascript:void(0)")]:
            with self.subTest(index=index), self.assertRaises(ValueError):
                fields = self.row.split("\t")
                fields[index] = bad
                self.build("\t".join(fields))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.build(self.row, self.row)
        self.header = "wrong"
        with self.assertRaisesRegex(ValueError, "header"):
            self.build(self.row)

    def test_missing_section(self):
        self.page.write_text("", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "section"):
            self.build(self.row)
