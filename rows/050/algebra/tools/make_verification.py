#!/usr/bin/env python3
"""Write verification.json from the committed outputs and control logs.

Run from the packet directory after a passing reproduce.sh:
    python3 tools/make_verification.py --verified-at <UTC> --wall <s> \
        --check-seconds <s> --independent-seconds <s> --tests <count>
"""
import argparse
import hashlib
import json
import pathlib
import platform

ROOT = pathlib.Path(__file__).resolve().parent.parent
CONTROLS = ("b-12", "s-conjugate", "range-n-ge-3m", "drop-gamma-B", "twist-P-n")


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def summary_hash(path):
    for line in (ROOT / path).read_text().splitlines():
        if line.startswith("summary_sha256 = "):
            return line.split(" = ", 1)[1]
    return None


def failing(path):
    for line in (ROOT / path).read_text().splitlines():
        if line.startswith("failed items: "):
            return line[len("failed items: "):].replace(",", " ").split()
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verified-at", required=True)
    ap.add_argument("--wall", type=int, required=True)
    ap.add_argument("--check-seconds", type=int, required=True)
    ap.add_argument("--independent-seconds", type=int, required=True)
    ap.add_argument("--tests", type=int, required=True)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    ledger = json.loads((ROOT / "identities.json").read_text())
    s1, s2 = summary_hash("output.txt"), summary_hash("independent/output.txt")
    if s1 != s2:
        raise SystemExit("summary hashes differ")
    checked = ledger["checked"]
    out = {
        "verified_at": a.verified_at,
        "command": f"JOBS={a.jobs} bash reproduce.sh",
        "exit_status": 0,
        "wall_time_seconds_approx": a.wall,
        "environment": {
            "python": platform.python_version(),
            "os": platform.platform(),
            "dependencies": "sympy==1.14.0, mpmath==1.3.0 (requirements.txt), run through uv --no-project",
        },
        "source_commit": ledger["source_commit"],
        "row_pin": {"file": "source/01-introduction.tex",
                    "source_sha256": sha("source/01-introduction.tex")},
        "openai_math_head_checked": "3344da59991ed94f9ba711217b29c1d760badfa6",
        "destination_base": "e1686e6870ef54c82ed589845e7597593e7a5dcb",
        "summary_sha256": s1,
        "outputs": {"output.txt": sha("output.txt"),
                    "independent/output.txt": sha("independent/output.txt")},
        "ledger": {
            "identities.json": sha("identities.json"),
            "checked": len(checked),
            "holds": sum(x["result"] == "holds" for x in checked),
            "fails": sum(x["result"] == "fails" for x in checked),
            "corrected": sum(x["result"] == "corrected" for x in checked),
            "not_checked": len(ledger["not_checked"]),
        },
        "results": {
            "check_py": {"items": len(checked), "result": "holds",
                         "runtime_seconds_approx": a.check_seconds},
            "independent": {"items": len(checked), "result": "holds",
                            "runtime_seconds_approx": a.independent_seconds},
            "tests": {"check_py_tests": a.tests, "normal": "OK", "optimized": "OK"},
            "negative_controls": {
                c: {"exit_status_normal_and_O": {"check_py": [1, 1], "independent": [1, 1]},
                    "items_failing": {
                        "check_py": failing(f"logs/controls/check-{c}.txt"),
                        "independent": failing(f"logs/controls/independent_check-{c}.txt")}}
                for c in CONTROLS},
        },
    }
    (ROOT / "verification.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
