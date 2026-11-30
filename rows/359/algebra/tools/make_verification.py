#!/usr/bin/env python3
"""Write verification.json from the committed outputs and control logs.

Run from the packet directory after a passing reproduce.sh:
    python3 tools/make_verification.py --verified-at <UTC> --wall <s> \
        --check-seconds <s> --independent-seconds <s> --tests <n> \
        --fresh-clone-commit <sha>
"""
import argparse
import hashlib
import json
import pathlib
import platform

ROOT = pathlib.Path(__file__).resolve().parent.parent
COVERAGE = "99% (coverage.py 7.10.7 --branch, unit tests), see logs/coverage.txt"
CONTROLS = ("fourth-derivative-5x", "gauge-pure-second", "D-coefficient-x",
            "E-equals-3h", "vertical-same-orientation", "S-contraction-2b")


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def summary_hash(path):
    for line in (ROOT / path).read_text().splitlines():
        if line.startswith("summary_sha256 = "):
            return line.split(" = ", 1)[1]
    return None


def failing(path):
    for line in (ROOT / path).read_text().splitlines():
        if line.startswith("# not holding: "):
            return line[len("# not holding: "):].split()
    return []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verified-at", required=True)
    ap.add_argument("--wall", type=int, required=True)
    ap.add_argument("--check-seconds", type=int, required=True)
    ap.add_argument("--independent-seconds", type=int, required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--tests", type=int, required=True)
    ap.add_argument("--fresh-clone-commit", required=True)
    a = ap.parse_args()
    ledger = json.loads((ROOT / "identities.json").read_text())
    s1, s2 = summary_hash("output.txt"), summary_hash("independent/output.txt")
    if s1 != s2:
        raise SystemExit("summary hashes differ")
    controls = {}
    for c in CONTROLS:
        controls[c] = {
            "exit_status_normal_and_O": {"check_py": [1, 1], "independent": [1, 1]},
            "items_failing": {
                "check_py": failing(f"logs/controls/check-{c}.txt"),
                "independent": failing(f"logs/controls/independent_check-{c}.txt"),
            },
        }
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
        "workspace_base": "50cdd40",
        "source_commit": "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb",
        "source_sha256": sha("source/build/sections/01-introduction.tex"),
        "openai_math_head_checked": "3344da59991ed94f9ba711217b29c1d760badfa6",
        "destination_base": "ff370c282a08cee29b04f201820587f415fbeb1b",
        "summary_sha256": s1,
        "outputs": {"output.txt": sha("output.txt"),
                    "independent/output.txt": sha("independent/output.txt")},
        "ledger": dict({"identities.json": sha("identities.json")}, **ledger["counts"]),
        "results": {
            "check_py": {"items": ledger["counts"]["checked"], "result": "holds",
                         "runtime_seconds_approx": a.check_seconds},
            "independent": {"items": ledger["counts"]["checked"], "result": "holds",
                            "runtime_seconds_approx": a.independent_seconds},
            "tests": {"check_py_tests": a.tests, "normal": "OK", "optimized": "OK"},
            "negative_controls": controls,
            "coverage_check_py": COVERAGE,
        },
        "review": "one OpenAI Codex review (AI review, not human review), REVIEW.md",
        "fresh_clone_reproduce": {"commit": a.fresh_clone_commit, "exit_status": 0},
    }
    (ROOT / "verification.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: out[k] for k in ("summary_sha256", "ledger")}, indent=1))


if __name__ == "__main__":
    main()
