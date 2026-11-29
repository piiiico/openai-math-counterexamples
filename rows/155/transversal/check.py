#!/usr/bin/env python3
"""Exact checks for explicit rigid residue transversals (row 155, dimension three).

Target: Lemma ``geom:random-representatives`` of *A translational tile with no
fully periodic tiling in dimension three* (openai/math at fd4aeeb2ee4f,
``sections/07-three-dimensions.tex`` lines 33-92), and the Lean statement
``exists_rigid_assignment64`` (``lean/OAI/Geometry/PeriodicTiling/
ResidueTransversal.lean`` lines 158-163), whose witness ``rigidAssignment64``
is ``Classical.choose`` of it (lines 165-166).

Explicit transversals: the files ``transversals/m4.json``, ``m5.json`` and
``m64.json``, and for every m in 6..27 the SHA-256 rule (offsets
h(v)_i = bit i of the first byte of sha256("m,v1,v2,v3")), which m64.json also
follows.  For each one the script checks:

* the points t(v) = v + m*(omega(v) - 2) represent every residue mod m once;
* every offset lies in {-2,...,2} (Lean's ``LiftAlphabet = Fin 3 -> Fin 5``);
* the difference property: every d with |d|_inf <= m and d not in mZ^3 is
  t(v) - t(u) for nonzero residues u, v.  This is decided by a per-vector
  search for the lexicographically least witness u (all m), and for m <= 8
  also by enumerating the whole difference set T_* - T_*.

It also checks the m = 2 counting obstruction and the exact threshold of the
paper's union bound.  All decisions use int and Fraction arithmetic.
Standard library only.

Usage:
    python3 check.py                                  # RESULT: holds, exit 0
    python3 check.py --negative-control NAME          # RESULT: fails, exit 1
    python3 check.py --summary-json PATH              # also write the hashed bytes
"""

import argparse
import hashlib
import itertools
import json
import os
import sys
import time
from fractions import Fraction

SCHEMA = "family155-residue-transversal/1"
SUMMARY_SCHEMA = "family155-residue-transversal-summary/1"
HERE = os.path.dirname(os.path.abspath(__file__))
FILE_TRANSVERSALS = (4, 5, 64)
SHA_RULE_RANGE = range(6, 28)
FULL_ENUMERATION_MAX_M = 8
UNION_C = Fraction(27, 15625)          # (3/25)^3, paper line 80
UNION_RANGE = range(2, 41)
LEAN_EXPONENT = 32000                  # ResidueTransversal.lean: Fin 32000 pairs
LEAN_REQUESTED_BOUND = 129 ** 3        # card_requestedVectors_le 64

CONTROLS = ("moved-lift", "wrong-residue", "lean-alphabet", "m2", "union-27")

# Canonical summary hash; the independent implementation reproduces it.
EXPECTED_SUMMARY_SHA256 = (
    "b77381ffefde01889abc5cad99b44caa60dcfe558b5354fc6611a003c425521a")


class Report:
    """Collects named checks; prints one deterministic line per check."""

    def __init__(self, stream=None):
        self.results = []
        self.stream = stream

    def check(self, name, condition):
        ok = bool(condition)
        self.results.append((name, ok))
        if self.stream is not None:
            print(("ok: " if ok else "FAIL: ") + name, file=self.stream)
        return ok

    @property
    def all_ok(self):
        return all(ok for _, ok in self.results)

    def failed(self):
        return [name for name, ok in self.results if not ok]


# --------------------------------------------------------------------------
# Transversal files


class FormatError(ValueError):
    pass


def residues(m):
    """All residues in lexicographic order (v1 major); index = (v1*m+v2)*m+v3."""
    return list(itertools.product(range(m), repeat=3))


def _no_duplicate_keys(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise FormatError("duplicate JSON key")
    return dict(pairs)


def load_rows(path):
    """Read and strictly validate one transversal file.  Returns (m, rows)."""
    with open(path, encoding="ascii") as handle:
        data = json.load(handle, object_pairs_hook=_no_duplicate_keys)
    if not isinstance(data, dict) or data.get("schema") != SCHEMA:
        raise FormatError(f"{path}: wrong schema")
    m = data.get("m")
    if type(m) is not int or m < 2:
        raise FormatError(f"{path}: m must be an integer >= 2")
    rows = data.get("omega_rows")
    if not isinstance(rows, list) or len(rows) != m * m:
        raise FormatError(f"{path}: need m^2 omega rows")
    for row in rows:
        if (not isinstance(row, str) or len(row) != 3 * m
                or any(ch not in "01234" for ch in row)):
            raise FormatError(f"{path}: each row is 3m digits 0-4")
    return m, rows


def decode(m, rows):
    """Points t(v) = v + m*(omega(v) - 2), indexed like residues(m)."""
    points = []
    for v1, v2, v3 in residues(m):
        digits = rows[v1 * m + v2][3 * v3:3 * v3 + 3]
        points.append(tuple(c + m * (int(ch) - 2)
                            for c, ch in zip((v1, v2, v3), digits)))
    return points


def sha_offsets(m, v):
    """The SHA-256 rule: bits 0, 1, 2 of the first digest byte of 'm,v1,v2,v3'."""
    if v == (0, 0, 0):
        return (0, 0, 0)
    byte = hashlib.sha256(f"{m},{v[0]},{v[1]},{v[2]}".encode("ascii")).digest()[0]
    return (byte & 1, byte >> 1 & 1, byte >> 2 & 1)


def sha_rule_rows(m):
    """Digit rows of the SHA-256 rule at modulus m."""
    rows = []
    for v1 in range(m):
        for v2 in range(m):
            rows.append("".join("".join(str(x + 2) for x in sha_offsets(m, (v1, v2, v3)))
                                for v3 in range(m)))
    return rows


def index_of(m, v):
    return (v[0] * m + v[1]) * m + v[2]


# --------------------------------------------------------------------------
# The difference property


def requested(m):
    """R_m = {d : |d|_inf <= m, d not in mZ^3}, lexicographic (d1 major)."""
    span = range(-m, m + 1)
    return [d for d in itertools.product(span, span, span)
            if d[0] % m or d[1] % m or d[2] % m]


def is_residue_transversal(m, points):
    """Each point's residue mod m is computed; all m^3 residues occur once."""
    if len(points) != m ** 3:
        return False
    seen = set()
    for idx, (v, p) in enumerate(zip(residues(m), points)):
        r = tuple(c % m for c in p)
        if r != v or r in seen:
            return False
        seen.add(r)
    return len(seen) == m ** 3


def offsets(m, points):
    """Sorted distinct (t(v)_i - v_i)/m; None if some quotient is not integral."""
    values = set()
    for v, p in zip(residues(m), points):
        for c, x in zip(v, p):
            if (x - c) % m:
                return None
            values.add((x - c) // m)
    return sorted(values)


def least_witnesses(m, points):
    """For each requested d (lex order) the least nonzero u with
    v = u + d mod m nonzero and t(v) - t(u) = d, or None.

    Returns (lines, uncovered) where lines are 'd1 d2 d3 u1 u2 u3'."""
    lines = []
    uncovered = []
    for d in requested(m):
        d1, d2, d3 = d
        r1, r2, r3 = d1 % m, d2 % m, d3 % m
        found = None
        for u1 in range(m):
            w1 = (u1 + r1) % m
            for u2 in range(m):
                w2 = (u2 + r2) % m
                base_u = (u1 * m + u2) * m
                base_v = (w1 * m + w2) * m
                for u3 in range(m):
                    iu = base_u + u3
                    iv = base_v + (u3 + r3) % m
                    if iu == 0 or iv == 0:
                        continue
                    p = points[iu]
                    q = points[iv]
                    if q[0] - p[0] == d1 and q[1] - p[1] == d2 and q[2] - p[2] == d3:
                        found = (u1, u2, u3)
                        break
                if found is not None:
                    break
            if found is not None:
                break
        if found is None:
            uncovered.append(d)
        else:
            lines.append(f"{d1} {d2} {d3} {found[0]} {found[1]} {found[2]}\n")
    return lines, uncovered


def difference_set(points):
    """S = {x - y : x, y in T_*, x != y}; T_* drops index 0 = t(0)."""
    star = points[1:]
    return {(x[0] - y[0], x[1] - y[1], x[2] - y[2])
            for x in star for y in star if x != y}


def transversal_data(m, rows, points, report):
    req = requested(m)
    expected_count = (2 * m + 1) ** 3 - 27
    report.check(f"m = {m}: |R_m| = (2m+1)^3 - 27 = {expected_count}",
                 len(req) == expected_count)
    transversal = is_residue_transversal(m, points)
    report.check(f"m = {m}: T_0 has exactly one point in each residue class mod m",
                 transversal)
    offs = offsets(m, points)
    lean = offs is not None and all(-2 <= x <= 2 for x in offs)
    report.check(f"m = {m}: every offset (t(v)-v)/m lies in the Lean alphabet {{-2..2}}",
                 lean)
    lines, uncovered = least_witnesses(m, points)
    report.check(f"m = {m}: per-vector search finds a witness for every requested d",
                 not uncovered)
    witness_ok = True
    for line in lines:
        d1, d2, d3, u1, u2, u3 = map(int, line.split())
        u = (u1, u2, u3)
        v = ((u1 + d1) % m, (u2 + d2) % m, (u3 + d3) % m)
        p = points[index_of(m, u)]
        q = points[index_of(m, v)]
        if (u == (0, 0, 0) or v == (0, 0, 0)
                or (q[0] - p[0], q[1] - p[1], q[2] - p[2]) != (d1, d2, d3)):
            witness_ok = False
    report.check(f"m = {m}: every recorded witness pair is re-verified directly",
                 witness_ok)
    entry = {
        "m": m,
        "omega_sha256": hashlib.sha256("".join(rows).encode("ascii")).hexdigest(),
        "residue_transversal": transversal,
        "lean_alphabet": lean,
        "offsets": offs if offs is not None else [],
        "requested_count": len(req),
        "uncovered": len(uncovered),
        "witness_sha256": hashlib.sha256("".join(lines).encode("ascii")).hexdigest(),
        "full_enumeration": None,
        "matches_sha_rule": rows == sha_rule_rows(m),
    }
    if m <= FULL_ENUMERATION_MAX_M:
        diffs = difference_set(points)
        covered = sum(1 for d in req if d in diffs)
        report.check(f"m = {m}: enumeration of T_* - T_* contains all of R_m",
                     covered == len(req))
        report.check(f"m = {m}: enumeration and per-vector search agree",
                     (covered == len(req)) == (not uncovered))
        entry["full_enumeration"] = {"distinct_differences": len(diffs),
                                     "requested_covered": covered}
    return entry


# --------------------------------------------------------------------------
# Counting at m = 2 and the union bound


def m2_counting(report):
    m = 2
    pairs = (m ** 3 - 1) * (m ** 3 - 2)
    req = len(requested(m))
    report.check("m = 2: |T_*|(|T_*|-1) = 42 ordered differences < |R_2| = 98,"
                 " so no lift of any size works", pairs < req)
    return {"m": m, "ordered_pairs": pairs, "requested": req,
            "impossible": pairs < req}


def k_paper(m):
    return m ** 3 // 3 - 1


def union_holds(m, requested_bound=None, exponent=None):
    """Exact truth of N (1 - c)^k < 1 with c = 27/15625, as integers."""
    n = (2 * m + 1) ** 3 if requested_bound is None else requested_bound
    k = k_paper(m) if exponent is None else exponent
    return n * (15625 - 27) ** k < 15625 ** k


def union_bound(report, claim_27=False):
    values = [[m, union_holds(m)] for m in UNION_RANGE]
    first = next(m for m, ok in values if ok)
    report.check("union bound (2m+1)^3 (1-27/15625)^(floor(m^3/3)-1) < 1 fails"
                 " for 2 <= m <= 27 and first holds at m = 28",
                 first == 28 and all(not ok for m, ok in values if m < 28))
    # For m >= 28: k_{m+1} - k_m >= m^2 + m >= 812 (PROOF.md, Lemma 3), and
    # (2m+3)/(2m+1) <= 59/57, so f(m+1)/f(m) <= (59/57)^3 (15598/15625)^812.
    step_ok = 59 ** 3 * 15598 ** 812 < 57 ** 3 * 15625 ** 812
    gaps_ok = all(k_paper(m + 1) - k_paper(m) >= m * m + m for m in range(28, 2001))
    report.check("f(m+1) < f(m) for every m >= 28: (59/57)^3 (15598/15625)^812 < 1"
                 " and k_{m+1} - k_m >= m^2 + m (checked on [28, 2000])",
                 step_ok and gaps_ok)
    report.check("so the union bound holds for every m >= 28",
                 step_ok and gaps_ok and union_holds(first))
    if claim_27:
        report.check("negative control: the union bound holds at m = 27",
                     union_holds(27))
    lean_holds = union_holds(64, LEAN_REQUESTED_BOUND, LEAN_EXPONENT)
    report.check("Lean residue_union_bound_32000: 129^3 (15598/15625)^32000 < 1",
                 lean_holds)
    report.check("Lean residue_matching_budget_64: 32000 <= 64^3/3 - 1 = 87380",
                 LEAN_EXPONENT <= k_paper(64))
    report.check("Lean card bound 129^3 = (2*64+1)^3 >= |R_64| = 2146662",
                 LEAN_REQUESTED_BOUND >= len(requested(64)))
    return {
        "c": f"{UNION_C.numerator}/{UNION_C.denominator}",
        "first_m": first,
        "holds_for_all_m_from_first": step_ok and gaps_ok and union_holds(first),
        "lean_64": {"requested_bound": LEAN_REQUESTED_BOUND,
                    "exponent": LEAN_EXPONENT, "holds": lean_holds,
                    "k64": k_paper(64),
                    "exponent_le_k64": LEAN_EXPONENT <= k_paper(64)},
        "values": values,
    }


# --------------------------------------------------------------------------
# Driver


def summary_bytes(summary):
    return json.dumps(summary, sort_keys=True, separators=(",", ":")).encode()


def mutate(control, m, rows, points):
    """Apply a negative control to the m = 4 transversal."""
    if m != 4:
        return rows, points
    if control == "moved-lift":
        k = 0 * m + 0
        rows = list(rows)
        rows[k] = rows[k][:3] + "000" + rows[k][6:]       # residue (0,0,1)
        points = decode(m, rows)
    elif control in ("wrong-residue", "lean-alphabet"):
        idx = index_of(m, (1, 2, 3))
        points = list(points)
        p = points[idx]
        first = p[0] + 1 if control == "wrong-residue" else 1 + 3 * m   # offset 3
        points[idx] = (first, p[1], p[2])
    return rows, points


_STDOUT = object()


def run(control=None, stream=_STDOUT, directory=None):
    """Run every check.  Returns (report, summary dict)."""
    if stream is _STDOUT:
        stream = sys.stdout
    if directory is None:
        directory = os.path.join(HERE, "transversals")
    report = Report(stream)
    summary = {"schema": SUMMARY_SCHEMA}
    summary["m2_counting"] = m2_counting(report)
    summary["union_bound"] = union_bound(report, claim_27=(control == "union-27"))
    entries = []
    for m_expected in sorted(set(FILE_TRANSVERSALS) | set(SHA_RULE_RANGE)):
        if m_expected in FILE_TRANSVERSALS:
            path = os.path.join(directory, f"m{m_expected}.json")
            try:
                m, rows = load_rows(path)
            except (OSError, ValueError) as error:
                report.check(f"m = {m_expected}: transversal file is well formed"
                             f" ({error})", False)
                continue
            report.check(f"m = {m_expected}: transversal file is well formed",
                         m == m_expected)
        else:
            m, rows = m_expected, sha_rule_rows(m_expected)
        points = decode(m, rows)
        rows, points = mutate(control, m, rows, points)
        entries.append(transversal_data(m, rows, points, report))
    summary["transversals"] = entries
    m64 = [e for e in entries if e["m"] == 64]
    report.check("m = 64: transversals/m64.json is exactly the SHA-256 rule at m = 64",
                 len(m64) == 1 and m64[0]["matches_sha_rule"])
    report.check("existence for every m >= 4: explicit for 4..27 (and 64), union bound"
                 " from 28 on",
                 all(e["uncovered"] == 0 and e["residue_transversal"] and e["lean_alphabet"]
                     for e in entries)
                 and [e["m"] for e in entries if e["m"] < 28] == list(range(4, 28))
                 and summary["union_bound"]["first_m"] == 28
                 and summary["union_bound"]["holds_for_all_m_from_first"])
    if control == "m2":
        points = decode(2, ["222222", "222222", "222222", "222222"])
        lines, uncovered = least_witnesses(2, points)
        report.check("negative control: the all-zero lift at m = 2 has the"
                     " difference property", not uncovered)
    digest = hashlib.sha256(summary_bytes(summary)).hexdigest()
    if control is None:
        report.check("summary hash matches the pinned independent hash",
                     digest == EXPECTED_SUMMARY_SHA256)
    if stream is not None:
        print(f"summary_sha256 = {digest}", file=stream)
    return report, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--negative-control", choices=CONTROLS)
    parser.add_argument("--summary-json")
    args = parser.parse_args(argv)
    start = time.time()
    report, summary = run(args.negative_control)
    if args.summary_json:
        with open(args.summary_json, "wb") as handle:
            handle.write(summary_bytes(summary))
    print("RESULT: holds" if report.all_ok else "RESULT: fails")
    print(f"runtime {time.time() - start:.1f} s", file=sys.stderr)
    return 0 if report.all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
