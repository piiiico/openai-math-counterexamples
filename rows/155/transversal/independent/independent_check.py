#!/usr/bin/env python3
"""Independent checker for the rigid residue transversals (row 155).

Target: Lemma ``geom:random-representatives`` of ``07-three-dimensions.tex``
(the difference property ``geom:difference-property``) and the finite data
that instantiate it.

For an integer m >= 2 a residue is v in {0..m-1}^3, a lift is h(v) in Z^3 and
t(v) = v + m*h(v).  T_0 = {t(v)}, T_* = T_0 minus {t(0)} and

    R_m = {d in Z^3 : max|d_i| <= m, d not in m Z^3}.

The difference property is R_m subset of T_* - T_*.

Lifts checked
  * transversals/m4.json, m5.json, m64.json (digit rows, digit = h + 2);
  * for m = 6..27 the SHA-256 rule: h(0) = (0,0,0) and, for v != 0,
    h(v)_i = (b >> i) & 1 where b is the first byte of
    SHA-256(f"{m},{v1},{v2},{v3}").

Method (all arithmetic is exact integer / Fraction arithmetic; no ``assert``
is used, so ``python -O`` behaves identically):

  1. Structure of every lift is validated strictly, then decoded to points.
  2. ``residue_transversal`` reduces the m^3 points mod m and checks that the
     reductions are pairwise distinct (hence a bijection onto the residues).
  3. ``lean_alphabet`` checks that every (t(v)_i - v_i)/m is an integer in
     [-2, 2].
  4. The least-witness table w(d) is computed by a row-bitmask scan.  For a
     fixed (d1, d2), residues u are visited in lexicographic order; for each
     u the row of v = ((u1+d1) mod m, (u2+d2) mod m, *) is looked up in a
     precomputed dictionary keyed by (t1, t2, (t3 - v3) mod m).  The key
     forces t(v)_1 = t(u)_1 + d1, t(v)_2 = t(u)_2 + d2 and
     t(v)_3 - v3 = t(u)_3 - u3 (mod m); together with t(v)_3 = t(u)_3 + d3,
     read off a bitmask of t3 values, this is equivalent to
     v3 = (u3 + d3) mod m and t(v) - t(u) = d.  Every d3 that becomes
     witnessed for the first time records u, so the recorded u is the
     lexicographically least witness.
  5. Every recorded witness is re-verified directly from the definition, and
     a plain lexicographic scan over all u (a second implementation of the
     definition) recomputes w(d) for every d when m <= 8 and for a fixed
     deterministic sample (every 1021st requested vector) otherwise.
  6. For m <= 8 the full difference set S = {x - y : x, y in T_*, x != y} is
     enumerated from all ordered pairs.
  7. The union bound (2m+1)^3 (1-c)^(k_m), c = 27/15625,
     k_m = floor(m^3/3) - 1, is evaluated exactly; see ``union_bound``.

Usage:  python3 independent_check.py [--negative-control NAME]
"""

import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRANSVERSAL_DIR = HERE.parent / "transversals"  # packet layout: ../transversals (path adapted on import)
FILE_MS = (4, 5, 64)
SHA_RULE_MS = tuple(range(6, 28))
INPUT_SCHEMA = "family155-residue-transversal/1"
SUMMARY_SCHEMA = "family155-residue-transversal-summary/1"
INPUT_KEYS = frozenset({"schema", "m", "encoding", "method", "omega_rows"})
DIGITS = frozenset("01234")
LEAN_LOW, LEAN_HIGH = -2, 2
FULL_ENUMERATION_MAX_M = 8
SAMPLE_STRIDE = 1021
C = Fraction(27, 15625)
UNION_RANGE = range(2, 41)
LEAN64 = {"m": 64, "exponent": 32000}
CONTROLS = ("moved-lift", "wrong-residue", "lean-alphabet", "m2", "union-27")


# ----------------------------------------------------------------- reporting

class Report:
    """Collects check results and prints them in order on stdout."""

    def __init__(self):
        self.failed = 0

    def check(self, condition, description):
        good = condition is True
        print(("ok: " if good else "FAIL: ") + description, flush=True)
        if not good:
            self.failed += 1
        return good


def log(message):
    print(message, file=sys.stderr, flush=True)


# --------------------------------------------------------------- lift input

def reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def load_document(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle, object_pairs_hook=reject_duplicate_keys)


def structure_problems(doc, expected_m):
    """Return a list of structural problems (empty when the doc is valid)."""
    if not isinstance(doc, dict):
        return ["document is not a JSON object"]
    problems = []
    if set(doc) != INPUT_KEYS:
        problems.append(f"keys {sorted(doc)} != {sorted(INPUT_KEYS)}")
        return problems
    if doc["schema"] != INPUT_SCHEMA:
        problems.append(f"schema {doc['schema']!r}")
    m = doc["m"]
    if type(m) is not int or m != expected_m:
        problems.append(f"m {m!r} != {expected_m}")
        return problems
    for key in ("encoding", "method"):
        if not isinstance(doc[key], str):
            problems.append(f"{key} is not a string")
    rows = doc["omega_rows"]
    if not isinstance(rows, list) or len(rows) != m * m:
        problems.append(f"omega_rows is not a list of {m * m} rows")
        return problems
    for k, row in enumerate(rows):
        if not isinstance(row, str) or len(row) != 3 * m:
            problems.append(f"row {k} is not a string of length {3 * m}")
        elif not set(row) <= DIGITS:
            problems.append(f"row {k} has a character outside 0-4")
    return problems


def residue_of(idx, m):
    return (idx // (m * m), (idx // m) % m, idx % m)


def index_of(v, m):
    return (v[0] * m + v[1]) * m + v[2]


def decode_rows(rows, m):
    """Digit rows -> list of points t(v), indexed by the lexicographic index."""
    points = []
    for v1 in range(m):
        for v2 in range(m):
            row = rows[v1 * m + v2]
            for v3 in range(m):
                digits = row[3 * v3:3 * v3 + 3]
                points.append((v1 + m * (int(digits[0]) - 2),
                               v2 + m * (int(digits[1]) - 2),
                               v3 + m * (int(digits[2]) - 2)))
    return points


def sha_rule_offsets(m, v):
    if v == (0, 0, 0):
        return (0, 0, 0)
    b = hashlib.sha256(f"{m},{v[0]},{v[1]},{v[2]}".encode("ascii")).digest()[0]
    return tuple((b >> i) & 1 for i in range(3))


def sha_rule_rows(m):
    rows = []
    for v1 in range(m):
        for v2 in range(m):
            rows.append("".join(str(h + 2)
                                for v3 in range(m)
                                for h in sha_rule_offsets(m, (v1, v2, v3))))
    return rows


def sha_rule_points(m):
    points = []
    for idx in range(m ** 3):
        v = residue_of(idx, m)
        h = sha_rule_offsets(m, v)
        points.append(tuple(v[i] + m * h[i] for i in range(3)))
    return points


# ---------------------------------------------------------- basic properties

def is_residue_transversal(points, m):
    reductions = {tuple(x % m for x in p) for p in points}
    return len(points) == m ** 3 and len(reductions) == m ** 3


def labels_congruent(points, m):
    return all((points[idx][i] - v[i]) % m == 0
               for idx in range(m ** 3)
               for v in (residue_of(idx, m),)
               for i in range(3))


def offset_values(points, m):
    values = set()
    for idx, p in enumerate(points):
        v = residue_of(idx, m)
        for i in range(3):
            values.add(Fraction(p[i] - v[i], m))
    return sorted(values)


def json_rational(q):
    return q.numerator if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


def requested_vectors(m):
    """R_m in lexicographic order (d1 major)."""
    span = range(-m, m + 1)
    for d1 in span:
        for d2 in span:
            for d3 in span:
                if d1 % m or d2 % m or d3 % m:
                    yield (d1, d2, d3)


# ------------------------------------------------------- witness definitions

def realizes(points, m, u_idx, d):
    """Direct reading of the definition: u != 0, v = (u + d) mod m != 0 and
    t(v) - t(u) = d."""
    if u_idx == 0:
        return False
    u = residue_of(u_idx, m)
    v = tuple((u[i] + d[i]) % m for i in range(3))
    if v == (0, 0, 0):
        return False
    tu, tv = points[u_idx], points[index_of(v, m)]
    return all(tv[i] - tu[i] == d[i] for i in range(3))


def naive_least_witness(points, m, d):
    for u_idx in range(1, m ** 3):
        if realizes(points, m, u_idx, d):
            return u_idx
    return None


def build_row_tables(points, m):
    """rows[r][(t1, t2, (t3 - v3) mod m)] = bitmask of (t3 - low3) over the
    nonzero residues v of row r = v1*m + v2."""
    low3 = min(p[2] for p in points)
    rows = [dict() for _ in range(m * m)]
    for idx in range(1, m ** 3):
        p = points[idx]
        v3 = idx % m
        key = (p[0], p[1], (p[2] - v3) % m)
        table = rows[idx // m]
        table[key] = table.get(key, 0) | (1 << (p[2] - low3))
    return rows, low3


def witnesses_for_pair(points, m, rows, low3, d1, d2):
    """Least witnesses for all d3 at fixed (d1, d2).

    Returns a list w of length 2m+1 where w[d3 + m] is the least witness
    index, None if d is requested but uncovered, or -1 if d is in m Z^3.
    """
    width = 2 * m + 1
    excluded = 0
    if d1 % m == 0 and d2 % m == 0:
        excluded = 1 | (1 << m) | (1 << (2 * m))
    remaining = ((1 << width) - 1) & ~excluded
    found = [None] * width
    for bit in range(width):
        if excluded >> bit & 1:
            found[bit] = -1
    for u1 in range(m):
        row_v1 = ((u1 + d1) % m) * m
        for u2 in range(m):
            table = rows[row_v1 + (u2 + d2) % m]
            base = (u1 * m + u2) * m
            for u3 in range(m):
                idx = base + u3
                if idx == 0:
                    continue
                p = points[idx]
                mask = table.get((p[0] + d1, p[1] + d2, (p[2] - u3) % m))
                if mask is None:
                    continue
                shift = p[2] - low3 - m
                shifted = mask >> shift if shift >= 0 else mask << -shift
                new = shifted & remaining
                if new:
                    remaining ^= new
                    while new:
                        low = new & -new
                        found[low.bit_length() - 1] = idx
                        new ^= low
                    if not remaining:
                        return found
    return found


def least_witness_table(points, m):
    """Compute the table; return (uncovered, witness_sha256, stats)."""
    rows, low3 = build_row_tables(points, m)
    hasher = hashlib.sha256()
    uncovered = 0
    direct_failures = 0
    covered_set = set()
    sample = {}
    position = 0
    keep_covered = m <= FULL_ENUMERATION_MAX_M
    span = range(-m, m + 1)
    for d1 in span:
        for d2 in span:
            found = witnesses_for_pair(points, m, rows, low3, d1, d2)
            lines = []
            for d3 in span:
                u_idx = found[d3 + m]
                if u_idx == -1:
                    continue
                d = (d1, d2, d3)
                if m <= FULL_ENUMERATION_MAX_M or position % SAMPLE_STRIDE == 0:
                    sample[d] = u_idx
                position += 1
                if u_idx is None:
                    uncovered += 1
                    continue
                if not realizes(points, m, u_idx, d):
                    direct_failures += 1
                if keep_covered:
                    covered_set.add(d)
                u = residue_of(u_idx, m)
                lines.append(f"{d1} {d2} {d3} {u[0]} {u[1]} {u[2]}\n")
            hasher.update("".join(lines).encode("ascii"))
    return {
        "uncovered": uncovered,
        "witness_sha256": hasher.hexdigest(),
        "direct_failures": direct_failures,
        "covered_set": covered_set if keep_covered else None,
        "sample": sample,
        "requested_seen": position,
    }


def full_enumeration(points):
    t0 = set(points)
    t_star = t0 - {points[0]}
    differences = {tuple(x[i] - y[i] for i in range(3))
                   for x in t_star for y in t_star if x != y}
    return differences


# -------------------------------------------------------------- union bound

def union_bound_holds(m):
    """Exact truth of (2m+1)^3 (1-c)^(k_m) < 1."""
    k = m ** 3 // 3 - 1
    one_minus_c = 1 - C
    return (2 * m + 1) ** 3 * one_minus_c ** k < 1


def ratio_bound_below_one(m):
    """Exact truth of g(m) = ((2m+3)/(2m+1))^3 (1-c)^(m^2+m) < 1.

    Why this proves the bound for every m >= first_m.  Let
    f(m) = (2m+1)^3 (1-c)^(k_m).  Since floor is superadditive,
    k_{m+1} - k_m = floor((m+1)^3/3) - floor(m^3/3)
                 >= floor(((m+1)^3 - m^3)/3) = floor(m^2 + m + 1/3) = m^2 + m,
    and 0 < 1-c < 1, so f(m+1)/f(m) <= g(m).  The factor (2m+3)/(2m+1) is
    positive and decreasing, and (1-c)^(m^2+m) is positive and decreasing,
    so g is decreasing.  Hence g(first_m) < 1 gives g(m) < 1 for all
    m >= first_m, and with f(first_m) < 1 induction gives
    f(m) <= g(m-1) f(m-1) < f(m-1) < ... < f(first_m) < 1 for every
    m >= first_m.  Both inequalities are checked exactly with Fractions.
    """
    return (Fraction(2 * m + 3, 2 * m + 1) ** 3 * (1 - C) ** (m * m + m)) < 1


def exponent_gap_ok(m):
    """Exact check of the floor estimate k_{m+1} - k_m >= m^2 + m."""
    return ((m + 1) ** 3 // 3 - 1) - (m ** 3 // 3 - 1) >= m * m + m


def union_bound_section(report, control):
    values = [[m, union_bound_holds(m)] for m in UNION_RANGE]
    holding = [m for m, holds in values if holds]
    first_m = holding[0] if holding else None
    report.check(first_m is not None,
                 f"union bound: exact values for m = {UNION_RANGE[0]}.."
                 f"{UNION_RANGE[-1]} computed, first_m = {first_m}")
    all_from_first = False
    if first_m is not None:
        report.check(all(holds == (m >= first_m) for m, holds in values),
                     f"union bound: fails for every m < {first_m} and holds "
                     f"for every m in {first_m}..{UNION_RANGE[-1]}")
        f_first = union_bound_holds(first_m)
        g_first = ratio_bound_below_one(first_m)
        gaps = all(exponent_gap_ok(m) for m in range(2, 200))
        report.check(f_first, f"union bound: f({first_m}) < 1 exactly")
        report.check(g_first, f"union bound: ratio bound g({first_m}) = "
                     f"({2 * first_m + 3}/{2 * first_m + 1})^3 (1-c)^"
                     f"{first_m * first_m + first_m} < 1 exactly")
        report.check(gaps, "union bound: k_(m+1) - k_m >= m^2 + m holds "
                     "exactly for m = 2..199 (spot check of the floor estimate)")
        all_from_first = f_first and g_first
        report.check(all_from_first, f"union bound: holds for every m >= "
                     f"{first_m} (f({first_m}) < 1 and g decreasing below 1)")
    if control == "union-27":
        report.check(union_bound_holds(27), "union bound already holds at m = 27")

    m64 = LEAN64["m"]
    exponent = LEAN64["exponent"]
    k64 = m64 ** 3 // 3 - 1
    requested_bound = (2 * m64 + 1) ** 3
    lean_holds = requested_bound * (1 - C) ** exponent < 1
    report.check(lean_holds, f"lean_64: {2 * m64 + 1}^3 (15598/15625)^"
                 f"{exponent} < 1 exactly")
    report.check(exponent <= k64, f"lean_64: exponent {exponent} <= k_64 = {k64}")
    report.check(1 - C == Fraction(15598, 15625), "lean_64: 1 - c = 15598/15625")
    return {
        "c": f"{C.numerator}/{C.denominator}",
        "first_m": first_m,
        "holds_for_all_m_from_first": all_from_first,
        "lean_64": {
            "requested_bound": requested_bound,
            "exponent": exponent,
            "holds": lean_holds,
            "k64": k64,
            "exponent_le_k64": exponent <= k64,
        },
        "values": values,
    }


def m2_counting_section(report):
    m = 2
    nonzero = m ** 3 - 1
    ordered_pairs = nonzero * (nonzero - 1)
    requested = sum(1 for _ in requested_vectors(m))
    impossible = ordered_pairs < requested
    report.check(impossible, f"m2_counting: {nonzero} nonzero residues give at "
                 f"most {ordered_pairs} ordered differences < {requested} "
                 f"requested, so no lift works at m = 2")
    return {"m": m, "ordered_pairs": ordered_pairs, "requested": requested,
            "impossible": impossible}


# -------------------------------------------------------- one transversal

def check_transversal(report, m, label, doc, mutate_points):
    tag = f"m={m} ({label})"
    problems = structure_problems(doc, m)
    report.check(not problems, f"{tag}: structure valid (keys, schema, m, "
                 f"{m * m} rows of length {3 * m}, digits 0-4)"
                 + (f" [{'; '.join(problems)}]" if problems else ""))
    if problems:
        rows = doc.get("omega_rows") if isinstance(doc, dict) else None
        text = "".join(rows) if isinstance(rows, list) and all(
            isinstance(r, str) for r in rows) else ""
        return {"m": m, "omega_sha256": hashlib.sha256(text.encode()).hexdigest(),
                "residue_transversal": False, "lean_alphabet": False,
                "offsets": [], "requested_count": None, "uncovered": None,
                "witness_sha256": None, "full_enumeration": None,
                "matches_sha_rule": False}
    rows = doc["omega_rows"]
    omega_sha = hashlib.sha256("".join(rows).encode("ascii")).hexdigest()
    points = decode_rows(rows, m)
    if mutate_points is not None:
        points = mutate_points(points, m)

    transversal = is_residue_transversal(points, m)
    report.check(transversal, f"{tag}: residue_transversal (the {m ** 3} points "
                 f"reduce mod {m} to every residue exactly once)")
    report.check(labels_congruent(points, m),
                 f"{tag}: every t(v) is congruent to v mod {m}")
    offsets = offset_values(points, m)
    lean = all(q.denominator == 1 and LEAN_LOW <= q <= LEAN_HIGH for q in offsets)
    report.check(lean, f"{tag}: lean_alphabet (every (t(v)_i - v_i)/{m} is an "
                 f"integer in [{LEAN_LOW}, {LEAN_HIGH}])")
    matches_rule = points == sha_rule_points(m)

    requested_count = sum(1 for _ in requested_vectors(m))
    report.check(requested_count == (2 * m + 1) ** 3 - 27,
                 f"{tag}: requested_count {requested_count} = (2m+1)^3 - 27")

    started = time.perf_counter()
    table = least_witness_table(points, m)
    log(f"  {tag}: least-witness table in {time.perf_counter() - started:.2f} s")
    uncovered = table["uncovered"]
    covered = requested_count - uncovered
    report.check(table["requested_seen"] == requested_count,
                 f"{tag}: witness scan visited all {requested_count} requested vectors")
    report.check(uncovered == 0, f"{tag}: difference property holds "
                 f"(uncovered = {uncovered} of {requested_count})")
    report.check(table["direct_failures"] == 0,
                 f"{tag}: all {covered} recorded witnesses satisfy the "
                 f"definition directly")
    sample = table["sample"]
    mismatches = sum(1 for d, u_idx in sample.items()
                     if naive_least_witness(points, m, d) != u_idx)
    scope = "all" if m <= FULL_ENUMERATION_MAX_M else "sampled"
    report.check(mismatches == 0, f"{tag}: plain lexicographic scan reproduces "
                 f"w(d) on {scope} {len(sample)} requested vectors")

    enumeration = None
    if m <= FULL_ENUMERATION_MAX_M:
        differences = full_enumeration(points)
        requested_set = set(requested_vectors(m))
        hit = differences & requested_set
        enumeration = {"distinct_differences": len(differences),
                       "requested_covered": len(hit)}
        report.check((len(hit) == requested_count) == (uncovered == 0),
                     f"{tag}: full enumeration and least-witness table agree "
                     f"on coverage ({len(hit)} vs {covered} of {requested_count})")
        report.check(hit == table["covered_set"],
                     f"{tag}: full enumeration and least-witness table give the "
                     f"same covered set")
    return {"m": m, "omega_sha256": omega_sha, "residue_transversal": transversal,
            "lean_alphabet": lean, "offsets": [json_rational(q) for q in offsets],
            "requested_count": requested_count, "uncovered": uncovered,
            "witness_sha256": table["witness_sha256"],
            "full_enumeration": enumeration, "matches_sha_rule": matches_rule}


# ------------------------------------------------------- negative controls

CONTROL_RESIDUE = (1, 2, 3)


def moved_lift(doc):
    """Replace residue (0,0,1)'s digits by 000 in the m = 4 rows."""
    rows = list(doc["omega_rows"])
    m = doc["m"]
    v = (0, 0, 1)
    k = v[0] * m + v[1]
    rows[k] = rows[k][:3 * v[2]] + "000" + rows[k][3 * v[2] + 3:]
    changed = dict(doc)
    changed["omega_rows"] = rows
    return changed


def set_first_coordinate(new_value_of):
    """Return a mutation that replaces t(CONTROL_RESIDUE)_1 after decoding."""
    def mutate(points, m):
        idx = index_of(CONTROL_RESIDUE, m)
        p = points[idx]
        changed = list(points)
        changed[idx] = (new_value_of(m, p), p[1], p[2])
        return changed
    return mutate


def wrong_residue_value(m, p):
    # t((1,2,3))_1 + 1: the point no longer represents its residue.
    return p[0] + 1


def lean_alphabet_value(m, p):
    # UPDATE 2 of TASK.md: t((1,2,3))_1 = 1 + 3m, so the offset is exactly 3
    # (outside {-2..2}) while the residue is unchanged.
    return CONTROL_RESIDUE[0] + 3 * m


def m2_document():
    m = 2
    return {"schema": INPUT_SCHEMA, "m": m,
            "encoding": "negative control: all offsets 0",
            "method": "negative control: all offsets 0",
            "omega_rows": ["2" * (3 * m)] * (m * m)}


# --------------------------------------------------------------------- main

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--negative-control", choices=CONTROLS)
    args = parser.parse_args(argv)
    control = args.negative_control
    started = time.perf_counter()
    if control:
        log(f"negative control: {control}")
    report = Report()

    m2_counting = m2_counting_section(report)
    union = union_bound_section(report, control)

    entries = []
    if control == "m2":
        entries.append((2, "negative control, all offsets 0", m2_document(), None))
    for m in FILE_MS:
        label = f"transversals/m{m}.json"
        try:
            doc = load_document(TRANSVERSAL_DIR / f"m{m}.json")
        except (OSError, ValueError) as error:
            report.check(False, f"m={m} ({label}): file loads as JSON [{error}]")
            continue
        mutate = None
        if m == 4 and control == "moved-lift":
            doc = moved_lift(doc)
        if m == 4 and control == "wrong-residue":
            mutate = set_first_coordinate(wrong_residue_value)
        if m == 4 and control == "lean-alphabet":
            mutate = set_first_coordinate(lean_alphabet_value)
        entries.append((m, label, doc, mutate))
    for m in SHA_RULE_MS:
        doc = {"schema": INPUT_SCHEMA, "m": m, "encoding": "SHA-256 rule",
               "method": "SHA-256 rule", "omega_rows": sha_rule_rows(m)}
        entries.append((m, "SHA-256 rule", doc, None))
    entries.sort(key=lambda entry: entry[0])

    transversals = []
    for m, label, doc, mutate in entries:
        t0 = time.perf_counter()
        transversals.append(check_transversal(report, m, label, doc, mutate))
        log(f"m={m}: {time.perf_counter() - t0:.2f} s")
    by_m = {entry["m"]: entry for entry in transversals}
    report.check(by_m.get(64, {}).get("matches_sha_rule") is True,
                 "transversals/m64.json equals the SHA-256 rule at m = 64")
    report.check(all(by_m.get(m, {}).get("matches_sha_rule") is True
                     for m in SHA_RULE_MS),
                 "m = 6..27 entries equal the SHA-256 rule (by construction)")

    summary = {"schema": SUMMARY_SCHEMA, "m2_counting": m2_counting,
               "union_bound": union, "transversals": transversals}
    blob = json.dumps(summary, sort_keys=True, separators=(",", ":")).encode()
    print(f"summary_sha256 = {hashlib.sha256(blob).hexdigest()}")
    log(json.dumps(summary, sort_keys=True, indent=1))
    log(f"total runtime {time.perf_counter() - started:.2f} s")
    if report.failed:
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
