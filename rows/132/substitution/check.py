#!/usr/bin/env python3
"""Exact checks for the family 132 parameter substitution t = 16 -> t = h + 2.

The manuscript (openai/math fd4aeeb2, pinned in source/) fixes t = 16 and a
random edge labelling (01-construction.tex:9-47).  The explicit labelling
a(i, j) = bit_length((i-1) XOR (j-1)) has values in [h], h = ceil(log2 k),
k = 2M^2 + 1, and every bad set has at most h + 1 elements in every
tournament (rows/132/explicit_labelling PROOF.md section 2; kernel-checked in
rows/132/lean).  This script audits the interface between that guarantee and
the manuscript's proof:

1. every cited source line still contains the text the interface table
   quotes (INTERFACE below; the README table is printed from it);
2. the parameter inequalities at every t- or r-dependent step, for every
   M >= 81, by a finite scan plus the two dyadic lemmas of PROOF.md;
3. the comparison induction of 03-separation.tex:63-102 in exact rationals;
4. the integer profile recurrence (Proposition prop:recurrences with the base
   bounds of Lemma lem:base) for the smallest admissible M at d = 1..10;
5. an explicit evaluator of f with every layout choice fixed, used to check
   f(0) = 0 and the disjoint sensitive blocks of Lemma lem:blocks on toy
   instances and on a sample at the smallest admissible instance.

Exact integers and fractions only.  No verification logic uses ``assert``, so
``python -O`` gives the same result.  ``summary`` is the canonical JSON also
produced by independent/independent_check.py; reproduce.sh compares hashes.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "source"
SCAN_LIMIT = 65536
CONTROLS = ("t-16", "r-manuscript", "M-9-pow-d", "eps-3-pow-d",
            "t-h-plus-1", "anchor-shift")

# A bad set of size h + 1 = 7 in the cyclic tournament with M = 5 (k = 51).
CYCLIC5_WITNESS = (1, 33, 34, 35, 37, 41, 49)

# SHA-256 of the canonical summary, reproduced by independent/independent_check.py.
EXPECTED_SUMMARY_SHA256 = "54c3f8b58c4c8089a0f0f7e521c3c005876c8ac661153ae188fc1337f8f9ad82"

# ---------------------------------------------------------------------------
# Interface table: every step where t, or r through the label range, enters.
# (file, first line, last line, anchor text that must occur in those lines,
#  what enters, verdict).
# ---------------------------------------------------------------------------
INTERFACE = (
    ("01-construction.tex", 9, 13, r"t=16",
     "definition of L, k, r and t = 16",
     "replace t = 16 by t = h + 2, h = ceil(log2 k); r see next row"),
    ("01-construction.tex", 11, 11, r"r=\lceil\sqrt M\rceil",
     "r = ceil(sqrt M) is also the label range",
     "labels lie in [h]; h <= ceil(sqrt M) iff M >= 290 (fails for all 81 <= M <= 289); "
     "else take r = max(ceil(sqrt M), h)"),
    ("01-construction.tex", 27, 34, r"of size \(t\)",
     "lem:labelling: no bad set of size t, labels in [r]",
     "holds for t = h + 2 by Lemma A (written + Lean) when h <= r"),
    ("01-construction.tex", 35, 46, r"k^{16}r^{-104}",
     "random proof; only use of r >= sqrt M (line 45)",
     "dropped; the explicit labelling needs no existence proof"),
    ("01-construction.tex", 49, 49, r"Fix such a labelling",
     "a labelling is fixed",
     "fix the XOR bit-length labelling (deterministic)"),
    ("01-construction.tex", 82, 82, r"x_{j,a(i,j)}",
     "gate child position a(i,j) in row j",
     "needs a(i,j) in [r]: same condition h <= r"),
    ("02-recurrences.tex", 12, 17, r"tS'_0",
     "coefficient t in S_{l,0} and J_{l,0}",
     "t-generic: valid for any t with #T < t"),
    ("02-recurrences.tex", 70, 80, r"|\mathcal T|<t",
     "T is a bad set with m_j in [r], so #T < t",
     "uses only the bad-set bound: #T <= h + 1 < h + 2 = t"),
    ("02-recurrences.tex", 113, 113, r"tS'_0",
     "restatement of the S_{l,0} bound",
     "t-generic"),
    ("02-recurrences.tex", 127, 128, r"tS'_0",
     "joint case reuses the same list T",
     "same T, same bound #T < t"),
    ("02-recurrences.tex", 143, 143, r"tS'_0",
     "J_{l,0} bound",
     "t-generic"),
    ("03-separation.tex", 27, 27, r"\max(r,t)",
     "epsilon = max(r, t)/M",
     "definition, t-generic"),
    ("03-separation.tex", 33, 44, r"\frac tM",
     "normalised recurrences use t/M <= epsilon",
     "algebra, t-generic"),
    ("03-separation.tex", 55, 56, r"t=16\leq2\sqrt M",
     "the only numeric use of t: t <= 2 sqrt M from M >= 81",
     "(h+2)^2 <= 4M for every M >= 57; r^2 <= 4M for both choices of r"),
    ("03-separation.tex", 58, 61, r"\frac{2}{3^{d+1}}",
     "epsilon <= 2/sqrt M <= 2/3^(d+1)",
     "second step uses only M >= 9^(d+1), t-free"),
    ("03-separation.tex", 63, 102, r"U_\ell\leq2L",
     "comparison induction",
     "uses only epsilon <= 2/3^(d+1); exact check d <= 30"),
    ("03-separation.tex", 105, 107, r"Lemma~\ref{lem:labelling} provides",
     "theorem proof invokes lem:labelling",
     "use the explicit labelling"),
    ("03-separation.tex", 111, 114, r"n=LM^2(kr)^d",
     "dimension depends on r",
     "changes only if r is widened"),
    ("03-separation.tex", 126, 147, r"\frac{2^d}{4(d+2)^2}",
     "s(f), bs(f,0) and the ratio bound",
     "independent of t and r"),
    ("03-separation.tex", 150, 152, r"choose labels supplied by",
     "choice of labels for given C",
     "explicit labelling; M = 9^(d+1) makes the choice deterministic"),
    ("03-separation.tex", 232, 236, r"admissible",
     "corollary: d = 9, M >= 9^10, any admissible labelling",
     "M >= 9^10 >= 290, so r = ceil(sqrt M) works; A and B are t-free"),
    ("00-introduction.tex", 74, 77, r"Random labels exclude",
     "introduction prose on random labels and the union bound",
     "wording only"),
    ("00-introduction.tex", 94, 108, r"The edge labels bound",
     "outline of labels and candidate counting",
     "prose summary of 02:60-113; adds no hypothesis"),
)


def interface_markdown() -> str:
    rows = ["| Step | Source | What enters | Verdict |", "| --- | --- | --- | --- |"]
    for n, (fname, a, b, _anchor, what, verdict) in enumerate(INTERFACE, 1):
        loc = f"`{fname}:{a}`" if a == b else f"`{fname}:{a}-{b}`"
        rows.append(f"| {n} | {loc} | {what} | {verdict} |")
    return "\n".join(rows)


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------

def height(M: int) -> int:
    """h = ceil(log2 k) for k = 2M^2 + 1, i.e. bit_length(k - 1)."""
    return (2 * M * M).bit_length()


def ceil_sqrt(n: int) -> int:
    s = math.isqrt(n)
    return s if s * s == n else s + 1


def frac_str(x: Fraction) -> str:
    return f"{x.numerator}/{x.denominator}"


class Rules:
    """The parameter rules; negative controls mutate exactly one of them."""

    def __init__(self, control: str | None = None) -> None:
        self.control = control

    def t(self, M: int) -> int:
        if self.control == "t-16":
            return 16
        if self.control == "t-h-plus-1":
            return height(M) + 1
        return height(M) + 2

    def r(self, M: int) -> int:
        if self.control == "r-manuscript":
            return ceil_sqrt(M)
        return max(ceil_sqrt(M), height(M))

    def instance_M(self, d: int) -> int:
        if self.control == "M-9-pow-d":
            return 9 ** d
        return 81 if d == 1 else 9 ** (d + 1)

    def comparison_eps(self, d: int) -> Fraction:
        if self.control == "eps-3-pow-d":
            return Fraction(2, 3 ** d)
        return Fraction(2, 3 ** (d + 1))

    def line_shift(self) -> int:
        return 1 if self.control == "anchor-shift" else 0


# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------

class Report:
    def __init__(self) -> None:
        self.failed = False
        self.lines: list[str] = []

    def check(self, ok: bool, text: str) -> bool:
        self.lines.append(f"[{'ok' if ok else 'FAIL'}] {text}")
        if not ok:
            self.failed = True
        return ok


def check_anchors(rep: Report, rules: Rules) -> None:
    cache: dict[str, list[str]] = {}
    shift = rules.line_shift()
    bad = []
    for fname, a, b, anchor, _what, _verdict in INTERFACE:
        lines = cache.setdefault(fname, (SOURCE / fname).read_text().splitlines())
        window = "\n".join(lines[a - 1 + shift:b + shift])
        if anchor not in window:
            bad.append(f"{fname}:{a}-{b}")
    rep.check(not bad, f"interface anchors: {len(INTERFACE)} cited ranges contain their quoted text; "
                       f"missing={bad}")


def polymul(p: list[int], q: list[int]) -> list[int]:
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def polysub(p: list[int], q: list[int]) -> list[int]:
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0) for i in range(n)]


def dyadic(base_m: int, lhs_offset: int, rhs_shift: int) -> dict:
    """Data for: (2m + c)^2 vs 2^(m + s), and the step 2(2m+c)^2 - (2m+c+2)^2."""
    a = [lhs_offset, 2]
    b = [lhs_offset + 2, 2]
    step = polysub([2 * c for c in polymul(a, a)], polymul(b, b))
    return {"base_m": base_m, "base_lhs": (2 * base_m + lhs_offset) ** 2,
            "base_rhs": 2 ** (base_m + rhs_shift), "step_poly": step}


def comparison_row(d: int, eps: Fraction) -> list:
    U, V = Fraction(1), Fraction(0)
    ok = True
    for ell in range(1, d + 1):
        U, V = (1 + eps) * U + 3 * V, eps * U + 3 * V
        ok = ok and U < 2 and V <= eps * (3 ** ell - 1)
        # the manuscript's closed form for the sum (03-separation.tex:89-93) bounds U
        ok = ok and U <= 1 + eps * (Fraction(3, 2) * (3 ** ell - 1) - ell)
    return [d, frac_str(U), frac_str(V), ok]


def instance(d: int, M: int, rules: Rules) -> dict:
    L, k, h = d + 2, 2 * M * M + 1, height(M)
    t, r = rules.t(M), rules.r(M)
    eps = Fraction(max(r, t), M)
    S0, S1, J0, J1 = L, L * M, 0, 0
    profile_ok = S0 <= 2 * L and S1 <= 2 * L * M
    for ell in range(1, d + 1):
        S0, S1, J0, J1 = (t * S0 + S1 + 3 * J1, M * M * S0 + r * S1,
                          t * S0 + 3 * J1, M * M * J0 + r * S1)
        profile_ok = profile_ok and S0 <= 2 * L * M ** ell and S1 <= 2 * L * M ** (ell + 1)
    s_bound = max(M * S0, S1)
    bs_bound = M * M * k ** d
    ratio = Fraction(bs_bound, s_bound * s_bound)
    theorem = Fraction(2 ** d, 4 * (d + 2) ** 2)
    profile_ok = (profile_ok and eps <= Fraction(2, 3 ** (d + 1)) and t * t <= 4 * M
                  and r * r <= 4 * M and t >= h + 2 and h <= r and ratio >= theorem)
    return {"d": d, "M": M, "L": L, "k": k, "h": h, "t": t, "r_manuscript": ceil_sqrt(M),
            "r": r, "manuscript_r_ok": h <= ceil_sqrt(M), "eps": frac_str(eps),
            "S_d0": S0, "S_d1": S1, "s_bound": s_bound, "bs_bound": bs_bound,
            "ratio_lower": frac_str(ratio), "theorem_ratio": frac_str(theorem),
            "n": L * M * M * (k * r) ** d, "profile_ok": profile_ok}


def build_summary(rules: Rules) -> dict:
    t_fail = [M for M in range(1, SCAN_LIMIT + 1) if rules.t(M) ** 2 > 4 * M]
    exc = [M for M in range(81, SCAN_LIMIT + 1) if height(M) > ceil_sqrt(M)]
    widened = [M for M in range(81, SCAN_LIMIT + 1)
               if max(rules.r(M), rules.t(M)) ** 2 > 4 * M]
    return {
        "t_rule": {"t-16": "16", "t-h-plus-1": "h+1"}.get(rules.control or "", "h+2"),
        "scan_limit": SCAN_LIMIT,
        "t_sq_gt_4M_max": max(t_fail) if t_fail else 0,
        "label_range_exceptions": [min(exc), max(exc), len(exc)],
        "widened_r_failures": len(widened),
        "dyadic_t": dyadic(7, 5, 2),
        "dyadic_r": dyadic(9, 2, 0),
        "comparison": [comparison_row(d, rules.comparison_eps(d)) for d in range(1, 31)],
        "instances": [instance(d, rules.instance_M(d), rules) for d in range(1, 11)],
    }


def summary_holds(s: dict) -> bool:
    dt, dr = s["dyadic_t"], s["dyadic_r"]
    return (all(row[3] for row in s["comparison"])
            and all(inst["profile_ok"] for inst in s["instances"])
            and s["widened_r_failures"] == 0
            and s["t_sq_gt_4M_max"] < 81
            and dt["base_lhs"] <= dt["base_rhs"] and min(dt["step_poly"]) >= 0
            and dr["base_lhs"] < dr["base_rhs"] and min(dr["step_poly"][1:]) >= 0
            and dr["step_poly"][0] >= -4 * dr["step_poly"][2])


def short(n: int) -> str:
    """Exact decimal for small n, else the number of decimal digits."""
    text = str(n)
    return text if len(text) <= 12 else f"<{len(text)}-digit integer>"


def short_frac(text: str) -> str:
    x = Fraction(text)
    whole = x.numerator // x.denominator
    if whole >= 10 ** 6:
        return f"<{len(str(whole))}-digit integer part>"
    # floor to 4 decimals, exactly
    q = x.numerator * 10 ** 4 // x.denominator
    return f"{q // 10 ** 4}.{q % 10 ** 4:04d}"


def check_parameters(rep: Report, s: dict, rules: Rules) -> None:
    rep.check(s["t_sq_gt_4M_max"] < 81,
              f"03:55-56 with t = {s['t_rule']}: t^2 <= 4M for all M in [{s['t_sq_gt_4M_max'] + 1}, "
              f"{SCAN_LIMIT}]; largest failure M = {s['t_sq_gt_4M_max']} < 81")
    dt = s["dyadic_t"]
    rep.check(dt["base_lhs"] <= dt["base_rhs"] and min(dt["step_poly"]) >= 0,
              f"dyadic lemma for t (all M >= 128): (2*7+5)^2 = {dt['base_lhs']} <= 2^9 = "
              f"{dt['base_rhs']}; 2(2m+5)^2 - (2m+7)^2 = {dt['step_poly']} (low first), >= 0")
    lo, hi, cnt = s["label_range_exceptions"]
    rep.check((lo, hi, cnt) == (81, 289, 209) and cnt == hi - lo + 1,
              f"label range with r = ceil(sqrt M): h > ceil(sqrt M) exactly for M in [{lo}, {hi}] "
              f"({cnt} values) among 81 <= M <= {SCAN_LIMIT}")
    dr = s["dyadic_r"]
    rep.check(dr["base_lhs"] < dr["base_rhs"] and dr["step_poly"] == [-8, 0, 4],
              f"dyadic lemma for h <= ceil(sqrt M) (all M >= 512): (2*9+2)^2 = {dr['base_lhs']} "
              f"< 2^9 = {dr['base_rhs']}; 2(2m+2)^2 - (2m+4)^2 = {dr['step_poly']}, >= 0 for m >= 2")
    rep.check(s["widened_r_failures"] == 0,
              f"widened r = max(ceil(sqrt M), h): max(r, t)^2 <= 4M for all 81 <= M <= {SCAN_LIMIT}")
    literal = [M for M in range(81, 1000) if height(M) + 2 <= 16]
    weak = [M for M in range(81, 1000) if height(M) + 1 <= 16]
    rep.check(literal == list(range(81, 91)) and weak == list(range(81, 128)),
              "t = 16 among M >= 81: >= h+2 (literal lem:labelling) exactly for M in [81, 90]; "
              ">= h+1 (#T <= t, enough for t S'_0) exactly for M in [81, 127]")
    rows = s["comparison"]
    rep.check(all(row[3] for row in rows),
              f"03:63-102 comparison induction, eps = 2/3^(d+1): U_l < 2L, V_l <= eps L(3^l-1) "
              f"for all l <= d, d = 1..{len(rows)}; U_1/L = {rows[0][1]}, U_2/L = {rows[1][1]}")
    for inst in s["instances"]:
        rep.check(inst["profile_ok"],
                  f"instance d={inst['d']}, M={inst['M']}: h={inst['h']}, t={inst['t']}, "
                  f"r={inst['r']} (manuscript r ok: {inst['manuscript_r_ok']}), eps={inst['eps']}, "
                  f"profile S_l,b <= 2L M^(l+b) for all l, s(f) <= {short(inst['s_bound'])}, "
                  f"bs(f,0) >= {short(inst['bs_bound'])}, bs/s^2 >= {short_frac(inst['ratio_lower'])}, "
                  f"n = {short(inst['n'])}")


def is_bad(S: tuple[int, ...], k: int, outdeg: int) -> bool:
    for j in S:
        labels = {((i - 1) ^ (j - 1)).bit_length() for i in S
                  if i != j and 1 <= (j - i) % k <= outdeg}
        if len(labels) > 1:
            return False
    return True


def check_sharpness(rep: Report, rules: Rules) -> None:
    M = 5
    k, h = 2 * M * M + 1, height(M)
    W = CYCLIC5_WITNESS
    bad = len(set(W)) == len(W) and all(1 <= v <= k for v in W) and is_bad(W, k, M * M)
    t = rules.t(M)
    rep.check(bad and len(W) == h + 1 and len(W) < t,
              f"cyclic M=5 (k={k}, h={h}): {W} is a bad set of size h+1 = {len(W)}; "
              f"lem:labelling at t = {t} needs every bad set smaller than t")


# ---------------------------------------------------------------------------
# Explicit evaluator of f (sparse inputs: the set of coordinates equal to 1)
# ---------------------------------------------------------------------------

class Construction:
    """f with every choice fixed: cyclic tournament, XOR bit-length labels,
    E_j = consecutive L-blocks, child (j, c) at offset ((j-1) r + c-1) N_{l-1},
    copy m of P_{d,1} at offset m N_d."""

    def __init__(self, d: int, M: int, r: int) -> None:
        self.d, self.M, self.r = d, M, r
        self.L, self.k = d + 2, 2 * M * M + 1
        if height(M) > r:
            raise ValueError("labels must lie in [r]")
        self.N = [self.L * M * (self.k * r) ** ell for ell in range(d + 1)]
        self.zero: list[tuple[int, ...]] = []
        for ell in range(d + 1):
            self.zero.append(self._zero_values(ell))

    def H(self, ell: int) -> int:
        return self.d + 1 - ell

    def arc(self, i: int, j: int) -> bool:
        return 1 <= (j - i) % self.k <= self.M * self.M

    @staticmethod
    def label(i: int, j: int) -> int:
        return ((i - 1) ^ (j - 1)).bit_length()

    def _zero_values(self, ell: int) -> tuple[int, ...]:
        """P_{ell,q}(0) for q = 1..H_ell, computed from the definitions."""
        if ell == 0:
            return tuple(int(self.L <= self.H(0) - q) for q in range(1, self.H(0) + 1))
        below = self.zero[ell - 1]
        Q = self.H(ell) + 1
        # all children are zero: targets need below[Q], gates need not below[Q-q]
        return tuple(int(below[Q - 1] == 1 and below[Q - q - 1] == 0)
                     for q in range(1, self.H(ell) + 1))

    def values(self, ell: int, ones: frozenset[int]) -> tuple[int, ...]:
        """(P_{ell,1}, ..., P_{ell,H_ell}) at the input whose ones are `ones`."""
        if not ones:
            return self.zero[ell]
        if ell == 0:
            D = min(len(ones) + self.L - 2 * sum(1 for a in ones if a // self.L == j)
                    for j in range(self.M))
            return tuple(int(D <= self.H(0) - q) for q in range(1, self.H(0) + 1))
        n_child, r = self.N[ell - 1], self.r
        children: dict[tuple[int, int], set[int]] = {}
        for a in ones:
            idx, off = divmod(a, n_child)
            children.setdefault((idx // r + 1, idx % r + 1), set()).add(off)
        val = {key: self.values(ell - 1, frozenset(v)) for key, v in children.items()}
        below0 = self.zero[ell - 1]
        Q = self.H(ell) + 1
        if below0[Q - 1] == 1:
            rows = range(1, self.k + 1)
        else:
            rows = sorted({i for (i, _c) in val
                           if all((i, c) in val for c in range(1, r + 1))})
        out = [0] * self.H(ell)
        for i in rows:
            if not all(val.get((i, c), below0)[Q - 1] == 1 for c in range(1, r + 1)):
                continue
            gates = [(j, c) for (j, c) in val if j != i and self.arc(i, j) and c == self.label(i, j)]
            for q in range(1, self.H(ell) + 1):
                g = Q - q
                ok = all(val[key][g - 1] == 0 for key in gates)
                if len(gates) < self.M * self.M and below0[g - 1] == 1:
                    ok = False
                if ok:
                    out[q - 1] = 1
        return tuple(out)

    def f(self, ones: frozenset[int]) -> int:
        """OR of P_{d,1} over the M copies; empty copies use P_{d,1}(0)."""
        nd = self.N[self.d]
        if any(not 0 <= a < self.M * nd for a in ones):
            raise ValueError("coordinate outside the n input bits")
        copies: dict[int, set[int]] = {}
        for a in ones:
            m, off = divmod(a, nd)
            copies.setdefault(m, set()).add(off)
        if len(copies) < self.M and self.zero[self.d][0] == 1:
            return 1  # some copy is empty and P_{d,1}(0) = 1
        return int(any(self.values(self.d, frozenset(v))[0] == 1 for v in copies.values()))

    def child(self, ell: int, row: int, pos: int) -> range:
        """Coordinates of child (row, pos) of a level-ell input (1-based row, pos)."""
        n_child = self.N[ell - 1]
        start = ((row - 1) * self.r + pos - 1) * n_child
        return range(start, start + n_child)

    def block(self, ell: int, index: tuple[int, ...]) -> frozenset[int]:
        """Lemma lem:blocks block: index = (j_0, (i_1), ..., (i_ell)), 0-based j_0."""
        if ell == 0:
            j = index[0]
            return frozenset(range(j * self.L, (j + 1) * self.L))
        inner = self.block(ell - 1, index[:-1])
        i, n_child = index[-1], self.N[ell - 1]
        return frozenset(((i - 1) * self.r + c) * n_child + a
                         for c in range(self.r) for a in inner)

    def f_block(self, copy: int, index: tuple[int, ...]) -> frozenset[int]:
        nd = self.N[self.d]
        return frozenset(copy * nd + a for a in self.block(self.d, index))


def all_indices(con: Construction) -> list[tuple[int, ...]]:
    idx = [(j,) for j in range(con.M)]
    for _ in range(con.d):
        idx = [p + (i,) for p in idx for i in range(1, con.k + 1)]
    return idx


# Hand-derived gate edges (cyclic tournament: 1 -> j for 2 <= j <= M^2 + 1).
# a(1, j) = bit_length(j - 1): a(1, 5) = 3 since 4 = 0b100, and
# a(1, 4097) = 13 since 4096 = 2^12.  Format: (M, j, gate position, other position).
GATE_EDGES = ((3, 5, 3, 1), (81, 4097, 13, 12))


def gate_probe(con: Construction, j: int, pos: int) -> int:
    """f after flipping the block of row 1 in copy 0 and filling child (j, pos) with z_1."""
    ones = set(con.f_block(0, (0, 1)))
    ones |= {con.child(1, j, pos)[a] for a in con.block(0, (0,))}
    return con.f(frozenset(ones))


def check_explicit(rep: Report) -> None:
    probes = {M: (j, gate, other) for M, j, gate, other in GATE_EDGES}
    for d, M in ((1, 3), (2, 3)):
        r = max(ceil_sqrt(M), height(M))
        con = Construction(d, M, r)
        n = M * con.N[d]
        zero_ok = all(v == 0 for level in con.zero for v in level) and con.f(frozenset()) == 0
        blocks = [con.f_block(m, ix) for m in range(M) for ix in all_indices(con)]
        size = con.L * r ** d
        shapes = all(len(b) == size and min(b) >= 0 and max(b) < n for b in blocks)
        disjoint = len(frozenset().union(*blocks)) == len(blocks) * size
        flips = all(con.f(b) == 1 for b in blocks)
        rep.check(zero_ok and shapes and disjoint and flips and len(blocks) == M * M * con.k ** d,
                  f"explicit toy f (d={d}, M={M}, r={r}, n={n}): f(0)=0, all "
                  f"{len(blocks)} = M^2 k^d blocks have size {size}, lie in [0, n), are disjoint "
                  f"and flip f")
    for M in (3, 81):
        con = Construction(1, M, max(ceil_sqrt(M), height(M)))
        j, gate, other = probes[M]
        ok = con.arc(1, j) and gate_probe(con, j, gate) == 0 and gate_probe(con, j, other) == 1
        if M == 81:
            sample = [(m, (j0, i)) for m in (0, M - 1) for j0 in (0, M - 1)
                      for i in (1, 2, con.k - 1, con.k)]
            ok = ok and con.f(frozenset()) == 0 and all(
                con.f(con.f_block(m, ix)) == 1 for m, ix in sample)
            extra = f"f(0)=0, {len(sample)} sampled blocks flip f; "
        else:
            extra = ""
        rep.check(ok, f"explicit f (d=1, M={M}, r={con.r}, n={M * con.N[1]}): {extra}filling "
                      f"child ({j},{gate}) of row 1's gate 1 -> {j} undoes the row-1 block, "
                      f"filling child ({j},{other}) does not")


def run(control: str | None) -> int:
    rules = Rules(control)
    rep = Report()
    check_anchors(rep, rules)
    summary = build_summary(rules)
    check_parameters(rep, summary, rules)
    check_sharpness(rep, rules)
    check_explicit(rep)
    blob = json.dumps(summary, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(blob.encode()).hexdigest()
    if control is None:
        rep.check(digest == EXPECTED_SUMMARY_SHA256,
                  "summary hash equals the pinned hash of the independent implementation")
    holds = summary_holds(summary) and not rep.failed
    print("\n".join(rep.lines))
    print(f"sha256(summary) = {digest}")
    print(f"RESULT: {'holds' if holds else 'fails'}")
    return 0 if holds else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    ap.add_argument("--interface-markdown", action="store_true")
    ap.add_argument("--summary-json", action="store_true")
    args = ap.parse_args(argv)
    if args.interface_markdown:
        print(interface_markdown())
        return 0
    if args.summary_json:
        print(json.dumps(build_summary(Rules()), sort_keys=True, separators=(",", ":")))
        return 0
    return run(args.negative_control)


if __name__ == "__main__":
    sys.exit(main())
