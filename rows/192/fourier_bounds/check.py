#!/usr/bin/env python3
"""Family 192, finite arithmetic accompanying PROOF.md. Standard library only."""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, replace
from enum import Enum
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path

from bounds import Certificate, krawtchouk, require, verify
from expand import verify_expansion

HERE = Path(__file__).resolve().parent
FILES = HERE / "certificates"


class Control(Enum):
    NONE = "none"
    NEGATIVE = "negative-weight"
    ENERGY = "omit-energy"
    EDGE = "flip-triangle"
    EXAMPLE = "flip-output"
    DEGREE = "low-degree-dual"


@dataclass(frozen=True)
class Example:
    blocks: tuple[int, ...]
    negatives: int
    degree: int
    value: Q

    def evaluate(self) -> tuple[int, Q]:
        n = sum(self.blocks)
        require(
            0 <= self.negatives < 1 << prod(b + 1 for b in self.blocks), "table size"
        )
        table = []
        for mask in range(1 << n):
            index = 0
            for width in self.blocks:
                digit = (mask & ((1 << width) - 1)).bit_count()
                index = index * (width + 1) + digit
                mask >>= width
            table.append(1 - 2 * ((self.negatives >> index) & 1))
        for i in range(n):
            bit = 1 << i
            for j in range(1 << n):
                if not j & bit:
                    a, b = table[j], table[j + bit]
                    table[j], table[j + bit] = a + b, a - b
        require(sum(v * v for v in table) == 4**n, "Parseval")
        degree = max(s.bit_count() for s, v in enumerate(table) if v)
        value = Q(sum(table[1 << i] for i in range(n)), 1 << n)
        return degree, value


EXAMPLES = (
    Example((1,) * 7, 0xFFFFFBE0EECCEAE0FCFCF820AA88C801, 4, Q(7, 4)),
    Example((3, 3, 2, 1), 0xD3FFF4FF8E00FF8E00D00034, 5, Q(2)),
    Example((3, 3, 3, 1), 0xBEFCFCBEFFE8E800FFE8E80082C0C082, 5, Q(17, 8)),
)


@dataclass(frozen=True)
class Linear:
    n: int
    d: int
    terms: tuple[tuple[int, Q], ...]
    expected: Q

    def evaluate(self) -> Q:
        require(
            all(self.d < k <= self.n for k, _ in self.terms), "dual is not orthogonal"
        )
        total = Q()
        for w in range(self.n + 1):
            residual = Q(self.n - 2 * w)
            for k, a in self.terms:
                residual -= a * krawtchouk(self.n, k, w)
            total += comb(self.n, w) * abs(residual)
        return total / (1 << self.n)


LINEAR = (
    Linear(2, 2, (), Q(1)),
    Linear(4, 3, (), Q(3, 2)),
    Linear(6, 4, ((5, Q(1)),), Q(3, 2)),
    Linear(8, 4, ((5, Q(1, 5)), (7, -Q(2, 5))), Q(9, 5)),
    Linear(8, 5, ((7, -Q(1)),), Q(15, 8)),
    Linear(9, 5, ((7, -Q(1, 3)), (9, -Q(1, 3))), Q(25, 12)),
    Linear(
        15,
        7,
        ((9, Q(3, 77)), (11, -Q(6, 77)), (13, -Q(4, 77)), (15, Q(18, 11))),
        Q(1857, 704),
    ),
    Linear(
        17,
        8,
        (
            (9, Q(17, 585)),
            (11, -Q(4, 585)),
            (13, -Q(14, 585)),
            (15, -Q(4, 585)),
            (17, -Q(469, 585)),
        ),
        Q(1639, 585),
    ),
    Linear(
        17,
        10,
        ((11, -Q(1, 35)), (13, Q(9, 175)), (15, -Q(1, 25)), (17, -Q(59, 25))),
        Q(2313, 800),
    ),
    Linear(
        17, 12, ((13, Q(1, 21)), (15, -Q(10, 63)), (17, -Q(101, 63))), Q(4073, 1344)
    ),
    Linear(17, 17, (), Q(109395, 32768)),
)


@dataclass(frozen=True)
class Target:
    n: int
    d: int
    ceiling: Q

    def read(self, folder: Path) -> Certificate:
        cert = Certificate.load(folder / f"n{self.n}_d{self.d}.json")
        require((cert.n, cert.d) == (self.n, self.d), "wrong dimension or degree")
        return cert


TARGETS = (
    Target(13, 5, Q(17, 8)),
    Target(17, 6, Q(39, 16)),
    Target(16, 7, Q(85, 32)),
)


def grid_floor(d: int, bound: Q) -> Q:
    """Floor for the maximum A(n,d), not for arbitrary individual functions."""
    step = Q(1, 1 << (d - 2))
    return (bound // step) * step


def replay(folder: Path = FILES, control: Control = Control.NONE) -> tuple[str, ...]:
    messages = []
    upper: dict[tuple[int, int], Q] = {}
    for row in LINEAR:
        if control is Control.DEGREE and (row.n, row.d) == (9, 5):
            row = replace(row, terms=((5, Q(1)),))
        result = row.evaluate()
        require(result == row.expected, "linear dual value")
        upper[row.n, row.d] = result
    messages.append(f"{len(LINEAR)} exact linear bounds")
    for target in TARGETS:
        c = target.read(folder)
        if c.d == 5:
            if control is Control.ENERGY:
                c = replace(c, energy=0)
            elif control is Control.NEGATIVE:
                c = replace(
                    c, triangles=(replace(c.triangles[0], weight=-1), *c.triangles[1:])
                )
            elif control is Control.EDGE:
                biggest = max(c.triangles, key=lambda tri: tri.weight)
                c = replace(
                    c,
                    triangles=tuple(
                        replace(t, s=-t.s) if t == biggest else t for t in c.triangles
                    ),
                )
        bound = verify_expansion(c)
        require(verify(c) == bound, "probe replay differs from coefficient replay")
        limit = grid_floor(c.d, bound)
        require(limit <= target.ceiling, "certificate misses its target")
        upper[c.n, c.d] = limit
        messages.append(
            f"n={c.n} d={c.d}   C={bound}   grid upper={limit}   "
            f"{len(c.triangles)} triangles   {c.d + 1} positive blocks in both checks"
        )
    for sample in EXAMPLES:
        if control is Control.EXAMPLE and sample.value == Q(17, 8):
            sample = replace(sample, negatives=sample.negatives ^ 1)
        deg, actual = sample.evaluate()
        require((deg, actual) == (sample.degree, sample.value), "witness degree or sum")
        messages.append(f"n={sum(sample.blocks)} d={deg}   attained={actual}")

    for n, d, cap in ((2, 2, Q(1)), (4, 3, Q(3, 2)), (8, 4, Q(7, 4))):
        require(grid_floor(d, upper[n, d]) <= cap, "base case")
        require(grid_floor(d, cap * Q(n + 1, n)) == cap, "restriction step")
    require(grid_floor(5, upper[9, 5]) == 2, "nine-variable case")
    # Minimal dimension with a degree-five excess, subject to the written reduction.
    require(upper[13, 5] == Q(17, 8), "degree-five base")
    base = int(16 * upper[13, 5])
    require(base == 34 and base * 14 < 37 * 13, "first excess")
    excess = base + 2
    require(14 * 3 > excess, "minimum singleton")
    orders = [n for n in range(14, excess // 2 + 1) if (n - 1) % 4 == 0]
    require(orders == [17] and excess - 2 * orders[0] == 2, "exceptional pair count")
    for edge in range(-4, -1):
        total = -2 * (comb(17, 2) - 1) + edge
        incident = -2 * 15 + edge
        require(total % 3 != 0 or incident % 2 != 0, "surviving pair sum")
    messages.append("degree-five extension   candidate n=17   0 surviving edge values")
    for n, d, low in (
        (17, 6, 6),
        (15, 7, 7),
        (17, 8, 8),
        (17, 10, 9),
        (17, 12, 11),
        (17, 17, 13),
    ):
        require(upper[n, d] ** 2 < low, "square-root comparison")
    require(Q(169, 64) ** 2 < 7 < upper[16, 7] ** 2, "sixteen-variable threshold")
    return tuple(messages)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificates", type=Path, default=FILES)
    parser.add_argument(
        "--negative-control",
        choices=[c.value for c in Control],
        default=Control.NONE.value,
    )
    args = parser.parse_args()
    try:
        for message in replay(args.certificates, Control(args.negative_control)):
            print(message)
    except (ValueError, OSError) as exc:
        print(f"RESULT: rejected ({exc})", file=sys.stderr)
        return 1
    print(
        "RESULT: exact arithmetic agrees with the written bounds. Row 192 remains not-explicit."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
