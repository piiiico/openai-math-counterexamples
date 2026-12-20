"""Finite observations of independent uniform signs. Set bits encode minus."""

from collections.abc import Callable
from dataclasses import dataclass
from enum import IntEnum
from fractions import Fraction


class CheckError(ValueError):
    """A claimed combinatorial or arithmetic condition failed."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise CheckError(message)


class Outputs(IntEnum):
    TWO = 2
    THREE = 3
    FOUR = 4


def report(vertex: int, n: int, outputs: Outputs) -> int:
    """Give a label. Its numerical value need not equal the conditional mean."""
    require(n in (9, 10) and 0 <= vertex < 1 << n, "outside the cube")
    if n == 9 and outputs is Outputs.TWO:
        return 1 if varied_report(vertex, ThirdTest.FLIPPED) > 0 else -1

    triples = [(vertex >> shift) & 7 for shift in (0, 3, 6)]
    flags = [triple in (0, 7) for triple in triples]
    for i in range(3):
        if flags[i] and not flags[(i + 1) % 3]:
            sign = 1 if triples[i] == 0 else -1
            return sign if outputs is Outputs.TWO else 3 * sign
    if outputs is Outputs.THREE:
        return 0
    return 1 - 2 * ((vertex >> (n - 1)) & 1)


@dataclass(frozen=True)
class Cell:
    label: int
    count: int
    mean: Fraction
    degree: int


@dataclass(frozen=True)
class Observation:
    dimension: int
    cells: tuple[Cell, ...]

    @property
    def variance(self) -> Fraction:
        return sum((c.count * c.mean**2 for c in self.cells), Fraction()) / (
            1 << self.dimension
        )

    @property
    def cost(self) -> int:
        return max(c.degree for c in self.cells)


def measure(n: int, rule: Callable[[int], int], cap: int) -> Observation:
    """Check every cell indicator, including labels with mean zero."""
    size = 1 << n
    labels = tuple(map(rule, range(size)))
    cells: list[Cell] = []
    for label in sorted(set(labels)):
        table = [int(value == label) for value in labels]
        count = sum(table)
        total = sum(n - 2 * x.bit_count() for x, flag in enumerate(table) if flag)
        for bit in range(n):
            step = 1 << bit
            for start in range(0, size, 2 * step):
                for i in range(start, start + step):
                    a, b = table[i], table[i + step]
                    table[i], table[i + step] = a + b, a - b
        require(
            table[0] == count and sum(t * t for t in table) == size * count,
            "Walsh normalization",
        )
        require(sum(table[1 << i] for i in range(n)) == total, "singleton sum")
        degree = max(i.bit_count() for i, t in enumerate(table) if t)
        require(degree <= cap, "cell degree exceeds cap")
        cells.append(Cell(label, count, Fraction(total, count), degree))
    return Observation(n, tuple(cells))


class ThirdTest(IntEnum):
    UNANIMOUS = 4
    FIXED_PAIR = 6
    FLIPPED = 8


def varied_report(vertex: int, test: ThirdTest) -> int:
    """The three optimal nine-sign laws up to global sign, labeled by 7*mean."""
    require(0 <= vertex < 512, "outside the nine-cube")
    signs = [1 - 2 * ((vertex >> i) & 1) for i in range(9)]
    x, y = signs[:3], signs[3:6]
    a, b, c = signs[6:]
    middle = {ThirdTest.UNANIMOUS: b, ThirdTest.FIXED_PAIR: -1, ThirdTest.FLIPPED: -b}[
        test
    ]
    last = (a, middle, c)
    ex, ey, ez = abs(sum(x)) == 3, abs(sum(y)) == 3, a == middle == c
    if ex == ey == ez:
        return 7 * b - 4 * middle
    if ex and not ey:
        return 7 * sum(x)
    if ey and not ez:
        if test is ThirdTest.FIXED_PAIR:
            return 7 * (sum(y) + a + c)
        i = next(i for i in range(3) if last[i] == 1 and last[(i + 1) % 3] == -1)
        return 7 * (sum(y) + (a, b, c)[i] + (a, b, c)[(i + 1) % 3])
    return 7 * (a + b + c)
