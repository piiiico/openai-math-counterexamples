"""Exhaustive necessary Hamming layer conditions. All inequalities use integers."""

from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import comb

from observations import require

Vector = tuple[int, ...]


def layer_counts(q: Vector, k: int) -> Vector:
    """Coefficients of (1+t)^k Q(t), including leading zeros at either end."""
    return tuple(
        sum(a * comb(k, w - i) for i, a in enumerate(q) if i <= w)
        for w in range(len(q) + k)
    )


def _ends(n: int, k: int, length: int) -> Iterator[tuple[Vector, Vector]]:
    # The first length counts determine this end of Q by unit triangularity.
    for counts in product(*(range(comb(n, j) + 1) for j in range(length))):
        q: list[int] = []
        for j, b in enumerate(counts):
            q.append(b - sum(a * comb(k, j - i) for i, a in enumerate(q)))
        yield tuple(q), layer_counts(tuple(q), k)[length:]


def profiles(n: int, d: int) -> Iterator[Vector]:
    """All nonempty integral profiles satisfying every layer size bound."""
    require(1 <= d <= n, "invalid degree")
    k = n - d
    left = (d + 1) // 2
    right = d + 1 - left
    limits = tuple(comb(n, w) for w in range(left, n + 1 - right))
    tails = [(q[::-1], b[::-1]) for q, b in _ends(n, k, right)]
    for lead, low in _ends(n, k, left):
        for tail, high in tails:
            if all(
                0 <= a + b <= cap for a, b, cap in zip(low, high, limits, strict=True)
            ) and (any(lead) or any(tail)):
                yield lead + tail


@dataclass(frozen=True)
class Summary:
    dimension: int
    degree: int
    profiles: int
    positive: int
    short_list: int = 0
    triple_count: int = 0


def low_degrees(d: int) -> Summary:
    """Check the four low-degree claims on ten coordinates."""
    require(1 <= d <= 4, "expected a cap through four")
    count = positive = 0
    for q in profiles(10, d):
        m = sum(q)
        u = sum((d - 2 * i) * a for i, a in enumerate(q))
        z = sum((d - 2 * i) ** 2 * a for i, a in enumerate(q))
        v = u * u - m * z
        count += 1
        positive += int(v > 0)
        if d <= 2:
            require(v <= 0, "positive gain at degree one or two")
        elif d == 3 and v > 0:
            bad = (0, 7, -4, 1)
            require(q in (bad, bad[::-1]), "unclassified cubic gain")
            require(layer_counts(bad, 7)[:4] == (0, 7, 45, 120), "cubic face")
        elif d == 4:
            slack = 8 * m * q[2] - 9 * v
            require(slack >= 0, "negative quartic slack")
            if slack < 48 * m:
                require(q[2] >= -m, "quartic center too negative")
                if v > 0:
                    require(m == 11 and q[2] == 21, "unclassified quartic gain")
    return Summary(10, d, count, positive)


@dataclass(frozen=True)
class Cut:
    """The slack of a cell is price*(q2+q3) - multiplier*G."""

    price: int
    multiplier: int
    binary: Q


NINE = Cut(8, 21, Q(4))
TEN = Cut(4, 5, Q(289, 64))
EXTREME = (1, -4, 10, 0, 0, 0)
INNER = (0, 0, 10, -4, 1, 0)
SPARE = (1, -5, 15, -5, 1, 0)


def _nine(q: Vector, m: int, v: int, slack: int) -> None:
    """Conditions for every profile with slack at most 64, scaled by m."""
    c, h = q[2:4]
    if v <= 0:
        if min(c, h) < 0:
            require(
                slack >= 42 * m and min(c, h) >= -4 and c + h >= -3, "negative center"
            )
        if v == 0 and sum(x != 0 for x in q) > 1:
            require(max(c, h) >= 10 and min(c, h) < 0, "mixed neutral")
        return

    t = max(c, h) // 10
    require(7 * v <= 16 * m * t and min(c, h) >= -4 * t, "positive center")
    if t == 1 and 7 * v == 16 * m:
        require(q in (EXTREME, INNER, EXTREME[::-1], INNER[::-1]), "sharp nine")


def _ten(q: Vector, v: int) -> None:
    """Equality in the ten-coordinate linear bound."""
    if v == 0:
        require(sum(x != 0 for x in q) == 1, "nonmonomial neutral")
    else:
        require(q in (SPARE, SPARE[::-1]) and v == 8 * sum(q), "sharp ten")


def _triples(table: dict[Vector, Q]) -> int:
    """Check every ordered triple with positive total gain and first gain positive."""
    target = (1, 5, 10, 10, 5, 1)
    ordinary = (0, 9, 0, 0, 0, 0)
    tied = (1, -4, 10, 10, -4, 1)
    count = 0
    for p, g in table.items():
        if g <= 0:
            continue
        residual = tuple(a - b for a, b in zip(target, p, strict=True))
        for q, h in table.items():
            r = tuple(a - b for a, b in zip(residual, q, strict=True))
            last = table.get(r)
            if last is None:
                continue
            total = g + h + last
            if total > 0:
                count += 1
                require(total <= 2, "three-label gain")
                if total == 2:
                    require(
                        {p, q, r} == {ordinary, ordinary[::-1], tied}, "sharp triple"
                    )
    return count


def degree_five(n: int, cut: Cut) -> Summary:
    require(n in (9, 10), "expected nine or ten coordinates")
    count = positive = 0
    table: dict[Vector, Q] = {}
    for q in profiles(n, 5):
        a, b, c, h, e, f = q
        m = a + b + c + h + e + f
        u = 5 * (a - f) + 3 * (b - e) + c - h
        z = 25 * (a + f) + 9 * (b + e) + c + h
        v = u * u - m * z
        count += 1
        positive += int(v > 0)
        require(1 <= m <= 32, "cell mass")
        require(
            u * u * cut.binary.denominator <= cut.binary.numerator * m * (32 - m),
            "binary cap",
        )
        slack = cut.price * m * (c + h) - cut.multiplier * v
        require(slack >= 0, "negative quintic slack")
        if slack < 20 * cut.price * m:
            table[q] = Q(v, m)
        if n == 9 and slack <= 64 * m:
            _nine(q, m, v, slack)
        if n == 10 and slack == 0:
            _ten(q, v)
    return Summary(n, 5, count, positive, len(table), _triples(table))
