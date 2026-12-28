"""Expand the full ordered coefficient table and reconstruct squares over Q."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb

from bounds import Certificate, Degree, N, require

Index = tuple[int, int, int]
Polynomial = dict[Index, int]
Matrix = list[list[Q]]


@dataclass(frozen=True)
class Form:
    factors: tuple[tuple[int, int], ...]
    scale: int = 1


def first(k: int) -> int:
    return (1 << k) - 1


def point(mask: int | None) -> Form | None:
    if mask is None:
        return None
    return Form(tuple((1, -1 if mask & (1 << i) else 1) for i in range(N)))


def coefficient(mask: int) -> Form:
    return Form(tuple((0, 1) if mask & (1 << i) else (1, 0) for i in range(N)), 32)


@lru_cache(maxsize=256)
def multiply(a: Form, b: Form, degree: int) -> Polynomial:
    """Ordered entries by both sizes and intersection, prior to averaging."""
    table = {(0, 0, 0): a.scale * b.scale}
    for (x0, x1), (y0, y1) in zip(a.factors, b.factors, strict=True):
        new: Polynomial = defaultdict(int)
        for (k, l, j), v in table.items():
            new[k, l, j] += x0 * y0 * v
            if k < degree:
                new[k + 1, l, j] += x1 * y0 * v
            if l < degree:
                new[k, l + 1, j] += x0 * y1 * v
            if k < degree and l < degree:
                new[k + 1, l + 1, j + 1] += x1 * y1 * v
        table = {key: value for key, value in new.items() if value}
    return table


def target(c: Certificate) -> tuple[Polynomial, list[int], int]:
    """Fourier table, u-row and corner of the symmetric matrix for 2 Q."""
    d = c.degree.value
    table: Polynomial = defaultdict(int)
    border = [0] * (d + 1)
    border[1] = -N * c.scale
    corner = 2 * (c.upper - sum(c.layers))
    empty = Form(((1, 0),) * N)

    def add(a: Form | None, b: Form | None, w: int) -> None:
        nonlocal corner
        if not w:
            return
        if a is None:
            a, b = b, a
        if a is None:
            corner += 2 * w
        elif b is None:
            for (k, _, _), value in multiply(a, empty, d).items():
                if k % 2:
                    border[k] += value * w
        else:
            for (k, l, j), value in multiply(a, b, d).items():
                if (k + l) % 2 == 0:
                    table[k, l, j] += value * w
                    table[l, k, j] += value * w

    for w, weight in enumerate(c.layers):
        x = point(first(w))
        add(x, x, weight)
    for tr in c.triangles:
        x, y, z = point(tr.x), point(tr.y), point(tr.z)
        add(None, None, -tr.weight)
        add(x, y, -tr.weight * tr.s)
        add(x, z, -tr.weight * tr.t)
        add(y, z, -tr.weight * tr.s * tr.t)
    if c.degree is Degree.SIX:
        a, b = coefficient(first(3)), coefficient(first(6))
        w6 = c.weights
        add(a, a, -w6.triple)
        add(a, None, -w6.triple)
        add(b, b, -w6.sextuple)
        add(b, point(first(6)), w6.sextuple)
        triples = [coefficient(first(2) | (1 << i)) for i in range(2, N)]
        for a in triples:
            for b in triples:
                add(a, b, -w6.pair)
            add(a, None, -6 * w6.pair)
        add(None, None, -8 * w6.pair)
        neighbors = [coefficient(first(4) ^ (1 << i)) for i in range(N)]
        v = point(first(4))
        for a in neighbors:
            for b in neighbors:
                add(a, b, -w6.neighbors)
            add(a, None, -2 * w6.neighbors)
            add(a, v, w6.neighbors)
        add(None, None, -w6.neighbors)
        add(None, v, w6.neighbors)
    return table, border, corner


def orbit_factor(n: int, k: int, l: int, r: int, i: int) -> int:
    """Multiplier of Gram entry (k,l) at order i in Z-1, for rank r <= i."""
    return (
        (1 << r)
        * comb(n - 2 * r, i - r)
        * comb(n - r - i, k - i)
        * comb(n - r - i, l - i)
    )


def positive(matrix: Matrix) -> None:
    require(matrix == list(map(list, zip(*matrix))), "asymmetric Gram matrix")
    while matrix:
        pivot = matrix[0][0]
        require(pivot > 0, "nonpositive Gram pivot")
        matrix = [
            [v - row[0] * u / pivot for v, u in zip(row[1:], matrix[0][1:])]
            for row in matrix[1:]
        ]


def match(c: Certificate) -> list[Matrix]:
    c.validate()
    n = N
    levels = c.degree.levels
    table, border, corner = target(c)
    grams: list[dict[tuple[int, int], Q]] = [{} for _ in range(c.degree.value + 1)]
    for k, l in product(levels, repeat=2):
        for i in range(min(k, l) + 1):
            z = sum(comb(j, i) * table[k, l, j] for j in range(i, min(k, l) + 1))
            earlier = sum(
                orbit_factor(n, k, l, r, i) * grams[r][k, l] for r in range(i)
            )
            grams[i][k, l] = Q(z - earlier, orbit_factor(n, k, l, i, i))
        for j in range(min(k, l) + 1):
            # Re-expand in Z to check every ordinary orbit sum.
            actual = sum(
                (-1 if (i - j) % 2 else 1)
                * comb(i, j)
                * orbit_factor(n, k, l, r, i)
                * grams[r][k, l]
                for i in range(j, min(k, l) + 1)
                for r in range(i + 1)
            )
            require(actual == table[k, l, j], "unmatched orbit sum")
    for k in levels:
        grams[0][k, -1] = grams[0][-1, k] = Q(border[k], comb(n, k))
    grams[0][-1, -1] = Q(corner)
    result = []
    for r, g in enumerate(grams):
        idx = ([-1] if r == 0 else []) + [k for k in levels if k >= r]
        result.append([[g[k, l] for l in idx] for k in idx])
        positive(result[-1])
    return result
