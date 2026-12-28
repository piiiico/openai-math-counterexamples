"""Match the whole invariant quadratic form by its ordered Fourier entries."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import comb

from cases import Certificate, D, require

Index = tuple[int, int, int]
Polynomial = dict[Index, int]
Matrix = list[list[Q]]


@dataclass(frozen=True)
class Form:
    """Coefficient at S is scale times the product of the selected factors."""

    factors: tuple[tuple[int, int], ...]
    scale: int = 1


def product_table(a: Form, b: Form) -> Polynomial:
    """Polynomial of ordered coefficient sums, grouped by two sizes and overlap."""
    prev: Polynomial = {(0, 0, 0): a.scale * b.scale}
    for (x0, x1), (y0, y1) in zip(a.factors, b.factors, strict=True):
        new: Polynomial = defaultdict(int)
        for (k, l, j), v in prev.items():
            new[k, l, j] += x0 * y0 * v
            if k < D:
                new[k + 1, l, j] += x1 * y0 * v
            if l < D:
                new[k, l + 1, j] += x0 * y1 * v
            if k < D and l < D:
                new[k + 1, l + 1, j + 1] += x1 * y1 * v
        prev = {m: t for m, t in new.items() if t}
    return prev


def target(c: Certificate) -> tuple[Polynomial, list[int]]:
    """The Fourier block and one homogeneous row of twice the target."""
    n = c.case.n
    table: Polynomial = defaultdict(int)
    border = [0] * (D + 1)
    border[1] = -n * c.scale
    if c.case.slice:
        border[0] = -c.scale
    unit = Form(((1, 0),) * n)

    def evaluation(mask: int) -> Form:
        return Form(tuple((1, -1 if mask & (1 << i) else 1) for i in range(n)))

    def add(a: Form, b: Form | None, w: int) -> None:
        if w == 0:
            return
        if b is None:
            for (k, _, _), v in product_table(a, unit).items():
                border[k] += v * w
        else:
            for (k, l, j), v in product_table(a, b).items():
                table[k, l, j] += v * w
                table[l, k, j] += v * w

    for j, w in enumerate(c.layers):
        point = evaluation((1 << j) - 1)
        add(point, point, w)
    for a in c.conditions:
        add(evaluation((1 << a.order) - 1), None, a.value)
    for tr in c.triangles:
        x = None if tr.x is None else evaluation(tr.x)
        y, z = evaluation(tr.y), evaluation(tr.z)
        add(y, x, -tr.weight * tr.s)
        add(z, x, -tr.weight * tr.t)
        add(y, z, -tr.weight * tr.s * tr.t)
    for cut in c.fourier:
        k = cut.order
        m = Form(((0, 1),) * k + ((1, 0),) * (n - k), 64)
        s = 1 if k % 2 else -1
        point = Form(((1, -s),) * k + ((1, s),) * (n - k))
        add(m, m, -cut.value)
        add(m, point, -cut.value * s)
    for cut in c.differences:
        k = cut.order
        s = 1 if k == 4 else -1
        diff = Form(((0, 1),) * k + ((1, s),) * (n - k), 1 << (k - 1))
        add(diff, diff, -cut.value)
        add(diff, None, -cut.value)
    return table, border


def coefficient(n: int, k: int, l: int, r: int, i: int) -> int:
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


def match(c: Certificate) -> Q:
    c.validate()
    n = c.case.n
    levels = c.case.levels
    table, border = target(c)
    grams: list[dict[tuple[int, int], Q]] = [{} for _ in range(D + 1)]
    for k, l in product(levels, repeat=2):
        for i in range(min(k, l) + 1):
            z = sum(comb(j, i) * table[k, l, j] for j in range(i, min(k, l) + 1))
            earlier = sum(coefficient(n, k, l, r, i) * grams[r][k, l] for r in range(i))
            grams[i][k, l] = Q(z - earlier, coefficient(n, k, l, i, i))
        for j in range(min(k, l) + 1):
            # Re-expand in Z to check every ordinary orbit sum.
            actual = sum(
                (-1 if (i - j) % 2 else 1)
                * comb(i, j)
                * coefficient(n, k, l, r, i)
                * grams[r][k, l]
                for i in range(j, min(k, l) + 1)
                for r in range(i + 1)
            )
            require(actual == table[k, l, j], "unmatched orbit sum")
    for k in levels:
        grams[0][k, -1] = grams[0][-1, k] = Q(border[k], comb(n, k))
    grams[0][-1, -1] = Q(2 * c.slack)
    for r, g in enumerate(grams):
        idx = ([-1] if r == 0 else []) + [k for k in levels if k >= r]
        positive([[g[k, l] for l in idx] for k in idx])
    return c.upper_bound()
