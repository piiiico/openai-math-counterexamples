"""Reconstruct a sum of squares by matching every orbit of Fourier entries.

The data loader is shared with bounds.py. This calculation uses no paired
difference averages, no Krawtchouk evaluations and no symmetry theorem.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterator
from fractions import Fraction as Q
from math import comb

from bounds import Certificate, Invalid

Entry = tuple[int, int, int]
Table = dict[Entry, int]
Gram = list[list[Q]]


def characters(n: int, d: int, x: int, y: int) -> Table:
    """Coefficients in u,v,z of prod_i (1 + x_i u + y_i v + x_i y_i uvz)."""
    table = {(0, 0, 0): 1}
    for i in range(n):
        a, b = 1 - 2 * ((x >> i) & 1), 1 - 2 * ((y >> i) & 1)
        new: Table = defaultdict(int)
        for (k, l, j), val in table.items():
            new[k, l, j] += val
            if k < d:
                new[k + 1, l, j] += a * val
            if l < d:
                new[k, l + 1, j] += b * val
            if k < d and l < d:
                new[k + 1, l + 1, j + 1] += a * b * val
        table = new
    return table


def target(c: Certificate) -> tuple[Table, list[int]]:
    """Sum over all ordered pairs of Fourier indices, scaled by 2H."""
    n, d = c.n, c.d
    h = 2 ** (d - 1)
    table: Table = defaultdict(int)
    border = [0] * (d + 1)
    border[1] = -h * n * c.scale
    border[3] = -comb(n, 3) * c.energy
    table[3, 3, 3] -= 2 * h * comb(n, 3) * c.energy
    for w, a in enumerate(c.layers):
        x = (1 << w) - 1
        for key, val in characters(n, d, x, x).items():
            table[key] += 2 * h * a * val
    for tr in c.triangles:
        signs = (1, tr.s, tr.t)
        points = (tr.x, tr.y, tr.z)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            u = -h * tr.weight * signs[i] * signs[j]
            first, second = points[i], points[j]
            if second is None:
                raise Invalid("missing second point")
            if first is None:
                poly = characters(n, d, second, 0)
                for k in range(d + 1):
                    border[k] += u * poly[k, 0, 0]
            else:
                for (k, l, m), val in characters(n, d, first, second).items():
                    table[k, l, m] += u * val
                    table[l, k, m] += u * val
    return table, border


def basis(n: int, k: int, l: int, r: int, i: int) -> int:
    """Coefficient of u^k v^l (z-1)^i in the r-th Gram basis polynomial."""
    if i < r:
        return 0
    return (
        (1 << r)
        * comb(n - 2 * r, i - r)
        * comb(n - r - i, k - i)
        * comb(n - r - i, l - i)
    )


def reconstruct(c: Certificate) -> Iterator[Gram]:
    """Match the target at z=1 in increasing orders, for each (k,l)."""
    n, d = c.n, c.d
    table, border = target(c)
    blocks = [
        [[Q() for _ in range(d - r + 1)] for _ in range(d - r + 1)]
        for r in range(d + 1)
    ]
    for k in range(d + 1):
        for l in range(d + 1):
            for i in range(min(k, l) + 1):
                moment = sum(
                    comb(j, i) * table[k, l, j] for j in range(i, min(k, l) + 1)
                )
                known = sum(
                    blocks[r][k - r][l - r] * basis(n, k, l, r, i) for r in range(i)
                )
                blocks[i][k - i][l - i] = Q(moment - known, basis(n, k, l, i, i))
            # Return to ordinary z powers. There must be no unmatched entry.
            for j in range(min(k, l) + 1):
                actual = sum(
                    (-1) ** (i - j)
                    * comb(i, j)
                    * basis(n, k, l, r, i)
                    * blocks[r][k - r][l - r]
                    for i in range(j, min(k, l) + 1)
                    for r in range(i + 1)
                )
                if actual != table[k, l, j]:
                    raise Invalid("unmatched orbit coefficient")
    linear = [Q(value, comb(n, k)) for k, value in enumerate(border)]
    yield [[Q(2**d * c.slack), *linear]] + [
        [a, *row] for a, row in zip(linear, blocks[0])
    ]
    yield from blocks[1:]


def verify_expansion(c: Certificate) -> Q:
    c.validate()
    for rank, gram in enumerate(reconstruct(c)):
        if gram != [list(row) for row in zip(*gram)]:
            raise Invalid("asymmetric Gram matrix")
        while gram:
            pivot = gram[0][0]
            if pivot <= 0:
                raise Invalid(f"Gram block {rank} fails at dimension {len(gram)}")
            gram = [
                [a - row[0] * v / pivot for a, v in zip(row[1:], gram[0][1:])]
                for row in gram[1:]
            ]
    return (
        Q(c.slack, c.scale)
        + sum(Q(a, c.scale) for a in c.layers)
        + sum(Q(t.weight, c.scale) for t in c.triangles)
    )
