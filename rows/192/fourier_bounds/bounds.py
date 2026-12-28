"""Exact replay of permutation-invariant quadratic bounds on a Boolean cube.

See PROOF.md for the reduction. Integers in each certificate share one
positive scale. A null point denotes the constant sign +1, including in
the homogeneous row of a quadratic form. Bit i set means coordinate i is -1.
"""

from __future__ import annotations

import json
from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import comb, perm
from pathlib import Path


class Invalid(ValueError):
    """The input is malformed or fails a mathematical check."""


def require(ok: bool, reason: str) -> None:
    if not ok:
        raise Invalid(reason)


def integer(x: object) -> int:
    if type(x) is not int:
        raise Invalid("expected an integer")
    return x


def unique_fields(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result = dict(pairs)
    require(len(result) == len(pairs), "repeated JSON key")
    return result


def array(x: object) -> list[object]:
    if not isinstance(x, list):
        raise Invalid("expected an array")
    return x


@dataclass(frozen=True)
class Triangle:
    x: int | None
    y: int
    z: int
    s: int
    t: int
    weight: int

    @classmethod
    def parse(cls, raw: object) -> Triangle:
        row = array(raw)
        require(len(row) == 6, "triangle length")
        x, y, z, s, t, weight = row
        return cls(
            None if x is None else integer(x),
            integer(y),
            integer(z),
            integer(s),
            integer(t),
            integer(weight),
        )

    def edges(self) -> Iterator[tuple[int | None, int, int]]:
        yield self.x, self.y, self.s
        yield self.x, self.z, self.t
        yield self.y, self.z, self.s * self.t


@dataclass(frozen=True)
class Certificate:
    n: int
    d: int
    scale: int
    slack: int
    layers: tuple[int, ...]
    energy: int
    triangles: tuple[Triangle, ...]

    @classmethod
    def load(cls, path: Path) -> Certificate:
        data = json.loads(path.read_bytes(), object_pairs_hook=unique_fields)
        fields = {"n", "d", "scale", "slack", "layers", "energy", "triangles"}
        require(isinstance(data, dict) and set(data) == fields, "certificate fields")
        return cls(
            integer(data["n"]),
            integer(data["d"]),
            integer(data["scale"]),
            integer(data["slack"]),
            tuple(map(integer, array(data["layers"]))),
            integer(data["energy"]),
            tuple(map(Triangle.parse, array(data["triangles"]))),
        )

    def validate(self) -> None:
        require(3 <= self.d <= self.n // 2 and self.n <= 32, "cube parameters")
        require(
            self.scale > 0 and len(self.layers) == self.n + 1, "scale or layer count"
        )
        require(self.energy >= 0, "negative energy multiplier")
        for tri in self.triangles:
            require(tri.weight >= 0, "negative triangle multiplier")
            require(tri.s in (-1, 1) and tri.t in (-1, 1), "triangle signs")
            for v in (tri.x, tri.y, tri.z):
                require(v is None or 0 <= v < 1 << self.n, "mask outside cube")


@cache
def krawtchouk(n: int, k: int, w: int) -> int:
    return sum(
        (-1 if j % 2 else 1) * comb(w, j) * comb(n - w, k - j) for j in range(k + 1)
    )


def multiplier(n: int, r: int, x: int, y: int) -> int:
    """Falling factorial (n)_{2r} times the paired-difference average divided by 2^r."""
    a, b = (x & y).bit_count(), (x & ~y).bit_count()
    c, e = (y & ~x).bit_count(), n - (x | y).bit_count()
    return (1 << (2 * r)) * sum(
        (-1 if (r - j) % 2 else 1)
        * comb(r, j)
        * perm(a, j)
        * perm(e, j)
        * perm(b, r - j)
        * perm(c, r - j)
        for j in range(r + 1)
    )


def block(cert: Certificate, r: int) -> list[list[int]]:
    """Evaluate the rank-r probe. Clear denominators by 2 (n)_{2r} H."""
    n, d = cert.n, cert.d
    h = 1 << (d - 1)
    norm = perm(n, 2 * r) * h
    size = d - r + 1 + int(r == 0)
    matrix = [[0] * size for _ in range(size)]
    vectors = {
        w: [krawtchouk(n - 2 * r, k - r, w - r) for k in range(r, d + 1)]
        for w in range(r, n - r + 1)
    }
    if r == 0:
        for v in vectors.values():
            v.insert(0, 0)
        matrix[0][0] = 2 * norm * cert.slack
        matrix[0][2] = matrix[2][0] = -norm * n * cert.scale
        matrix[0][4] = matrix[4][0] = -cert.energy * comb(n, 3)
    if r <= 3:
        i = 3 - r + int(r == 0)
        matrix[i][i] -= 2 * norm * cert.energy * comb(n - 2 * r, 3 - r)

    def add(x: int | None, y: int, weight: int) -> None:
        right = vectors.get(y.bit_count())
        if right is None or not weight:
            return
        if x is None:
            if r == 0:
                for i, a in enumerate(right):
                    matrix[0][i] += norm * weight * a
                    matrix[i][0] += norm * weight * a
            return
        left = vectors.get(x.bit_count())
        if left is None:
            return
        factor = h * weight * multiplier(n, r, x, y)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                matrix[i][j] += factor * a * b
                matrix[j][i] += factor * a * b

    for w, weight in enumerate(cert.layers):
        point = (1 << w) - 1
        add(point, point, weight)
    for tri in cert.triangles:
        for x, y, sign in tri.edges():
            add(x, y, -tri.weight * sign)
    return matrix


def positive(matrix: list[list[int]]) -> bool:
    """Sylvester's criterion via fraction-free elimination on a symmetric matrix."""
    a = [row.copy() for row in matrix]
    previous = 1
    for k, row in enumerate(a):
        pivot = row[k]
        if pivot <= 0:
            return False
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j], remainder = divmod(
                    pivot * a[i][j] - a[i][k] * row[j], previous
                )
                require(remainder == 0, "non-exact division")
        previous = pivot
    return True


def verify(cert: Certificate) -> Fraction:
    cert.validate()
    for r in range(cert.d + 1):
        require(positive(block(cert, r)), f"nonpositive minor at rank {r}")
    total = cert.slack + sum(cert.layers) + sum(tri.weight for tri in cert.triangles)
    return Fraction(total, cert.scale)
