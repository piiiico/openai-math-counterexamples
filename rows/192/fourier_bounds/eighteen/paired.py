"""Cross-check positivity on paired differences with integer arithmetic."""

from __future__ import annotations

from dataclasses import dataclass
from math import comb, perm

from bounds import Certificate, Degree, N, require


@dataclass(frozen=True)
class Probe:
    mask: int
    values: tuple[int, ...]


def elementary(size: int, degree: int, negatives: int) -> int:
    return sum(
        (-1 if j % 2 else 1) * comb(negatives, j) * comb(size - negatives, degree - j)
        for j in range(degree + 1)
    )


def pairing(n: int, r: int, a: int, b: int) -> int:
    """Signed count of ordered 2r-tuples separated by both supports."""
    same_in = (a & b).bit_count()
    same_out = n - (a | b).bit_count()
    left, right = (a & ~b).bit_count(), (b & ~a).bit_count()
    return (1 << r) * sum(
        (-1 if (r - j) % 2 else 1)
        * comb(r, j)
        * perm(same_in, j)
        * perm(same_out, j)
        * perm(left, r - j)
        * perm(right, r - j)
        for j in range(r + 1)
    )


def block(c: Certificate, r: int) -> list[list[int]]:
    """Matrix of 2 (n)_{2r} Q evaluated on rank-r paired differences."""
    n = N
    indices = ([-1] if r == 0 else []) + [k for k in c.degree.levels if k >= r]
    a = [[0 for _ in indices] for _ in indices]

    def homogeneous() -> Probe:
        return Probe(0, tuple(int(k == -1) for k in indices))

    def point(mask: int | None) -> Probe:
        if mask is None:
            return homogeneous()
        w = mask.bit_count()
        return Probe(
            mask,
            tuple(
                (-2) ** r * elementary(n - 2 * r, k - r, w - r)
                if k >= r and r <= w <= n - r
                else 0
                for k in indices
            ),
        )

    def add(x: Probe, y: Probe, weight: int) -> None:
        amount = weight * pairing(n, r, x.mask, y.mask)
        if not amount:
            return
        for i, u in enumerate(x.values):
            for j, v in enumerate(y.values):
                a[i][j] += amount * u * v
                a[j][i] += amount * u * v

    h = homogeneous()
    if r == 0:
        goal = Probe(0, tuple(n * int(k == 1) for k in indices))
        add(h, h, c.upper)
        add(h, goal, -c.scale)
    for w, weight in enumerate(c.layers):
        v = point((1 << w) - 1)
        add(v, v, weight)
        add(h, h, -weight)
    for tr in c.triangles:
        x, y, z = point(tr.x), point(tr.y), point(tr.z)
        add(h, h, -tr.weight)
        add(y, z, -tr.weight * tr.s * tr.t)
        add(x, z, -tr.weight * tr.t)
        add(x, y, -tr.weight * tr.s)

    def linear(x: Probe, shift: int, sign: int = 0) -> Probe:
        """x + shift u + sign v_x, with the common support of x."""
        v = point(x.mask)
        # The vector h vanishes at positive rank. At rank zero the
        # common support factor is 1, including on the u coordinate.
        return Probe(
            x.mask,
            tuple(
                p + shift * q + sign * t
                for p, q, t in zip(x.values, h.values, v.values, strict=True)
            ),
        )

    if c.degree is Degree.SIX:
        t = Probe(7, tuple(32 * int(k == 3) for k in indices))
        s = Probe(63, tuple(32 * int(k == 6) for k in indices))
        add(t, linear(t, 1), -c.weights.triple)
        add(s, linear(s, 0, -1), -c.weights.sextuple)
        p = Probe(3, tuple(32 * (n - 2 - r) * int(k == 3) for k in indices))
        add(linear(p, 2), linear(p, 4), -c.weights.pair)
        j = Probe(
            15,
            tuple(
                32 * ((4 - r) * int(k == 3) + (n - 4 - r) * int(k == 5))
                for k in indices
            ),
        )
        add(linear(j, 1), linear(j, 1, -1), -c.weights.neighbors)
    # Average the polynomial over f(x) and -f(-x).
    for i, k in enumerate(indices):
        for j_idx, l in enumerate(indices):
            if (k + l) % 2:
                a[i][j_idx] = 0
    return a


def check_minors(a: list[list[int]]) -> None:
    """Use exact Bareiss elimination for Sylvester's criterion."""
    previous = 1
    for k, row in enumerate(a):
        require(row[k] > 0, "nonpositive probe minor")
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                value = row[k] * a[i][j] - a[i][k] * row[j]
                a[i][j], remainder = divmod(value, previous)
                require(remainder == 0, "non-exact Bareiss division")
        previous = row[k]


def probe(c: Certificate) -> list[list[list[int]]]:
    c.validate()
    blocks = [block(c, r) for r in range(c.degree.value + 1)]
    for matrix in blocks:
        check_minors([row.copy() for row in matrix])
    return blocks
