"""Cross-check positivity on paired differences with integer arithmetic."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import comb, perm

from cases import Case, Certificate, D, require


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
    n = c.case.n
    indices = ([-1] if r == 0 else []) + [k for k in c.case.levels if k >= r]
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
    if not r:
        goal = Probe(
            0, tuple(n if k == 1 else int(c.case.slice and k == 0) for k in indices)
        )
        add(h, h, c.slack)
        add(goal, h, -c.scale)
        for cond in c.conditions:
            add(point((1 << cond.order) - 1), h, cond.value)
    for w, weight in enumerate(c.layers):
        x = point((1 << w) - 1)
        add(x, x, weight)
    for tr in c.triangles:
        xyz = (point(tr.x), point(tr.y), point(tr.z))
        signs = (1, tr.s, tr.t)
        for i in range(3):
            for j in range(i):
                add(xyz[i], xyz[j], -tr.weight * signs[i] * signs[j])
    for cut in c.fourier:
        order = cut.order
        mask = (1 << order) - 1
        m = Probe(mask, tuple(64 * int(k == order) for k in indices))
        add(m, m, -cut.value)
        if order in (3, 7):
            add(m, point(mask), -cut.value)
        else:
            add(m, point(((1 << n) - 1) ^ mask), cut.value)
    for cut in c.differences:
        order = cut.order
        if r > order:
            continue
        values = []
        for k in indices:
            if k < order:
                values.append(0)
            else:
                sign = -1 if order == 5 and (k - order) % 2 else 1
                values.append(
                    sign * (1 << (order - 1)) * comb(n - order - r, k - order)
                )
        delta = Probe((1 << order) - 1, tuple(values))
        add(delta, delta, -cut.value)
        add(delta, h, -cut.value)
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


def probe(c: Certificate) -> Fraction:
    c.validate()
    for r in range(D + 1):
        check_minors(block(c, r))
    # Independently total the cost at the specified layer values.
    total = Fraction(c.slack + sum(c.layers) + sum(t.weight for t in c.triangles))
    for w in c.conditions:
        if w.order == 0:
            total -= w.value
        elif w.order == 1 and c.case is Case.TWO_SINGLES:
            total += w.value * Fraction(12, 16)
        elif w.order == 2 and c.case in (Case.NEGATIVE_PAIR, Case.SLICE_NEGATIVE_PAIR):
            total += w.value * Fraction(comb(c.case.n, 2) - 2, comb(c.case.n, 2))
        else:
            total += w.value
    return total / c.scale
