"""Cases for the degree-seven estimates on sixteen to eighteen signs."""

from __future__ import annotations

import json
from dataclasses import dataclass
from enum import Enum
from fractions import Fraction as Q
from math import comb
from pathlib import Path

D = 7
LIMIT = Q(170, 64)
ROOT = Path(__file__).resolve().with_name("certificates")


class Invalid(ValueError):
    """Malformed input, invalid sign or failed bound."""


def require(value: bool, reason: str) -> None:
    if not value:
        raise Invalid(reason)


@dataclass(frozen=True)
class Assumption:
    layer: int
    value: Q
    upper_only: bool = False


class Case(Enum):
    POSITIVE_PAIRS = "positive_pairs"
    NEGATIVE_PAIR = "negative_pair"
    TWO_SINGLES = "two_singles"
    SLICE_POSITIVE_PAIRS = "slice_positive_pairs"
    SLICE_NEGATIVE_PAIR = "slice_negative_pair"
    ODD_17 = "odd_17"
    ODD_18 = "odd_18"

    @property
    def slice(self) -> bool:
        return self in (Case.SLICE_POSITIVE_PAIRS, Case.SLICE_NEGATIVE_PAIR)

    @property
    def n(self) -> int:
        if self is Case.ODD_17:
            return 17
        if self is Case.ODD_18:
            return 18
        return 15 if self.slice else 16

    @property
    def threshold(self) -> Q:
        if self is Case.ODD_17:
            return Q(87, 32)
        if self is Case.ODD_18:
            return Q(89, 32)
        return LIMIT

    @property
    def levels(self) -> tuple[int, ...]:
        return tuple(range(D + 1)) if self.slice else tuple(range(1, D + 1, 2))

    @property
    def assumptions(self) -> tuple[Assumption, ...]:
        if self.n > 16:
            return ()
        first = Assumption(0, Q(-1))
        if self is Case.TWO_SINGLES:
            return first, Assumption(1, Q(1) - Q(4, self.n), True)
        ends = (first, Assumption(15, Q(1))) if self.slice else (first,)
        negative = self in (Case.NEGATIVE_PAIR, Case.SLICE_NEGATIVE_PAIR)
        last = (
            Assumption(2, Q(1) - Q(2, comb(self.n, 2)), True)
            if negative
            else Assumption(2, Q(1))
        )
        return *ends, Assumption(1, Q(1)), last

    def read(self, directory: Path = ROOT) -> Certificate:
        data = json.loads(
            (directory / (self.value + ".json")).read_bytes(), object_pairs_hook=unique
        )
        fields = {
            "n",
            "scale",
            "slack",
            "layers",
            "conditions",
            "fourier",
            "differences",
            "triangles",
        }
        require(isinstance(data, dict) and set(data) == fields, "certificate fields")
        require(integer(data["n"]) == self.n, "case dimension")
        result = Certificate(
            self,
            integer(data["scale"]),
            integer(data["slack"]),
            tuple(map(integer, array(data["layers"]))),
            tuple(map(Weight.parse, array(data["conditions"]))),
            tuple(map(Weight.parse, array(data["fourier"]))),
            tuple(map(Weight.parse, array(data["differences"]))),
            tuple(map(Triangle.parse, array(data["triangles"]))),
        )
        result.validate()
        return result


def integer(value: object) -> int:
    if type(value) is not int:
        raise Invalid("expected integer")
    return value


def array(value: object) -> list[object]:
    if not isinstance(value, list):
        raise Invalid("expected list")
    return value


def unique(pairs: list[tuple[str, object]]) -> dict[str, object]:
    data = dict(pairs)
    require(len(data) == len(pairs), "duplicate field")
    return data


@dataclass(frozen=True)
class Weight:
    order: int
    value: int

    @classmethod
    def parse(cls, raw: object) -> Weight:
        order, value = array(raw)
        return cls(integer(order), integer(value))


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
        x, y, z, s, t, weight = array(raw)
        return cls(
            None if x is None else integer(x),
            integer(y),
            integer(z),
            integer(s),
            integer(t),
            integer(weight),
        )


@dataclass(frozen=True)
class Certificate:
    case: Case
    scale: int
    slack: int
    layers: tuple[int, ...]
    conditions: tuple[Weight, ...]
    fourier: tuple[Weight, ...]
    differences: tuple[Weight, ...]
    triangles: tuple[Triangle, ...]

    def validate(self) -> None:
        n = self.case.n
        require(self.scale > 0 and len(self.layers) == n + 1, "scale or layers")
        for w, rule in zip(self.conditions, self.case.assumptions, strict=True):
            require(w.order == rule.layer, "condition applies to wrong layer")
            require(not rule.upper_only or w.value >= 0, "wrong inequality orientation")
        for c in self.fourier:
            require(c.order in (2, 3, 6, 7) and c.value >= 0, "Fourier inequality")
        for c in self.differences:
            require(c.order in (4, 5) and c.value >= 0, "finite difference inequality")
        for tr in self.triangles:
            require(
                tr.weight >= 0 and tr.s in (-1, 1) and tr.t in (-1, 1), "triangle signs"
            )
            for point in (tr.x, tr.y, tr.z):
                require(point is None or 0 <= point < 1 << n, "input mask")

    def upper_bound(self) -> Q:
        self.validate()
        result = Q(
            self.slack + sum(self.layers) + sum(t.weight for t in self.triangles)
        )
        for w, rule in zip(self.conditions, self.case.assumptions, strict=True):
            result += w.value * rule.value
        return result / self.scale
