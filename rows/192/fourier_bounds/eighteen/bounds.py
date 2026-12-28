"""Exact inputs for two permutation-invariant quadratic forms."""

from __future__ import annotations

import json
from dataclasses import dataclass
from enum import Enum
from fractions import Fraction
from pathlib import Path

N = 18
ROOT = Path(__file__).resolve().with_name("certificates")


class Invalid(ValueError):
    """A certificate or a proof obligation failed."""


def require(value: bool, reason: str) -> None:
    if not value:
        raise Invalid(reason)


def integer(raw: object) -> int:
    if type(raw) is not int:
        raise Invalid("expected integer")
    return raw


def array(raw: object) -> list[object]:
    if not isinstance(raw, list):
        raise Invalid("expected list")
    return raw


def unique(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate key")
    return result


class Degree(Enum):
    SIX = 6
    NINE = 9

    @property
    def levels(self) -> tuple[int, ...]:
        if self is Degree.NINE:
            return tuple(range(1, 10, 2))
        return tuple(range(7))

    @property
    def step(self) -> Fraction:
        return Fraction(2, 1 << (self.value - 1))

    def read(self, folder: Path = ROOT) -> Certificate:
        path = folder / f"degree_{self.value}.json"
        data = json.loads(path.read_bytes(), object_pairs_hook=unique)
        fields = {
            "n",
            "degree",
            "scale",
            "upper",
            "layers",
            "triangles",
            "integer_weights",
        }
        require(isinstance(data, dict) and set(data) == fields, "certificate fields")
        require(integer(data["n"]) == N, "wrong dimension")
        require(integer(data["degree"]) == self.value, "wrong degree")
        result = Certificate(
            self,
            integer(data["scale"]),
            integer(data["upper"]),
            tuple(map(integer, array(data["layers"]))),
            tuple(map(Triangle.parse, array(data["triangles"]))),
            Weights.parse(data["integer_weights"]),
        )
        result.validate()
        return result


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
class Weights:
    triple: int
    sextuple: int
    pair: int
    neighbors: int

    @classmethod
    def parse(cls, raw: object) -> Weights:
        names = ("triple", "sextuple", "pair", "neighbors")
        if not isinstance(raw, dict) or set(raw) != set(names):
            raise Invalid("integer weight fields")
        return cls(*(integer(raw[name]) for name in names))


@dataclass(frozen=True)
class Certificate:
    degree: Degree
    scale: int
    upper: int
    layers: tuple[int, ...]
    triangles: tuple[Triangle, ...]
    weights: Weights

    def validate(self) -> None:
        require(self.scale > 0 and len(self.layers) == N // 2 + 1, "scale or layers")
        for tr in self.triangles:
            require(tr.weight >= 0 and tr.s in (-1, 1) and tr.t in (-1, 1), "triangle")
            for mask in (tr.x, tr.y, tr.z):
                require(mask is None or 0 <= mask < 1 << N, "input mask")
        w = self.weights
        require(
            min(w.triple, w.sextuple, w.pair, w.neighbors) >= 0, "negative multiplier"
        )
        if self.degree is Degree.NINE:
            require(w == Weights(0, 0, 0, 0), "degree-six integrality unavailable")

    @property
    def bound(self) -> Fraction:
        return Fraction(self.upper, self.scale)

    @property
    def rounded(self) -> Fraction:
        return (self.bound // self.degree.step) * self.degree.step
