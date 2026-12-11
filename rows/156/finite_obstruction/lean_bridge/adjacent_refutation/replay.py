"""Replay the smaller Family 156 RUP certificate under explicit normalization."""

import argparse
import hashlib
from itertools import combinations, permutations, product
import json
from pathlib import Path

from hints import InvalidTrace, replay_hints, trace_proof

PACKET = Path(__file__).resolve().parent
EXPORT = PACKET.parent / "lean-export.json"
SOURCE_SHA256 = "e4eb00d5b65fab7618e987168ba54e7d4945e6b14a8e019a6fd188de3f45d7c2"
ROOT = (0, 1, 2, 3)
NEIGHBOR = (0, 1, 2, 4)
OUTSIDE = tuple(range(4, 10))
CYCLE = (5, 6, 8, 9, 7)


def design_from_cycle(cycle):
    """Use the link at 4 and choose the complementary triples elsewhere."""
    edges = {frozenset((a, b)) for a, b in zip(cycle, cycle[1:] + cycle[:1])}
    outside = set(OUTSIDE)
    return frozenset(
        triple for triple in combinations(OUTSIDE, 3)
        if (frozenset(set(triple) - {4}) in edges if 4 in triple
            else frozenset(outside - set(triple) - {4}) not in edges)
    )


def verify_classification():
    """Compare every complement-compatible pattern with the orbit of one cycle."""
    triples = [triple for triple in combinations(OUTSIDE, 3) if 4 in triple]
    opposite_pairs = [(a, tuple(sorted(set(OUTSIDE) - set(a)))) for a in triples]
    pairs = [set(pair) for pair in combinations(OUTSIDE, 2)]
    admissible = set()
    for selected in product(*opposite_pairs):
        if all(sum(pair.issubset(t) for t in selected) == 2 for pair in pairs):
            admissible.add(frozenset(selected))
    orbit = {design_from_cycle(order) for order in permutations(CYCLE)}
    if orbit != admissible or len(orbit) != 12:
        raise ValueError("cycles do not describe the complete complement pattern set")
    return len(orbit)


def normalized_formula(export):
    """Replace the nonempty disjunction with units implied by the normal form."""
    variables = {
        (entry["kind"], tuple(entry["labels"])): i
        for i, entry in enumerate(export["variables"], 1)
    }
    if len(variables) != 330:
        raise ValueError("expected 330 distinct variables")
    clauses = export["clauses"]
    tetrahedron_vars = {i for (kind, _), i in variables.items() if kind == "tetrahedron"}
    if len(clauses) != 30361 or len(tetrahedron_vars) != 210 or set(clauses[-1]) != tetrahedron_vars:
        raise ValueError("source nonempty clause does not match the tetrahedron variables")
    design = design_from_cycle(CYCLE)
    units = [[variables["tetrahedron", ROOT]]]
    units.extend(
        [idx if triangle in design else -idx]
        for (kind, triangle), idx in variables.items()
        if kind == "triangle" and set(triangle).issubset(OUTSIDE)
    )
    units.append([variables["tetrahedron", NEIGHBOR]])
    return [*clauses[:-1], *units]


def trim_trace(clauses, steps):
    """Keep only clauses cited transitively from the final empty addition."""
    count = len(clauses)
    if not steps or steps[-1][0]:
        raise InvalidTrace("missing empty conclusion")
    used = {count + len(steps)}
    pending = list(used)
    while pending:
        index = pending.pop()
        if index <= count:
            continue
        for hint in steps[index - count - 1][1]:
            if type(hint) is not int or not 1 <= hint < index:
                raise InvalidTrace("invalid or forward reference")
            if hint not in used:
                used.add(hint)
                pending.append(hint)
    indices = sorted(used)
    mapping = {old: new for new, old in enumerate(indices, 1)}
    return {
        "base_indices": [i for i in indices if i <= count],
        "steps": [
            [steps[i - count - 1][0], [mapping[h] for h in steps[i - count - 1][1]]]
            for i in indices if i > count
        ],
    }


def replay(export, certificate, *, negative=False):
    clauses = normalized_formula(export)
    indices = certificate["base_indices"]
    if (
        any(type(i) is not int or not 1 <= i <= len(clauses) for i in indices)
        or indices != sorted(set(indices))
    ):
        raise InvalidTrace("invalid or duplicate base indices")
    base = [clauses[i - 1] for i in indices]
    steps = certificate["steps"]
    if negative:
        steps = [*steps[:-1], [[], []]]
    replay_hints(len(export["variables"]), base, steps)
    # A distinct propagation engine checks the same additions without the supplied hints.
    trace_proof(len(export["variables"]), base, [clause for clause, _ in steps])
    return len(base), len(steps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative-control", action="store_true")
    args = parser.parse_args()
    source = EXPORT.read_bytes()
    if hashlib.sha256(source).hexdigest() != SOURCE_SHA256:
        parser.exit(1, "source export hash mismatch\n")
    patterns = verify_classification()
    try:
        clauses, additions = replay(
            json.loads(source), json.loads((PACKET / "certificate.json").read_text()),
            negative=args.negative_control,
        )
    except InvalidTrace as error:
        parser.exit(1, f"REJECTED: {error}\n")
    print(f"RESULT: {patterns} complement patterns, {clauses} base clauses, {additions} RUP additions")


if __name__ == "__main__":
    main()
