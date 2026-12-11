"""Regenerate the untrusted proof with the pinned python-sat CaDiCaL build."""

import argparse
import json
from pathlib import Path

from pysat.solvers import Solver

from hints import InvalidTrace, trace_proof
from replay import EXPORT, normalized_formula, replay, trim_trace


def generate(export):
    clauses = normalized_formula(export)
    with Solver(name="cadical195", bootstrap_with=clauses, with_proof=True) as solver:
        if solver.solve() is not False:
            raise InvalidTrace("solver did not return an UNSAT candidate")
        lines = solver.get_proof()
    if not lines:
        raise InvalidTrace("missing proof")
    proof = []
    for line in lines:
        fields = line.split()
        if fields[0] == "d":
            # Every retained addition is subsequently checked as RUP.
            continue
        literals = list(map(int, fields))
        if literals[-1] != 0:
            raise InvalidTrace("unterminated proof clause")
        proof.append(literals[:-1])
    if not proof or proof[-1]:
        proof.append([])
    certificate = trim_trace(clauses, trace_proof(len(export["variables"]), clauses, proof))
    replay(export, certificate)
    return certificate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    certificate = generate(json.loads(EXPORT.read_text()))
    with args.output.open("x") as stream:
        stream.write(json.dumps(certificate, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
