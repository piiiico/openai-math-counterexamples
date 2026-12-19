from copy import deepcopy
import hashlib
from itertools import combinations
import json

import pytest

from hints import InvalidTrace, replay_hints, trace_proof
from replay import (
    CYCLE,
    EXPORT,
    OUTSIDE,
    PACKET,
    SOURCE_SHA256,
    design_from_cycle,
    normalized_formula,
    replay,
    trim_trace,
    verify_classification,
)


@pytest.fixture
def export():
    return json.loads(EXPORT.read_text())


@pytest.fixture
def certificate():
    return json.loads((PACKET / "certificate.json").read_text())


def test_exact_source_and_cycle():
    assert hashlib.sha256(EXPORT.read_bytes()).hexdigest() == SOURCE_SHA256
    assert verify_classification() == 12
    design = design_from_cycle(CYCLE)
    assert len(design) == 10
    assert all(sum(set(pair).issubset(t) for t in design) == 2
               for pair in combinations(OUTSIDE, 2))


def test_trim_remaps_base_and_derived_clauses():
    clauses = [[3], [1], [-1], [2]]
    steps = trace_proof(3, clauses, [[-2], []])
    certificate = trim_trace(clauses, steps)
    base = [clauses[i - 1] for i in certificate["base_indices"]]
    assert replay_hints(3, base, certificate["steps"])
    assert len(base) < len(clauses)


def test_trim_rejects_forward_reference_and_missing_empty():
    with pytest.raises(InvalidTrace, match="forward reference"):
        trim_trace([[1]], [[[], [2]]])
    with pytest.raises(InvalidTrace, match="missing empty"):
        trim_trace([[1]], [[[2], [1]]])


def test_concrete_replay_and_mutations(export, certificate):
    assert replay(export, certificate) == (1126, 130)
    with pytest.raises(InvalidTrace, match="contradiction"):
        replay(export, certificate, negative=True)
    invalid = deepcopy(certificate)
    invalid["base_indices"].append(invalid["base_indices"][-1])
    with pytest.raises(InvalidTrace, match="base indices"):
        replay(export, invalid)


def test_source_nonempty_clause_guard(export):
    export["clauses"][-1].pop()
    with pytest.raises(ValueError, match="source nonempty clause"):
        normalized_formula(export)


def test_cli_accepts_certificate_and_rejects_damaged_one(monkeypatch, capsys):
    from replay import main

    monkeypatch.setattr("sys.argv", ["replay"])
    main()
    assert "130 RUP additions" in capsys.readouterr().out

    monkeypatch.setattr("sys.argv", ["replay", "--negative-control"])
    with pytest.raises(SystemExit) as failure:
        main()
    assert failure.value.code == 1
    assert capsys.readouterr().err.startswith("REJECTED:")


def test_lean_generator_covers_normalization_units(export, certificate):
    from collections import Counter

    from generate_lean import justification

    clauses = normalized_formula(export)
    normalized_ids = [i for i in certificate["base_indices"] if i >= len(export["clauses"])]
    rules = [justification(clauses[i - 1], export["variables"]) for i in normalized_ids]
    assert Counter(rule.split()[0] for rule in rules) == {
        ".root": 1,
        ".neighbor": 1,
        ".link": 10,
        ".opposite": 10,
    }


def test_lean_generator_rejects_an_unrecognized_unit(export):
    from generate_lean import justification

    with pytest.raises(ValueError, match="unexpected normalization unit"):
        justification([1], export["variables"])


def test_lean_generator_cli_writes_both_datasets(tmp_path, monkeypatch):
    from generate_lean import main

    monkeypatch.setattr("sys.argv", ["generate_lean", str(tmp_path)])
    main()
    proof = (tmp_path / "ReducedCertificateData.lean").read_text()
    binding = (tmp_path / "ReducedBindingData.lean").read_text()
    assert "def baseSize : Nat := 1126" in proof
    assert "def stepCount : Nat := 130" in proof
    assert "def baseRulesTrie : BinTrie (Justification)" in binding
    for chunk in range(6):
        assert (tmp_path / f"ReducedBaseChecks{chunk}.lean").exists()
    original_hashes = [hashlib.sha256(path.read_bytes()).digest() for path in sorted(tmp_path.iterdir())]
    main()
    assert original_hashes == [
        hashlib.sha256(path.read_bytes()).digest() for path in sorted(tmp_path.iterdir())
    ]
