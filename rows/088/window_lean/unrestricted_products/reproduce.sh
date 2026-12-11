#!/usr/bin/env bash
# Alexander Richard Towell, with OpenAI Codex assistance. MIT.
set -euo pipefail

packet=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
parent=$(cd -- "$packet/../lean" && pwd)
lake_env=${FAMILY088_LEAN_ENV:-$parent}
build_dir=$(mktemp -d)
trap 'rm -r -- "$build_dir"' EXIT

python3 - "$parent" "$lake_env" <<'PYTHON'
import json
from pathlib import Path
import sys


def pins(directory):
    path = Path(directory)
    toolchain = (path / "lean-toolchain").read_text().strip()
    manifest = json.loads((path / "lake-manifest.json").read_text())
    return toolchain, {entry["name"]: entry["rev"] for entry in manifest["packages"]}


expected_toolchain, expected = pins(sys.argv[1])
actual_toolchain, actual = pins(sys.argv[2])
if expected_toolchain != actual_toolchain or any(actual.get(name) != rev for name, rev in expected.items()):
    sys.exit("The Lake environment differs from the pinned Lean or package revisions.")
PYTHON

cd -- "$lake_env"
lean_binary=$(lake env which lean)
lean_path=$(lake env printenv LEAN_PATH)
export LEAN_PATH="$build_dir:$lean_path"

build() {
    "$lean_binary" --root="$2" -j 2 -DwarningAsError=true -o "$build_dir/$1.olean" "$2/$1.lean"
}

for m in WindowPeriodicity ConcreteCertificate CappedValue; do
    build "$m" "$parent"
done
for m in FactorBound UnrestrictedProducts; do
    build "$m" "$packet/lean"
done
"$lean_binary" --root="$packet/lean" -j 2 -DwarningAsError=true "$packet/lean/ProductControls.lean"
echo 'RESULT: unrestricted maximum, period and seven controls verified'
