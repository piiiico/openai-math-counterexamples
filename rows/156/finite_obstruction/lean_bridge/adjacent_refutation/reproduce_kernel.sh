#!/usr/bin/env bash
# Alexander Richard Towell, with OpenAI Codex assistance. MIT.
# Run after installing the pinned Lean toolchain and caching the Lake packages.
set -euo pipefail
packet_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
bridge_dir=$(cd -- "$packet_dir/../lean" && pwd)
lean_env_dir=${FAMILY156_LEAN_ENV:-$bridge_dir}
build_dir=$(mktemp -d)
trap 'rm -r -- "$build_dir"' EXIT

cd -- "$packet_dir"
python3 generate_lean.py "$build_dir"

python3 - "$bridge_dir" "$lean_env_dir" <<'PYTHON'
import json
from pathlib import Path
import sys


def pins(path):
    toolchain = (path / "lean-toolchain").read_text().strip()
    packages = json.loads((path / "lake-manifest.json").read_text())["packages"]
    mathlib = next(package["rev"] for package in packages if package["name"] == "mathlib")
    return toolchain, mathlib


expected, actual = map(pins, map(Path, sys.argv[1:]))
if expected != actual:
    sys.exit(f"Pinned Lean and Mathlib differ. Expected {expected}, received {actual}.")
PYTHON

cd -- "$lean_env_dir"
lean_path=$(lake env printenv LEAN_PATH)
lean_binary=$(lake env which lean)
export LEAN_PATH="$build_dir:$lean_path"
build() {
    "$lean_binary" --root="$2" -j "${3:-2}" -DwarningAsError=true -o "$build_dir/$1.olean" "$2/$1.lean"
}

build Family156Bridge "$bridge_dir"
for module in Normalize CycleMask AttachCycle CycleNormal SourceClauses RupCompute RupSound BindClauses; do
    build "$module" "$packet_dir/lean"
done
build ReducedCertificateData "$build_dir"
build ReducedBindingData "$build_dir"
build ReducedTrace "$packet_dir/lean"
for chunk in 0 1 2 3 4 5; do
    build "ReducedBaseChecks$chunk" "$build_dir" 1
done
build ReducedBaseChecks "$build_dir" 1
build ReducedBase "$packet_dir/lean"
build Family156Kernel "$packet_dir/lean"
"$lean_binary" --root="$packet_dir/lean" -j 2 -DwarningAsError=true "$packet_dir/lean/KernelControls.lean"
