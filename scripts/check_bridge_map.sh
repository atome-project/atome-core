#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Mechanically verifies doc/BRIDGE-MAP.md against:
#   1. scripts/check_rocq_assumptions.sh (exact 60/60 theorem bijection)
#   2. rocq/theories/*.v (every cited theorem exists)
#   3. Referenced atome-kernel source modules and layer2_rust/simd_lane harnesses

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

python3 - "${ROOT_DIR}" <<'PY'
import pathlib
import re
import sys

root = pathlib.Path(sys.argv[1])

bridge = (root / "doc" / "BRIDGE-MAP.md").read_text(encoding="utf-8")
assump = (root / "scripts" / "check_rocq_assumptions.sh").read_text(encoding="utf-8")

# 1. Exact theorem bijection with scripts/check_rocq_assumptions.sh
assump_thms = re.findall(r"^Print Assumptions ([A-Za-z0-9_.]+)\.$", assump, flags=re.MULTILINE)
row_re = re.compile(
    r"^\|\s*`([A-Za-z0-9_.]+)`\s*\|\s*`(rocq/theories/[^`]+\.v)`\s*\|",
    flags=re.MULTILINE,
)
bridge_rows = row_re.findall(bridge)
bridge_thms = [t for t, _ in bridge_rows]

errors = []
if len(assump_thms) != 60:
    errors.append(f"check_rocq_assumptions.sh has {len(assump_thms)} theorems (expected 60)")
if set(bridge_thms) != set(assump_thms):
    missing = sorted(set(assump_thms) - set(bridge_thms))
    extra = sorted(set(bridge_thms) - set(assump_thms))
    if missing:
        errors.append(f"BRIDGE-MAP.md missing theorems: {missing}")
    if extra:
        errors.append(f"BRIDGE-MAP.md has un-audited theorems: {extra}")
if len(bridge_thms) != len(set(bridge_thms)):
    errors.append("BRIDGE-MAP.md contains duplicate theorem entries")

# 2. Every cited Rocq theorem exists in its declared rocq/theories/*.v file
for thm, rel_v in bridge_rows:
    vpath = root / rel_v
    if not vpath.is_file():
        errors.append(f"missing Rocq file: {rel_v}")
        continue
    leaf = thm.split(".")[-1]
    text = vpath.read_text(encoding="utf-8")
    if not re.search(rf"\b(?:Lemma|Theorem|Corollary|Proposition)\s+{re.escape(leaf)}\b", text):
        errors.append(f"theorem '{thm}' not found in {rel_v}")

# 3. Referenced Rust kernel files and Layer 2 harnesses exist
local_paths = [
    "crates/atome-kernel/src/atg_dyadic.rs",
    "crates/atome-kernel/src/atg_layout.rs",
    "crates/atome-kernel/src/atg_codec.rs",
    "crates/atome-kernel/src/atg_pav.rs",
    "crates/atome-kernel/src/atg_screen.rs",
    "crates/atome-kernel/src/wilks.rs",
    "crates/atome-kernel/src/bsr.rs",
    "crates/atome-kernel/src/tdma.rs",
    "crates/atome-kernel/src/transpose.rs",
    "crates/atome-kernel/src/prefix.rs",
    "crates/atome-kernel/src/perm.rs",
    "crates/atome-kernel/src/xyz.rs",
    "crates/atome-kernel/src/face_graph.rs",
    "crates/atome-kernel/src/continuum.rs",
    "crates/atome-kernel/src/sparse_adjoint.rs",
    "layer2_rust/simd_lane/src/lib.rs",
]
for rel in local_paths:
    if not (root / rel).is_file():
        errors.append(f"missing local path cited in BRIDGE-MAP.md: {rel}")

local_checks = [
    ("layer2_rust/simd_lane/src/lib.rs", "fn check_simd4_matches_scalar_axpy_f64"),
]
for rel, needle in local_checks:
    p = root / rel
    if p.is_file() and needle not in p.read_text(encoding="utf-8"):
        errors.append(f"missing identifier '{needle}' in {rel}")

if errors:
    for e in errors:
        print(f"FAIL: {e}", file=sys.stderr)
    sys.exit(1)

print(
    f"PASS: BRIDGE-MAP.md verified "
    f"({len(bridge_thms)}/60 Rocq theorems, {len(local_paths)} local files, "
    f"{len(local_checks)} local harnesses)"
)
PY
