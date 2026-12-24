#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Locks the exact uncommented `#[trusted]` attribute count across atome-core:
#   - 0 inside published crates/
#   - 10 inside isolated layer2_rust/simd_lane/src/lib.rs (2 leaf impls x 5 FP ops)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

python3 - "${ROOT_DIR}" <<'PY'
import pathlib
import re
import sys

root = pathlib.Path(sys.argv[1])
trusted_re = re.compile(r"#\[\s*trusted\s*\]")

def strip_rust_comments_and_strings(src: str) -> str:
    out = []
    i = 0
    n = len(src)
    block = 0
    while i < n:
        ch = src[i]
        nxt = src[i + 1] if i + 1 < n else ""
        if block > 0:
            if ch == "/" and nxt == "*":
                block += 1
                i += 2
            elif ch == "*" and nxt == "/":
                block -= 1
                i += 2
            else:
                if ch == "\n":
                    out.append("\n")
                i += 1
        elif ch == "/" and nxt == "/":
            while i < n and src[i] != "\n":
                i += 1
        elif ch == "/" and nxt == "*":
            block = 1
            i += 2
        elif ch == '"':
            i += 1
            while i < n:
                if src[i] == "\\":
                    i += 2
                elif src[i] == '"':
                    i += 1
                    break
                else:
                    if src[i] == "\n":
                        out.append("\n")
                    i += 1
        else:
            out.append(ch)
            i += 1
    return "".join(out)

def count_in_tree(base: pathlib.Path) -> dict[str, int]:
    counts: dict[str, int] = {}
    if not base.is_dir():
        return counts
    for p in sorted(base.rglob("*.rs")):
        if "target" in p.parts:
            continue
        code = strip_rust_comments_and_strings(p.read_text(encoding="utf-8"))
        hits = len(trusted_re.findall(code))
        if hits:
            counts[str(p.relative_to(root))] = hits
    return counts

crates_hits = count_in_tree(root / "crates")
layer2_hits = count_in_tree(root / "layer2_rust")
crates_total = sum(crates_hits.values())
layer2_total = sum(layer2_hits.values())
total = crates_total + layer2_total

errors = []
if crates_total != 0:
    errors.append(f"expected 0 #[trusted] in crates/, found {crates_total}: {crates_hits}")
expected_layer2 = {"layer2_rust/simd_lane/src/lib.rs": 10}
if layer2_hits != expected_layer2:
    errors.append(f"expected {expected_layer2} in layer2_rust/, found {layer2_hits}")

if errors:
    for e in errors:
        print(f"FAIL: {e}", file=sys.stderr)
    sys.exit(1)

print(f"PASS: #[trusted] TCB lock verified (crates={crates_total}, layer2_rust={layer2_total}, total={total})")
PY
