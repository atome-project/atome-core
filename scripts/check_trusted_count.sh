#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Locks the exact uncommented `#[trusted]` and `unsafe {` counts across atome-core:
#   - #[trusted]: 0 in crates/, 10 in layer2_rust/simd_lane/src/lib.rs
#   - unsafe {:   0 in crates/, 16 in layer2_rust/simd_arch/src/lib.rs, 0 in simd_lane/

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

python3 - "${ROOT_DIR}" <<'PY'
import pathlib
import re
import sys

root = pathlib.Path(sys.argv[1])
trusted_re = re.compile(r"#\[\s*trusted\s*\]")
unsafe_block_re = re.compile(r"\bunsafe\s*\{")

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

def count_in_tree(base: pathlib.Path, pattern: re.Pattern[str]) -> dict[str, int]:
    counts: dict[str, int] = {}
    if not base.is_dir():
        return counts
    for p in sorted(base.rglob("*.rs")):
        if "target" in p.parts:
            continue
        code = strip_rust_comments_and_strings(p.read_text(encoding="utf-8"))
        hits = len(pattern.findall(code))
        if hits:
            counts[str(p.relative_to(root))] = hits
    return counts

crates_trusted = count_in_tree(root / "crates", trusted_re)
layer2_trusted = count_in_tree(root / "layer2_rust", trusted_re)
crates_unsafe = count_in_tree(root / "crates", unsafe_block_re)
layer2_unsafe = count_in_tree(root / "layer2_rust", unsafe_block_re)

crates_trusted_total = sum(crates_trusted.values())
layer2_trusted_total = sum(layer2_trusted.values())
crates_unsafe_total = sum(crates_unsafe.values())
layer2_unsafe_total = sum(layer2_unsafe.values())

errors = []
if crates_trusted_total != 0:
    errors.append(
        f"expected 0 #[trusted] in crates/, found {crates_trusted_total}: {crates_trusted}"
    )
expected_layer2_trusted = {"layer2_rust/simd_lane/src/lib.rs": 10}
if layer2_trusted != expected_layer2_trusted:
    errors.append(
        f"expected {expected_layer2_trusted} #[trusted] in layer2_rust/, found {layer2_trusted}"
    )

if crates_unsafe_total != 0:
    errors.append(
        f"expected 0 `unsafe {{` in crates/, found {crates_unsafe_total}: {crates_unsafe}"
    )
expected_layer2_unsafe = {"layer2_rust/simd_arch/src/lib.rs": 16}
if layer2_unsafe != expected_layer2_unsafe:
    errors.append(
        f"expected {expected_layer2_unsafe} `unsafe {{` in layer2_rust/, found {layer2_unsafe}"
    )

if errors:
    for e in errors:
        print(f"FAIL: {e}", file=sys.stderr)
    sys.exit(1)

print(
    f"PASS: #[trusted] TCB lock verified "
    f"(crates={crates_trusted_total}, layer2_rust={layer2_trusted_total}, "
    f"total={crates_trusted_total + layer2_trusted_total}); "
    f"`unsafe {{` lock verified "
    f"(crates={crates_unsafe_total}, layer2_rust/simd_arch={layer2_unsafe_total}, "
    f"layer2_rust/simd_lane=0)"
)
PY
