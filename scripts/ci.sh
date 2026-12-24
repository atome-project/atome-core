#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Atome core (physics-agnostic) CI verification script.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_ROOT"

echo "==> (a) Shell syntax check across scripts/"
for s in "$REPO_ROOT"/scripts/*; do
  [[ -f "$s" ]] && bash -n "$s"
done

echo "==> (b) Rust formatting, style check, Clippy, and tests"
export CARGO_ENCODED_RUSTFLAGS="${CARGO_ENCODED_RUSTFLAGS:--Dwarnings}"
cargo fmt --all -- --check
"$REPO_ROOT/scripts/check_rust_style.sh"
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace --locked

echo "==> (c) Creusot deductive proof replay (atome-kernel)"
if command -v cargo-creusot >/dev/null 2>&1; then
  cargo creusot --replay -p atome-kernel
elif [ "${ATOME_REQUIRE_CREUSOT:-0}" = "1" ]; then
  echo "error: cargo-creusot not installed and ATOME_REQUIRE_CREUSOT=1" >&2
  exit 1
else
  echo "cargo-creusot not installed; skipping Creusot replay."
fi

echo "==> (d) Kani bounded model checking (atome-kernel)"
if cargo +stable kani --version >/dev/null 2>&1; then
  cargo +stable kani -p atome-kernel -j --output-format terse
elif [ "${ATOME_REQUIRE_KANI:-0}" = "1" ]; then
  echo "error: cargo-kani not installed and ATOME_REQUIRE_KANI=1" >&2
  exit 1
else
  echo "cargo-kani not installed; skipping Kani bounded model checking."
fi

echo "==> All atome-core CI checks passed."
