# SPDX-License-Identifier: MIT
.PHONY: build test clippy fmt fmt-check creusot kani

build:
	cargo build --workspace --locked

test:
	cargo test --workspace --locked

clippy:
	cargo clippy --workspace --all-targets -- -D warnings

fmt:
	cargo fmt --all

fmt-check:
	cargo fmt --all -- --check
	./scripts/check_rust_style.sh

creusot:
	cargo creusot --replay -p atome-kernel

kani:
	cargo kani -p atome-kernel -j --output-format terse
