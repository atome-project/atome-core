# SPDX-License-Identifier: MIT
.PHONY: help build test clippy fmt fmt-check package-check check-all creusot kani deny machete nextest msrv-check semver-check cov careful

help:
	@echo "atome-core Makefile targets:"
	@echo "  build          Build the workspace (--locked)"
	@echo "  test           Run all workspace unit tests and doc-tests (--locked)"
	@echo "  clippy         Workspace clippy with -D warnings"
	@echo "  fmt            Format Rust sources (cargo fmt --all)"
	@echo "  fmt-check      Check Rust formatting and 90-column style rules"
	@echo "  deny           Check advisories, bans, licenses, and sources (cargo-deny)"
	@echo "  machete        Check for unused dependencies (cargo-machete)"
	@echo "  package-check  Package all 4 workspace crates (--no-verify --allow-dirty)"
	@echo "  check-all      Run fmt-check, clippy, test, deny, machete, package-check"
	@echo "  nextest        Run tests via cargo-nextest plus doc-tests"
	@echo "  msrv-check     Verify declared rust-version (cargo-msrv)"
	@echo "  semver-check   Check public API semver compatibility"
	@echo "  cov            Generate lcov.info coverage report (cargo-llvm-cov)"
	@echo "  careful        Run tests with extra nightly stdlib/UB checks"
	@echo "  creusot        Replay all 229 Creusot proofs in atome-kernel"
	@echo "  kani           Run all 11 Kani harnesses in atome-kernel"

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
	cargo +stable kani -p atome-kernel -j --output-format terse

deny:
	cargo deny check

machete:
	cargo machete

nextest:
	cargo nextest run --workspace --locked
	cargo test --doc --workspace --locked

msrv-check:
	cargo msrv verify

semver-check:
	cargo semver-checks check-release

cov:
	cargo llvm-cov --workspace --locked --lcov --output-path lcov.info

careful:
	cargo +nightly careful test --workspace --locked

package-check:
	cargo package --workspace --no-verify --allow-dirty

check-all: fmt-check clippy test deny machete package-check
