# SPDX-License-Identifier: MIT
ROCQ_SWITCH ?= atome-rocq

.PHONY: help build test clippy doc-check fmt fmt-check package-check check-all creusot kani layer2 rocq rocq-clean check-axioms check-axioms-strict check-assumptions check-rocq-switch check-bridge-map check-rocq-all check-trusted check-creusot-warnings check-status-claims deny machete nextest msrv-check semver-check cov careful

help:
	@echo "atome-core Makefile targets:"
	@echo "  build                Build the workspace (--locked)"
	@echo "  test                 Run all workspace unit tests and doc-tests (--locked)"
	@echo "  clippy               Workspace clippy with -D warnings"
	@echo "  doc-check            Build workspace rustdoc with -D warnings"
	@echo "  fmt                  Format Rust sources (root + layer2_rust)"
	@echo "  fmt-check            Check Rust formatting, 90-col Rust/TOML, 80-col Rocq, and #[trusted] lock"
	@echo "  rocq                 Build rocq/theories/*.v out-of-tree via Dune (rocq/_build/)"
	@echo "  rocq-clean           Remove compiled Rocq/Dune build output under rocq/"
	@echo "  check-axioms         Fail closed on uncommented Admitted/admit./Abort./Axiom/Parameter/Conjecture"
	@echo "  check-axioms-strict  Same as check-axioms, plus require Qed. in every rocq/theories/*.v file"
	@echo "  check-assumptions    Run Print Assumptions on all 60 headline Layer 1 theorems"
	@echo "  check-rocq-switch    Verify installed opam packages match rocq/atome-rocq.opam.switch"
	@echo "  check-bridge-map     Verify doc/BRIDGE-MAP.md matches Rocq theorems and local harnesses"
	@echo "  check-rocq-all       Run rocq, check-rocq-switch, check-axioms-strict, check-assumptions, check-bridge-map"
	@echo "  check-trusted        Verify 0 #[trusted] in crates/ and exact 10 in layer2_rust/simd_lane/"
	@echo "  check-creusot-warnings Lock Creusot frontend warning census (0/0)"
	@echo "  check-status-claims  Verify README/BRIDGE-MAP status claims match live counts"
	@echo "  layer2               Test, clippy, Creusot-replay (34), and Kani-check (1) layer2_rust/"
	@echo "  deny                 Check advisories, bans, licenses, and sources (cargo-deny)"
	@echo "  machete              Check for unused dependencies (cargo-machete)"
	@echo "  package-check        Package all 4 workspace crates (--no-verify --allow-dirty)"
	@echo "  check-all            Run fmt-check, doc-check, check-rocq-all, check-trusted, layer2, clippy, test, deny, machete, package-check"
	@echo "  nextest              Run tests via cargo-nextest plus doc-tests"
	@echo "  msrv-check           Verify declared rust-version (cargo-msrv)"
	@echo "  semver-check         Check public API semver compatibility"
	@echo "  cov                  Generate lcov.info coverage report (cargo-llvm-cov)"
	@echo "  careful              Run tests with extra nightly stdlib/UB checks"
	@echo "  creusot              Replay all 274 Creusot proofs in atome-kernel"
	@echo "  kani                 Run all 18 Kani harnesses in atome-kernel"

build:
	cargo build --workspace --locked

test:
	cargo test --workspace --locked

clippy:
	cargo clippy --workspace --all-targets -- -D warnings

doc-check:
	RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps

fmt:
	cargo fmt --all
	cd layer2_rust && cargo fmt --all

fmt-check:
	cargo fmt --all -- --check
	cd layer2_rust && cargo fmt --all -- --check
	./scripts/check_rust_style.sh
	./scripts/check_rocq_style.sh
	./scripts/check_trusted_count.sh

rocq:
	@if command -v dune >/dev/null 2>&1 && command -v rocq >/dev/null 2>&1; then \
		cd rocq && dune build; \
	elif command -v opam >/dev/null 2>&1 && opam switch list --color=never --short 2>/dev/null | grep -qx "$(ROCQ_SWITCH)"; then \
		cd rocq && opam exec --switch="$(ROCQ_SWITCH)" -- dune build; \
	else \
		echo "error: neither 'dune'+'rocq' in PATH nor opam switch '$(ROCQ_SWITCH)' found."; \
		echo "Provision an isolated opam switch (see rocq/README.md) before running 'make rocq'."; \
		exit 1; \
	fi

rocq-clean:
	rm -rf rocq/_build
	find rocq -type f \( -name '*.vo' -o -name '*.vok' -o -name '*.vos' -o -name '*.glob' -o -name '.*.aux' -o -name '.*.cache' -o -name 'Makefile.coq*' \) -delete

check-axioms:
	./scripts/check_rocq_axioms.sh

check-axioms-strict:
	./scripts/check_rocq_axioms.sh --strict

check-assumptions:
	ROCQ_SWITCH="$(ROCQ_SWITCH)" ./scripts/check_rocq_assumptions.sh

check-rocq-switch:
	ROCQ_SWITCH="$(ROCQ_SWITCH)" ./scripts/check_rocq_switch.sh

check-bridge-map:
	./scripts/check_bridge_map.sh

check-rocq-all: rocq check-rocq-switch check-axioms-strict check-assumptions check-bridge-map

check-trusted:
	./scripts/check_trusted_count.sh

check-creusot-warnings:
	./scripts/check_creusot_warnings.sh

check-status-claims:
	./scripts/check_status_claims.sh

layer2:
	cd layer2_rust && cargo test --workspace
	cd layer2_rust && cargo clippy --workspace --all-targets -- -D warnings
	cd layer2_rust && cargo creusot --replay
	@if command -v cargo-kani >/dev/null 2>&1; then \
		cd layer2_rust && cargo +stable kani --workspace --output-format terse; \
	else \
		echo "note: cargo-kani not installed; skipping Kani check"; \
	fi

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

check-all: fmt-check doc-check check-rocq-all check-trusted check-status-claims check-creusot-warnings layer2 clippy test deny machete package-check
