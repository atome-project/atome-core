# Verification Gates & Audit Status (`atome-core`)

This document defines the six verification gates enforced on **`atome-core`** and records live verified status.

---

## 1. Verification Tiers

| Tier | Applies To | Required Gates | Execution |
| :--- | :--- | :--- | :--- |
| **Tier A (Foundational Proofs & Docs)** | `rocq/theories/*.v`, `doc/TCB-BOUNDARIES.md`, `doc/BRIDGE-MAP.md` | Gate 1 + Gate 5 | Local `make check-all` + CI (`rocq-replay`, `rust-and-proofs`) |
| **Tier B (Rust Verification & Crates)** | `crates/*`, `layer2_rust/simd_lane/` | Gates 1, 2, 3, 4, 5, 6 | Local `make check-all` + CI (`rust-and-proofs`, `kani-verify`, `hygiene`, `msrv`, `windows-check`) |
| **Tier C (Downstream GPU Kernels)** | `atome-nuclear/opgraph/` & CUDA kernels | Enforced inside `atome-nuclear` | `atome-nuclear` `make opgraph` + live GPU validation |

---

## 2. Six Verification Gates (Live Status)

- [x] **Gate 1 — Zero Unapproved Axioms, Locked Dependencies & Fresh Bridge Map:**
  - Verified by `make check-rocq-all` (`make rocq && make check-rocq-switch && make check-axioms-strict && make check-assumptions && make check-bridge-map`).
  - Status: **`9` Rocq files, `201 Qed.` total, `0 Admitted`**, **`10/10`** pinned `opam` packages, **`60/60`** headline theorems audited (`19` closed, `41` stdlib-classical, `0` disallowed; `300 s` timeout guard), and **`60/60`** bijection + **`16`** local files + **`1`** harness in [`BRIDGE-MAP.md`](BRIDGE-MAP.md).
- [x] **Gate 2 — Layer 2 Regression, Deductive Replay & Bounded Model Checking:**
  - Verified by `make creusot && make layer2 && make kani && make test`.
  - Status: **`250`** in-kernel Creusot proofs + **`34`** `simd_lane` Creusot proofs (`verif/` + `why3find.proofs/` committed), **`18 + 1`** Kani harnesses verified, **`171`** workspace tests (`131` unit/integration + `40` doc-tests), and **`3`** `simd_lane` tests (`2` unit + `1` doc-test) green.
- [x] **Gate 3 — Safety & `#[trusted]` TCB Lock:**
  - Verified by `Cargo.toml` (`unsafe_code = "forbid"`) and `make check-trusted`.
  - Status: **`0`** `unsafe` blocks workspace-wide, **`0`** `#[trusted]` inside published `crates/`, and exact **`10`** `#[trusted]` FP leaf methods inside `layer2_rust/simd_lane/src/lib.rs`.
- [x] **Gate 4 — Formatting, Rustdoc, Warning-Free Builds & Hygiene:**
  - Verified by `make fmt-check && make doc-check && make clippy && make deny && make machete && make package-check`.
  - Status: `rustfmt`, exact 90-col Rust/TOML banners, exact 80-col unique canonical Rocq banners, `RUSTDOCFLAGS="-D warnings"` clean, `clippy --workspace --all-targets -- -D warnings` clean, `cargo-deny` and `cargo-machete` clean, and all `4` crates package cleanly.
- [x] **Gate 5 — Honest TCB, Hypotheses & Caveat Alignment:**
  - Status: Every trust assumption, dynamic-range hypothesis, and probabilistic caveat is documented consistently in [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md) and [`BRIDGE-MAP.md`](BRIDGE-MAP.md).
- [ ] **Gate 6 — Automated Creusot Replay in CI (Wired; Awaiting GHCR Publish):**
  - `ci.yml` wires `rust-and-proofs` (Linux + macOS), `rocq-replay`, `creusot-replay` (`ghcr.io/atome-project/creusot-why3:0.16`), `hygiene`, `msrv` (`1.89.0`), `kani-verify` (`18 + 1` harnesses), and `windows-check` into `ci-gate`. Live `creusot-replay` CI execution awaits publishing `atome-ci-images` to GHCR (visibility set to Public); `cargo creusot --replay` continues to pass locally via `make creusot` / `make layer2`.
