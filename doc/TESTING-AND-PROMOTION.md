# Verification Gates & Audit Status (`atome-core`)

This document defines the six verification gates enforced on **`atome-core`** and records live verified status.

---

## 1. Verification Tiers

| Tier | Applies To | Required Gates | Execution |
| :--- | :--- | :--- | :--- |
| **Tier A (Foundational Proofs & Docs)** | `rocq/theories/*.v`, `doc/TCB-BOUNDARIES.md`, `doc/BRIDGE-MAP.md` | Gate 1 + Gate 5 | Local `make check-all` + CI (`rocq-replay`, `rust-and-proofs`) |
| **Tier B (Rust Verification & Crates)** | `crates/*`, `layer2_rust/simd_lane/` | Gates 1, 2, 3, 4, 5, 6 | Local `make check-all` + CI (`rust-and-proofs`, `kani-verify`, `hygiene`, `msrv`) |
| **Tier C (Downstream GPU Kernels)** | `atome-nuclear/opgraph/` & CUDA kernels | Enforced inside `atome-nuclear` | `atome-nuclear` `make opgraph` + live GPU validation |

---

## 2. Six Verification Gates (Live Status)

- [x] **Gate 1 — Zero Unapproved Axioms, Locked Dependencies & Fresh Bridge Map:**
  - Verified by `make rocq && make check-rocq-switch && make check-axioms-strict && make check-assumptions && make check-bridge-map`.
  - Status: **`7` Rocq files, `191 Qed.` total, `0 Admitted`**, **`10/10`** pinned `opam` packages, **`50/50`** headline theorems audited (`14` closed, `36` stdlib-classical, `0` disallowed; `300 s` timeout guard), and **`50/50`** bijection in [`BRIDGE-MAP.md`](BRIDGE-MAP.md).
- [x] **Gate 2 — Layer 2 Regression, Deductive Replay & Bounded Model Checking:**
  - Verified by `make creusot && make layer2 && make kani`.
  - Status: **`229`** in-kernel Creusot proofs + **`34`** `simd_lane` Creusot proofs (`verif/` + `why3find.proofs/` committed), **`11 + 1`** Kani harnesses verified, and all workspace + `simd_lane` unit/doc tests green.
- [x] **Gate 3 — Safety & `#[trusted]` TCB Lock:**
  - Verified by `Cargo.toml` (`unsafe_code = "forbid"`) and `make check-trusted`.
  - Status: **`0`** `unsafe` blocks workspace-wide, **`0`** `#[trusted]` inside published `crates/`, and exact **`10`** `#[trusted]` FP leaf methods inside `layer2_rust/simd_lane/src/lib.rs`.
- [x] **Gate 4 — Formatting, Warning-Free Builds & Hygiene:**
  - Verified by `make fmt-check && make clippy && make deny && make machete && make package-check`.
  - Status: `rustfmt`, exact 90-col Rust/TOML banners, exact 80-col unique canonical Rocq banners, `-D warnings` clean, `cargo-deny` and `cargo-machete` clean, and all 4 crates package cleanly.
- [x] **Gate 5 — Honest TCB, Hypotheses & Caveat Alignment:**
  - Status: Every trust assumption, dynamic-range hypothesis, and probabilistic caveat is documented consistently in [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md) and [`BRIDGE-MAP.md`](BRIDGE-MAP.md).
- [ ] **Gate 6 — Automated Creusot Replay in CI (Planned):**
  - `ci.yml` runs `rust-and-proofs` (Linux + macOS), `rocq-replay`, `hygiene`, `msrv` (`1.89.0`), and `kani-verify` (`11 + 1` harnesses) into `ci-gate`. `cargo creusot --replay` runs locally via `make creusot` / `make layer2` until the shared Creusot/Why3 GHCR container image is published.
