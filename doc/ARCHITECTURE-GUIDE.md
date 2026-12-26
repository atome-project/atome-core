# Architecture Guide — Proof Layering (`atome-core`)

This guide gives a visual walkthrough of how **`atome-core`** organizes its two-layer formal verification stack (`rocq/`, `crates/atome-kernel/`, and `layer2_rust/simd_lane/`), how audit scripts and CI enforce invariants, and where the residual Trusted Computing Base (TCB) sits.

For problem statements, see [`PROBLEM.md`](PROBLEM.md). For theorem mappings and caveats, see [`PROOF-LAYERS.md`](PROOF-LAYERS.md), [`BRIDGE-MAP.md`](BRIDGE-MAP.md), [`TCB-BOUNDARIES.md`](TCB-BOUNDARIES.md), and [`TESTING-AND-PROMOTION.md`](TESTING-AND-PROMOTION.md).

---

## 1. Verification Stack

<div align="center">

```mermaid
flowchart TD
    L1["Layer 1: rocq/theories/ (Rocq 9.3.1, Flocq 4.2.2, Interval 4.11.5)"]
    L1M["9 modules, 201 Qed., 0 Admitted, 60/60 headline theorems audited"]
    BR["Seam check: scripts/check_bridge_map.sh (60/60 bijection, 16 local files)"]
    L2A["Layer 2a: crates/atome-kernel/ (unsafe_code = forbid)"]
    L2AM["250 Creusot proofs, 18 Kani harnesses, 0 trusted attributes"]
    L2B["Layer 2b: layer2_rust/simd_lane/ (unsafe_code = forbid)"]
    L2BM["34 Creusot proofs, 1 Kani harness, 10 locked trusted FP methods"]
    TCB["Residual TCB: Rocq kernel, stdlib axioms, rustc/LLVM, Why3/SMT, CBMC"]
    DOWN["Downstream: atome-nuclear (adds Layer 3 live CUDA ExprDag)"]

    L1 --> L1M
    L1M --> BR
    BR --> L2A
    BR --> L2B
    L2A --> L2AM
    L2B --> L2BM
    L2AM --> TCB
    L2BM --> TCB
    L2AM --> DOWN
```

</div>

---

## 2. Layer 1 — Rocq Proof & Audit Pipeline

Layer 1 builds out-of-tree under `rocq/_build/` via Dune (`3.21` / `rocq 0.11`) inside the `atome-rocq` `opam` switch locked by `rocq/atome-rocq.opam.switch` (override locally with `ROCQ_SWITCH=<name>`). Run all five checks with `make check-rocq-all`.

<div align="center">

```mermaid
flowchart TD
    TH["rocq/theories/L1_1..L1_9.v (canonical 80-col banners)"]
    SW["scripts/check_rocq_switch.sh (10/10 opam lock)"]
    BUILD["make rocq (dune build under rocq/_build/)"]
    STY["scripts/check_rocq_style.sh (SPDX, 80-col, unique sections)"]
    AX["scripts/check_rocq_axioms.sh --strict (201 Qed., 0 Admitted)"]
    AS["scripts/check_rocq_assumptions.sh (60/60, 300s timeout)"]

    SW --> BUILD
    TH --> STY
    TH --> BUILD
    BUILD --> AX
    BUILD --> AS
```

</div>

---

## 3. Layer 2 — Opaque-FP Universal SIMD Congruence (`layer2_rust/simd_lane/`)

`atome-simd-lane` separates algebraic loop structure (`34` Creusot proofs covering all slice lengths `n` including `load`/`store`) from floating-point leaf arithmetic (`2` leaf impls, `10` locked `#[trusted]` methods):

<div align="center">

```mermaid
flowchart TD
    GEN["Generic kernels (axpy, fma_poly, envelope_accum_step, select_clamp)"]
    TRAIT["trait Lane (9 ops: width, splat, load, store, add, sub, mul, fma, clamp_low)"]
    LOGIC["Opaque #[logic(opaque)] FP model (uninterpreted FP ops)"]
    PROOF["Creusot proof (34 files, load/store proved, axpy_simd_eq_scalar)"]
    LEAVES["2 leaf impls: ScalarLane and Simd4Lane (10 trusted FP methods)"]
    LOCK["scripts/check_trusted_count.sh (crates=0, layer2_rust=10)"]
    CHECK["Cross-check: to_bits() tests (15 lengths) + Kani (alpha = 1.5)"]

    GEN --> TRAIT
    TRAIT --> LOGIC
    LOGIC --> PROOF
    TRAIT --> LEAVES
    LEAVES --> LOCK
    PROOF --> CHECK
    LEAVES --> CHECK
```

</div>

---

## 4. CI Jobs & Required Branch-Protection Gate

<div align="center">

```mermaid
flowchart TD
    PUSH["PR / Push"]
    J1["rust-and-proofs (ubuntu + macos): scripts/ci.sh + package-check"]
    J2["rocq-replay (ubuntu): switch lock, dune build, 60/60 assumptions"]
    J3["creusot-replay (ubuntu container): 250 core + 34 simd_lane proofs"]
    J4["hygiene (ubuntu): shellcheck, cargo-deny, cargo-machete"]
    J5["msrv (ubuntu, Rust 1.89.0): workspace check"]
    J6["kani-verify (ubuntu, Kani 0.68.0): 18 core + 1 simd_lane"]
    J7["windows-check (windows): check, test, doc-test"]
    GATE["ci-gate (single required status check)"]

    PUSH --> J1
    PUSH --> J2
    PUSH --> J3
    PUSH --> J4
    PUSH --> J5
    PUSH --> J6
    PUSH --> J7
    J1 --> GATE
    J2 --> GATE
    J3 --> GATE
    J4 --> GATE
    J5 --> GATE
    J6 --> GATE
    J7 --> GATE
```

</div>
