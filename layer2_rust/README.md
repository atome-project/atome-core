# `atome-core/layer2_rust/` — Isolated Layer 2 Verification Workspace

Isolated (`publish = false`, excluded from the root workspace) Rust verification workspace enforcing `unsafe_code = "forbid"` and `#![deny(clippy::indexing_slicing)]`.

## Contents

| Crate | Purpose | Creusot Proofs | Kani Harnesses | `#[trusted]` Methods |
| :--- | :--- | :---: | :---: | :---: |
| `simd_lane/` (`atome-simd-lane`) | Opaque-FP `Lane` trait proving lane-for-lane scalar (`ScalarLane`) ↔ 4-wide (`Simd4Lane`) equivalence for `axpy` | `34` (`why3find.proofs/`) | `1` (`check_simd4_matches_scalar_axpy_f64`) | `10` (locked by `scripts/check_trusted_count.sh`) |

The `229` existing in-kernel Creusot proofs and `11` Kani harnesses remain in `crates/atome-kernel/` unchanged.

## Commands (from repo root)

```bash
make layer2         # cargo test, clippy -D warnings, cargo creusot --replay, cargo kani
make check-trusted  # Verify 0 #[trusted] in crates/ and exact 10 in layer2_rust/simd_lane/
```
