# `atome-core/layer2_rust/` — Isolated Layer 2 Verification Workspace

Isolated (`publish = false`, excluded from the root workspace) Rust verification workspace enforcing `unsafe_code = "forbid"` and `#![deny(clippy::indexing_slicing)]`.

## Contents

| Crate | Purpose | Creusot Proofs | Kani Harnesses | `#[trusted]` Methods |
| :--- | :--- | :---: | :---: | :---: |
| [`simd_lane/`](simd_lane/README.md) (`atome-simd-lane`) | Opaque-FP `Lane` trait proving universal lane-for-lane scalar (`ScalarLane`) ↔ 4-wide (`Simd4Lane`) equivalence across `axpy`, Horner `fma_poly`, `envelope_accum_step`, and `select_clamp` | `34` (`why3find.proofs/`) | `1` (`check_simd4_matches_scalar_axpy_f64`) | `10` (locked by `scripts/check_trusted_count.sh`) |

The **`250`** in-kernel Creusot proofs (`0` `#[trusted]`) and **`18`** Kani harnesses live in `crates/atome-kernel/`.

## Commands (from repo root)

```bash
make layer2         # cargo test (2 unit + 1 doc-test), clippy -D warnings, cargo creusot --replay (34), cargo kani (1)
make check-trusted  # Verify 0 #[trusted] in crates/ and exact 10 in layer2_rust/simd_lane/
```
