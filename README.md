# atome-core

**`atome-core`** is the physics-agnostic, formally verified numerical foundation of the **[Atome Project](https://github.com/atome-project)**.

Every crate in `atome-core` is independent of nuclear physics so it can be reused across future CFD, thermo-mechanics, plasma, and nuclear solvers:

1. **`atome-kernel`** — zero-dependency Creusot/Kani-verified discrete indexing, sparse graph/CSR/BSR, hexagonal geometry, interpolation, TDMA, Anderson acceleration, UQ sampler, Wilks statistics, CUDA launch descriptors, and tensor-compression (`ATG`) contracts.
2. **`atome-mesh`** — unified polyhedral cell-face mesh traits (`GeometryEngine`), `RZ`, `Hex2D`, `HexZ`, and conformal explicit Voronoi pin-lattice cutout geometry (`PinCutoutHex2dMesh`, `PinCutoutHexZMesh`) with idempotent thermal expansion and `VtkGeometryData` export.
3. **`atome-uq`** — seeded i.i.d. SRS/LHS ensemble engine, correlated covariance factors, and Wilks `95/95` order-statistic bounds.
4. **`atome-viz`** — hybrid 2D `Plotters` SVG/PNG charts, heatmaps, VTU/PVD 3D ParaView export, and CSV telemetry.

All nuclear-specific verified kernels, physics solvers, reactor families (`atome-sfr`), GPU backend (`atome-cuda`), and public SDK (`atome-sdk`) live in the sibling repository **[`atome-nuclear`](https://github.com/atome-project/atome-nuclear)**.

---

## Verified Baseline

- **Layer 1 Rocq proofs:** `7` modules (`AtomeCore`, **`50/50`** audited headline theorems, **`191` total `Qed.`** incl. helpers, `0 Admitted`) in `rocq/theories/` (`make rocq && make check-assumptions`).
- **Creusot deductive proofs:** `229` proved files in `atome-kernel` (`make creusot`) + `34` in isolated `layer2_rust/simd_lane/` (`make layer2`, `10` locked `#[trusted]` FP methods).
- **Kani symbolic `f64` harnesses:** `11` harnesses in `atome-kernel` + `1` in `layer2_rust/simd_lane/`.
- **Safety & lints:** `unsafe_code = "forbid"` workspace-wide, zero warnings under `CARGO_ENCODED_RUSTFLAGS="-Dwarnings"` and `clippy --workspace --all-targets -- -D warnings`, exact 90-col Rust/TOML & 80-col Rocq style checkers.

## Toolchain, MSRV & Error Strategy

- **MSRV (`rust-version = "1.89"`):** all 4 crates compile cleanly on **stable Rust `>= 1.89`** (edition `2024`, `resolver = "3"`, zero unstable `#![feature(...)]`). Bumped from `1.87` to `1.89` for `creusot-std-proc 0.16.0` (`let`-chains, stabilized in `1.88`) and locked `uuid 1.29.3` (`1.89`) compatibility, as well as `cargo package --workspace` (`1.89`). The pinned `rust-toolchain.toml` (`nightly-2026-10-26`) is strictly for local `Creusot 0.16` verification; CI jobs pin `RUSTUP_TOOLCHAIN` explicitly.
- **Verification `cfg` flags:** `#[cfg(creusot)]` and `#[cfg(kani)]` are inactive during ordinary downstream builds; unit tests in `atome-kernel` use `#[cfg(all(test, not(creusot)))]`.
- **Two-tier error strategy:** Creusot-verified `atome-kernel` uses manual `Display` impls (`#[cfg(not(creusot))]`) because `thiserror` proc-macros are incompatible with Creusot; `atome-mesh`, `atome-uq`, and `atome-viz` use `thiserror::Error`.
- **Per-crate READMEs:** each crate ships its own `crates/*/README.md` for crates.io (`readme = "README.md"`).

---

## Quick Start

```bash
make help           # List available targets
make build          # Build the workspace (--locked)
make test           # Run all workspace unit tests and doc-tests (--locked)
make nextest        # Run tests via cargo-nextest + doctests
make clippy         # Workspace clippy with -D warnings
make fmt-check      # Rustfmt + 90-col Rust style checker
make deny           # License, advisory, ban, and source policy (cargo-deny)
make machete        # Unused dependency check (cargo-machete)
make msrv-check     # Verify rust-version = 1.89 (cargo-msrv)
make semver-check   # API compatibility check (informational until post-0.1.0)
make cov            # Generate lcov.info coverage report (cargo-llvm-cov)
make careful        # Extra nightly stdlib/UB assertions (cargo-careful)
make package-check  # Verify crates.io package tarballs (cargo package --workspace)
make check-all      # Run fmt-check, clippy, test, deny, machete, package-check
make creusot          # Replay all 229 Creusot proof files
make kani             # Run all 11 Kani bounded model checks (cargo +stable kani)
make rocq             # Build all 7 Rocq Layer 1 modules (AtomeCore, Dune out-of-tree)
make check-assumptions # Audit all 50 headline Layer 1 theorems
make check-bridge-map # Verify 50/50 doc/BRIDGE-MAP.md bijection
make check-trusted    # Enforce 0 #[trusted] in crates/ and 10 in layer2_rust/simd_lane/
make layer2           # Test, clippy, Creusot, and Kani check layer2_rust/
```

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `crates/atome-kernel/` | Physics-agnostic verified discrete & algebraic kernels (`229` Creusot proofs, `11` Kani harnesses) |
| `crates/atome-mesh/` | Unified `RZ`, `Hex2D`, `HexZ`, and conformal Voronoi cutout meshes + `VtkGeometryData` |
| `crates/atome-uq/` | Seeded SRS/LHS sampling, covariance factors, Wilks `95/95` statistics |
| `crates/atome-viz/` | `Plotters` SVG/PNG charts, heatmaps, VTU/PVD 3D export, CSV telemetry |
| `verif/` | Replayed Creusot / Why3 `.coma` verification modules (`229` files) |
| `why3find.proofs/` | Replayed Why3 proof session records (`229` `.json` files) |
| `deny.toml` | `cargo-deny` v2 policy (licenses, advisories, bans, sources) |
| `rocq/` | Layer 1 `AtomeCore` Rocq `9.3.1` + Flocq + Interval proofs (`7` files, `50/50` headline / `191` `Qed.`) |
| `layer2_rust/` | Isolated `simd_lane` Layer 2 verification workspace (`34` Creusot proofs, `1` Kani, `10` locked `#[trusted]`) |
| `doc/` | Overview, problem spec, proof layers, bridge map, TCB boundaries, gates, architecture guide, milestones, roadmap, and doc license |
| `scripts/` | Rust style checker (`check_rust_style.sh`) and CI script (`ci.sh`) |
| `.github/workflows/` | GitHub Actions CI (`ci.yml`) and weekly verification (`weekly.yml`) |
| `Makefile` | Root build, test, lint, and proof commands |
| `CHANGELOG.md` | Version history and release map |

---

## Companion Repositories

- [`.github`](https://github.com/atome-project/.github) · [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) · [`atome-ndgen`](https://github.com/atome-project/atome-ndgen) · [`atome-results`](https://github.com/atome-project/atome-results) · [`atome-articles`](https://github.com/atome-project/atome-articles) · [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering) · [`atome-mc`](https://github.com/atome-project/atome-mc)

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
