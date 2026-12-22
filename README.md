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

- **Creusot deductive proofs:** `216` proved files in `atome-kernel` (`make creusot`).
- **Kani symbolic `f64` harnesses:** `11` harnesses in `atome-kernel`.
- **Formatting & lints:** zero warnings under `clippy --workspace --all-targets -- -D warnings`, exact 90-column Rust/TOML style checker.

---

## Quick Start

```bash
make build      # Build the workspace (--locked)
make test       # Run all workspace tests
make clippy     # Workspace clippy with -D warnings
make fmt-check  # Rustfmt + 90-col Rust style checker
make creusot    # Replay all 216 Creusot proof files
make kani       # Run all 11 Kani bounded model checks
```

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `crates/atome-kernel/` | Physics-agnostic verified discrete & algebraic kernels (`216` Creusot proofs, `11` Kani harnesses) |
| `crates/atome-mesh/` | Unified `RZ`, `Hex2D`, `HexZ`, and conformal Voronoi cutout meshes + `VtkGeometryData` |
| `crates/atome-uq/` | Seeded SRS/LHS sampling, covariance factors, Wilks `95/95` statistics |
| `crates/atome-viz/` | `Plotters` SVG/PNG charts, heatmaps, VTU/PVD 3D export, CSV telemetry |
| `verif/` | Replayed Creusot / Why3 proof session artifacts (`216` files) |
| `doc/` | Overview, done milestones, roadmap, and documentation license |
| `scripts/` | Rust style checker (`check_rust_style.sh`) and CI script (`ci.sh`) |
| `.github/workflows/` | GitHub Actions CI (`ci.yml`) |
| `Makefile` | Root build, test, lint, and proof commands |
| `CHANGELOG.md` | Version history and release map |

---

## Companion Repositories

- [`.github`](https://github.com/atome-project/.github) · [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) · [`atome-ndgen`](https://github.com/atome-project/atome-ndgen) · [`atome-results`](https://github.com/atome-project/atome-results) · [`atome-articles`](https://github.com/atome-project/atome-articles) · [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering) · [`atome-mc`](https://github.com/atome-project/atome-mc)

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
