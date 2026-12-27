# atome-core

**`atome-core`** is the physics-agnostic, formally verified numerical foundation of the **[Atome Project](https://github.com/atome-project)**.

Every crate in `atome-core` is independent of nuclear physics so it can be reused across CFD, thermo-mechanics, plasma, and nuclear solvers:

1. **`atome-kernel`** — zero-runtime-dependency Creusot/Kani-verified discrete indexing (`xyz`, `prefix`, `perm`), sparse graph/CSR/BSR/face-graph and differentiable adjoint/VJP algebra (`csr`, `bsr`, `graph`, `face_graph`, `transpose`, `sparse_adjoint`, `etree`), 3D hexahedral deformation and Signorini/Coulomb/thermal contact (`continuum`), hexagonal geometry/symmetry and conformal cutout contracts (`hexgeom`, `hexsym`, `cutout`, `aggregate`), interpolation, TDMA, Brent–Dekker root finding (`brent`), Anderson acceleration, seeded UQ sampling & Wilks statistics (`uq_sampler`, `wilks`), GPU launch/batch layouts, and tensor-compression (`atg_*`) contracts.
2. **`atome-mesh`** — unified polyhedral cell-face mesh trait (`GeometryEngine`) implemented by `RzMesh`, `Hex2dMesh`, `HexZMesh`, structured 3D Cartesian `Xyz3dMesh` (`VTK_HEXAHEDRON`), and conformal explicit Voronoi pin-lattice cutout meshes (`PinCutoutHex2dMesh`, `PinCutoutHexZMesh`), with idempotent cold-reference thermal expansion, 3D hexahedral nodal deformation (`DeformationField3d`), surface contact mechanics (`ContactInterface`), and `VtkGeometryData` export.
3. **`atome-uq`** — seeded replayable i.i.d. SRS/LHS ensemble engine, PSD-clipped correlated `CovarianceFactor` (cyclic Jacobi + semi-definite Cholesky), one-sided and simultaneous two-sided Wilks `95/95` bounds, Spearman rank sensitivities, fan-chart envelopes, and batched lockstep Brent search.
4. **`atome-viz`** — pure-Rust vector SVG and HiDPI `plotters` PNG charts, adaptive 2D `RZ` and fixed/mixed-arity polygon SVG heatmaps, parallel deterministic `.vtu`/`.pvd` 3D ParaView export, and validated CSV telemetry.

All nuclear-specific verified kernels, physics solvers, reactor families (`atome-sfr`), GPU backend (`atome-cuda`), and public SDK (`atome-sdk`) live in the sibling repository **[`atome-nuclear`](https://github.com/atome-project/atome-nuclear)**.

---

## Verified Baseline

- **Layer 1 Rocq proofs:** `9` modules (`AtomeCore`, **`60/60`** audited headline theorems, **`201` total `Qed.`** incl. `141` internal helper lemmas, `0 Admitted`, `10/10` locked opam packages) in `rocq/theories/` (`make check-rocq-all`).
- **Layer 2 Creusot deductive proofs:** **`274`** proved files in `atome-kernel` (`0` `#[trusted]`, `make creusot`) + **`35`** in isolated `layer2_rust/simd_lane/` (`10` locked `#[trusted]` FP leaf methods, `make layer2`).
- **Layer 2 Kani symbolic `f64` harnesses:** **`18`** harnesses in `atome-kernel` (`make kani`) + **`3`** in `layer2_rust/simd_lane/` (`make layer2`).
- **Automated test suite:** **`176`** workspace tests (`131` unit/integration + `45` doc-tests) across `4` crates (`make test`), plus **`3`** tests (`2` unit + `1` doc-test) in `layer2_rust/simd_lane/`.
- **Safety & lints:** `unsafe_code = "forbid"` workspace-wide (`0` `unsafe` blocks), zero warnings under `CARGO_ENCODED_RUSTFLAGS="-Dwarnings"`, `clippy --workspace --all-targets -- -D warnings`, and `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`, plus exact 90-col Rust/TOML & 80-col Rocq style checkers.

## Toolchain, MSRV & Error Strategy

- **MSRV (`rust-version = "1.89"`):** all 4 crates compile cleanly on **stable Rust `>= 1.89`** (edition `2024`, `resolver = "3"`, zero unstable `#![feature(...)]`). Rust `1.89` matches `creusot-std-proc 0.16.0` (`let`-chains), locked `uuid`, and `cargo package --workspace`. The pinned `rust-toolchain.toml` (`nightly-2026-10-26`) is strictly for local `Creusot 0.16` verification; CI jobs pin `RUSTUP_TOOLCHAIN` explicitly.
- **Verification `cfg` flags:** `#[cfg(creusot)]` and `#[cfg(kani)]` are inactive during ordinary downstream builds; unit tests in `atome-kernel` use `#[cfg(all(test, not(creusot)))]`.
- **Two-tier error strategy:** Creusot-verified `atome-kernel` uses manual `Display` impls (`#[cfg(not(creusot))]`) because `thiserror` proc-macros are incompatible with Creusot; `atome-mesh`, `atome-uq`, and `atome-viz` use `thiserror::Error`.
- **Per-crate READMEs:** each crate ships its own `crates/*/README.md` for crates.io (`readme = "README.md"`).

---

## Quick Start

```bash
make help               # List all Makefile targets
make build              # Build the workspace (--locked)
make test               # Run all 176 workspace unit, integration, and doc tests (--locked)
make nextest            # Run tests via cargo-nextest + doc-tests
make clippy             # Workspace clippy with -D warnings
make doc-check          # Build workspace rustdoc with -D warnings
make fmt-check          # Rustfmt + 90-col Rust/TOML + 80-col Rocq + #[trusted] TCB lock
make deny               # License, advisory, ban, and source policy (cargo-deny)
make machete            # Unused dependency check (cargo-machete)
make msrv-check         # Verify rust-version = 1.89 (cargo-msrv)
make semver-check       # API compatibility check (informational until post-0.1.0)
make cov                # Generate lcov.info coverage report (cargo-llvm-cov)
make careful            # Extra nightly stdlib/UB assertions (cargo-careful)
make package-check      # Verify crates.io package tarballs (cargo package --workspace)
make check-all          # Full local gate: fmt-check, doc-check, check-rocq-all, check-trusted, layer2, clippy, test, deny, machete, package-check
make creusot            # Replay all 274 Creusot proof files in atome-kernel
make kani               # Run all 18 Kani bounded model checks (cargo +stable kani)
make rocq               # Build all 9 Rocq Layer 1 modules (AtomeCore, Dune out-of-tree)
make check-rocq-switch  # Verify 10/10 pinned opam packages match rocq/atome-rocq.opam.switch
make check-axioms-strict # Verify 201 Qed., 0 Admitted, 0 custom axioms across 9 Rocq files
make check-assumptions  # Audit all 60 headline Layer 1 theorems via Print Assumptions
make check-bridge-map   # Verify 60/60 doc/BRIDGE-MAP.md bijection + 16 local files
make check-rocq-all     # Run all 5 Rocq build & audit gates in sequence
make check-trusted      # Enforce 0 #[trusted] in crates/ and exact 10 in layer2_rust/simd_lane/
make layer2             # Test, clippy, Creusot-replay (34), and Kani-check (1) layer2_rust/
```

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| [`crates/atome-kernel/`](crates/atome-kernel/README.md) | Physics-agnostic verified discrete, algebraic, continuum, and adjoint kernels (`35` submodules, `274` Creusot proofs, `18` Kani harnesses, `0` `#[trusted]`) |
| [`crates/atome-mesh/`](crates/atome-mesh/README.md) | Unified `RZ`, `Hex2D`, `HexZ`, `Xyz3dMesh`, conformal Voronoi cutouts, 3D continuum deformation/contact, and `VtkGeometryData` |
| [`crates/atome-uq/`](crates/atome-uq/README.md) | Seeded SRS/LHS sampling, PSD-clipped `CovarianceFactor`, Wilks `95/95` bounds, Spearman ranks, fan charts, and lockstep Brent search |
| [`crates/atome-viz/`](crates/atome-viz/README.md) | Vector SVG and HiDPI PNG `plotters` charts, adaptive `RZ`/polygon heatmaps, parallel `.vtu`/`.pvd` export, and CSV telemetry |
| `verif/` | Replayed Creusot `0.16` / Why3 `.coma` verification modules (`274` files) |
| `why3find.proofs/` | Replayed Why3 proof session records (`274` `.json` files) |
| `deny.toml` | `cargo-deny` v2 policy (licenses, advisories, bans, sources) |
| [`rocq/`](rocq/README.md) | Layer 1 `AtomeCore` Rocq `9.3.1` + Flocq + Interval proofs (`9` files, `60/60` headline theorems, `201 Qed.`, `0 Admitted`) |
| [`layer2_rust/`](layer2_rust/README.md) | Isolated `atome-simd-lane` Layer 2 verification workspace (`34` Creusot proofs, `3` Kani harnesses, `10` locked `#[trusted]` FP leaf methods) |
| `doc/` | [`OVERVIEW.md`](doc/OVERVIEW.md), [`PROBLEM.md`](doc/PROBLEM.md), [`PROOF-LAYERS.md`](doc/PROOF-LAYERS.md), [`BRIDGE-MAP.md`](doc/BRIDGE-MAP.md), [`TCB-BOUNDARIES.md`](doc/TCB-BOUNDARIES.md), [`TESTING-AND-PROMOTION.md`](doc/TESTING-AND-PROMOTION.md), [`ARCHITECTURE-GUIDE.md`](doc/ARCHITECTURE-GUIDE.md), [`M20-XYZ-SPEC.md`](doc/M20-XYZ-SPEC.md), [`TODO.md`](doc/TODO.md), [`DONE-MILESTONES.md`](doc/DONE-MILESTONES.md), [`ROADMAP.md`](doc/ROADMAP.md), and [`doc/LICENSE`](doc/LICENSE) |
| [`SECURITY.md`](SECURITY.md) | Private vulnerability disclosure policy and zero-`unsafe` safety posture |
| `scripts/` | Rust/Rocq style, strict axiom, `Print Assumptions`, opam switch lock, bridge-map, `#[trusted]` TCB lock, and CI runner scripts |
| `.github/workflows/` | GitHub Actions CI (`ci.yml`) and weekly verification (`weekly.yml`) |
| [`Makefile`](Makefile) | Root build, test, doc, lint, and proof-replay commands |
| [`CHANGELOG.md`](CHANGELOG.md) | Version history and release map |

---

## Companion Repositories

- [`.github`](https://github.com/atome-project/.github) · [`atome-nuclear`](https://github.com/atome-project/atome-nuclear) · [`atome-ndgen`](https://github.com/atome-project/atome-ndgen) · [`atome-results`](https://github.com/atome-project/atome-results) · [`atome-articles`](https://github.com/atome-project/atome-articles) · [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering) · [`atome-mc`](https://github.com/atome-project/atome-mc)

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
