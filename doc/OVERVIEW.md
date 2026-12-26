# Overview — `atome-core`

**`atome-core`** is the physics-agnostic, formally verified numerical foundation of [`atome-project`](https://github.com/atome-project). It contains zero nuclear-physics crates, types, or dependencies.

---

## Directory Structure

```text
.
├── .github/workflows/                    # CI (ci.yml) and weekly verification (weekly.yml)
├── CHANGELOG.md                          # Release history and version map (0.1.0 to 1.0.0)
├── Cargo.toml / Cargo.lock               # Workspace manifest (4 crates, resolver = "3", MSRV 1.89)
├── LICENSE                               # MIT License (source code)
├── Makefile                              # build, test, clippy, doc-check, fmt-check, check-rocq-all, check-all, creusot, kani, layer2
├── README.md                             # Landing page and quick start
├── SECURITY.md                           # Private disclosure and safety posture
├── deny.toml                             # cargo-deny v2 license, advisory, ban, and source policy
├── crates/
│   ├── atome-kernel/                     # Zero-runtime-dep verified indexing, sparse/adjoint, continuum, UQ, GPU-layout, ATG kernels (250 Creusot, 18 Kani, 0 #[trusted])
│   ├── atome-mesh/                       # RZ, Hex2D, HexZ, Xyz3dMesh, conformal Voronoi cutouts, 3D deformation/contact, VtkGeometryData
│   ├── atome-uq/                         # Seeded SRS/LHS sampling, PSD CovarianceFactor, Wilks 95/95, Spearman, fan charts, lockstep Brent search
│   └── atome-viz/                        # Plotters SVG/PNG charts, adaptive RZ/polygon heatmaps, parallel VTU/PVD export, CSV telemetry
├── doc/
│   ├── ARCHITECTURE-GUIDE.md             # Visual Mermaid walkthrough of Layers 1–2 and CI gates
│   ├── BRIDGE-MAP.md                     # CI-checked 60/60 theorem-to-module bijection
│   ├── DONE-MILESTONES.md                # Historical completed milestones (M0–M10, M15)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── M20-XYZ-SPEC.md                   # 0.2.0 hardening, 3D XYZ mesh, continuum & sparse-adjoint spec
│   ├── OVERVIEW.md                       # This document
│   ├── PROBLEM.md                        # Bounded verification problem spec
│   ├── PROOF-LAYERS.md                   # Layer 1–2 obligations & module summary
│   ├── ROADMAP.md                        # Physics-agnostic foundation roadmap
│   ├── TCB-BOUNDARIES.md                 # Trust matrix, non-goals, caveats
│   ├── TESTING-AND-PROMOTION.md          # Six verification gates and live audit status
│   └── TODO.md                           # Actionable dev/0.2.0 -> 1.0.0 checklist
├── layer2_rust/                          # Isolated atome-simd-lane Creusot/Kani workspace (34 proofs, 1 Kani, 10 #[trusted])
├── rocq/                                 # Out-of-tree Dune Rocq 9.3.1 AtomeCore (9 files, 60 headline theorems, 201 Qed.)
├── scripts/                              # Style, axiom, assumption, switch, bridge, trusted & CI checks
├── verif/                                # Replayed Creusot 0.16 / Why3 .coma files (250 files)
└── why3find.proofs/                      # Replayed Creusot 0.16 / Why3 proof artifacts (250 *.json files)
```

---

## How It Connects

```text
atome-core (atome-kernel, atome-mesh, atome-uq, atome-viz; 176 workspace tests)
   ├──▶ atome-nuclear (nuclear-kernel, data, io, neutronics, depletion, th, sfr, sdk, cli, cuda)
   │         └──▶ atome-results (studies/sfr/superphenix/, studies/pwr/vera/, benchmarks/)
   ├──▶ atome-mc (independent CE Monte Carlo reusing interpolation, prefix sums, hex geometry, UQ sampler, GPU launch, mesh, uq)
   ├──▶ future physics engines (CFD, thermo-mechanics, plasma)
   └──▶ atome-proof-layering (standalone layered-proof demonstrator)
```
