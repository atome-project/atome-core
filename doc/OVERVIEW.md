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
├── Makefile                              # build, test, clippy, fmt-check, check-all, creusot, kani
├── README.md                             # Landing page and quick start
├── deny.toml                             # cargo-deny v2 license, advisory, ban, and source policy
├── crates/
│   ├── atome-kernel/                     # Zero-dependency verified math, graph, UQ, GPU-layout, ATG kernels (229 Creusot, 11 Kani)
│   ├── atome-mesh/                       # RZ, Hex2D, HexZ, conformal Voronoi cutouts, VtkGeometryData
│   ├── atome-uq/                         # Seeded i.i.d. SRS/LHS sampling, Wilks 95/95, Spearman, covariances
│   └── atome-viz/                        # Plotters SVG/PNG charts, heatmaps, VTU/PVD export, CSV telemetry
├── doc/
│   ├── DONE-MILESTONES.md                # Completed milestones (M0–M10, M15)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── OVERVIEW.md                       # This document
│   └── ROADMAP.md                        # Physics-agnostic foundation roadmap
├── scripts/                              # check_rust_style.sh and ci.sh
├── verif/                                # Replayed Creusot 0.16.0/Why3 .coma files (229 files)
└── why3find.proofs/                      # Replayed Creusot 0.16.0/Why3 proof artifacts (229 *.json files)
```

---

## How It Connects

```text
atome-core (kernel, mesh, uq, viz)
   ├──▶ atome-nuclear (nuclear-kernel, data, io, neutronics, depletion, th, sfr, sdk, cli, cuda)
   │         └──▶ atome-results (superphenix/, phenix/, astrid/, benchmarks/)
   ├──▶ future physics engines (CFD, thermo-mechanics, plasma)
   └──▶ atome-proof-layering (M11 Rocq + SIMD Lane + host audit)
```
