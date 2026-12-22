# Overview — `atome-core`

**`atome-core`** is the physics-agnostic, formally verified numerical foundation of [`atome-project`](https://github.com/atome-project). It contains zero nuclear-physics crates, types, or dependencies.

---

## Directory Structure

```text
.
├── .github/workflows/ci.yml              # CI (fmt, 90-col style checker, clippy, tests, Creusot)
├── CHANGELOG.md                          # Release history and version map (0.1.0 to 1.0.0)
├── Cargo.toml / Cargo.lock               # Workspace manifest (4 crates)
├── LICENSE                               # MIT License (source code)
├── Makefile                              # build, test, clippy, fmt-check, creusot, kani
├── README.md                             # Landing page and quick start
├── crates/
│   ├── atome-kernel/                     # Zero-dependency verified math, graph, UQ, GPU-layout, ATG kernels (216 Creusot, 11 Kani)
│   ├── atome-mesh/                       # RZ, Hex2D, HexZ, conformal Voronoi cutouts, VtkGeometryData
│   ├── atome-uq/                         # Seeded i.i.d. SRS/LHS sampling, Wilks 95/95, Spearman, covariances
│   └── atome-viz/                        # Plotters SVG/PNG charts, heatmaps, VTU/PVD export, CSV telemetry
├── doc/
│   ├── DONE-MILESTONES.md                # Completed milestones (M0–M10, M15)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── OVERVIEW.md                       # This document
│   └── ROADMAP.md                        # Physics-agnostic foundation roadmap
├── scripts/                              # check_rust_style.sh and ci.sh
└── verif/                                # Replayed Creusot/Why3 proof artifacts (216 proof.json files)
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
