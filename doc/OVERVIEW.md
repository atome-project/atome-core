# Overview — `atome-core`

**`atome-core`** is the Rust and CUDA physics solver engine of [`atome-project`](https://github.com/atome-project). This overview reflects the current state of the repository and will be updated as solver crates and proofs are migrated and added.

---

## Directory Structure

```text
.
├── CHANGELOG.md                          # Release history and version map (0.1.0 to 1.0.0)
├── LICENSE                               # MIT License (source code)
├── Makefile                              # Commands to build, test, and run the solver (placeholder)
├── README.md                             # Repository introduction and quick links
├── ci/                                   # Continuous integration workflows (placeholder)
├── doc/                                  # Repository documentation
│   ├── DONE-MILESTONES.md                # Completed solver milestones (M0–M9)
│   ├── LICENSE                           # CC-BY 4.0 License (documentation)
│   ├── OVERVIEW.md                       # This directory and component overview
│   ├── ROADMAP-VALIDATION-THRESHOLDS.md  # Concrete numeric pass/fail targets (M10–M35)
│   └── ROADMAP.md                        # Upcoming solver milestones (M10–M35)
└── scripts/                              # Build and verification helper scripts (placeholder)
```

---

## Overview of the Repository

- **`doc/`** — Holds the repository documentation and the `CC-BY 4.0` documentation license (`DONE-MILESTONES.md`, `OVERVIEW.md`, `ROADMAP.md`, `ROADMAP-VALIDATION-THRESHOLDS.md`, and `LICENSE`).
- **`ci/`** — Placeholder directory for continuous integration workflows (build, lint, tests, and proof checks).
- **`scripts/`** — Placeholder directory for helper scripts to build, verify, and benchmark `atome-core`.
- **`Makefile`** — Root command entry point (currently a placeholder for build, test, and run targets).
- **`CHANGELOG.md`** — Version history and shared milestone-to-version map (`0.1.0` = `M10` to `1.0.0` = `M35`).
- **`LICENSE` & `README.md`** — Repository MIT code license and landing overview page.

---

## How It Connects

`atome-core` sits at the center of the three-repository workflow:

```text
atome-ndgen (HDF5 bundle) ──▶ atome-core (Rust + CUDA solver) ──▶ atome-results (Reactor studies via atome-sdk)
```

- **Input:** Checksummed HDF5 nuclear data bundles built by [`atome-ndgen`](https://github.com/atome-project/atome-ndgen).
- **Consumer:** Reactor models and validation suites inside [`atome-results`](https://github.com/atome-project/atome-results), calling `atome-core` through `atome-sdk`.
