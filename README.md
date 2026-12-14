# atome-core

**`atome-core`** is the nuclear reactor physics engine of the **[Atome Project](https://github.com/atome-project)**.

It is written in **Rust** and **CUDA**, with formal mathematical proofs ([Creusot](https://creusot.rs/) and [Kani](https://model-checking.github.io/kani/)) on critical logic. It solves how neutrons behave, how fuel burns over time, how heat moves out of the core, and how uncertainties affect safety margins—without hard-coding any specific reactor.

---

## What It Computes

- **Neutron transport:** 3D core power and reactivity on CPU and GPU.
- **Fuel burnup:** How fuel isotopes change over a reactor cycle.
- **Thermal-hydraulics:** Coolant temperatures, fuel temperatures, and pin-by-pin subchannel heat transfer.
- **Transients:** Fast core response when control rods move or coolant flow drops.
- **Uncertainty analysis:** Hundreds of parallel GPU runs to compute statistical safety bounds.

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `doc/` | Overview, done milestones, roadmap, validation thresholds, and documentation license |
| `ci/` | Continuous integration workflows (coming with M15) |
| `scripts/` | Build and verification helper scripts (coming with M15) |
| `Makefile` | Common commands to build, test, and run the solver |
| `CHANGELOG.md` | Version history and release map (`0.1.0` = M10 to `1.0.0` = M35) |
| `LICENSE` | MIT License for all source code |

---

## Documentation

- [**Overview (`doc/OVERVIEW.md`)**](doc/OVERVIEW.md) — Directory structure, component overview, and how `atome-core` connects to the rest of the organization.
- [**Done Milestones (`doc/DONE-MILESTONES.md`)**](doc/DONE-MILESTONES.md) — Milestones `M0`–`M9` already implemented and verified.
- [**Roadmap (`doc/ROADMAP.md`)**](doc/ROADMAP.md) — Planned features from M10 (`0.1.0`) to M35 (`1.0.0`).
- [**Validation Thresholds (`doc/ROADMAP-VALIDATION-THRESHOLDS.md`)**](doc/ROADMAP-VALIDATION-THRESHOLDS.md) — Exact speed, accuracy, and proof targets for each milestone.
- [**Changelog (`CHANGELOG.md`)**](CHANGELOG.md) — Release history and version map (`0.1.0` = M10 to `1.0.0` = M35).

---

## Other Repositories

- [**`.github`**](https://github.com/atome-project/.github) — Organization overview, purpose, disclaimer, and contribution guide.
- [**`atome-ndgen`**](https://github.com/atome-project/atome-ndgen) — OxCaml nuclear data compiler producing the HDF5 input bundles for `atome-core`.
- [**`atome-results`**](https://github.com/atome-project/atome-results) — Reactor models, benchmark suites, and Typst PDF reports.

---

## Licenses

- **Source code:** MIT License ([`LICENSE`](LICENSE)).
- **Documentation and non-code assets:** CC-BY 4.0 ([`doc/LICENSE`](doc/LICENSE)).
