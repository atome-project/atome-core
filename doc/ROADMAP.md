# Roadmap — `atome-core`

This roadmap covers the **physics-agnostic** numerical foundation (`atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz`). Nuclear solver and reactor-family milestones live in [`atome-nuclear/doc/ROADMAP.md`](https://github.com/atome-project/atome-nuclear/blob/main/doc/ROADMAP.md).

---

## Milestones

### M15 (`v0.1.0`) — Physics-Agnostic Split *(Status: Complete)*
- Separated `atome-core` (4 general crates: `atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz`; `229` Creusot proofs, `11` Kani harnesses) from `atome-nuclear`.
- Removed `atome-data` dependency from `atome-mesh`; moved `VtkGeometryData` and pure hexagonal symmetry helpers into `atome-mesh`.

### M11 (`v0.2.0`) — Layered Formal Verification *(Status: Next — in [`atome-proof-layering`](https://github.com/atome-project/atome-proof-layering))*
- Discharge `Rocq` Layer 1 theorems covering Ozaki arithmetic, TT+dyadic quantization, PAV monotonicity, and conditional Wilks screening.
- Prototype opaque-op SIMD `Lane` traits and host panic-freedom audits for `atome-kernel`, `atome-mesh`, and `atome-uq`.

### M20 (`v0.4.0`) — General 3D `XYZ` & Unstructured Meshes *(Status: Planned)*
- Add Cartesian `XYZ` finite-volume meshes alongside `RZ` and hexagonal meshes in `atome-mesh`.
- Extend Creusot/Kani contracts for 3D structured indexing and general face-graph topology checks.

### M30 (`v0.8.0`) — Continuum Mechanics & Multi-Physics Mesh Primitives *(Status: Planned)*
- Support non-uniform 3D mesh deformation and contact-interface primitives reusable by CFD and thermo-mechanics solvers.

### M35 (`v1.0.0`) — Differentiable Sparse Linear Algebra *(Status: Planned)*
- Add verified sparse transpose/adjoint primitives supporting gradient-based optimization across physics domains.
