# atome-mesh

Unified polyhedral finite-volume mesh topology, idempotent thermal expansion, 3D continuum nodal deformation, and surface contact mechanics for **[`atome-core`](https://github.com/atome-project/atome-core)**.

## Crate Boundary & Architecture

- **Dependencies:** depends only on `atome-kernel` and `thiserror` (`atome-viz` is a dev-dependency for VTU round-trip integration tests). Zero nuclear-physics types or solver dependencies.
- **Safety:** `#![forbid(unsafe_code)]`; every mesh validates cell metrics, unique undirected interior faces, and `atome-kernel` graph/CSR invariants at construction time and after deformation.
- **Cold-reference idempotence:** every mesh stores immutable cold-state geometry alongside active metrics so repeated thermal expansions and 3D displacement updates never accumulate floating-point drift and maintain a strong rollback guarantee on invalid inputs.
- **Automated tests:** `31` tests (`12` unit + `7` integration across `mesh_pipeline`, `xyz_mesh_integration`, and `continuum_integration` + `12` doc-tests).

## Capabilities & Modules

| Module | Public Types / Entry Points | Purpose |
| :--- | :--- | :--- |
| `engine` (re-exported at root) | `GeometryEngine`, `FaceDescriptor`, `FaceKind`, `BoundaryCond`, `VtkGeometryData` | Unified finite-volume cell-face trait, `Arc`-shared boundary conditions (zero per-face heap clone), Creusot-verified topology checks, and pure VTK geometry export |
| `rz` | `RzMesh` | 2D axisymmetric cylindrical `(r, z)` meshes (`iz * nr + ir`) with exact annular volumes and `VTK_QUAD` (`9`) export |
| `hex` | `Hex2dMesh`, `HexZMesh`, `HexSubdivision`, `AxialCoord`, `hex_ring_coords`, `hex_sector120_coords` | 2D flat-topped hexagonal (`Hex1`, `Tri(k)`) and extruded 3D Hex-Z meshes with exact integer `(u, v)` vertex interning, `120°` rotational quotient stitching, flat sorted lookup tables, and `VTK_WEDGE`/`VTK_HEXAGONAL_PRISM` export |
| `xyz` | `Xyz3dMesh`, `XyzBoundaryConds`, `XyzBoundarySide` | Structured 3D Cartesian meshes (`i + nx * (j + ny * k)`), 6-plane boundary assignments, anisotropic zero-allocation thermal expansion, and `VTK_HEXAHEDRON` (`12`) export |
| `pin_cutout` | `PinCutoutHex2dMesh`, `PinCutoutHexZMesh`, `CutoutKind`, `CutoutSaInfo`, `CutoutCellRole` | Conformal embedded Voronoi pin-lattice cutouts (`271`-pin, `91`-pin, `31`-pin, `85`-rod) using dense `PinLatticeGrid` lookup and fixed-point flat tick stitching |
| `continuum` | `DeformationField3d`, `ContactInterface`, `ContactPair`, `ContactState` | Idempotent 3D hexahedral nodal deformation (`Xyz3dMesh::apply_node_displacement`) with `2×2×2` Gauss–Legendre volume/centroid integration and inversion rejection, plus Signorini normal penalty, Coulomb stick/slip friction, and thermal gap conductance |
| `error` | `MeshError`, `MeshResult` | Structured fail-closed geometry, topology, expansion, and cutout errors |

## Quick Examples

Build a structured 3D Cartesian mesh, apply a 3D nodal deformation field, and export `VTK_HEXAHEDRON` geometry:

```rust
use atome_mesh::{
    BoundaryCond, DeformationField3d, GeometryEngine, MeshError, Xyz3dMesh,
};

fn build_and_deform() -> Result<Xyz3dMesh, MeshError> {
    let mut mesh = Xyz3dMesh::uniform(
        [2, 2, 2],
        [2.0, 2.0, 4.0],
        [0.0, 0.0, 0.0],
        &BoundaryCond::Vacuum,
    )?;
    let disp = DeformationField3d::from_cold_nodes(2, 2, 2, mesh.cold_nodes_cm(), |p| {
        [0.05 * p[2], 0.0, 0.0]
    })?;
    mesh.apply_node_displacement(&disp)?;
    mesh.validate_topology()?;
    let vtk = mesh.export_vtk_geometry();
    assert_eq!(vtk.cell_types, vec![12; 8]); // VTK_HEXAHEDRON
    Ok(mesh)
}
```

## Verification Commands (from repo root)

```bash
cargo test -p atome-mesh --locked
cargo clippy -p atome-mesh --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc -p atome-mesh --no-deps
```

## Documentation & Links

- API reference: <https://docs.rs/atome-mesh>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`../../LICENSE`)
- Documentation: CC-BY 4.0 (`../../doc/LICENSE`)
