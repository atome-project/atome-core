// SPDX-License-Identifier: MIT

//! Unified polyhedral cell-face mesh, thermal expansion, and 3D continuum deformation
//! (`RZ`, `Hex2D`, `HexZ`, `XYZ`).
//!
//! Defines the [`GeometryEngine`] contract shared by `RzMesh`, `Hex2dMesh`, `HexZMesh`,
//! `Xyz3dMesh`, `PinCutoutHex2dMesh`, and `PinCutoutHexZMesh`. Every mesh enforces finite positive cell
//! metrics, unique undirected interior face pairs, and Creusot-verified graph/CSR
//! invariants (`atome_kernel::graph::{validate_mesh_graph, validate_cell_face_refs}`),
//! with idempotent cold-reference thermal expansion verified by
//! `verify_expansion_topology_preserved`.
//!
//! # Examples
//!
//! ```
//! use atome_mesh::{BoundaryCond, GeometryEngine, MeshError, RzMesh};
//!
//! # fn main() -> Result<(), MeshError> {
//! let mesh = RzMesh::new(
//!     vec![0.0, 1.0, 2.0],
//!     vec![0.0, 1.0],
//!     vec![0, 1],
//!     BoundaryCond::Vacuum,
//! )?;
//! assert_eq!(mesh.num_cells(), 2);
//! mesh.validate_topology()?;
//! # Ok(())
//! # }
//! ```
//!
//! Build a 1-ring hexagonal mesh and verify its topology:
//!
//! ```
//! use atome_mesh::{
//!     BoundaryCond, GeometryEngine, Hex2dMesh, HexSubdivision, MeshError, hex_ring_coords,
//! };
//!
//! # fn main() -> Result<(), MeshError> {
//! let coords = hex_ring_coords(1);
//! let regions = vec![0; coords.len()];
//! let mesh = Hex2dMesh::new(
//!     &coords,
//!     &regions,
//!     10.0,
//!     HexSubdivision::Hex1,
//!     None,
//!     BoundaryCond::Vacuum,
//! )?;
//! assert_eq!(mesh.num_cells(), 7);
//! mesh.validate_topology()?;
//! # Ok(())
//! # }
//! ```
//!
//! Export VTK unstructured geometry from an `RzMesh`:
//!
//! ```
//! use atome_mesh::{BoundaryCond, GeometryEngine, MeshError, RzMesh};
//!
//! # fn main() -> Result<(), MeshError> {
//! let mesh = RzMesh::new(
//!     vec![0.0, 1.0],
//!     vec![0.0, 2.0],
//!     vec![0],
//!     BoundaryCond::Vacuum,
//! )?;
//! let vtk = mesh.export_vtk_geometry();
//! assert_eq!(vtk.offsets.len(), 1);
//! # Ok(())
//! # }
//! ```
//!
//! Build a structured 3D Cartesian `Xyz3dMesh` and export `VTK_HEXAHEDRON` (`12`) cells:
//!
//! ```
//! use atome_mesh::{
//!     BoundaryCond, GeometryEngine, MeshError, Xyz3dMesh, XyzBoundaryConds,
//!     XyzBoundarySide,
//! };
//!
//! # fn main() -> Result<(), MeshError> {
//! let bcs = XyzBoundaryConds::uniform(&BoundaryCond::Vacuum)
//!     .with_side(XyzBoundarySide::Left, BoundaryCond::Reflective);
//! let mesh = Xyz3dMesh::with_boundaries(
//!     vec![1.0, 1.0],
//!     vec![2.0],
//!     vec![3.0],
//!     [0.0, 0.0, 0.0],
//!     vec![0, 0],
//!     bcs,
//! )?;
//! assert_eq!(mesh.num_cells(), 2);
//! assert_eq!(mesh.export_vtk_geometry().cell_types, vec![12, 12]);
//! # Ok(())
//! # }
//! ```
//!
//! Apply an idempotent 3D nodal deformation field to an `Xyz3dMesh`:
//!
//! ```
//! use atome_mesh::{
//!     BoundaryCond, DeformationField3d, GeometryEngine, MeshError, Xyz3dMesh,
//! };
//!
//! # fn main() -> Result<(), MeshError> {
//! let mut mesh = Xyz3dMesh::uniform([2, 2, 2], [2.0, 2.0, 4.0], [0.0; 3], &BoundaryCond::Vacuum)?;
//! let disp = DeformationField3d::from_cold_nodes(2, 2, 2, mesh.cold_nodes_cm(), |p| {
//!     [0.05 * p[2], 0.0, 0.0]
//! })?;
//! mesh.apply_node_displacement(&disp)?;
//! mesh.validate_topology()?;
//! # Ok(())
//! # }
//! ```

pub mod continuum;
mod engine;
pub mod error;
mod expansion;
pub mod hex;
pub mod pin_cutout;
pub mod rz;
pub mod xyz;
pub use continuum::{ContactInterface, ContactPair, ContactState, DeformationField3d};
pub(crate) use engine::BuiltMeshGeom;
#[cfg(test)]
pub(crate) use engine::check_expansion_preserved;
pub use engine::{
    BoundaryCond, FaceDescriptor, FaceKind, GeometryEngine, VtkGeometryData,
};
pub use error::{MeshError, Result as MeshResult};
pub(crate) use expansion::{
    PlanarExpansionBounds, extrude_planar_geometry_3d, resolve_extruded_regions,
    scale_extruded_3d_in_place, scale_planar_expansion_in_place,
    validate_extruded_axial_expansion, validate_extruded_z_edges,
    validate_planar_expansion,
};

pub use hex::{
    AxialCoord, Hex2dMesh, HexSubdivision, HexZMesh, canonical_sector120_coord,
    hex_ring_coords, hex_ring_of, hex_sector120_coords, in_sector120_fundamental,
};
pub use pin_cutout::{
    CutoutCellRole, CutoutKind, CutoutSaInfo, PinCutoutHex2dMesh, PinCutoutHexZMesh,
};
pub use rz::RzMesh;
pub use xyz::{Xyz3dMesh, XyzBoundaryConds, XyzBoundarySide};

// - constants section                                                                - //

/// Human-readable crate identifier returned by CLI diagnostics.
pub const CRATE_NAME: &str = "atome-mesh";

// - functions section                                                                - //

/// Smoke link check exercising `atome-kernel` linkage.
#[must_use]
pub fn smoke_link() -> u32 {
    atome_kernel::smoke_checked_add(1, 0)
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;
    use std::sync::Arc;

    use super::*;

    #[test]
    fn rz_mesh_volumes_expansion_idempotence_and_vtk() {
        let mut rz = RzMesh::new(
            vec![0.0, 5.0, 10.0],
            vec![0.0, 10.0, 30.0],
            vec![0, 1, 0, 1],
            BoundaryCond::DirichletZero,
        )
        .expect("rz mesh");
        assert_eq!(rz.num_cells(), 4);
        assert!(rz.validate_topology().is_ok());

        let total_vol: f64 = rz.cell_volumes().iter().sum();
        let expected = PI * 100.0 * 30.0;
        assert!((total_vol - expected).abs() < 1e-10);

        let before_faces: Vec<(usize, Option<usize>)> = rz
            .faces()
            .iter()
            .map(|f| {
                let n = match f.kind {
                    FaceKind::Interior { neighbor, .. } => Some(neighbor),
                    FaceKind::Boundary(_) => None,
                };
                (f.owner, n)
            })
            .collect();

        // Apply expansion twice with same strains -> idempotent!
        rz.apply_expansion(0.02, &[0.01, 0.03]).expect("expand 1");
        let vols_1 = rz.cell_volumes().to_vec();
        rz.apply_expansion(0.02, &[0.01, 0.03]).expect("expand 2");
        assert_eq!(vols_1, rz.cell_volumes());
        assert!(rz.validate_topology().is_ok());

        let after_faces: Vec<(usize, Option<usize>)> = rz
            .faces()
            .iter()
            .map(|f| {
                let n = match f.kind {
                    FaceKind::Interior { neighbor, .. } => Some(neighbor),
                    FaceKind::Boundary(_) => None,
                };
                (f.owner, n)
            })
            .collect();
        assert_eq!(before_faces, after_faces);

        let expanded_vol: f64 = rz.cell_volumes().iter().sum();
        let expected_exp = PI * (10.2_f64).powi(2) * (10.0 * 1.01 + 20.0 * 1.03);
        assert!((expanded_vol - expected_exp).abs() < 1e-9);

        let vtk = rz.export_vtk_geometry();
        assert_eq!(vtk.points.len(), 9);
        assert_eq!(vtk.cell_types, vec![9, 9, 9, 9]);
        assert_eq!(vtk.offsets, vec![4, 8, 12, 16]);
    }

    #[test]
    fn hex2d_and_hexz_volumes_topology_and_vtk() {
        let coords = hex_ring_coords(1);
        assert_eq!(coords.len(), 7);
        let regions: Vec<usize> = coords
            .iter()
            .map(|c| usize::from(!(c.q == 0 && c.r == 0)))
            .collect();
        let pitch = 17.99_f64;
        let sqrt3 = 3.0_f64.sqrt();
        let hex_area = 0.5 * sqrt3 * pitch * pitch;

        for sub in [
            HexSubdivision::Hex1,
            HexSubdivision::Tri(1),
            HexSubdivision::Tri(2),
        ] {
            let mut h2d = Hex2dMesh::new(
                &coords,
                &regions,
                pitch,
                sub,
                Some(1e-4),
                BoundaryCond::DirichletZero,
            )
            .expect("hex2d");
            assert!(h2d.validate_topology().is_ok());
            let total_area: f64 = h2d.cell_volumes().iter().sum();
            assert!((total_area - 7.0 * hex_area).abs() < 1e-8);
            assert_eq!(h2d.axial_buckling_sq(), Some(1e-4));

            h2d.apply_expansion(0.01, &[0.0]).expect("expand hex2d");
            let exp_area: f64 = h2d.cell_volumes().iter().sum();
            assert!((exp_area - 7.0 * hex_area * 1.01 * 1.01).abs() < 1e-8);
            assert!(h2d.validate_topology().is_ok());

            let vtk2 = h2d.export_vtk_geometry();
            assert_eq!(vtk2.cell_types.len(), h2d.num_cells());

            let hz = HexZMesh::new(
                Hex2dMesh::new(
                    &coords,
                    &regions,
                    pitch,
                    sub,
                    None,
                    BoundaryCond::DirichletZero,
                )
                .unwrap(),
                vec![0.0, 50.0, 100.0],
                None,
                BoundaryCond::DirichletZero,
            )
            .expect("hexz");
            assert!(hz.validate_topology().is_ok());
            assert_eq!(hz.num_cells(), 2 * h2d.num_cells());
            let total_vol: f64 = hz.cell_volumes().iter().sum();
            assert!((total_vol - 7.0 * hex_area * 100.0).abs() < 1e-6);

            let vtk3 = hz.export_vtk_geometry();
            assert_eq!(vtk3.cell_types.len(), hz.num_cells());
            match sub {
                HexSubdivision::Hex1 => {
                    assert!(vtk3.cell_types.iter().all(|&t| t == 16));
                }
                HexSubdivision::Tri(_) => {
                    assert!(vtk3.cell_types.iter().all(|&t| t == 13));
                }
            }
        }
    }

    #[test]
    fn boundary_cond_arc_sharing_and_inplace_expansion_preserves_c4_and_rollback() {
        assert!(std::mem::size_of::<BoundaryCond>() <= 24);
        assert!(std::mem::size_of::<FaceDescriptor>() <= 72);
        assert_eq!(BoundaryCond::Vacuum.marshak_albedo(32), Some(0.0));
        assert_eq!(BoundaryCond::Reflective.marshak_albedo(32), Some(1.0));

        let expected_arc: Arc<[f64]> = Arc::from(vec![0.25; 33]);
        let shared = BoundaryCond::Albedo(Arc::clone(&expected_arc));
        let coords = hex_ring_coords(1);
        let regs = vec![0_usize; coords.len()];
        let base =
            Hex2dMesh::new(&coords, &regs, 17.90, HexSubdivision::Hex1, None, shared)
                .unwrap();
        // Every exterior face shares the same Arc<[f64]> allocation with zero per-face heap clone.
        for f in base.faces() {
            if let FaceKind::Boundary(BoundaryCond::Albedo(a)) = &f.kind {
                assert!(Arc::ptr_eq(a, &expected_arc));
            }
        }

        let mut hz =
            HexZMesh::new(base, vec![0.0, 20.0, 50.0], None, BoundaryCond::Vacuum)
                .unwrap();
        let faces_before = hz.faces().to_vec();
        hz.apply_expansion(0.02, &[0.01, 0.03]).unwrap();
        check_expansion_preserved(hz.num_cells(), &faces_before, hz.faces()).unwrap();
        assert!(hz.validate_topology().is_ok());

        // Overflowing strain must fail cleanly without mutating any mesh field.
        let snapshot = hz.clone();
        assert!(hz.apply_expansion(1.0e308, &[0.0]).is_err());
        assert_eq!(hz, snapshot);

        let mut rz = RzMesh::new(
            vec![1.0, 5.0, 10.0],
            vec![0.0, 10.0, 30.0],
            vec![0, 1, 0, 1],
            BoundaryCond::Vacuum,
        )
        .unwrap();
        let rz_faces_before = rz.faces().to_vec();
        rz.apply_expansion(0.015, &[0.01, 0.02]).unwrap();
        check_expansion_preserved(rz.num_cells(), &rz_faces_before, rz.faces()).unwrap();
        assert!(rz.validate_topology().is_ok());
        let rz_snap = rz.clone();
        assert!(rz.apply_expansion(1.0e308, &[0.0]).is_err());
        assert_eq!(rz, rz_snap);
    }
}
