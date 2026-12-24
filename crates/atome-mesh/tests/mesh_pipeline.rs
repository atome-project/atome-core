// SPDX-License-Identifier: MIT

//! End-to-end integration tests for `atome-mesh` (`RzMesh`, `Hex2dMesh`, `HexZMesh`).
//!
//! Verifies build -> topology validation -> idempotent cold-reference thermal expansion
//! -> VTK unstructured geometry export across all three mesh geometries.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    reason = "integration tests assert pipeline invariants with explicit failure messages"
)]

use atome_mesh::{
    BoundaryCond, GeometryEngine, Hex2dMesh, HexSubdivision, HexZMesh, RzMesh,
    hex_ring_coords,
};

// - tests section                                                                    - //

#[test]
fn rz_mesh_build_validate_expand_vtk_pipeline() {
    let r_edges = vec![0.0, 1.5, 3.0, 5.0];
    let z_edges = vec![0.0, 10.0, 25.0];
    let regions = vec![0, 0, 1, 0, 1, 1];
    let mut mesh = RzMesh::new(r_edges, z_edges, regions, BoundaryCond::Vacuum)
        .expect("construct valid RzMesh");

    mesh.validate_topology().expect("initial RZ topology valid");
    assert_eq!(mesh.num_cells(), 6);
    let cold_vols = mesh.cell_volumes().to_vec();

    // Uniform thermal expansion: V' = V * (1 + eps_r)^2 * (1 + eps_z).
    let eps_r = 0.015;
    let eps_z = [0.02, 0.02];
    mesh.apply_expansion(eps_r, &eps_z)
        .expect("apply expansion");
    mesh.validate_topology()
        .expect("expanded RZ topology valid");
    let scale = (1.0 + eps_r) * (1.0 + eps_r) * (1.0 + eps_z[0]);
    for (cold, hot) in cold_vols.iter().zip(mesh.cell_volumes()) {
        let rel = ((hot / (cold * scale)) - 1.0).abs();
        assert!(rel < 1.0e-12, "RZ volume scaling error {rel}");
    }

    // Re-applying identical strains must be idempotent relative to cold reference.
    let hot_once = mesh.cell_volumes().to_vec();
    mesh.apply_expansion(eps_r, &eps_z)
        .expect("re-apply expansion");
    for (v1, v2) in hot_once.iter().zip(mesh.cell_volumes()) {
        assert!((v1 - v2).abs() < 1.0e-12, "expansion not idempotent");
    }

    let vtk = mesh.export_vtk_geometry();
    assert_eq!(vtk.offsets.len(), mesh.num_cells());
    assert_eq!(vtk.cell_types.len(), mesh.num_cells());
    assert_ne!(vtk.points, Vec::<[f64; 3]>::new());
    assert!(
        vtk.points
            .iter()
            .all(|p| p.iter().all(|coord| coord.is_finite()))
    );
}

#[test]
fn hex2d_and_hexz_pipeline() {
    let coords = hex_ring_coords(1);
    assert_eq!(coords.len(), 7);
    let regions = vec![0, 1, 1, 1, 1, 1, 1];

    for sub in [HexSubdivision::Hex1, HexSubdivision::Tri(1)] {
        let mut h2d = Hex2dMesh::new(
            &coords,
            &regions,
            12.0,
            sub,
            Some(1.0e-3),
            BoundaryCond::Vacuum,
        )
        .expect("construct Hex2dMesh");
        h2d.validate_topology().expect("Hex2d topology valid");
        let cold_2d = h2d.cell_volumes().to_vec();
        h2d.apply_expansion(0.01, &[]).expect("expand Hex2dMesh");
        let expected_2d = (1.0 + 0.01) * (1.0 + 0.01);
        for (c, h) in cold_2d.iter().zip(h2d.cell_volumes()) {
            assert!(((h / (c * expected_2d)) - 1.0).abs() < 1.0e-12);
        }
        let vtk2d = h2d.export_vtk_geometry();
        assert_eq!(vtk2d.offsets.len(), h2d.num_cells());
        assert_eq!(vtk2d.cell_types.len(), h2d.num_cells());

        h2d.apply_expansion(0.0, &[]).expect("reset Hex2dMesh");
        let z_edges = vec![0.0, 20.0, 50.0];
        let mut h3d = HexZMesh::new(h2d, z_edges, None, BoundaryCond::Vacuum)
            .expect("construct HexZMesh");
        h3d.validate_topology().expect("HexZ topology valid");
        assert_eq!(h3d.nz(), 2);
        let cold_3d = h3d.cell_volumes().to_vec();
        h3d.apply_expansion(0.01, &[0.02, 0.02])
            .expect("expand HexZMesh");
        let expected_3d = expected_2d * 1.02;
        for (c, h) in cold_3d.iter().zip(h3d.cell_volumes()) {
            assert!(((h / (c * expected_3d)) - 1.0).abs() < 1.0e-12);
        }
        let vtk3d = h3d.export_vtk_geometry();
        assert_eq!(vtk3d.offsets.len(), h3d.num_cells());
        assert_eq!(vtk3d.cell_types.len(), h3d.num_cells());
        assert!(
            vtk3d
                .points
                .iter()
                .all(|p| p.iter().all(|coord| coord.is_finite()))
        );
    }
}
