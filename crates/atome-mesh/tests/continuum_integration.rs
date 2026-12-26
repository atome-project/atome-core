// SPDX-License-Identifier: MIT

//! Integration tests for non-uniform 3D hexahedral bending/bowing deformation,
//! idempotent re-application, element-inversion rejection, and Signorini contact
//! complementarity with Coulomb friction and thermal contact conductance continuity.

use std::error::Error;
use std::f64::consts::PI;

use atome_mesh::{
    BoundaryCond, ContactInterface, ContactState, DeformationField3d, GeometryEngine,
    Xyz3dMesh,
};

// - tests section                                                                    - //

#[test]
fn xyz_3d_bending_bowing_idempotence_and_volume_preservation()
-> Result<(), Box<dyn Error>> {
    let (nx, ny, nz) = (3, 3, 6);
    let (lx, ly, lz) = (3.0, 3.0, 12.0);
    let mut mesh =
        Xyz3dMesh::uniform([nx, ny, nz], [lx, ly, lz], [0.0; 3], &BoundaryCond::Vacuum)?;
    let vol_cold: f64 = mesh.cell_volumes().iter().sum();
    let faces_before: Vec<(usize, usize)> = mesh
        .faces()
        .iter()
        .map(|f| {
            let nb = match f.kind {
                atome_mesh::FaceKind::Interior { neighbor, .. } => neighbor,
                atome_mesh::FaceKind::Boundary(_) => usize::MAX,
            };
            (f.owner, nb)
        })
        .collect();

    // Volume-preserving sinusoidal fuel-assembly bowing + slight transverse shear.
    let bow_amp = 0.35_f64;
    let disp =
        DeformationField3d::from_cold_nodes(nx, ny, nz, mesh.cold_nodes_cm(), |p| {
            let dx = bow_amp * (PI * p[2] / lz).sin();
            let dy = 0.15 * (PI * p[2] / lz).sin() * (p[0] / lx);
            [dx, dy, 0.0]
        })?;
    assert!(disp.max_displacement_norm_cm() > bow_amp);

    mesh.apply_node_displacement(&disp)?;
    let snap_1 = mesh.clone();
    mesh.validate_topology()?;

    // Re-applying the same field from cold reference is strictly idempotent.
    mesh.apply_node_displacement(&disp)?;
    assert_eq!(mesh, snap_1);

    // Pure lateral shift per z-plane preserves total volume to machine precision.
    let vol_bowed: f64 = mesh.cell_volumes().iter().sum();
    assert!(
        (vol_bowed - vol_cold).abs() / vol_cold < 1.0e-12,
        "bowing altered volume: cold={vol_cold}, bowed={vol_bowed}"
    );

    // Face connectivity (owners & neighbors) is strictly invariant.
    let faces_after: Vec<(usize, usize)> = mesh
        .faces()
        .iter()
        .map(|f| {
            let nb = match f.kind {
                atome_mesh::FaceKind::Interior { neighbor, .. } => neighbor,
                atome_mesh::FaceKind::Boundary(_) => usize::MAX,
            };
            (f.owner, nb)
        })
        .collect();
    assert_eq!(faces_before, faces_after);
    Ok(())
}

#[test]
fn xyz_deformation_rejects_inversion_and_rolls_back() -> Result<(), Box<dyn Error>> {
    let mut mesh =
        Xyz3dMesh::uniform([2, 2, 2], [2.0, 2.0, 2.0], [0.0; 3], &BoundaryCond::Vacuum)?;
    let snap = mesh.clone();

    // Push x=0 corner past x=1 plane to invert cell (0, 0, 0).
    let mut bad = DeformationField3d::zero(2, 2, 2)?;
    bad.set_node_displacement(0, 0, 0, [1.5, 0.0, 0.0])?;
    let err = mesh.apply_node_displacement(&bad);
    assert!(err.is_err());
    // Strong rollback guarantee: mesh is completely unchanged.
    assert_eq!(mesh, snap);

    // Dimension mismatch must also fail cleanly without mutation.
    let wrong_dim = DeformationField3d::zero(3, 2, 2)?;
    assert!(mesh.apply_node_displacement(&wrong_dim).is_err());
    assert_eq!(mesh, snap);

    // Returning zero displacement restores cold coordinates exactly and metrics to ~1e-14.
    let mut stretch = DeformationField3d::zero(2, 2, 2)?;
    stretch.set_node_displacement(2, 2, 2, [0.5, 0.5, 0.5])?;
    mesh.apply_node_displacement(&stretch)?;
    assert_ne!(mesh, snap);
    mesh.apply_node_displacement(&DeformationField3d::zero(2, 2, 2)?)?;
    assert_eq!(mesh.nodes_cm(), snap.nodes_cm());
    for (&v, &v0) in mesh.cell_volumes().iter().zip(snap.cell_volumes().iter()) {
        assert!((v - v0).abs() < 1.0e-14);
    }
    for (c, c0) in mesh
        .cell_centroids()
        .iter()
        .zip(snap.cell_centroids().iter())
    {
        for axis in 0..3 {
            assert!((c[axis] - c0[axis]).abs() < 1.0e-14);
        }
    }
    for (f, f0) in mesh.faces().iter().zip(snap.faces().iter()) {
        assert!((f.area_cm2 - f0.area_cm2).abs() < 1.0e-14);
        assert!((f.d_owner_cm - f0.d_owner_cm).abs() < 1.0e-14);
        assert_eq!(f.owner, f0.owner);
    }
    Ok(())
}

#[test]
fn contact_signorini_coulomb_and_thermal_conductance_continuity()
-> Result<(), Box<dyn Error>> {
    // Two adjacent 1x1x2 hex columns separated by an initial 0.2 cm gap along +x.
    let mut master = Xyz3dMesh::uniform(
        [1, 1, 2],
        [1.0, 2.0, 4.0],
        [0.0, 0.0, 0.0],
        &BoundaryCond::Vacuum,
    )?;
    let mut slave = Xyz3dMesh::uniform(
        [1, 1, 2],
        [1.0, 2.0, 4.0],
        [1.2, 0.0, 0.0],
        &BoundaryCond::Vacuum,
    )?;

    let m_right: Vec<usize> = master
        .faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| (f.center_cm[0] - 1.0).abs() < 1.0e-12)
        .map(|(i, _)| i)
        .collect();
    let s_left: Vec<usize> = slave
        .faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| (f.center_cm[0] - 1.2).abs() < 1.0e-12)
        .map(|(i, _)| i)
        .collect();
    assert_eq!(m_right.len(), 2);
    assert_eq!(s_left.len(), 2);

    let k_n = 1.0e5_f64;
    let mu = 0.4_f64;
    let (h_solid, k_gas, rough) = (1.5_f64, 0.25_f64, 0.05_f64);
    let mut iface = ContactInterface::pair_two_meshes(
        &master,
        &m_right,
        &slave,
        &s_left,
        [1.0, 0.0, 0.0],
        k_n,
        mu,
    )?
    .with_thermal(h_solid, k_gas, rough)?;

    // Initially open with gap = +0.2 cm -> zero pressure, exact complementarity.
    assert!(
        iface
            .pairs()
            .iter()
            .all(|p| p.state() == ContactState::Open)
    );
    assert!((iface.max_complementarity_residual()).abs() < 1.0e-15);
    assert!(iface.total_normal_force().abs() < 1.0e-15);

    // Bow master outward by +0.25 cm on bottom half (closed, penetration = 0.05 cm)
    // and keep top gap open (+0.15 cm).
    let d_master =
        DeformationField3d::from_cold_nodes(1, 1, 2, master.cold_nodes_cm(), |p| {
            if p[2] < 2.1 {
                [0.25, 0.0, 0.0]
            } else {
                [0.05, 0.0, 0.0]
            }
        })?;
    master.apply_node_displacement(&d_master)?;

    // Also test non-trivial slave translation = 0.0 cm.
    slave.apply_node_displacement(&DeformationField3d::zero(1, 1, 2)?)?;

    // Wait: both master faces are averaged by their deformed centers; check signs!
    iface.update_from_two_meshes(&master, &slave, &[[300.0, 400.0], [100.0, 0.0]])?;
    assert!(iface.max_complementarity_residual() < 1.0e-14);

    // Direct gap sweep verifying exact Signorini complementarity, Stick/Slip, and continuity
    // of thermal conductance across gap = 0.
    let gaps = [0.20, 0.05];
    iface.update_gaps(&gaps, &[[10.0, 0.0], [10.0, 0.0]])?;
    assert_eq!(iface.pairs()[0].state(), ContactState::Open);
    assert_eq!(iface.pairs()[1].state(), ContactState::Open);
    let h_open_eps = iface.pairs()[1].h_conductance;

    iface.update_gaps(&[1.0e-9, -1.0e-9], &[[0.0, 0.0], [0.0, 0.0]])?;
    let h_plus = iface.pairs()[0].h_conductance;
    let h_minus = iface.pairs()[1].h_conductance;
    assert!(
        (h_plus - h_minus).abs() < 1.0e-3,
        "conductance jump across g=0: h+={h_plus}, h-={h_minus}"
    );
    assert!(h_minus > h_open_eps);

    // Deep penetration with Stick (pair 0) vs Slip (pair 1).
    // g = -0.02 -> p_n = 2000.0 -> Coulomb limit = 0.4 * 2000 = 800.0.
    iface.update_gaps(&[-0.02, -0.02], &[[300.0, 400.0], [600.0, 800.0]])?;
    assert_eq!(iface.pairs()[0].state(), ContactState::Stick);
    assert!((iface.pairs()[0].t_tangential[0] - 300.0).abs() < 1.0e-12);
    assert!((iface.pairs()[0].t_tangential[1] - 400.0).abs() < 1.0e-12);

    assert_eq!(iface.pairs()[1].state(), ContactState::Slip);
    let t1 = iface.pairs()[1].t_tangential;
    let t1_norm = t1[0].hypot(t1[1]);
    assert!((t1_norm - 800.0).abs() < 1.0e-10);
    assert!((t1[0] - 480.0).abs() < 1.0e-10);
    assert!((t1[1] - 640.0).abs() < 1.0e-10);
    assert!(iface.max_complementarity_residual() < 1.0e-14);

    // Heat flux density matches h_c * (T_master - T_slave).
    let q = iface.heat_flux_density(&[700.0, 750.0], &[650.0, 650.0])?;
    assert!((q[0] - iface.pairs()[0].h_conductance * 50.0).abs() < 1.0e-9);
    assert!((q[1] - iface.pairs()[1].h_conductance * 100.0).abs() < 1.0e-9);

    // Same-mesh pairing uses Creusot-verified validate_contact_pairs and rejects self-pairs.
    assert!(
        ContactInterface::pair_same_mesh(
            &master,
            &[m_right[0]],
            &[m_right[0]],
            [1.0, 0.0, 0.0],
            k_n,
            mu,
        )
        .is_err()
    );
    Ok(())
}
