// SPDX-License-Identifier: MIT

//! Idempotent cold-reference thermal expansion and 2D→3D extrusion helpers shared by
//! hexagonal and pin-cutout meshes in `atome-mesh`.

use crate::engine::{
    BoundaryCond, BuiltMeshGeom, FaceDescriptor, FaceKind, GeometryEngine,
};
use crate::error::MeshError;

// - structures section                                                               - //

/// Summary bounds `(min_vol, max_vol, min_area, max_area)` from a validated
/// 2D planar radial expansion, used to pre-flight 3D extruded expansions with zero allocations.
pub(crate) struct PlanarExpansionBounds {
    pub(crate) min_vol: f64,
    pub(crate) max_vol: f64,
    pub(crate) min_area: f64,
    pub(crate) max_area: f64,
}

// - functions section                                                                - //

/// Pre-flight read-only validation of planar radial expansion `s = 1 + eps_r` against immutable
/// cold-reference arrays (zero allocations; guarantees rollback safety before in-place mutation).
#[allow(
    clippy::too_many_arguments,
    reason = "borrows immutable cold-reference SoA arrays without copying"
)]
pub(crate) fn validate_planar_expansion(
    mesh_name: &str,
    eps_r: f64,
    eps_z: &[f64],
    cold_pitch_cm: f64,
    cold_points_2d: &[[f64; 2]],
    cold_volumes: &[f64],
    cold_centroids: &[[f64; 3]],
    faces: &[FaceDescriptor],
    cold_face_areas: &[f64],
    cold_face_d_owner: &[f64],
    cold_face_d_neighbor: &[Option<f64>],
    cold_face_centers: &[[f64; 3]],
) -> Result<PlanarExpansionBounds, MeshError> {
    if !eps_r.is_finite() || eps_r <= -1.0 {
        return Err(MeshError::Expansion(format!(
            "invalid radial strain eps_r={eps_r}"
        )));
    }
    if eps_z.iter().any(|&e| !e.is_finite() || e <= -1.0) {
        return Err(MeshError::Expansion(
            "eps_z contains invalid strain <= -1.0 or non-finite".to_string(),
        ));
    }
    let s = 1.0 + eps_r;
    let s2 = s * s;
    let new_pitch = cold_pitch_cm * s;
    if !new_pitch.is_finite() || new_pitch <= 0.0 {
        return Err(MeshError::Expansion(format!(
            "expanded {mesh_name} pitch_cm underflowed/overflowed"
        )));
    }
    if cold_points_2d
        .iter()
        .any(|p| !(p[0] * s).is_finite() || !(p[1] * s).is_finite())
        || cold_centroids.iter().any(|c| {
            !(c[0] * s).is_finite() || !(c[1] * s).is_finite() || !c[2].is_finite()
        })
    {
        return Err(MeshError::Expansion(format!(
            "expanded {mesh_name} coordinates became non-finite"
        )));
    }
    let mut min_vol_2d = f64::INFINITY;
    let mut max_vol_2d = 0.0_f64;
    for &v0 in cold_volumes {
        let v = v0 * s2;
        if !v.is_finite() || v <= 0.0 {
            return Err(MeshError::Expansion(format!(
                "expanded {mesh_name} volume became non-finite or non-positive"
            )));
        }
        min_vol_2d = min_vol_2d.min(v);
        max_vol_2d = max_vol_2d.max(v);
    }
    let mut min_area_2d = f64::INFINITY;
    let mut max_area_2d = 0.0_f64;
    for (f_idx, f) in faces.iter().enumerate() {
        let a = cold_face_areas[f_idx] * s;
        let d_own = cold_face_d_owner[f_idx] * s;
        let c0 = cold_face_centers[f_idx];
        if !a.is_finite()
            || a <= 0.0
            || !d_own.is_finite()
            || d_own <= 0.0
            || !(c0[0] * s).is_finite()
            || !(c0[1] * s).is_finite()
            || !c0[2].is_finite()
        {
            return Err(MeshError::Expansion(format!(
                "expanded {mesh_name} face metric became non-finite or non-positive"
            )));
        }
        if matches!(f.kind, FaceKind::Interior { .. }) {
            let dn0 = cold_face_d_neighbor[f_idx].ok_or_else(|| {
                MeshError::Expansion(format!(
                    "{mesh_name} interior face missing cold d_neighbor"
                ))
            })?;
            let dn = dn0 * s;
            if !dn.is_finite() || dn <= 0.0 {
                return Err(MeshError::Expansion(format!(
                    "expanded {mesh_name} interior d_neighbor became non-finite or non-positive"
                )));
            }
        }
        min_area_2d = min_area_2d.min(a);
        max_area_2d = max_area_2d.max(a);
    }
    Ok(PlanarExpansionBounds {
        min_vol: min_vol_2d,
        max_vol: max_vol_2d,
        min_area: min_area_2d,
        max_area: max_area_2d,
    })
}

/// Scales planar 2D geometry metrics in place from immutable cold-reference arrays without
/// allocating or altering topology (`owner`, `neighbor`, or `BoundaryCond`).
#[allow(
    clippy::too_many_arguments,
    reason = "mutates planar SoA arrays in place from immutable cold references"
)]
pub(crate) fn scale_planar_expansion_in_place(
    eps_r: f64,
    cold_pitch_cm: f64,
    pitch_cm: &mut f64,
    cold_points_2d: &[[f64; 2]],
    points_2d: &mut [[f64; 2]],
    cold_volumes: &[f64],
    volumes: &mut [f64],
    cold_centroids: &[[f64; 3]],
    centroids: &mut [[f64; 3]],
    faces: &mut [FaceDescriptor],
    cold_face_areas: &[f64],
    cold_face_d_owner: &[f64],
    cold_face_d_neighbor: &[Option<f64>],
    cold_face_centers: &[[f64; 3]],
) {
    let s = 1.0 + eps_r;
    let s2 = s * s;
    *pitch_cm = cold_pitch_cm * s;
    for (dst, &p0) in points_2d.iter_mut().zip(cold_points_2d.iter()) {
        *dst = [p0[0] * s, p0[1] * s];
    }
    for (dst, &v0) in volumes.iter_mut().zip(cold_volumes.iter()) {
        *dst = v0 * s2;
    }
    for (dst, &c0) in centroids.iter_mut().zip(cold_centroids.iter()) {
        *dst = [c0[0] * s, c0[1] * s, c0[2]];
    }
    for (f_idx, f) in faces.iter_mut().enumerate() {
        f.area_cm2 = cold_face_areas[f_idx] * s;
        f.d_owner_cm = cold_face_d_owner[f_idx] * s;
        let c0 = cold_face_centers[f_idx];
        f.center_cm = [c0[0] * s, c0[1] * s, c0[2]];
        if let FaceKind::Interior { d_neighbor_cm, .. } = &mut f.kind
            && let Some(dn0) = cold_face_d_neighbor[f_idx]
        {
            *d_neighbor_cm = dn0 * s;
        }
    }
}

/// Validates axial `eps_z` expansion against `cold_z_edges` and 2D planar expansion bounds
/// without heap allocation, returning `(min_dz, max_dz)` on success.
pub(crate) fn validate_extruded_axial_expansion(
    mesh_name: &str,
    cold_z_edges: &[f64],
    eps_z: &[f64],
    planar: &PlanarExpansionBounds,
) -> Result<(), MeshError> {
    let nz = cold_z_edges.len().saturating_sub(1);
    if !(eps_z.len() == 1 || eps_z.len() == nz) {
        return Err(MeshError::Expansion(format!(
            "eps_z length ({}) must be 1 or nz ({nz})",
            eps_z.len()
        )));
    }
    if eps_z.iter().any(|&e| !e.is_finite() || e <= -1.0) {
        return Err(MeshError::Expansion(
            "eps_z contains invalid strain <= -1.0 or non-finite".to_string(),
        ));
    }
    let mut z_cur = cold_z_edges[0];
    if !z_cur.is_finite() {
        return Err(MeshError::Expansion(format!(
            "{mesh_name} cold_z_edges[0] is non-finite"
        )));
    }
    let mut min_dz = f64::INFINITY;
    let mut max_dz = 0.0_f64;
    for iz in 0..nz {
        let ez = if eps_z.len() == 1 {
            eps_z[0]
        } else {
            eps_z[iz]
        };
        let dz0 = cold_z_edges[iz + 1] - cold_z_edges[iz];
        let z_next = z_cur + dz0 * (1.0 + ez);
        let dz = z_next - z_cur;
        if !z_next.is_finite()
            || z_next <= z_cur
            || !dz.is_finite()
            || dz <= 0.0
            || (0.5 * dz) <= 0.0
        {
            return Err(MeshError::Expansion(format!(
                "expanded {mesh_name} z_edges are non-finite or not strictly ascending"
            )));
        }
        min_dz = min_dz.min(dz);
        max_dz = max_dz.max(dz);
        z_cur = z_next;
    }
    let min_vol = planar.min_vol * min_dz;
    let max_vol = planar.max_vol * max_dz;
    let min_area = planar.min_area * min_dz;
    let max_area = planar.max_area * max_dz;
    if !(0.5 * max_dz).is_finite()
        || !min_vol.is_finite()
        || min_vol <= 0.0
        || !max_vol.is_finite()
        || !min_area.is_finite()
        || min_area <= 0.0
        || !max_area.is_finite()
    {
        return Err(MeshError::Expansion(format!(
            "expanded {mesh_name} 3D geometry became non-finite or non-positive"
        )));
    }
    Ok(())
}

/// Scales extruded 3D mesh `z_edges`, `volumes`, `centroids`, and `faces` in place from
/// an already-expanded 2D base mesh and `cold_z_edges` with zero heap allocations.
#[allow(
    clippy::too_many_arguments,
    reason = "updates extruded 3D geometry arrays in place without allocation"
)]
pub(crate) fn scale_extruded_3d_in_place(
    cold_z_edges: &[f64],
    eps_z: &[f64],
    z_edges: &mut [f64],
    base_volumes: &[f64],
    base_centroids: &[[f64; 3]],
    base_faces: &[FaceDescriptor],
    volumes: &mut [f64],
    centroids: &mut [[f64; 3]],
    faces: &mut [FaceDescriptor],
) {
    let nz = cold_z_edges.len() - 1;
    let n2d = base_volumes.len();
    let n_lat = base_faces.len();

    z_edges[0] = cold_z_edges[0];
    for iz in 0..nz {
        let ez = if eps_z.len() == 1 {
            eps_z[0]
        } else {
            eps_z[iz]
        };
        let dz0 = cold_z_edges[iz + 1] - cold_z_edges[iz];
        z_edges[iz + 1] = z_edges[iz] + dz0 * (1.0 + ez);
    }

    for iz in 0..nz {
        let dz = z_edges[iz + 1] - z_edges[iz];
        let z_mid = f64::midpoint(z_edges[iz], z_edges[iz + 1]);
        let c_off = iz * n2d;
        let vol_layer = &mut volumes[c_off..c_off + n2d];
        let cen_layer = &mut centroids[c_off..c_off + n2d];
        for ((v_dst, c_dst), (&bv, &bc)) in vol_layer
            .iter_mut()
            .zip(cen_layer.iter_mut())
            .zip(base_volumes.iter().zip(base_centroids.iter()))
        {
            *v_dst = bv * dz;
            *c_dst = [bc[0], bc[1], z_mid];
        }
        let f_off = iz * n_lat;
        let face_layer = &mut faces[f_off..f_off + n_lat];
        for (dst, f2d) in face_layer.iter_mut().zip(base_faces.iter()) {
            dst.area_cm2 = f2d.area_cm2 * dz;
            dst.d_owner_cm = f2d.d_owner_cm;
            dst.center_cm = [f2d.center_cm[0], f2d.center_cm[1], z_mid];
            if let (
                FaceKind::Interior { d_neighbor_cm, .. },
                FaceKind::Interior {
                    d_neighbor_cm: d2_nei,
                    ..
                },
            ) = (&mut dst.kind, &f2d.kind)
            {
                *d_neighbor_cm = *d2_nei;
            }
        }
    }

    let axial_start = nz * n_lat;
    let faces_per_col = nz + 1;
    let half_dz0 = 0.5 * (z_edges[1] - z_edges[0]);
    let half_dzn = 0.5 * (z_edges[nz] - z_edges[nz - 1]);
    let axial_faces = &mut faces[axial_start..];
    for i2d in 0..n2d {
        let area_z = base_volumes[i2d];
        let c2 = base_centroids[i2d];
        let col = &mut axial_faces[i2d * faces_per_col..(i2d + 1) * faces_per_col];

        let bot = &mut col[0];
        bot.area_cm2 = area_z;
        bot.d_owner_cm = half_dz0;
        bot.center_cm = [c2[0], c2[1], z_edges[0]];

        for iz in 0..(nz - 1) {
            let dz_own = z_edges[iz + 1] - z_edges[iz];
            let dz_nei = z_edges[iz + 2] - z_edges[iz + 1];
            let mid = &mut col[1 + iz];
            mid.area_cm2 = area_z;
            mid.d_owner_cm = 0.5 * dz_own;
            mid.center_cm = [c2[0], c2[1], z_edges[iz + 1]];
            if let FaceKind::Interior { d_neighbor_cm, .. } = &mut mid.kind {
                *d_neighbor_cm = 0.5 * dz_nei;
            }
        }

        let top = &mut col[nz];
        top.area_cm2 = area_z;
        top.d_owner_cm = half_dzn;
        top.center_cm = [c2[0], c2[1], z_edges[nz]];
    }
}

/// Validates that axial layer edges `z_edges` contain at least 2 finite, strictly ascending
/// coordinates, returning the axial layer count `nz = z_edges.len() - 1`.
pub(crate) fn validate_extruded_z_edges(z_edges: &[f64]) -> Result<usize, MeshError> {
    if z_edges.len() < 2 || z_edges.iter().any(|v| !v.is_finite()) {
        return Err(MeshError::InvalidGeometry(
            "z_edges must have >= 2 finite coordinates".to_string(),
        ));
    }
    if z_edges.windows(2).any(|w| w[1] <= w[0]) {
        return Err(MeshError::InvalidGeometry(
            "z_edges must be strictly ascending".to_string(),
        ));
    }
    Ok(z_edges.len() - 1)
}

/// Resolves 3D cell region assignments for an extruded planar mesh across `nz` axial layers.
/// If `cell_regions_3d` is `None`, repeats `base_regions` uniformly across every layer.
pub(crate) fn resolve_extruded_regions(
    mesh_name: &str,
    base_regions: &[usize],
    nz: usize,
    cell_regions_3d: Option<Vec<usize>>,
    map_err: fn(String) -> MeshError,
) -> Result<Vec<usize>, MeshError> {
    let n2d = base_regions.len();
    let total_cells = nz
        .checked_mul(n2d)
        .ok_or_else(|| map_err(format!("{mesh_name} nz * n2d overflow")))?;
    if let Some(r) = cell_regions_3d {
        if r.len() != total_cells {
            return Err(map_err(format!(
                "cell_regions_3d len ({}) != nz * n2d ({total_cells})",
                r.len(),
            )));
        }
        Ok(r)
    } else {
        let mut r = Vec::with_capacity(total_cells);
        for _ in 0..nz {
            r.extend_from_slice(base_regions);
        }
        Ok(r)
    }
}

/// Extrudes a 2D planar mesh across `z_edges` into 3D cells (`iz * n2d + i2d`), layer-ordered
/// lateral faces (`area * dz`), and column-ordered bottom/interior/top axial faces (`area = V_2d`).
pub(crate) fn extrude_planar_geometry_3d(
    base_2d: &impl GeometryEngine,
    z_edges: &[f64],
    axial_bc: &BoundaryCond,
) -> BuiltMeshGeom {
    let n2d = base_2d.num_cells();
    let nz = z_edges.len() - 1;
    let base_vols = base_2d.cell_volumes();
    let base_centroids = base_2d.cell_centroids();
    let base_faces = base_2d.faces();

    let mut volumes = Vec::with_capacity(nz * n2d);
    let mut centroids = Vec::with_capacity(nz * n2d);
    for iz in 0..nz {
        let dz = z_edges[iz + 1] - z_edges[iz];
        let z_mid = f64::midpoint(z_edges[iz], z_edges[iz + 1]);
        for i2d in 0..n2d {
            let c2 = base_centroids[i2d];
            volumes.push(base_vols[i2d] * dz);
            centroids.push([c2[0], c2[1], z_mid]);
        }
    }

    let mut faces = Vec::with_capacity(nz * base_faces.len() + (nz + 1) * n2d);
    for iz in 0..nz {
        let dz = z_edges[iz + 1] - z_edges[iz];
        let z_mid = f64::midpoint(z_edges[iz], z_edges[iz + 1]);
        let offset = iz * n2d;
        for f2d in base_faces {
            let kind = match &f2d.kind {
                FaceKind::Interior {
                    neighbor,
                    d_neighbor_cm,
                } => FaceKind::Interior {
                    neighbor: offset + *neighbor,
                    d_neighbor_cm: *d_neighbor_cm,
                },
                FaceKind::Boundary(bc) => FaceKind::Boundary(bc.clone()),
            };
            faces.push(FaceDescriptor {
                owner: offset + f2d.owner,
                kind,
                area_cm2: f2d.area_cm2 * dz,
                d_owner_cm: f2d.d_owner_cm,
                center_cm: [f2d.center_cm[0], f2d.center_cm[1], z_mid],
            });
        }
    }

    let half_dz: Vec<f64> = (0..nz)
        .map(|iz| 0.5 * (z_edges[iz + 1] - z_edges[iz]))
        .collect();
    let half_dz0 = half_dz[0];
    let half_dzn = half_dz[nz - 1];
    for i2d in 0..n2d {
        let area_z = base_vols[i2d];
        let c2 = base_centroids[i2d];
        faces.push(FaceDescriptor {
            owner: i2d,
            kind: FaceKind::Boundary(axial_bc.clone()),
            area_cm2: area_z,
            d_owner_cm: half_dz0,
            center_cm: [c2[0], c2[1], z_edges[0]],
        });
        for iz in 0..(nz - 1) {
            faces.push(FaceDescriptor {
                owner: iz * n2d + i2d,
                kind: FaceKind::Interior {
                    neighbor: (iz + 1) * n2d + i2d,
                    d_neighbor_cm: half_dz[iz + 1],
                },
                area_cm2: area_z,
                d_owner_cm: half_dz[iz],
                center_cm: [c2[0], c2[1], z_edges[iz + 1]],
            });
        }
        faces.push(FaceDescriptor {
            owner: (nz - 1) * n2d + i2d,
            kind: FaceKind::Boundary(axial_bc.clone()),
            area_cm2: area_z,
            d_owner_cm: half_dzn,
            center_cm: [c2[0], c2[1], z_edges[nz]],
        });
    }

    (volumes, centroids, faces)
}
