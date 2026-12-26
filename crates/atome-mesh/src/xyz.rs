// SPDX-License-Identifier: MIT

//! 3D structured Cartesian `XYZ` finite-volume mesh (`Xyz3dMesh`).
//!
//! Cells are linearized as `i + nx * (j + ny * k)` via Creusot-verified
//! [`atome_kernel::xyz`] and validated against
//! [`atome_kernel::face_graph::validate_polyhedral_face_graph`] plus
//! [`GeometryEngine::validate_topology`]. Corner nodes are stored in immutable cold
//! reference order `i + (nx + 1) * (j + (ny + 1) * k)` and exported as standard 8-node
//! `VTK_HEXAHEDRON` (`12`) cells using `[cm]` coordinates matching `RzMesh` / `HexZMesh`.
//!
//! Cold reference widths (`cold_dx`, `cold_dy`, `cold_dz`) and corner nodes (`cold_nodes_cm`)
//! are kept immutable so anisotropic thermal expansion and nodal deformations are strictly
//! idempotent; axis-aligned thermal updates walk cumulative edges in place with zero heap
//! allocations (`refresh_axis_aligned_faces`).

use atome_kernel::cast::usize_to_u32;
use atome_kernel::face_graph::validate_polyhedral_face_graph;
use atome_kernel::graph::BOUNDARY_NEIGHBOR;
use atome_kernel::xyz::{xyz_cell_count, xyz_face_count, xyz_index};

use crate::BuiltMeshGeom;
use crate::engine::{
    BoundaryCond, FaceDescriptor, FaceKind, GeometryEngine, VtkGeometryData,
};
use crate::error::MeshError;

// - constants section                                                                - //

/// VTK cell type tag for an 8-node linear hexahedron (`VTK_HEXAHEDRON`).
const VTK_HEXAHEDRON: u8 = 12;

// - enumerations section                                                             - //

/// One of the six exterior axis-aligned boundary planes of an [`Xyz3dMesh`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum XyzBoundarySide {
    /// Minimum-`x` plane (`i == 0`).
    Left,
    /// Maximum-`x` plane (`i == nx - 1`).
    Right,
    /// Minimum-`y` plane (`j == 0`).
    Front,
    /// Maximum-`y` plane (`j == ny - 1`).
    Back,
    /// Minimum-`z` plane (`k == 0`).
    Bottom,
    /// Maximum-`z` plane (`k == nz - 1`).
    Top,
}

// - structures section                                                               - //

/// Boundary condition assignment for each of the six exterior faces of an [`Xyz3dMesh`].
#[derive(Clone, Debug, PartialEq)]
#[must_use = "XyzBoundaryConds should be passed to Xyz3dMesh"]
pub struct XyzBoundaryConds {
    /// Boundary condition on the `-x` (`i == 0`) plane.
    pub left: BoundaryCond,
    /// Boundary condition on the `+x` (`i == nx - 1`) plane.
    pub right: BoundaryCond,
    /// Boundary condition on the `-y` (`j == 0`) plane.
    pub front: BoundaryCond,
    /// Boundary condition on the `+y` (`j == ny - 1`) plane.
    pub back: BoundaryCond,
    /// Boundary condition on the `-z` (`k == 0`) plane.
    pub bottom: BoundaryCond,
    /// Boundary condition on the `+z` (`k == nz - 1`) plane.
    pub top: BoundaryCond,
}

impl XyzBoundaryConds {
    // constructors

    /// Assigns the same [`BoundaryCond`] to all six exterior domain planes.
    pub fn uniform(bc: &BoundaryCond) -> Self {
        Self {
            left: bc.clone(),
            right: bc.clone(),
            front: bc.clone(),
            back: bc.clone(),
            bottom: bc.clone(),
            top: bc.clone(),
        }
    }

    /// Constructs boundary conditions from explicit per-side values.
    pub fn new(
        left: BoundaryCond,
        right: BoundaryCond,
        front: BoundaryCond,
        back: BoundaryCond,
        bottom: BoundaryCond,
        top: BoundaryCond,
    ) -> Self {
        Self {
            left,
            right,
            front,
            back,
            bottom,
            top,
        }
    }

    // methods

    /// Sets the boundary condition on `side` and returns `self` for chaining.
    pub fn with_side(mut self, side: XyzBoundarySide, bc: BoundaryCond) -> Self {
        self.set(side, bc);
        self
    }

    /// Replaces the boundary condition on `side` in place.
    pub fn set(&mut self, side: XyzBoundarySide, bc: BoundaryCond) {
        match side {
            XyzBoundarySide::Left => self.left = bc,
            XyzBoundarySide::Right => self.right = bc,
            XyzBoundarySide::Front => self.front = bc,
            XyzBoundarySide::Back => self.back = bc,
            XyzBoundarySide::Bottom => self.bottom = bc,
            XyzBoundarySide::Top => self.top = bc,
        }
    }

    // functions

    /// Returns a shared reference to the boundary condition assigned to `side`.
    #[must_use]
    pub fn get(&self, side: XyzBoundarySide) -> &BoundaryCond {
        match side {
            XyzBoundarySide::Left => &self.left,
            XyzBoundarySide::Right => &self.right,
            XyzBoundarySide::Front => &self.front,
            XyzBoundarySide::Back => &self.back,
            XyzBoundarySide::Bottom => &self.bottom,
            XyzBoundarySide::Top => &self.top,
        }
    }
}

/// Structured 3D Cartesian hexahedral finite-volume mesh (`i + nx * (j + ny * k)`).
///
/// Cold reference cell widths (`cold_dx`, `cold_dy`, `cold_dz`), origin (`origin_cm`), and
/// corner node coordinates (`cold_nodes_cm`) are immutable after construction so both
/// thermal expansion and general nodal displacement fields remain strictly idempotent.
#[derive(Clone, Debug, PartialEq)]
pub struct Xyz3dMesh {
    nx: usize,
    ny: usize,
    nz: usize,
    origin_cm: [f64; 3],
    cold_dx: Vec<f64>,
    cold_dy: Vec<f64>,
    cold_dz: Vec<f64>,
    dx: Vec<f64>,
    dy: Vec<f64>,
    dz: Vec<f64>,
    cold_nodes_cm: Vec<[f64; 3]>,
    nodes_cm: Vec<[f64; 3]>,
    regions: Vec<usize>,
    boundaries: XyzBoundaryConds,
    volumes: Vec<f64>,
    centroids: Vec<[f64; 3]>,
    faces: Vec<FaceDescriptor>,
}

// - helper functions section                                                         - //

/// Validates that a cell-width vector is non-empty with strictly positive finite widths.
fn validate_widths(widths: &[f64], axis: &str) -> Result<(), MeshError> {
    if widths.is_empty() {
        return Err(MeshError::InvalidGeometry(format!(
            "Xyz3dMesh {axis} widths must be non-empty"
        )));
    }
    for (i, &w) in widths.iter().enumerate() {
        if !w.is_finite() || w <= 0.0 || (0.5 * w) <= 0.0 {
            return Err(MeshError::InvalidGeometry(format!(
                "Xyz3dMesh {axis}[{i}] = {w} must be finite and strictly positive"
            )));
        }
    }
    Ok(())
}

/// Computes cumulative 1D edge coordinates starting at `origin` from positive widths.
fn build_edges(origin: f64, widths: &[f64], axis: &str) -> Result<Vec<f64>, MeshError> {
    let mut edges = Vec::with_capacity(widths.len() + 1);
    edges.push(origin);
    let mut cur = origin;
    for (i, &w) in widths.iter().enumerate() {
        let next = cur + w;
        if !next.is_finite() || next <= cur {
            return Err(MeshError::InvalidGeometry(format!(
                "Xyz3dMesh {axis} cumulative edge at index {i} is non-finite or non-ascending"
            )));
        }
        edges.push(next);
        cur = next;
    }
    Ok(edges)
}

/// Pre-flight validation of per-slab (length `1` or `n`) thermal strains on one axis.
fn validate_axis_strains(
    cold_widths: &[f64],
    eps: &[f64],
    axis: &str,
    origin: f64,
) -> Result<(f64, f64), MeshError> {
    let n = cold_widths.len();
    if !(eps.len() == 1 || eps.len() == n) {
        return Err(MeshError::Expansion(format!(
            "eps_{axis} length ({}) must be 1 or n_{axis} ({n})",
            eps.len()
        )));
    }
    if eps.iter().any(|&e| !e.is_finite() || e <= -1.0) {
        return Err(MeshError::Expansion(format!(
            "eps_{axis} contains invalid strain <= -1.0 or non-finite"
        )));
    }
    let mut cur = origin;
    let mut min_w = f64::INFINITY;
    let mut max_w = 0.0_f64;
    for (i, &w0) in cold_widths.iter().enumerate() {
        let e = if eps.len() == 1 { eps[0] } else { eps[i] };
        let w = w0 * (1.0 + e);
        let next = cur + w;
        if !w.is_finite()
            || w <= 0.0
            || (0.5 * w) <= 0.0
            || !next.is_finite()
            || next <= cur
        {
            return Err(MeshError::Expansion(format!(
                "expanded Xyz3dMesh {axis}[{i}] became non-finite or non-ascending"
            )));
        }
        min_w = min_w.min(w);
        max_w = max_w.max(w);
        cur = next;
    }
    Ok((min_w, max_w))
}

/// Computes `x + (nx + 1) * (y + (ny + 1) * z)` node index on the corner vertex grid.
fn node_index(ix: usize, iy: usize, iz: usize, nx: usize, ny: usize) -> Option<usize> {
    let npx = nx.checked_add(1)?;
    let npy = ny.checked_add(1)?;
    let yz = iz.checked_mul(npy)?.checked_add(iy)?;
    yz.checked_mul(npx)?.checked_add(ix)
}

/// Builds corner nodes `(nx+1)*(ny+1)*(nz+1)` from edge coordinate arrays.
fn build_nodes_from_edges(
    x_edges: &[f64],
    y_edges: &[f64],
    z_edges: &[f64],
) -> Result<Vec<[f64; 3]>, MeshError> {
    let n_pts = x_edges
        .len()
        .checked_mul(y_edges.len())
        .and_then(|v| v.checked_mul(z_edges.len()))
        .ok_or_else(|| {
            MeshError::InvalidGeometry("Xyz3dMesh node count overflow".to_string())
        })?;
    let mut nodes = Vec::with_capacity(n_pts);
    for &z in z_edges {
        for &y in y_edges {
            for &x in x_edges {
                nodes.push([x, y, z]);
            }
        }
    }
    Ok(nodes)
}

/// Builds `volumes`, `centroids`, and `faces` (x-normal, y-normal, z-normal) from edges.
fn build_xyz_geometry(
    dx: &[f64],
    dy: &[f64],
    dz: &[f64],
    x_edges: &[f64],
    y_edges: &[f64],
    z_edges: &[f64],
    boundaries: &XyzBoundaryConds,
) -> Result<BuiltMeshGeom, MeshError> {
    let nx = dx.len();
    let ny = dy.len();
    let nz = dz.len();
    let n_cells = xyz_cell_count(nx, ny, nz).ok_or_else(|| {
        MeshError::InvalidGeometry("Xyz3dMesh cell count overflow".to_string())
    })?;
    let n_faces = xyz_face_count(nx, ny, nz).ok_or_else(|| {
        MeshError::InvalidGeometry("Xyz3dMesh face count overflow".to_string())
    })?;

    let mut volumes = Vec::with_capacity(n_cells);
    let mut centroids = Vec::with_capacity(n_cells);
    for (k, &dz_k) in dz.iter().enumerate() {
        let z_mid = f64::midpoint(z_edges[k], z_edges[k + 1]);
        for (j, &dy_j) in dy.iter().enumerate() {
            let y_mid = f64::midpoint(y_edges[j], y_edges[j + 1]);
            for (i, &dx_i) in dx.iter().enumerate() {
                let vol = dx_i * dy_j * dz_k;
                if !vol.is_finite() || vol <= 0.0 {
                    return Err(MeshError::InvalidGeometry(format!(
                        "Xyz3dMesh cell ({i}, {j}, {k}) volume {vol} is non-finite or non-positive"
                    )));
                }
                let x_mid = f64::midpoint(x_edges[i], x_edges[i + 1]);
                volumes.push(vol);
                centroids.push([x_mid, y_mid, z_mid]);
            }
        }
    }

    let mut faces = Vec::with_capacity(n_faces);
    append_x_faces(
        dx, dy, dz, x_edges, y_edges, z_edges, boundaries, &mut faces,
    )?;
    append_y_faces(
        dx, dy, dz, x_edges, y_edges, z_edges, boundaries, &mut faces,
    )?;
    append_z_faces(
        dx, dy, dz, x_edges, y_edges, z_edges, boundaries, &mut faces,
    )?;
    Ok((volumes, centroids, faces))
}

/// Helper validating face area positivity/finiteness.
#[inline]
fn checked_face_area(a: f64, b: f64, label: &str) -> Result<f64, MeshError> {
    let area = a * b;
    if !area.is_finite() || area <= 0.0 {
        return Err(MeshError::InvalidGeometry(format!(
            "Xyz3dMesh {label} face area {area} is non-finite or non-positive"
        )));
    }
    Ok(area)
}

/// Appends `(nx + 1) * ny * nz` x-normal faces (Left, interior `owner < neighbor`, Right).
#[allow(
    clippy::too_many_arguments,
    reason = "borrows immutable axis widths, edge arrays, and boundary config directly"
)]
fn append_x_faces(
    dx: &[f64],
    dy: &[f64],
    dz: &[f64],
    x_edges: &[f64],
    y_edges: &[f64],
    z_edges: &[f64],
    boundaries: &XyzBoundaryConds,
    faces: &mut Vec<FaceDescriptor>,
) -> Result<(), MeshError> {
    let (nx, ny, nz) = (dx.len(), dy.len(), dz.len());
    let stride_z = nx * ny;
    for k in 0..nz {
        let z_mid = f64::midpoint(z_edges[k], z_edges[k + 1]);
        let k_off = k * stride_z;
        for j in 0..ny {
            let y_mid = f64::midpoint(y_edges[j], y_edges[j + 1]);
            let area = checked_face_area(dy[j], dz[k], "x-normal")?;
            let row_off = k_off + j * nx;

            // Left boundary (`-x`).
            faces.push(FaceDescriptor {
                owner: row_off,
                kind: FaceKind::Boundary(boundaries.left.clone()),
                area_cm2: area,
                d_owner_cm: 0.5 * dx[0],
                center_cm: [x_edges[0], y_mid, z_mid],
            });
            // Interior x-normal faces (`owner < neighbor`).
            for i in 0..(nx - 1) {
                faces.push(FaceDescriptor {
                    owner: row_off + i,
                    kind: FaceKind::Interior {
                        neighbor: row_off + i + 1,
                        d_neighbor_cm: 0.5 * dx[i + 1],
                    },
                    area_cm2: area,
                    d_owner_cm: 0.5 * dx[i],
                    center_cm: [x_edges[i + 1], y_mid, z_mid],
                });
            }
            // Right boundary (`+x`).
            faces.push(FaceDescriptor {
                owner: row_off + nx - 1,
                kind: FaceKind::Boundary(boundaries.right.clone()),
                area_cm2: area,
                d_owner_cm: 0.5 * dx[nx - 1],
                center_cm: [x_edges[nx], y_mid, z_mid],
            });
        }
    }
    Ok(())
}

/// Appends `nx * (ny + 1) * nz` y-normal faces (Front, interior `owner < neighbor`, Back).
#[allow(
    clippy::too_many_arguments,
    reason = "borrows immutable axis widths, edge arrays, and boundary config directly"
)]
fn append_y_faces(
    dx: &[f64],
    dy: &[f64],
    dz: &[f64],
    x_edges: &[f64],
    y_edges: &[f64],
    z_edges: &[f64],
    boundaries: &XyzBoundaryConds,
    faces: &mut Vec<FaceDescriptor>,
) -> Result<(), MeshError> {
    let (nx, ny, nz) = (dx.len(), dy.len(), dz.len());
    let stride_z = nx * ny;
    for k in 0..nz {
        let z_mid = f64::midpoint(z_edges[k], z_edges[k + 1]);
        let k_off = k * stride_z;
        for i in 0..nx {
            let x_mid = f64::midpoint(x_edges[i], x_edges[i + 1]);
            let area = checked_face_area(dx[i], dz[k], "y-normal")?;
            let col_off = k_off + i;

            // Front boundary (`-y`).
            faces.push(FaceDescriptor {
                owner: col_off,
                kind: FaceKind::Boundary(boundaries.front.clone()),
                area_cm2: area,
                d_owner_cm: 0.5 * dy[0],
                center_cm: [x_mid, y_edges[0], z_mid],
            });
            // Interior y-normal faces (`owner < neighbor`).
            for j in 0..(ny - 1) {
                let owner = col_off + j * nx;
                faces.push(FaceDescriptor {
                    owner,
                    kind: FaceKind::Interior {
                        neighbor: owner + nx,
                        d_neighbor_cm: 0.5 * dy[j + 1],
                    },
                    area_cm2: area,
                    d_owner_cm: 0.5 * dy[j],
                    center_cm: [x_mid, y_edges[j + 1], z_mid],
                });
            }
            // Back boundary (`+y`).
            faces.push(FaceDescriptor {
                owner: col_off + (ny - 1) * nx,
                kind: FaceKind::Boundary(boundaries.back.clone()),
                area_cm2: area,
                d_owner_cm: 0.5 * dy[ny - 1],
                center_cm: [x_mid, y_edges[ny], z_mid],
            });
        }
    }
    Ok(())
}

/// Appends `nx * ny * (nz + 1)` z-normal faces (Bottom, interior `owner < neighbor`, Top).
#[allow(
    clippy::too_many_arguments,
    reason = "borrows immutable axis widths, edge arrays, and boundary config directly"
)]
fn append_z_faces(
    dx: &[f64],
    dy: &[f64],
    dz: &[f64],
    x_edges: &[f64],
    y_edges: &[f64],
    z_edges: &[f64],
    boundaries: &XyzBoundaryConds,
    faces: &mut Vec<FaceDescriptor>,
) -> Result<(), MeshError> {
    let (nx, ny, nz) = (dx.len(), dy.len(), dz.len());
    let stride_z = nx * ny;
    for j in 0..ny {
        let y_mid = f64::midpoint(y_edges[j], y_edges[j + 1]);
        let j_off = j * nx;
        for i in 0..nx {
            let x_mid = f64::midpoint(x_edges[i], x_edges[i + 1]);
            let area = checked_face_area(dx[i], dy[j], "z-normal")?;
            let ij = j_off + i;

            // Bottom boundary (`-z`).
            faces.push(FaceDescriptor {
                owner: ij,
                kind: FaceKind::Boundary(boundaries.bottom.clone()),
                area_cm2: area,
                d_owner_cm: 0.5 * dz[0],
                center_cm: [x_mid, y_mid, z_edges[0]],
            });
            // Interior z-normal faces (`owner < neighbor`).
            for k in 0..(nz - 1) {
                let owner = ij + k * stride_z;
                faces.push(FaceDescriptor {
                    owner,
                    kind: FaceKind::Interior {
                        neighbor: owner + stride_z,
                        d_neighbor_cm: 0.5 * dz[k + 1],
                    },
                    area_cm2: area,
                    d_owner_cm: 0.5 * dz[k],
                    center_cm: [x_mid, y_mid, z_edges[k + 1]],
                });
            }
            // Top boundary (`+z`).
            faces.push(FaceDescriptor {
                owner: ij + (nz - 1) * stride_z,
                kind: FaceKind::Boundary(boundaries.top.clone()),
                area_cm2: area,
                d_owner_cm: 0.5 * dz[nz - 1],
                center_cm: [x_mid, y_mid, z_edges[nz]],
            });
        }
    }
    Ok(())
}

/// Validates `Xyz3dMesh` faces and cell volumes against Creusot-verified
/// [`validate_polyhedral_face_graph`].
fn validate_face_graph(
    n_cells: usize,
    volumes: &[f64],
    faces: &[FaceDescriptor],
) -> Result<(), MeshError> {
    let mut owners = Vec::with_capacity(faces.len());
    let mut neighbors = Vec::with_capacity(faces.len());
    let mut areas = Vec::with_capacity(faces.len());
    for f in faces {
        owners.push(usize_to_u32(f.owner)?);
        let nb = match &f.kind {
            FaceKind::Interior { neighbor, .. } => usize_to_u32(*neighbor)?,
            FaceKind::Boundary(_) => BOUNDARY_NEIGHBOR,
        };
        neighbors.push(nb);
        areas.push(f.area_cm2);
    }
    if !validate_polyhedral_face_graph(n_cells, &owners, &neighbors, &areas, volumes) {
        return Err(MeshError::Topology(
            "Xyz3dMesh failed polyhedral face-graph validation".to_string(),
        ));
    }
    Ok(())
}

/// Updates all active x-normal, y-normal, and z-normal face metrics in place by walking
/// cumulative edge coordinates directly from `origin_cm` (zero heap allocations).
fn refresh_axis_aligned_faces(
    dx: &[f64],
    dy: &[f64],
    dz: &[f64],
    origin_cm: [f64; 3],
    faces: &mut [FaceDescriptor],
) {
    let (nx, ny, nz) = (dx.len(), dy.len(), dz.len());
    let [x0, y0, z0] = origin_cm;
    let mut f_idx = 0_usize;

    let mut z_cur = z0;
    for &dz_k in dz {
        let z_next = z_cur + dz_k;
        let z_mid = f64::midpoint(z_cur, z_next);
        let mut y_cur = y0;
        for &dy_j in dy {
            let y_next = y_cur + dy_j;
            let y_mid = f64::midpoint(y_cur, y_next);
            let area = dy_j * dz_k;
            let left = &mut faces[f_idx];
            left.area_cm2 = area;
            left.d_owner_cm = 0.5 * dx[0];
            left.center_cm = [x0, y_mid, z_mid];
            f_idx += 1;
            let mut x_cur = x0;
            for i in 0..(nx - 1) {
                x_cur += dx[i];
                let mid = &mut faces[f_idx];
                mid.area_cm2 = area;
                mid.d_owner_cm = 0.5 * dx[i];
                mid.center_cm = [x_cur, y_mid, z_mid];
                if let FaceKind::Interior { d_neighbor_cm, .. } = &mut mid.kind {
                    *d_neighbor_cm = 0.5 * dx[i + 1];
                }
                f_idx += 1;
            }
            let x_end = x_cur + dx[nx - 1];
            let right = &mut faces[f_idx];
            right.area_cm2 = area;
            right.d_owner_cm = 0.5 * dx[nx - 1];
            right.center_cm = [x_end, y_mid, z_mid];
            f_idx += 1;
            y_cur = y_next;
        }
        z_cur = z_next;
    }

    z_cur = z0;
    for &dz_k in dz {
        let z_next = z_cur + dz_k;
        let z_mid = f64::midpoint(z_cur, z_next);
        let mut x_cur = x0;
        for &dx_i in dx {
            let x_next = x_cur + dx_i;
            let x_mid = f64::midpoint(x_cur, x_next);
            let area = dx_i * dz_k;
            let front = &mut faces[f_idx];
            front.area_cm2 = area;
            front.d_owner_cm = 0.5 * dy[0];
            front.center_cm = [x_mid, y0, z_mid];
            f_idx += 1;
            let mut y_cur = y0;
            for j in 0..(ny - 1) {
                y_cur += dy[j];
                let mid = &mut faces[f_idx];
                mid.area_cm2 = area;
                mid.d_owner_cm = 0.5 * dy[j];
                mid.center_cm = [x_mid, y_cur, z_mid];
                if let FaceKind::Interior { d_neighbor_cm, .. } = &mut mid.kind {
                    *d_neighbor_cm = 0.5 * dy[j + 1];
                }
                f_idx += 1;
            }
            let y_end = y_cur + dy[ny - 1];
            let back = &mut faces[f_idx];
            back.area_cm2 = area;
            back.d_owner_cm = 0.5 * dy[ny - 1];
            back.center_cm = [x_mid, y_end, z_mid];
            f_idx += 1;
            x_cur = x_next;
        }
        z_cur = z_next;
    }

    let mut y_cur = y0;
    for &dy_j in dy {
        let y_next = y_cur + dy_j;
        let y_mid = f64::midpoint(y_cur, y_next);
        let mut x_cur = x0;
        for &dx_i in dx {
            let x_next = x_cur + dx_i;
            let x_mid = f64::midpoint(x_cur, x_next);
            let area = dx_i * dy_j;
            let bot = &mut faces[f_idx];
            bot.area_cm2 = area;
            bot.d_owner_cm = 0.5 * dz[0];
            bot.center_cm = [x_mid, y_mid, z0];
            f_idx += 1;
            let mut z_cur_inner = z0;
            for k in 0..(nz - 1) {
                z_cur_inner += dz[k];
                let mid = &mut faces[f_idx];
                mid.area_cm2 = area;
                mid.d_owner_cm = 0.5 * dz[k];
                mid.center_cm = [x_mid, y_mid, z_cur_inner];
                if let FaceKind::Interior { d_neighbor_cm, .. } = &mut mid.kind {
                    *d_neighbor_cm = 0.5 * dz[k + 1];
                }
                f_idx += 1;
            }
            let z_end = z_cur_inner + dz[nz - 1];
            let top = &mut faces[f_idx];
            top.area_cm2 = area;
            top.d_owner_cm = 0.5 * dz[nz - 1];
            top.center_cm = [x_mid, y_mid, z_end];
            f_idx += 1;
            x_cur = x_next;
        }
        y_cur = y_next;
    }
}

// - implementations section                                                          - //

impl Xyz3dMesh {
    // constructors

    /// Builds a 3D Cartesian `XYZ` mesh with uniform boundary condition `default_bc`.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if widths are empty/non-positive/non-finite,
    /// `origin_cm` is non-finite, `regions.len() != nx * ny * nz`, or counts overflow.
    /// Returns [`MeshError::Topology`] if polyhedral face-graph or mesh topology validation fails.
    ///
    /// # Examples
    /// ```
    /// use atome_mesh::{BoundaryCond, GeometryEngine, Xyz3dMesh};
    ///
    /// let mesh = Xyz3dMesh::new(
    ///     vec![1.0, 2.0],
    ///     vec![1.0, 1.0],
    ///     vec![3.0],
    ///     [0.0, 0.0, 0.0],
    ///     vec![0, 0, 1, 1],
    ///     &BoundaryCond::Vacuum,
    /// )?;
    /// assert_eq!(mesh.num_cells(), 4);
    /// # Ok::<(), atome_mesh::MeshError>(())
    /// ```
    pub fn new(
        dx: Vec<f64>,
        dy: Vec<f64>,
        dz: Vec<f64>,
        origin_cm: [f64; 3],
        regions: Vec<usize>,
        default_bc: &BoundaryCond,
    ) -> Result<Self, MeshError> {
        Self::with_boundaries(
            dx,
            dy,
            dz,
            origin_cm,
            regions,
            XyzBoundaryConds::uniform(default_bc),
        )
    }

    /// Builds a 3D Cartesian `XYZ` mesh with explicit per-side boundary conditions.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if widths are empty/non-positive/non-finite,
    /// `origin_cm` is non-finite, `regions.len() != nx * ny * nz`, or counts overflow.
    /// Returns [`MeshError::Topology`] if polyhedral face-graph or mesh topology validation fails.
    pub fn with_boundaries(
        dx: Vec<f64>,
        dy: Vec<f64>,
        dz: Vec<f64>,
        origin_cm: [f64; 3],
        regions: Vec<usize>,
        boundaries: XyzBoundaryConds,
    ) -> Result<Self, MeshError> {
        validate_widths(&dx, "dx")?;
        validate_widths(&dy, "dy")?;
        validate_widths(&dz, "dz")?;
        if origin_cm.iter().any(|&c| !c.is_finite()) {
            return Err(MeshError::InvalidGeometry(
                "Xyz3dMesh origin_cm contains non-finite coordinate".to_string(),
            ));
        }

        let nx = dx.len();
        let ny = dy.len();
        let nz = dz.len();
        let n_cells = xyz_cell_count(nx, ny, nz).ok_or_else(|| {
            MeshError::InvalidGeometry(
                "Xyz3dMesh dimensions overflow cell count".to_string(),
            )
        })?;
        let expected_faces = xyz_face_count(nx, ny, nz).ok_or_else(|| {
            MeshError::InvalidGeometry(
                "Xyz3dMesh dimensions overflow face count".to_string(),
            )
        })?;
        if regions.len() != n_cells {
            return Err(MeshError::InvalidGeometry(format!(
                "Xyz3dMesh regions length ({}) != nx * ny * nz ({n_cells})",
                regions.len()
            )));
        }

        let x_edges = build_edges(origin_cm[0], &dx, "x")?;
        let y_edges = build_edges(origin_cm[1], &dy, "y")?;
        let z_edges = build_edges(origin_cm[2], &dz, "z")?;
        let cold_nodes_cm = build_nodes_from_edges(&x_edges, &y_edges, &z_edges)?;
        let nodes_cm = cold_nodes_cm.clone();
        let (volumes, centroids, faces) =
            build_xyz_geometry(&dx, &dy, &dz, &x_edges, &y_edges, &z_edges, &boundaries)?;
        if faces.len() != expected_faces {
            return Err(MeshError::Topology(format!(
                "Xyz3dMesh generated {} faces, expected {expected_faces}",
                faces.len()
            )));
        }

        validate_face_graph(n_cells, &volumes, &faces)?;

        let mesh = Self {
            nx,
            ny,
            nz,
            origin_cm,
            cold_dx: dx.clone(),
            cold_dy: dy.clone(),
            cold_dz: dz.clone(),
            dx,
            dy,
            dz,
            cold_nodes_cm,
            nodes_cm,
            regions,
            boundaries,
            volumes,
            centroids,
            faces,
        };
        mesh.validate_topology()?;
        Ok(mesh)
    }

    /// Builds a uniform `nx x ny x nz` Cartesian box spanning `origin_cm + [0, lx] x [0, ly] x [0, lz]`.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if any cell count is zero, box length is
    /// non-positive/non-finite, `origin_cm` is non-finite, or counts overflow.
    /// Returns [`MeshError::Topology`] if polyhedral face-graph or mesh topology validation fails.
    pub fn uniform(
        counts: [usize; 3],
        lengths_cm: [f64; 3],
        origin_cm: [f64; 3],
        default_bc: &BoundaryCond,
    ) -> Result<Self, MeshError> {
        let [nx, ny, nz] = counts;
        let [lx_cm, ly_cm, lz_cm] = lengths_cm;
        let n_cells = xyz_cell_count(nx, ny, nz).ok_or_else(|| {
            MeshError::InvalidGeometry(
                "Xyz3dMesh::uniform requires nx, ny, nz >= 1 without overflow"
                    .to_string(),
            )
        })?;
        let nxf = atome_kernel::cast::usize_to_f64(nx);
        let nyf = atome_kernel::cast::usize_to_f64(ny);
        let nzf = atome_kernel::cast::usize_to_f64(nz);
        if !lx_cm.is_finite()
            || lx_cm <= 0.0
            || !ly_cm.is_finite()
            || ly_cm <= 0.0
            || !lz_cm.is_finite()
            || lz_cm <= 0.0
        {
            return Err(MeshError::InvalidGeometry(
                "Xyz3dMesh::uniform box lengths must be finite and strictly positive"
                    .to_string(),
            ));
        }
        let dx = vec![lx_cm / nxf; nx];
        let dy = vec![ly_cm / nyf; ny];
        let dz = vec![lz_cm / nzf; nz];
        let regions = vec![0_usize; n_cells];
        Self::new(dx, dy, dz, origin_cm, regions, default_bc)
    }

    // accessors

    /// Number of cells along `x`.
    #[must_use]
    pub fn nx(&self) -> usize {
        self.nx
    }

    /// Number of cells along `y`.
    #[must_use]
    pub fn ny(&self) -> usize {
        self.ny
    }

    /// Number of cells along `z`.
    #[must_use]
    pub fn nz(&self) -> usize {
        self.nz
    }

    /// Domain origin `[x0, y0, z0]` `[cm]`.
    #[must_use]
    pub fn origin_cm(&self) -> [f64; 3] {
        self.origin_cm
    }

    /// Active cell widths along `x` `[cm]`.
    #[must_use]
    pub fn dx(&self) -> &[f64] {
        &self.dx
    }

    /// Active cell widths along `y` `[cm]`.
    #[must_use]
    pub fn dy(&self) -> &[f64] {
        &self.dy
    }

    /// Active cell widths along `z` `[cm]`.
    #[must_use]
    pub fn dz(&self) -> &[f64] {
        &self.dz
    }

    /// Immutable cold-reference corner node coordinates `[cm]` (`(nx+1)*(ny+1)*(nz+1)`).
    #[must_use]
    pub fn cold_nodes_cm(&self) -> &[[f64; 3]] {
        &self.cold_nodes_cm
    }

    /// Active corner node coordinates `[cm]` (`(nx+1)*(ny+1)*(nz+1)`).
    #[must_use]
    pub fn nodes_cm(&self) -> &[[f64; 3]] {
        &self.nodes_cm
    }

    /// Configured per-side exterior boundary conditions.
    #[must_use]
    pub fn boundaries(&self) -> &XyzBoundaryConds {
        &self.boundaries
    }

    /// Checked linear cell index `i + nx * (j + ny * k)` via `atome_kernel::xyz::xyz_index`.
    #[must_use]
    pub fn cell_index(&self, i: usize, j: usize, k: usize) -> Option<usize> {
        xyz_index(i, j, k, self.nx, self.ny, self.nz)
    }

    /// Checked corner node index `ix + (nx + 1) * (iy + (ny + 1) * iz)`.
    #[must_use]
    pub fn corner_node_index(&self, ix: usize, iy: usize, iz: usize) -> Option<usize> {
        if ix > self.nx || iy > self.ny || iz > self.nz {
            return None;
        }
        node_index(ix, iy, iz, self.nx, self.ny)
    }

    /// Commits validated deformed geometry arrays in place without altering cold reference
    /// coordinates or face topology (`owner`, `neighbor`, or `BoundaryCond`).
    pub(crate) fn commit_deformed_geometry(
        &mut self,
        nodes_cm: Vec<[f64; 3]>,
        volumes: Vec<f64>,
        centroids: Vec<[f64; 3]>,
        face_metrics: &[crate::continuum::DeformedFaceMetric],
    ) {
        self.nodes_cm = nodes_cm;
        self.volumes = volumes;
        self.centroids = centroids;
        for (f, &(area, d_own, d_nei_opt, center)) in
            self.faces.iter_mut().zip(face_metrics.iter())
        {
            f.area_cm2 = area;
            f.d_owner_cm = d_own;
            f.center_cm = center;
            if let (FaceKind::Interior { d_neighbor_cm, .. }, Some(d_nei)) =
                (&mut f.kind, d_nei_opt)
            {
                *d_neighbor_cm = d_nei;
            }
        }
    }

    // methods

    /// Applies idempotent anisotropic thermal strains from the immutable cold reference.
    ///
    /// Each slice (`eps_x`, `eps_y`, `eps_z`) must have length `1` (uniform along that axis)
    /// or match the axis cell count (`nx`, `ny`, `nz`), with every entry finite and `> -1.0`.
    /// On error, the mesh is left strictly unchanged (strong rollback guarantee).
    ///
    /// # Errors
    /// Returns [`MeshError::Expansion`] if any strain slice has invalid length, contains
    /// non-finite values or values `<= -1.0`, or produces non-finite/non-positive metrics.
    ///
    /// # Examples
    /// ```
    /// use atome_mesh::{BoundaryCond, GeometryEngine, Xyz3dMesh};
    ///
    /// let mut mesh = Xyz3dMesh::uniform([2, 1, 1], [2.0, 1.0, 1.0], [0.0; 3], &BoundaryCond::Vacuum)?;
    /// mesh.apply_anisotropic_expansion(&[0.05, 0.10], &[0.0], &[0.02])?;
    /// let total_vol: f64 = mesh.cell_volumes().iter().sum();
    /// assert!((total_vol - (1.05 + 1.10) * 1.02).abs() < 1.0e-12);
    /// # Ok::<(), atome_mesh::MeshError>(())
    /// ```
    pub fn apply_anisotropic_expansion(
        &mut self,
        eps_x: &[f64],
        eps_y: &[f64],
        eps_z: &[f64],
    ) -> Result<(), MeshError> {
        let (min_dx, max_dx) =
            validate_axis_strains(&self.cold_dx, eps_x, "x", self.origin_cm[0])?;
        let (min_dy, max_dy) =
            validate_axis_strains(&self.cold_dy, eps_y, "y", self.origin_cm[1])?;
        let (min_dz, max_dz) =
            validate_axis_strains(&self.cold_dz, eps_z, "z", self.origin_cm[2])?;

        let min_vol = min_dx * min_dy * min_dz;
        let max_vol = max_dx * max_dy * max_dz;
        let min_area = (min_dy * min_dz).min(min_dx * min_dz).min(min_dx * min_dy);
        let max_area = (max_dy * max_dz).max(max_dx * max_dz).max(max_dx * max_dy);
        if !min_vol.is_finite()
            || min_vol <= 0.0
            || !max_vol.is_finite()
            || !min_area.is_finite()
            || min_area <= 0.0
            || !max_area.is_finite()
        {
            return Err(MeshError::Expansion(
                "expanded Xyz3dMesh geometry became non-finite or non-positive"
                    .to_string(),
            ));
        }

        // Pre-flight passed; mutate in place from immutable cold reference arrays
        // with zero heap allocations.
        let [x0, y0, z0] = self.origin_cm;
        for i in 0..self.nx {
            let ex = if eps_x.len() == 1 { eps_x[0] } else { eps_x[i] };
            self.dx[i] = self.cold_dx[i] * (1.0 + ex);
        }
        for j in 0..self.ny {
            let ey = if eps_y.len() == 1 { eps_y[0] } else { eps_y[j] };
            self.dy[j] = self.cold_dy[j] * (1.0 + ey);
        }
        for k in 0..self.nz {
            let ez = if eps_z.len() == 1 { eps_z[0] } else { eps_z[k] };
            self.dz[k] = self.cold_dz[k] * (1.0 + ez);
        }

        let mut n_idx = 0_usize;
        let mut z_cur = z0;
        for kz in 0..=self.nz {
            let mut y_cur = y0;
            for jy in 0..=self.ny {
                let mut x_cur = x0;
                for &dx_i in &self.dx {
                    self.nodes_cm[n_idx] = [x_cur, y_cur, z_cur];
                    n_idx += 1;
                    x_cur += dx_i;
                }
                self.nodes_cm[n_idx] = [x_cur, y_cur, z_cur];
                n_idx += 1;
                if jy < self.ny {
                    y_cur += self.dy[jy];
                }
            }
            if kz < self.nz {
                z_cur += self.dz[kz];
            }
        }

        let mut c_idx = 0_usize;
        z_cur = z0;
        for &dz_k in &self.dz {
            let z_next = z_cur + dz_k;
            let z_mid = f64::midpoint(z_cur, z_next);
            let mut y_cur = y0;
            for &dy_j in &self.dy {
                let y_next = y_cur + dy_j;
                let y_mid = f64::midpoint(y_cur, y_next);
                let dyz = dy_j * dz_k;
                let mut x_cur = x0;
                for &dx_i in &self.dx {
                    let x_next = x_cur + dx_i;
                    let x_mid = f64::midpoint(x_cur, x_next);
                    self.volumes[c_idx] = dx_i * dyz;
                    self.centroids[c_idx] = [x_mid, y_mid, z_mid];
                    c_idx += 1;
                    x_cur = x_next;
                }
                y_cur = y_next;
            }
            z_cur = z_next;
        }

        refresh_axis_aligned_faces(
            &self.dx,
            &self.dy,
            &self.dz,
            self.origin_cm,
            &mut self.faces,
        );
        Ok(())
    }
}

impl GeometryEngine for Xyz3dMesh {
    fn num_cells(&self) -> usize {
        self.volumes.len()
    }

    fn cell_volumes(&self) -> &[f64] {
        &self.volumes
    }

    fn cell_centroids(&self) -> &[[f64; 3]] {
        &self.centroids
    }

    fn cell_regions(&self) -> &[usize] {
        &self.regions
    }

    fn faces(&self) -> &[FaceDescriptor] {
        &self.faces
    }

    fn faces_mut(&mut self) -> &mut [FaceDescriptor] {
        &mut self.faces
    }

    fn axial_buckling_sq(&self) -> Option<f64> {
        None
    }

    fn apply_expansion(&mut self, eps_r: f64, eps_z: &[f64]) -> Result<(), MeshError> {
        self.apply_anisotropic_expansion(&[eps_r], &[eps_r], eps_z)
    }

    /// Exports 8-node `VTK_HEXAHEDRON` (`12`) unstructured geometry using active `[cm]`
    /// node coordinates (matching `RzMesh`, `Hex2dMesh`, and `HexZMesh` conventions).
    fn export_vtk_geometry(&self) -> VtkGeometryData {
        let n_cells = self.volumes.len();
        let mut connectivity = Vec::with_capacity(8 * n_cells);
        let mut offsets = Vec::with_capacity(n_cells);
        let mut cell_types = Vec::with_capacity(n_cells);

        let sy_opt = self.nx.checked_add(1).and_then(|v| usize_to_u32(v).ok());
        let sz_opt = self
            .nx
            .checked_add(1)
            .and_then(|npx| self.ny.checked_add(1).and_then(|npy| npx.checked_mul(npy)))
            .and_then(|v| usize_to_u32(v).ok());
        let max_node_ok = self
            .nodes_cm
            .len()
            .checked_sub(1)
            .is_none_or(|m| usize_to_u32(m).is_ok());

        if let (Some(sy), Some(sz), true) = (sy_opt, sz_opt, max_node_ok) {
            let mut off = 0_u32;
            for k in 0..self.nz {
                let k_base = usize_to_u32(k).unwrap_or(0).saturating_mul(sz);
                for j in 0..self.ny {
                    let j_base = k_base
                        .saturating_add(usize_to_u32(j).unwrap_or(0).saturating_mul(sy));
                    for i in 0..self.nx {
                        // Standard VTK_HEXAHEDRON (12) vertex ordering:
                        // bottom (z_k) CCW from +z, then top (z_{k+1}) directly above.
                        let n0 = j_base.saturating_add(usize_to_u32(i).unwrap_or(0));
                        let n1 = n0.saturating_add(1);
                        let n3 = n0.saturating_add(sy);
                        let n2 = n3.saturating_add(1);
                        let n4 = n0.saturating_add(sz);
                        let n5 = n4.saturating_add(1);
                        let n7 = n4.saturating_add(sy);
                        let n6 = n7.saturating_add(1);
                        connectivity.extend_from_slice(&[n0, n1, n2, n3, n4, n5, n6, n7]);
                        off = off.saturating_add(8);
                        offsets.push(off);
                        cell_types.push(VTK_HEXAHEDRON);
                    }
                }
            }
        }

        VtkGeometryData {
            points: self.nodes_cm.clone(),
            connectivity,
            offsets,
            cell_types,
        }
    }
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::check_expansion_preserved;

    #[test]
    fn xyz_validation_rejects_invalid_inputs() {
        let vac = BoundaryCond::Vacuum;
        assert!(
            Xyz3dMesh::new(vec![], vec![1.0], vec![1.0], [0.0; 3], vec![], &vac).is_err()
        );
        assert!(
            Xyz3dMesh::new(vec![0.0], vec![1.0], vec![1.0], [0.0; 3], vec![0], &vac)
                .is_err()
        );
        assert!(
            Xyz3dMesh::new(vec![-1.0], vec![1.0], vec![1.0], [0.0; 3], vec![0], &vac)
                .is_err()
        );
        assert!(
            Xyz3dMesh::new(
                vec![f64::NAN],
                vec![1.0],
                vec![1.0],
                [0.0; 3],
                vec![0],
                &vac
            )
            .is_err()
        );
        assert!(
            Xyz3dMesh::new(
                vec![1.0],
                vec![1.0],
                vec![1.0],
                [0.0, f64::INFINITY, 0.0],
                vec![0],
                &vac
            )
            .is_err()
        );
        assert!(
            Xyz3dMesh::new(
                vec![1.0, 1.0],
                vec![1.0],
                vec![1.0],
                [0.0; 3],
                vec![0],
                &vac
            )
            .is_err()
        );
        assert!(Xyz3dMesh::uniform([0, 2, 2], [1.0, 1.0, 1.0], [0.0; 3], &vac).is_err());
        assert!(Xyz3dMesh::uniform([2, 2, 2], [-1.0, 1.0, 1.0], [0.0; 3], &vac).is_err());
    }

    #[test]
    fn xyz_face_counts_ordering_and_per_side_bcs() {
        let bcs = XyzBoundaryConds::new(
            BoundaryCond::Reflective,
            BoundaryCond::Vacuum,
            BoundaryCond::DirichletZero,
            BoundaryCond::Vacuum,
            BoundaryCond::Reflective,
            BoundaryCond::Vacuum,
        );
        let mesh = Xyz3dMesh::with_boundaries(
            vec![1.0, 2.0],
            vec![3.0, 4.0, 5.0],
            vec![2.0, 6.0],
            [1.0, -2.0, 0.5],
            vec![0; 12],
            bcs,
        )
        .expect("valid xyz mesh");

        assert_eq!(mesh.num_cells(), 12);
        assert_eq!(Some(mesh.faces().len()), xyz_face_count(2, 3, 2));
        for f in mesh.faces() {
            if let FaceKind::Interior { neighbor, .. } = f.kind {
                assert!(f.owner < neighbor);
            }
        }
        let total_vol: f64 = mesh.cell_volumes().iter().sum();
        assert!((total_vol - 3.0 * 12.0 * 8.0).abs() < 1.0e-12);

        let n_refl = mesh
            .faces()
            .iter()
            .filter(|f| matches!(&f.kind, FaceKind::Boundary(bc) if bc.is_reflective()))
            .count();
        // Left (ny * nz = 6) + Bottom (nx * ny = 6) = 12 reflective faces.
        assert_eq!(n_refl, 12);
    }

    #[test]
    fn xyz_expansion_idempotence_and_rollback() {
        let mut mesh = Xyz3dMesh::new(
            vec![1.0, 3.0],
            vec![2.0, 2.0],
            vec![4.0, 6.0],
            [0.0, 0.0, 0.0],
            vec![0; 8],
            &BoundaryCond::Vacuum,
        )
        .expect("mesh");
        let faces_before = mesh.faces().to_vec();

        mesh.apply_expansion(0.02, &[0.01, 0.03]).expect("exp 1");
        let snap_u = mesh.clone();
        mesh.apply_expansion(0.02, &[0.01, 0.03]).expect("exp 2");
        assert_eq!(mesh, snap_u);
        check_expansion_preserved(mesh.num_cells(), &faces_before, mesh.faces())
            .expect("topology preserved");
        assert!(mesh.validate_topology().is_ok());

        let expected_vol = (4.0 * 1.02) * (4.0 * 1.02) * (4.0 * 1.01 + 6.0 * 1.03);
        let got_vol: f64 = mesh.cell_volumes().iter().sum();
        assert!((got_vol - expected_vol).abs() < 1.0e-10);

        // Anisotropic expansion overrides cleanly from cold reference.
        mesh.apply_anisotropic_expansion(&[0.05, 0.10], &[0.02], &[0.01, 0.04])
            .expect("aniso 1");
        let snap_a = mesh.clone();
        mesh.apply_anisotropic_expansion(&[0.05, 0.10], &[0.02], &[0.01, 0.04])
            .expect("aniso 2");
        assert_eq!(mesh, snap_a);
        let expected_aniso =
            (1.0 * 1.05 + 3.0 * 1.10) * (4.0 * 1.02) * (4.0 * 1.01 + 6.0 * 1.04);
        let got_aniso: f64 = mesh.cell_volumes().iter().sum();
        assert!((got_aniso - expected_aniso).abs() < 1.0e-10);

        // Invalid strains fail closed without mutating the mesh.
        assert!(
            mesh.apply_anisotropic_expansion(&[-1.0], &[0.0], &[0.0])
                .is_err()
        );
        assert!(
            mesh.apply_anisotropic_expansion(&[1.0e308], &[0.0], &[0.0])
                .is_err()
        );
        assert!(
            mesh.apply_anisotropic_expansion(&[0.0, 0.0, 0.0], &[0.0], &[0.0])
                .is_err()
        );
        assert_eq!(mesh, snap_a);
    }
}
