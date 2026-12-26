// SPDX-License-Identifier: MIT

//! 3D hexahedral nodal deformation and surface contact mechanics.
//!
//! Built directly on verified `atome_kernel::continuum` contracts:
//! - [`DeformationField3d`] stores per-node 3D displacements `[cm]` on the structured
//!   `(nx + 1) * (ny + 1) * (nz + 1)` corner grid of an [`Xyz3dMesh`].
//! - [`Xyz3dMesh::apply_node_displacement`] applies displacements idempotently from the
//!   immutable cold reference corner grid, rejecting element inversion or degeneracy via
//!   [`hex_min_corner_jacobian`] and [`atome_kernel::continuum::hex_volume_exact`] with
//!   strong rollback safety.
//! - [`ContactInterface`], [`ContactPair`], and [`ContactState`] evaluate opposing
//!   surface face pairs (`[cm]`, `[cm^2]`) for Signorini normal penalty pressure, Coulomb
//!   isotropic friction return mapping, and solid+gas thermal contact conductance (in any
//!   consistent force/pressure/conductance unit system).
//!
//! # Examples
//!
//! ```
//! use atome_mesh::{
//!     BoundaryCond, DeformationField3d, GeometryEngine, Xyz3dMesh,
//! };
//!
//! let mut mesh = Xyz3dMesh::uniform([1, 1, 2], [1.0, 1.0, 4.0], [0.0; 3], &BoundaryCond::Vacuum)?;
//! let disp = DeformationField3d::from_cold_nodes(1, 1, 2, mesh.cold_nodes_cm(), |p| {
//!     [0.05 * p[2], 0.0, 0.0]
//! })?;
//! mesh.apply_node_displacement(&disp)?;
//! assert!((mesh.cell_volumes().iter().sum::<f64>() - 4.0).abs() < 1.0e-12);
//! # Ok::<(), atome_mesh::MeshError>(())
//! ```

use atome_kernel::cast::usize_to_u32;
use atome_kernel::continuum::{
    coulomb_friction_clamp, hex_min_corner_jacobian, hex_node_count, hex_node_index,
    signorini_penalty_pressure, thermal_contact_conductance, validate_contact_pairs,
};

use crate::engine::GeometryEngine;
use crate::error::MeshError;
use crate::xyz::Xyz3dMesh;

// - types section                                                                    - //

/// Pre-validated deformed face metrics `(area_cm2, d_owner_cm, d_neighbor_cm, center_cm)`.
pub(crate) type DeformedFaceMetric = (f64, f64, Option<f64>, [f64; 3]);

// - constants section                                                                - //

/// Reference corner coordinates `(xi, eta, zeta) in {-1, +1}^3` matching VTK hex order.
const HEX_REF_SIGNS: [[f64; 3]; 8] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
];

// - enumerations section                                                             - //

/// Mechanical regime of a single surface [`ContactPair`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ContactState {
    /// Positive normal gap (`gap_n > 0`): surfaces separated, zero contact pressure.
    Open,
    /// Closed contact with tangential traction strictly inside the Coulomb cone.
    Stick,
    /// Closed contact with tangential traction clamped onto the Coulomb slip surface.
    Slip,
}

// - structures section                                                               - //

/// Per-node 3D displacement field `[dx, dy, dz]` `[cm]` on an `nx x ny x nz` hex grid.
///
/// Node ordering is `ix + (nx + 1) * (iy + (ny + 1) * iz)` matching
/// [`hex_node_index`] and [`Xyz3dMesh::cold_nodes_cm`].
#[derive(Clone, Debug, PartialEq)]
pub struct DeformationField3d {
    nx: usize,
    ny: usize,
    nz: usize,
    displacements_cm: Vec<[f64; 3]>,
}

/// Paired opposing surface faces carrying signed gap, traction, and thermal conductance.
#[derive(Clone, Debug, PartialEq)]
pub struct ContactPair {
    /// Face index on the master body (or unified mesh).
    pub master_face: usize,
    /// Face index on the slave body (or unified mesh).
    pub slave_face: usize,
    /// Unit normal pointing from the master surface toward the slave surface.
    pub outward_normal: [f64; 3],
    /// Representative pair contact area `[cm^2]`.
    pub area_cm2: f64,
    /// Signed normal gap `(x_slave - x_master) . outward_normal` (`> 0` open, `<= 0` closed).
    pub gap_n: f64,
    /// Signorini normal penalty contact pressure `max(0, -k_normal * gap_n)`.
    pub p_normal: f64,
    /// Coulomb-clamped tangential traction `[t_1, t_2]`.
    pub t_tangential: [f64; 2],
    /// `true` when the trial tangential traction exceeded `mu * p_normal` (slip regime).
    pub is_sliding: bool,
    /// Solid constriction + gap gas thermal contact conductance `h_c`.
    pub h_conductance: f64,
}

/// Collection of opposing surface [`ContactPair`] entries sharing contact law parameters.
#[derive(Clone, Debug, PartialEq)]
pub struct ContactInterface {
    pairs: Vec<ContactPair>,
    k_normal: f64,
    mu: f64,
    h_solid_coeff: f64,
    k_gas: f64,
    roughness: f64,
}

// - vector helper functions section                                                  - //

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn det3(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    dot3(a, cross3(b, c))
}

/// Overflow-safe fast 3D Euclidean norm (`sqrt` in normal range, `hypot` on extreme scales).
#[inline]
fn norm3(v: [f64; 3]) -> f64 {
    let n2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    if (1.0e-150..1.0e150).contains(&n2) {
        n2.sqrt()
    } else {
        v[0].hypot(v[1]).hypot(v[2])
    }
}

/// Validates and normalizes a non-zero finite 3D direction vector.
fn normalize_dir(v: [f64; 3]) -> Result<[f64; 3], MeshError> {
    if v.iter().any(|&c| !c.is_finite()) {
        return Err(MeshError::InvalidGeometry(
            "contact outward_normal contains non-finite component".to_string(),
        ));
    }
    let norm = norm3(v);
    if !norm.is_finite() || norm <= 0.0 {
        return Err(MeshError::InvalidGeometry(
            "contact outward_normal must be non-zero".to_string(),
        ));
    }
    let inv = 1.0 / norm;
    Ok([v[0] * inv, v[1] * inv, v[2] * inv])
}

/// Computes exact trilinear hexahedron volume and volume-weighted centroid in a single
/// 2x2x2 Gauss-Legendre quadrature pass, rejecting any non-positive Gauss-point Jacobian.
fn hex_volume_and_centroid_exact(
    corners: &[[f64; 3]; 8],
) -> Result<(f64, [f64; 3]), MeshError> {
    // Factor 1/8 out of pos and each Jacobian column: 1/8^3 = 1/512, 1/8^4 = 1/4096 (exact).
    const INV_512: f64 = 1.0 / 512.0;
    const INV_4096: f64 = 1.0 / 4096.0;
    // 1 / sqrt(3) rounded to exact 53-bit IEEE-754 binary64.
    const G: f64 = 0.577_350_269_189_625_8;
    let pts = [-G, G];
    let mut vol_scaled = 0.0_f64;
    let mut num = [0.0_f64; 3];
    for &xi in &pts {
        for &eta in &pts {
            for &zeta in &pts {
                let mut pos = [0.0_f64; 3];
                let mut d_xi = [0.0_f64; 3];
                let mut d_eta = [0.0_f64; 3];
                let mut d_zeta = [0.0_f64; 3];
                for (a, &s) in HEX_REF_SIGNS.iter().enumerate() {
                    let fx = 1.0 + s[0] * xi;
                    let fy = 1.0 + s[1] * eta;
                    let fz = 1.0 + s[2] * zeta;
                    let n = fx * fy * fz;
                    let c_xi = s[0] * fy * fz;
                    let c_eta = s[1] * fx * fz;
                    let c_zeta = s[2] * fx * fy;
                    let p = corners[a];
                    pos[0] += n * p[0];
                    pos[1] += n * p[1];
                    pos[2] += n * p[2];
                    d_xi[0] += c_xi * p[0];
                    d_xi[1] += c_xi * p[1];
                    d_xi[2] += c_xi * p[2];
                    d_eta[0] += c_eta * p[0];
                    d_eta[1] += c_eta * p[1];
                    d_eta[2] += c_eta * p[2];
                    d_zeta[0] += c_zeta * p[0];
                    d_zeta[1] += c_zeta * p[1];
                    d_zeta[2] += c_zeta * p[2];
                }
                let j_raw = det3(d_xi, d_eta, d_zeta);
                if !j_raw.is_finite() || j_raw <= 0.0 {
                    return Err(MeshError::InvalidGeometry(
                        "deformed hexahedron has non-positive or non-finite Gauss Jacobian"
                            .to_string(),
                    ));
                }
                vol_scaled += j_raw;
                num[0] += j_raw * pos[0];
                num[1] += j_raw * pos[1];
                num[2] += j_raw * pos[2];
            }
        }
    }
    let vol = vol_scaled * INV_512;
    if !vol.is_finite() || vol <= 0.0 {
        return Err(MeshError::InvalidGeometry(
            "deformed hexahedron volume is non-positive or non-finite".to_string(),
        ));
    }
    let scale = INV_4096 / vol;
    let centroid = [num[0] * scale, num[1] * scale, num[2] * scale];
    if centroid.iter().any(|&c| !c.is_finite()) {
        return Err(MeshError::InvalidGeometry(
            "deformed hexahedron centroid is non-finite".to_string(),
        ));
    }
    Ok((vol, centroid))
}

/// Computes `(area_cm2, unit_normal, center_cm)` for a possibly warped quad face split
/// into two triangles `(p0, p1, p2)` and `(p0, p2, p3)`.
#[inline]
fn quad_face_metrics(p: [[f64; 3]; 4]) -> Result<(f64, [f64; 3], [f64; 3]), MeshError> {
    let e1 = sub3(p[1], p[0]);
    let e2 = sub3(p[2], p[0]);
    let e3 = sub3(p[3], p[0]);
    let n1 = cross3(e1, e2);
    let n2 = cross3(e2, e3);
    let a1 = 0.5 * norm3(n1);
    let a2 = 0.5 * norm3(n2);
    let area = a1 + a2;
    let n_sum = [n1[0] + n2[0], n1[1] + n2[1], n1[2] + n2[2]];
    let n_norm = norm3(n_sum);
    if !area.is_finite() || area <= 0.0 || !n_norm.is_finite() || n_norm <= 0.0 {
        return Err(MeshError::InvalidGeometry(
            "deformed quad face has non-positive or non-finite area".to_string(),
        ));
    }
    let inv_n = 1.0 / n_norm;
    let normal = [n_sum[0] * inv_n, n_sum[1] * inv_n, n_sum[2] * inv_n];
    let inv_3area = 1.0 / (3.0 * area);
    let center = [
        (a1 * (p[0][0] + p[1][0] + p[2][0]) + a2 * (p[0][0] + p[2][0] + p[3][0]))
            * inv_3area,
        (a1 * (p[0][1] + p[1][1] + p[2][1]) + a2 * (p[0][1] + p[2][1] + p[3][1]))
            * inv_3area,
        (a1 * (p[0][2] + p[1][2] + p[2][2]) + a2 * (p[0][2] + p[2][2] + p[3][2]))
            * inv_3area,
    ];
    if center.iter().any(|&c| !c.is_finite()) {
        return Err(MeshError::InvalidGeometry(
            "deformed quad face centroid is non-finite".to_string(),
        ));
    }
    Ok((area, normal, center))
}

/// Computes orthogonal distances from a face centroid to owner (and optional neighbor).
fn face_orth_distances(
    face_center: [f64; 3],
    normal: [f64; 3],
    owner_centroid: [f64; 3],
    neighbor_centroid: Option<[f64; 3]>,
    label: &str,
) -> Result<(f64, Option<f64>), MeshError> {
    let d_own = dot3(sub3(face_center, owner_centroid), normal).abs();
    if !d_own.is_finite() || d_own <= 0.0 {
        return Err(MeshError::InvalidGeometry(format!(
            "deformed {label} face produced invalid d_owner_cm={d_own}"
        )));
    }
    let d_nei = if let Some(nc) = neighbor_centroid {
        let d = dot3(sub3(nc, face_center), normal).abs();
        if !d.is_finite() || d <= 0.0 {
            return Err(MeshError::InvalidGeometry(format!(
                "deformed {label} face produced invalid d_neighbor_cm={d}"
            )));
        }
        Some(d)
    } else {
        None
    };
    Ok((d_own, d_nei))
}

/// Evaluates `FaceDescriptor` corner quads for one deformed `Xyz3dMesh` in exact
/// `(x-normal, y-normal, z-normal)` face order matching `append_{x,y,z}_faces`.
fn compute_deformed_face_metrics(
    nx: usize,
    ny: usize,
    nz: usize,
    nodes_cm: &[[f64; 3]],
    centroids: &[[f64; 3]],
) -> Result<Vec<DeformedFaceMetric>, MeshError> {
    let n_nodes = hex_node_count(nx, ny, nz)
        .ok_or_else(|| MeshError::Topology("hex node count overflow".to_string()))?;
    if nodes_cm.len() != n_nodes {
        return Err(MeshError::Topology(
            "hex node slice length mismatch".to_string(),
        ));
    }
    let n_stride_y = nx + 1;
    let n_stride_z = (nx + 1) * (ny + 1);
    let node = |ix: usize, iy: usize, iz: usize| -> [f64; 3] {
        nodes_cm[ix + n_stride_y * iy + n_stride_z * iz]
    };
    let c_stride_z = nx * ny;
    let cell = |i: usize, j: usize, k: usize| -> usize { i + nx * j + c_stride_z * k };

    let n_faces = 3 * nx * ny * nz + ny * nz + nx * nz + nx * ny;
    let mut metrics = Vec::with_capacity(n_faces);

    // X-normal faces (Left, interior, Right).
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..=nx {
                let quad = [
                    node(i, j, k),
                    node(i, j + 1, k),
                    node(i, j + 1, k + 1),
                    node(i, j, k + 1),
                ];
                let (area, normal, center) = quad_face_metrics(quad)?;
                let (own, nei) = if i == 0 {
                    (cell(0, j, k), None)
                } else if i == nx {
                    (cell(nx - 1, j, k), None)
                } else {
                    (cell(i - 1, j, k), Some(cell(i, j, k)))
                };
                let (d_own, d_nei) = face_orth_distances(
                    center,
                    normal,
                    centroids[own],
                    nei.map(|c| centroids[c]),
                    "x-normal",
                )?;
                metrics.push((area, d_own, d_nei, center));
            }
        }
    }

    // Y-normal faces (Front, interior, Back).
    for k in 0..nz {
        for i in 0..nx {
            for j in 0..=ny {
                let quad = [
                    node(i, j, k),
                    node(i, j, k + 1),
                    node(i + 1, j, k + 1),
                    node(i + 1, j, k),
                ];
                let (area, normal, center) = quad_face_metrics(quad)?;
                let (own, nei) = if j == 0 {
                    (cell(i, 0, k), None)
                } else if j == ny {
                    (cell(i, ny - 1, k), None)
                } else {
                    (cell(i, j - 1, k), Some(cell(i, j, k)))
                };
                let (d_own, d_nei) = face_orth_distances(
                    center,
                    normal,
                    centroids[own],
                    nei.map(|c| centroids[c]),
                    "y-normal",
                )?;
                metrics.push((area, d_own, d_nei, center));
            }
        }
    }

    // Z-normal faces (Bottom, interior, Top).
    for j in 0..ny {
        for i in 0..nx {
            for k in 0..=nz {
                let quad = [
                    node(i, j, k),
                    node(i + 1, j, k),
                    node(i + 1, j + 1, k),
                    node(i, j + 1, k),
                ];
                let (area, normal, center) = quad_face_metrics(quad)?;
                let (own, nei) = if k == 0 {
                    (cell(i, j, 0), None)
                } else if k == nz {
                    (cell(i, j, nz - 1), None)
                } else {
                    (cell(i, j, k - 1), Some(cell(i, j, k)))
                };
                let (d_own, d_nei) = face_orth_distances(
                    center,
                    normal,
                    centroids[own],
                    nei.map(|c| centroids[c]),
                    "z-normal",
                )?;
                metrics.push((area, d_own, d_nei, center));
            }
        }
    }

    Ok(metrics)
}

// - deformation field section                                                        - //

impl DeformationField3d {
    // constructors

    /// Creates a zero displacement field for an `nx x ny x nz` structured hex grid.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if the node count overflows `usize`.
    pub fn zero(nx: usize, ny: usize, nz: usize) -> Result<Self, MeshError> {
        let n_nodes = hex_node_count(nx, ny, nz).ok_or_else(|| {
            MeshError::InvalidGeometry(
                "DeformationField3d node count overflow".to_string(),
            )
        })?;
        Ok(Self {
            nx,
            ny,
            nz,
            displacements_cm: vec![[0.0, 0.0, 0.0]; n_nodes],
        })
    }

    /// Creates a validated displacement field from an owned per-node vector `[cm]`.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if counts overflow, length mismatches
    /// `(nx + 1) * (ny + 1) * (nz + 1)`, or any displacement component is non-finite.
    pub fn new(
        nx: usize,
        ny: usize,
        nz: usize,
        displacements_cm: Vec<[f64; 3]>,
    ) -> Result<Self, MeshError> {
        let n_nodes = hex_node_count(nx, ny, nz).ok_or_else(|| {
            MeshError::InvalidGeometry(
                "DeformationField3d node count overflow".to_string(),
            )
        })?;
        if displacements_cm.len() != n_nodes {
            return Err(MeshError::InvalidGeometry(format!(
                "DeformationField3d len ({}) != expected node count ({n_nodes})",
                displacements_cm.len()
            )));
        }
        if displacements_cm
            .iter()
            .any(|d| d.iter().any(|&c| !c.is_finite()))
        {
            return Err(MeshError::InvalidGeometry(
                "DeformationField3d contains non-finite displacement".to_string(),
            ));
        }
        Ok(Self {
            nx,
            ny,
            nz,
            displacements_cm,
        })
    }

    /// Samples a displacement closure `f(cold_pos_cm) -> disp_cm` over every cold node.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if `cold_nodes_cm` length mismatches or any
    /// sampled displacement is non-finite.
    pub fn from_cold_nodes(
        nx: usize,
        ny: usize,
        nz: usize,
        cold_nodes_cm: &[[f64; 3]],
        mut f: impl FnMut([f64; 3]) -> [f64; 3],
    ) -> Result<Self, MeshError> {
        let displacements_cm: Vec<[f64; 3]> =
            cold_nodes_cm.iter().map(|&p| f(p)).collect();
        Self::new(nx, ny, nz, displacements_cm)
    }

    // accessors

    /// Grid cell count along `x`.
    #[must_use]
    pub fn nx(&self) -> usize {
        self.nx
    }

    /// Grid cell count along `y`.
    #[must_use]
    pub fn ny(&self) -> usize {
        self.ny
    }

    /// Grid cell count along `z`.
    #[must_use]
    pub fn nz(&self) -> usize {
        self.nz
    }

    /// Immutable slice of per-node displacements `[cm]`.
    #[must_use]
    pub fn displacements_cm(&self) -> &[[f64; 3]] {
        &self.displacements_cm
    }

    /// Returns the displacement vector at corner `(ix, iy, iz)`, if in bounds.
    #[must_use]
    pub fn node_displacement(&self, ix: usize, iy: usize, iz: usize) -> Option<[f64; 3]> {
        let idx = hex_node_index(ix, iy, iz, self.nx, self.ny, self.nz)?;
        self.displacements_cm.get(idx).copied()
    }

    /// Updates the displacement at corner `(ix, iy, iz)`.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if the index is out of bounds or any
    /// component is non-finite.
    pub fn set_node_displacement(
        &mut self,
        ix: usize,
        iy: usize,
        iz: usize,
        disp_cm: [f64; 3],
    ) -> Result<(), MeshError> {
        if disp_cm.iter().any(|&c| !c.is_finite()) {
            return Err(MeshError::InvalidGeometry(
                "node displacement contains non-finite component".to_string(),
            ));
        }
        let idx =
            hex_node_index(ix, iy, iz, self.nx, self.ny, self.nz).ok_or_else(|| {
                MeshError::InvalidGeometry(format!(
                    "corner node ({ix}, {iy}, {iz}) out of bounds ({}, {}, {})",
                    self.nx, self.ny, self.nz
                ))
            })?;
        self.displacements_cm[idx] = disp_cm;
        Ok(())
    }

    /// Maximum Euclidean displacement magnitude across all corner nodes `[cm]`.
    #[must_use]
    pub fn max_displacement_norm_cm(&self) -> f64 {
        self.displacements_cm
            .iter()
            .map(|&d| norm3(d))
            .fold(0.0_f64, f64::max)
    }
}

// - mesh continuum section                                                           - //

impl Xyz3dMesh {
    /// Applies a per-node 3D displacement field idempotently from the immutable cold
    /// reference corner grid (`cold_nodes_cm + disp`).
    ///
    /// Every cell is checked against Creusot-verified node bounds
    /// ([`hex_node_count`]), [`hex_min_corner_jacobian`], and exact 2x2x2
    /// Gauss-Legendre volume and centroid integration. Element inversion, degeneracy, or
    /// non-finite metrics fail closed with [`MeshError::InvalidGeometry`] without mutating
    /// the mesh (strong rollback guarantee: all new geometry arrays are validated before
    /// commit).
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] on dimension mismatch, non-finite displaced
    /// nodes, inverted/degenerate elements, or non-positive face areas / orthogonal distances.
    pub fn apply_node_displacement(
        &mut self,
        disp: &DeformationField3d,
    ) -> Result<(), MeshError> {
        let (nx, ny, nz) = (self.nx(), self.ny(), self.nz());
        if disp.nx() != nx || disp.ny() != ny || disp.nz() != nz {
            return Err(MeshError::InvalidGeometry(format!(
                "DeformationField3d dims ({}, {}, {}) != mesh dims ({nx}, {ny}, {nz})",
                disp.nx(),
                disp.ny(),
                disp.nz()
            )));
        }
        let n_nodes = hex_node_count(nx, ny, nz).ok_or_else(|| {
            MeshError::InvalidGeometry("hex node count overflow".to_string())
        })?;
        let cold_nodes = self.cold_nodes_cm();
        let d_vec = disp.displacements_cm();
        if cold_nodes.len() != n_nodes || d_vec.len() != n_nodes {
            return Err(MeshError::InvalidGeometry(
                "cold node count mismatch with displacement field".to_string(),
            ));
        }

        let mut new_nodes = Vec::with_capacity(n_nodes);
        for (&p0, &u) in cold_nodes.iter().zip(d_vec.iter()) {
            let p = [p0[0] + u[0], p0[1] + u[1], p0[2] + u[2]];
            if p.iter().any(|&c| !c.is_finite()) {
                return Err(MeshError::InvalidGeometry(
                    "displaced corner node coordinate is non-finite".to_string(),
                ));
            }
            new_nodes.push(p);
        }

        let sy = nx + 1;
        let sz = sy * (ny + 1);
        let n_cells = self.num_cells();
        let mut new_volumes = Vec::with_capacity(n_cells);
        let mut new_centroids = Vec::with_capacity(n_cells);
        for k in 0..nz {
            let k_base = k * sz;
            for j in 0..ny {
                let jk_base = k_base + j * sy;
                for i in 0..nx {
                    let n0 = jk_base + i;
                    let n4 = n0 + sz;
                    let corners = [
                        new_nodes[n0],
                        new_nodes[n0 + 1],
                        new_nodes[n0 + sy + 1],
                        new_nodes[n0 + sy],
                        new_nodes[n4],
                        new_nodes[n4 + 1],
                        new_nodes[n4 + sy + 1],
                        new_nodes[n4 + sy],
                    ];
                    let min_j = hex_min_corner_jacobian(&corners);
                    if !min_j.is_finite() || min_j <= 0.0 {
                        return Err(MeshError::InvalidGeometry(format!(
                            "cell ({i}, {j}, {k}) inverted or degenerate (min_corner_jac={min_j})"
                        )));
                    }
                    let (vol, centroid) = hex_volume_and_centroid_exact(&corners)?;
                    new_volumes.push(vol);
                    new_centroids.push(centroid);
                }
            }
        }

        let face_metrics =
            compute_deformed_face_metrics(nx, ny, nz, &new_nodes, &new_centroids)?;
        if face_metrics.len() != self.faces().len() {
            return Err(MeshError::Topology(
                "deformed face metrics length mismatch".to_string(),
            ));
        }

        self.commit_deformed_geometry(
            new_nodes,
            new_volumes,
            new_centroids,
            &face_metrics,
        );
        Ok(())
    }
}

// - contact interface section                                                        - //

impl ContactPair {
    /// Classifies the current contact state as [`ContactState::Open`],
    /// [`ContactState::Stick`], or [`ContactState::Slip`].
    #[must_use]
    pub fn state(&self) -> ContactState {
        if self.gap_n > 0.0 || self.p_normal <= 0.0 {
            ContactState::Open
        } else if self.is_sliding {
            ContactState::Slip
        } else {
            ContactState::Stick
        }
    }
}

impl ContactInterface {
    // constructors

    /// Pairs opposing faces within a single `Xyz3dMesh`, validating indices against
    /// Creusot-verified [`validate_contact_pairs`].
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if slice lengths mismatch, any face pair
    /// fails `validate_contact_pairs`, `outward_normal` is invalid, or penalty/friction
    /// parameters are invalid.
    pub fn pair_same_mesh(
        mesh: &Xyz3dMesh,
        master_faces: &[usize],
        slave_faces: &[usize],
        outward_normal: [f64; 3],
        k_normal: f64,
        mu: f64,
    ) -> Result<Self, MeshError> {
        let n_faces = mesh.faces().len();
        if master_faces.len() != slave_faces.len() {
            return Err(MeshError::InvalidGeometry(
                "master_faces and slave_faces lengths must match".to_string(),
            ));
        }
        let m_u32: Vec<u32> = master_faces
            .iter()
            .map(|&f| usize_to_u32(f))
            .collect::<Result<Vec<_>, _>>()?;
        let s_u32: Vec<u32> = slave_faces
            .iter()
            .map(|&f| usize_to_u32(f))
            .collect::<Result<Vec<_>, _>>()?;
        if !validate_contact_pairs(n_faces, &m_u32, &s_u32) {
            return Err(MeshError::InvalidGeometry(
                "contact face pairs failed validate_contact_pairs".to_string(),
            ));
        }
        Self::build_from_faces(
            mesh,
            master_faces,
            mesh,
            slave_faces,
            outward_normal,
            k_normal,
            mu,
        )
    }

    /// Pairs opposing faces between two distinct [`Xyz3dMesh`] bodies.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if slice lengths mismatch, any face index
    /// is out of bounds, `outward_normal` is invalid, or penalty/friction parameters are
    /// invalid.
    pub fn pair_two_meshes(
        master_mesh: &Xyz3dMesh,
        master_faces: &[usize],
        slave_mesh: &Xyz3dMesh,
        slave_faces: &[usize],
        outward_normal: [f64; 3],
        k_normal: f64,
        mu: f64,
    ) -> Result<Self, MeshError> {
        Self::build_from_faces(
            master_mesh,
            master_faces,
            slave_mesh,
            slave_faces,
            outward_normal,
            k_normal,
            mu,
        )
    }

    /// Internal shared builder validating face indices, normal, and contact law values.
    fn build_from_faces(
        master_mesh: &Xyz3dMesh,
        master_faces: &[usize],
        slave_mesh: &Xyz3dMesh,
        slave_faces: &[usize],
        outward_normal: [f64; 3],
        k_normal: f64,
        mu: f64,
    ) -> Result<Self, MeshError> {
        if master_faces.len() != slave_faces.len() {
            return Err(MeshError::InvalidGeometry(
                "master_faces and slave_faces lengths must match".to_string(),
            ));
        }
        let n_hat = normalize_dir(outward_normal)?;
        // Default thermal parameters provide zero solid/gas conduction until configured.
        let (h_solid_coeff, k_gas, roughness) = (0.0, 0.0, 1.0);
        let mf = master_mesh.faces();
        let sf = slave_mesh.faces();
        let mut pairs = Vec::with_capacity(master_faces.len());
        for (&mi, &si) in master_faces.iter().zip(slave_faces.iter()) {
            let m = mf.get(mi).ok_or_else(|| {
                MeshError::InvalidGeometry(format!(
                    "master face {mi} out of bounds ({})",
                    mf.len()
                ))
            })?;
            let s = sf.get(si).ok_or_else(|| {
                MeshError::InvalidGeometry(format!(
                    "slave face {si} out of bounds ({})",
                    sf.len()
                ))
            })?;
            let gap_n = dot3(sub3(s.center_cm, m.center_cm), n_hat);
            let p_normal = signorini_penalty_pressure(gap_n, k_normal)?;
            let (t_tangential, is_sliding) =
                coulomb_friction_clamp([0.0, 0.0], mu, p_normal)?;
            let h_conductance = thermal_contact_conductance(
                p_normal,
                gap_n,
                h_solid_coeff,
                k_gas,
                roughness,
            )?;
            pairs.push(ContactPair {
                master_face: mi,
                slave_face: si,
                outward_normal: n_hat,
                area_cm2: f64::midpoint(m.area_cm2, s.area_cm2),
                gap_n,
                p_normal,
                t_tangential,
                is_sliding,
                h_conductance,
            });
        }
        Ok(Self {
            pairs,
            k_normal,
            mu,
            h_solid_coeff,
            k_gas,
            roughness,
        })
    }

    // methods

    /// Configures solid constriction and gap gas thermal contact conductance parameters
    /// and immediately recomputes `h_conductance` for all pairs.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] or [`MeshError::Kernel`] if any parameter
    /// violates `thermal_contact_conductance` preconditions.
    pub fn with_thermal(
        mut self,
        h_solid_coeff: f64,
        k_gas: f64,
        roughness: f64,
    ) -> Result<Self, MeshError> {
        for pair in &mut self.pairs {
            pair.h_conductance = thermal_contact_conductance(
                pair.p_normal,
                pair.gap_n,
                h_solid_coeff,
                k_gas,
                roughness,
            )?;
        }
        self.h_solid_coeff = h_solid_coeff;
        self.k_gas = k_gas;
        self.roughness = roughness;
        Ok(self)
    }

    /// Re-evaluates all contact pairs from the active geometry of one `Xyz3dMesh`.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] or [`MeshError::Kernel`] on length mismatch
    /// or invalid contact law inputs.
    pub fn update_from_same_mesh(
        &mut self,
        mesh: &Xyz3dMesh,
        trial_tangential: &[[f64; 2]],
    ) -> Result<(), MeshError> {
        self.update_from_two_meshes(mesh, mesh, trial_tangential)
    }

    /// Re-evaluates all contact pairs from the active geometry of two `Xyz3dMesh` bodies.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] or [`MeshError::Kernel`] on length mismatch,
    /// out-of-bounds face index, or invalid contact law inputs.
    pub fn update_from_two_meshes(
        &mut self,
        master_mesh: &Xyz3dMesh,
        slave_mesh: &Xyz3dMesh,
        trial_tangential: &[[f64; 2]],
    ) -> Result<(), MeshError> {
        if trial_tangential.len() != self.pairs.len() {
            return Err(MeshError::InvalidGeometry(format!(
                "trial_tangential len ({}) != pairs len ({})",
                trial_tangential.len(),
                self.pairs.len()
            )));
        }
        let mf = master_mesh.faces();
        let sf = slave_mesh.faces();
        // Pre-flight validation pass ensures strong rollback with zero heap allocation.
        for (pair, &t_trial) in self.pairs.iter().zip(trial_tangential.iter()) {
            let m = mf.get(pair.master_face).ok_or_else(|| {
                MeshError::InvalidGeometry("master face index out of bounds".to_string())
            })?;
            let s = sf.get(pair.slave_face).ok_or_else(|| {
                MeshError::InvalidGeometry("slave face index out of bounds".to_string())
            })?;
            let gap_n = dot3(sub3(s.center_cm, m.center_cm), pair.outward_normal);
            let p_normal = signorini_penalty_pressure(gap_n, self.k_normal)?;
            let _ = coulomb_friction_clamp(t_trial, self.mu, p_normal)?;
            let _ = thermal_contact_conductance(
                p_normal,
                gap_n,
                self.h_solid_coeff,
                self.k_gas,
                self.roughness,
            )?;
        }
        // In-place update after all pairs pass validation (zero clones/allocations).
        for (pair, &t_trial) in self.pairs.iter_mut().zip(trial_tangential.iter()) {
            let m = &mf[pair.master_face];
            let s = &sf[pair.slave_face];
            let gap_n = dot3(sub3(s.center_cm, m.center_cm), pair.outward_normal);
            let p_normal = signorini_penalty_pressure(gap_n, self.k_normal)?;
            let (t_tangential, is_sliding) =
                coulomb_friction_clamp(t_trial, self.mu, p_normal)?;
            let h_conductance = thermal_contact_conductance(
                p_normal,
                gap_n,
                self.h_solid_coeff,
                self.k_gas,
                self.roughness,
            )?;
            pair.area_cm2 = f64::midpoint(m.area_cm2, s.area_cm2);
            pair.gap_n = gap_n;
            pair.p_normal = p_normal;
            pair.t_tangential = t_tangential;
            pair.is_sliding = is_sliding;
            pair.h_conductance = h_conductance;
        }
        Ok(())
    }

    /// Re-evaluates all contact pairs from explicitly supplied signed normal gaps.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] or [`MeshError::Kernel`] on length mismatch
    /// or invalid contact law inputs.
    pub fn update_gaps(
        &mut self,
        gaps: &[f64],
        trial_tangential: &[[f64; 2]],
    ) -> Result<(), MeshError> {
        if gaps.len() != self.pairs.len() || trial_tangential.len() != self.pairs.len() {
            return Err(MeshError::InvalidGeometry(
                "gaps and trial_tangential lengths must match pairs len".to_string(),
            ));
        }
        // Pre-flight validation pass ensures strong rollback with zero heap allocation.
        for (&gap_n, &t_trial) in gaps.iter().zip(trial_tangential.iter()) {
            let p_normal = signorini_penalty_pressure(gap_n, self.k_normal)?;
            let _ = coulomb_friction_clamp(t_trial, self.mu, p_normal)?;
            let _ = thermal_contact_conductance(
                p_normal,
                gap_n,
                self.h_solid_coeff,
                self.k_gas,
                self.roughness,
            )?;
        }
        // In-place update after all pairs pass validation (zero clones/allocations).
        for ((pair, &gap_n), &t_trial) in self
            .pairs
            .iter_mut()
            .zip(gaps.iter())
            .zip(trial_tangential.iter())
        {
            let p_normal = signorini_penalty_pressure(gap_n, self.k_normal)?;
            let (t_tangential, is_sliding) =
                coulomb_friction_clamp(t_trial, self.mu, p_normal)?;
            let h_conductance = thermal_contact_conductance(
                p_normal,
                gap_n,
                self.h_solid_coeff,
                self.k_gas,
                self.roughness,
            )?;
            pair.gap_n = gap_n;
            pair.p_normal = p_normal;
            pair.t_tangential = t_tangential;
            pair.is_sliding = is_sliding;
            pair.h_conductance = h_conductance;
        }
        Ok(())
    }

    // accessors

    /// Immutable slice of all contact pairs.
    #[must_use]
    pub fn pairs(&self) -> &[ContactPair] {
        &self.pairs
    }

    /// Maximum Signorini complementarity residual `max_i |p_normal_i * max(gap_n_i, 0)|`.
    #[must_use]
    pub fn max_complementarity_residual(&self) -> f64 {
        self.pairs
            .iter()
            .map(|p| (p.p_normal * p.gap_n.max(0.0)).abs())
            .fold(0.0_f64, f64::max)
    }

    /// Total integrated normal contact force `sum_i p_normal_i * area_cm2_i`.
    #[must_use]
    pub fn total_normal_force(&self) -> f64 {
        self.pairs.iter().map(|p| p.p_normal * p.area_cm2).sum()
    }

    /// Computes per-pair conductive heat flux density `q_i = h_c_i * (t_master_i - t_slave_i)`.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidGeometry`] if temperature slice lengths mismatch `pairs().len()`
    /// or contain non-finite entries.
    pub fn heat_flux_density(
        &self,
        t_master: &[f64],
        t_slave: &[f64],
    ) -> Result<Vec<f64>, MeshError> {
        if t_master.len() != self.pairs.len() || t_slave.len() != self.pairs.len() {
            return Err(MeshError::InvalidGeometry(
                "temperature slice lengths must match contact pair count".to_string(),
            ));
        }
        let mut q = Vec::with_capacity(self.pairs.len());
        for ((pair, &tm), &ts) in
            self.pairs.iter().zip(t_master.iter()).zip(t_slave.iter())
        {
            if !tm.is_finite() || !ts.is_finite() {
                return Err(MeshError::InvalidGeometry(
                    "contact temperature contains non-finite value".to_string(),
                ));
            }
            q.push(pair.h_conductance * (tm - ts));
        }
        Ok(q)
    }
}
