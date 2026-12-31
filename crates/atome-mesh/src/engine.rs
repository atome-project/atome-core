// SPDX-License-Identifier: MIT

//! Core finite-volume geometry contract ([`GeometryEngine`]), boundary conditions, face
//! descriptors, VTK geometry output, and Creusot-verified mesh-graph topology helpers.
//!
//! # Examples
//!
//! ```
//! use atome_mesh::BoundaryCond;
//!
//! let bc = BoundaryCond::albedo([0.25, 0.5]);
//! assert_eq!(bc.marshak_albedo(1), Some(0.5));
//! assert!(!bc.is_vacuum() && !bc.is_reflective());
//! ```

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::Arc;

use atome_kernel::cast::{u32_to_usize, usize_to_u32};
#[cfg(test)]
use atome_kernel::graph::verify_expansion_topology_preserved;
use atome_kernel::graph::{
    BOUNDARY_NEIGHBOR, validate_cell_face_refs, validate_mesh_graph,
};

use crate::error::MeshError;

// - types section                                                                    - //

/// Fast non-cryptographic 64-bit hasher for internal integer lattice/pair lookup tables.
///
/// Only used for deterministic-insertion interning maps whose iteration order is never observed.
#[derive(Default)]
pub(crate) struct FastIntHasher(u64);

impl Hasher for FastIntHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut h = self.0;
        for &b in bytes {
            h = (h ^ u64::from(b)).wrapping_mul(0x517c_c1b7_2722_0a95);
        }
        self.0 = h;
    }

    #[inline]
    fn write_i64(&mut self, i: i64) {
        self.write_u64(i.cast_unsigned());
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.0 = (self.0.rotate_left(5) ^ i).wrapping_mul(0x517c_c1b7_2722_0a95);
    }

    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.write_u64(u64::try_from(i).unwrap_or(0));
    }
}

/// Fast internal hash map keyed by integer coordinates or index pairs.
pub(crate) type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<FastIntHasher>>;

/// Allocates a [`FastMap`] with pre-reserved bucket capacity.
#[inline]
pub(crate) fn new_fast_map<K, V>(capacity: usize) -> FastMap<K, V> {
    FastMap::with_capacity_and_hasher(capacity, BuildHasherDefault::default())
}

/// Tuple `(volumes, centroids, faces)` returned by internal mesh geometry builders.
pub(crate) type BuiltMeshGeom = (Vec<f64>, Vec<[f64; 3]>, Vec<FaceDescriptor>);

/// Implements the standard slice/count accessors of [`GeometryEngine`] for meshes storing
/// `volumes`, `centroids`, `regions`, and `faces` directly.
macro_rules! impl_geometry_accessors {
    ($buckling:expr) => {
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
            $buckling(self)
        }
    };
}
pub(crate) use impl_geometry_accessors;

/// Pure VTK unstructured geometry data produced by [`GeometryEngine`] for `atome-viz`.
#[derive(Clone, Debug, PartialEq)]
pub struct VtkGeometryData {
    /// Vertex 3D coordinates `(x, y, z)` `[m]`.
    pub points: Vec<[f64; 3]>,
    /// Flat cell-vertex connectivity indices.
    pub connectivity: Vec<u32>,
    /// Cumulative cell-vertex offset array (`len == n_cells`).
    pub offsets: Vec<u32>,
    /// VTK cell type tag per cell (e.g., `13` wedge, `16` hex prism, or `42` polyhedron).
    pub cell_types: Vec<u8>,
}

// - enumerations section                                                             - //

/// Neutronic boundary condition assigned to exterior mesh faces.
#[derive(Clone, Debug, PartialEq)]
#[must_use = "BoundaryCond must be assigned to a face, not dropped"]
pub enum BoundaryCond {
    /// Marshak vacuum boundary condition (`alpha = 0` for every group; zero heap allocation).
    Vacuum,
    /// Fully reflective symmetry boundary condition (`alpha = 1` for every group; zero heap allocation).
    Reflective,
    /// Group-wise Marshak albedo reflection `[G]` (`0 = vacuum`, `1 = fully reflective`), shared via `Arc`.
    Albedo(Arc<[f64]>),
    /// Homogeneous zero-flux Dirichlet exterior boundary condition.
    DirichletZero,
    /// Prescribed outward normal flux `[G]` for manufactured-solution (`MMS`) verification, shared via `Arc`.
    MmsFlux(Arc<[f64]>),
}

impl BoundaryCond {
    // constructors

    /// Constructs a shared group-wise Marshak albedo boundary condition (`Arc<[f64]>`).
    pub fn albedo(alphas: impl Into<Arc<[f64]>>) -> Self {
        Self::Albedo(alphas.into())
    }

    /// Constructs a shared prescribed outward normal flux boundary condition (`Arc<[f64]>`).
    pub fn mms_flux(vals: impl Into<Arc<[f64]>>) -> Self {
        Self::MmsFlux(vals.into())
    }

    // functions

    /// Returns the Marshak albedo for energy group `group` (`0.0` for [`Self::Vacuum`],
    /// `1.0` for [`Self::Reflective`], or `alphas[group]` for [`Self::Albedo`]).
    #[must_use]
    pub fn marshak_albedo(&self, group: usize) -> Option<f64> {
        match self {
            Self::Vacuum => Some(0.0),
            Self::Reflective => Some(1.0),
            Self::Albedo(alphas) => alphas.get(group).copied(),
            Self::DirichletZero | Self::MmsFlux(_) => None,
        }
    }

    /// Returns `true` when this boundary condition is vacuum (`Vacuum` or all-zero `Albedo`).
    #[must_use]
    pub fn is_vacuum(&self) -> bool {
        match self {
            Self::Vacuum => true,
            Self::Albedo(a) => !a.is_empty() && a.iter().all(|&v| v.abs() < 1.0e-12),
            Self::Reflective | Self::DirichletZero | Self::MmsFlux(_) => false,
        }
    }

    /// Returns `true` when this boundary condition is reflective (`Reflective` or all-one `Albedo`).
    #[must_use]
    pub fn is_reflective(&self) -> bool {
        match self {
            Self::Reflective => true,
            Self::Albedo(a) => {
                !a.is_empty() && a.iter().all(|&v| (v - 1.0).abs() < 1.0e-12)
            }
            Self::Vacuum | Self::DirichletZero | Self::MmsFlux(_) => false,
        }
    }
}

/// Topological classification of a mesh face relative to its `owner` cell.
#[derive(Clone, Debug, PartialEq)]
pub enum FaceKind {
    /// Shared interior interface between `owner` and `neighbor`.
    Interior {
        /// Neighboring cell index `< num_cells`.
        neighbor: usize,
        /// Orthogonal distance from face centroid to `neighbor` cell centroid `[cm]`.
        d_neighbor_cm: f64,
    },
    /// Exterior domain boundary face carrying a [`BoundaryCond`].
    Boundary(BoundaryCond),
}

// - structures section                                                               - //

/// Oriented mesh face metric and adjacency descriptor.
#[derive(Clone, Debug, PartialEq)]
#[must_use = "FaceDescriptor describes mesh connectivity and should be used"]
pub struct FaceDescriptor {
    /// Owning cell index `< num_cells`.
    pub owner: usize,
    /// Interior connectivity or exterior boundary condition.
    pub kind: FaceKind,
    /// Face area in `3D` or edge length in `2D` (`[cm^2]` / `[cm]`).
    pub area_cm2: f64,
    /// Orthogonal distance from face centroid to `owner` cell centroid `[cm]`.
    pub d_owner_cm: f64,
    /// Geometric centroid `[x, y, z]` `[cm]`.
    pub center_cm: [f64; 3],
}

// - traits section                                                                   - //

/// Unified finite-volume geometry contract (`RZ`, `Hex2D`, `HexZ`, `XYZ`, and pin-cutout meshes).
pub trait GeometryEngine: Send + Sync {
    // required functions
    /// Total number of finite-volume control cells.
    fn num_cells(&self) -> usize;
    /// Cell volumes (`[cm^3]` in 3D, `[cm^2]` in 2D) of length `num_cells()`.
    fn cell_volumes(&self) -> &[f64];
    /// Cell centroids `[x, y, z]` `[cm]` of length `num_cells()`.
    fn cell_centroids(&self) -> &[[f64; 3]];
    /// Material region indices matching bundle `region_ids`, of length `num_cells()`.
    fn cell_regions(&self) -> &[usize];
    /// Oriented interior and exterior boundary faces.
    fn faces(&self) -> &[FaceDescriptor];
    /// Mutable access to mesh faces (used for per-face boundary assignments).
    fn faces_mut(&mut self) -> &mut [FaceDescriptor];
    /// Optional transverse axial buckling `B_z^2` `[cm^-2]` for 2D planar models.
    fn axial_buckling_sq(&self) -> Option<f64>;
    /// Natural contiguous coarse-mesh spatial aggregation block size (e.g., `cells_per_hex()`
    /// = `6 k^2` triangles per hexagon-layer on `Tri(k)` hexagonal meshes and `1` otherwise).
    fn cmfd_spatial_block(&self) -> usize {
        1
    }
    /// Idempotent update relative to immutable cold reference geometry.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` on non-physical strains (`<= -1`) or broken topology.
    fn apply_expansion(&mut self, eps_r: f64, eps_z: &[f64]) -> Result<(), MeshError>;
    /// Exports pure VTK unstructured geometry ready for `atome-viz`.
    fn export_vtk_geometry(&self) -> VtkGeometryData;

    /// Verifies cell-face graph invariants via Creusot-verified `atome_kernel::graph::validate_mesh_graph`.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` or `MeshError::Topology` if any metric, index bound, or graph invariant check fails.
    fn validate_topology(&self) -> Result<(), MeshError> {
        let n_cells = self.num_cells();
        // `u32::MAX` is reserved as the `BOUNDARY_NEIGHBOR` sentinel in the face graph.
        if n_cells >= u32_to_usize(u32::MAX) {
            return Err(MeshError::InvalidGeometry(
                "mesh n_cells exceeds u32::MAX - 1".to_string(),
            ));
        }
        let volumes = self.cell_volumes();
        let centroids = self.cell_centroids();
        let regions = self.cell_regions();
        if volumes.len() != n_cells
            || centroids.len() != n_cells
            || regions.len() != n_cells
        {
            return Err(MeshError::Topology(
                "mesh cell array lengths mismatch num_cells".to_string(),
            ));
        }
        if volumes.iter().any(|&v| !v.is_finite() || v <= 0.0) {
            return Err(MeshError::InvalidGeometry(
                "mesh contains non-finite or non-positive cell volume".to_string(),
            ));
        }
        if centroids
            .iter()
            .any(|c| c.iter().any(|&coord| !coord.is_finite()))
        {
            return Err(MeshError::InvalidGeometry(
                "mesh contains non-finite cell centroid".to_string(),
            ));
        }

        let faces = self.faces();
        let n_faces = faces.len();
        if u32::try_from(n_faces).is_err() {
            return Err(MeshError::Topology("face count exceeds u32".to_string()));
        }
        let mut owners: Vec<u32> = Vec::with_capacity(n_faces);
        let mut neighbors: Vec<u32> = Vec::with_capacity(n_faces);
        let mut counts = vec![0_u32; n_cells];

        for (f_idx, f) in faces.iter().enumerate() {
            if !f.area_cm2.is_finite()
                || f.area_cm2 <= 0.0
                || !f.d_owner_cm.is_finite()
                || f.d_owner_cm <= 0.0
                || f.center_cm.iter().any(|&c| !c.is_finite())
            {
                return Err(MeshError::InvalidGeometry(format!(
                    "face {f_idx} has invalid geometry metrics"
                )));
            }
            if f.owner >= n_cells {
                return Err(MeshError::Topology(format!(
                    "face {f_idx} owner {} >= n_cells ({n_cells})",
                    f.owner
                )));
            }
            let o = usize_to_u32(f.owner)?;
            owners.push(o);
            counts[f.owner] += 1;
            if let FaceKind::Interior {
                neighbor,
                d_neighbor_cm,
            } = &f.kind
            {
                if !d_neighbor_cm.is_finite() || *d_neighbor_cm <= 0.0 {
                    return Err(MeshError::InvalidGeometry(format!(
                        "interior face {f_idx} has invalid d_neighbor_cm={d_neighbor_cm}"
                    )));
                }
                if *neighbor >= n_cells {
                    return Err(MeshError::Topology(format!(
                        "face {f_idx} neighbor {neighbor} >= n_cells ({n_cells})"
                    )));
                }
                neighbors.push(usize_to_u32(*neighbor)?);
                counts[*neighbor] += 1;
            } else {
                neighbors.push(BOUNDARY_NEIGHBOR);
            }
        }
        if !validate_mesh_graph(n_cells, &owners, &neighbors) {
            return Err(MeshError::Topology(
                "mesh face graph failed validate_mesh_graph topology check".to_string(),
            ));
        }
        drop(owners);
        drop(neighbors);

        let (cell_face_indptr, cell_face_ids) =
            build_cell_face_csr(n_cells, faces, counts)?;
        if !validate_cell_face_refs(n_cells, n_faces, &cell_face_indptr, &cell_face_ids) {
            return Err(MeshError::Topology(
                "mesh cell-face CSR failed validate_cell_face_refs check".to_string(),
            ));
        }
        check_unique_interior_faces_from_csr(
            n_cells,
            faces,
            &cell_face_indptr,
            &cell_face_ids,
        )?;
        Ok(())
    }
}

// - functions section                                                                - //

/// Builds the cell-to-face incidence CSR from pre-counted per-cell degrees in two linear passes.
fn build_cell_face_csr(
    n_cells: usize,
    faces: &[FaceDescriptor],
    mut cursor: Vec<u32>,
) -> Result<(Vec<u32>, Vec<u32>), MeshError> {
    let mut cell_face_indptr = Vec::with_capacity(n_cells + 1);
    cell_face_indptr.push(0_u32);
    let mut total_inc = 0_u32;
    for slot in &mut cursor {
        let c = *slot;
        *slot = total_inc;
        total_inc = total_inc.checked_add(c).ok_or_else(|| {
            MeshError::Topology("cell_face_ids exceeds u32".to_string())
        })?;
        cell_face_indptr.push(total_inc);
    }
    let mut cell_face_ids = vec![0_u32; u32_to_usize(total_inc)];
    for (f, f_u32) in faces.iter().zip(0_u32..) {
        let p_own = cursor[f.owner];
        cell_face_ids[u32_to_usize(p_own)] = f_u32;
        cursor[f.owner] = p_own + 1;
        if let FaceKind::Interior { neighbor, .. } = &f.kind {
            let p_nei = cursor[*neighbor];
            cell_face_ids[u32_to_usize(p_nei)] = f_u32;
            cursor[*neighbor] = p_nei + 1;
        }
    }
    Ok((cell_face_indptr, cell_face_ids))
}

/// Rejects duplicate undirected interior faces `{lo, hi}` in `O(n_cells + n_faces)` time
/// by checking each cell `c`'s `other > c` neighbors directly from its CSR incidence slice.
fn check_unique_interior_faces_from_csr(
    n_cells: usize,
    faces: &[FaceDescriptor],
    indptr: &[u32],
    face_ids: &[u32],
) -> Result<(), MeshError> {
    let mut stack = [0_usize; 16];
    let mut spill: Vec<usize> = Vec::new();
    for c in 0..n_cells {
        let start = u32_to_usize(indptr[c]);
        let end = u32_to_usize(indptr[c + 1]);
        let mut count = 0_usize;
        let mut spilled = false;
        for &f_id in &face_ids[start..end] {
            let f = &faces[u32_to_usize(f_id)];
            if let FaceKind::Interior { neighbor, .. } = f.kind {
                let other = if f.owner == c { neighbor } else { f.owner };
                if other <= c {
                    continue;
                }
                if spilled {
                    spill.push(other);
                } else if stack[..count].contains(&other) {
                    return Err(MeshError::Topology(format!(
                        "duplicate interior face between cells {c} and {other}"
                    )));
                } else if count < stack.len() {
                    stack[count] = other;
                    count += 1;
                } else {
                    spill.clear();
                    spill.extend_from_slice(&stack);
                    spill.push(other);
                    spilled = true;
                }
            }
        }
        if spilled {
            spill.sort_unstable();
            if let Some([dup, ..]) = spill.windows(2).find(|w| w[0] == w[1]) {
                return Err(MeshError::Topology(format!(
                    "duplicate interior face between cells {c} and {dup}"
                )));
            }
        }
    }
    Ok(())
}

/// Packs face descriptors into parallel `u32` `(owners, neighbors)` arrays for
/// `atome_kernel::graph` checks, encoding exterior boundary faces with `BOUNDARY_NEIGHBOR`.
#[cfg(test)]
pub(crate) fn extract_face_graph(
    faces: &[FaceDescriptor],
) -> Result<(Vec<u32>, Vec<u32>), MeshError> {
    let mut owners = Vec::with_capacity(faces.len());
    let mut neighbors = Vec::with_capacity(faces.len());
    let max_cell = u32_to_usize(u32::MAX);
    for f in faces {
        if f.owner >= max_cell {
            return Err(MeshError::InvalidGeometry(
                "face owner exceeds u32::MAX - 1".to_string(),
            ));
        }
        owners.push(usize_to_u32(f.owner)?);
        match &f.kind {
            FaceKind::Interior { neighbor, .. } => {
                if *neighbor >= max_cell {
                    return Err(MeshError::InvalidGeometry(
                        "face neighbor exceeds u32::MAX - 1".to_string(),
                    ));
                }
                neighbors.push(usize_to_u32(*neighbor)?);
            }
            FaceKind::Boundary(_) => neighbors.push(BOUNDARY_NEIGHBOR),
        }
    }
    Ok((owners, neighbors))
}

/// Verifies that thermal expansion preserved face count, owner IDs, and neighbor IDs
/// via Creusot-verified `verify_expansion_topology_preserved`.
#[cfg(test)]
pub(crate) fn check_expansion_preserved(
    n_cells: usize,
    faces_before: &[FaceDescriptor],
    faces_after: &[FaceDescriptor],
) -> Result<(), MeshError> {
    let (owners_before, neighbors_before) = extract_face_graph(faces_before)?;
    let (owners_after, neighbors_after) = extract_face_graph(faces_after)?;
    if !verify_expansion_topology_preserved(
        n_cells,
        &owners_before,
        &neighbors_before,
        &owners_after,
        &neighbors_after,
    ) {
        return Err(MeshError::Expansion(
            "apply_expansion violated topology preservation check".to_string(),
        ));
    }
    Ok(())
}
