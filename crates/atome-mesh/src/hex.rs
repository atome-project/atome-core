// SPDX-License-Identifier: MIT

//! 2D Hexagonal (`Hex2dMesh`) and 3D extruded Hex-Z (`HexZMesh`) finite-volume meshes.
//!
//! - Uses flat-topped axial coordinates `(q, r)` with flat-to-flat `pitch_cm` and side
//!   `pitch_cm / sqrt(3)`.
//! - `Hex1` and `Tri(k)` vertices are interned on an exact integer `(u, v)` triangular lattice
//!   scaled by `k` to eliminate floating-point cracks across shared assembly interfaces.
//! - Each `Tri(k)` hexagon emits `6 * k^2` contiguous triangles (`6` sextants of `k^2` children),
//!   matching the coarse-mesh spatial aggregation block size (`atome_kernel::aggregate`).
//! - Sector `120°` domains apply exact `C_3` quotient stitching, pairing cut faces across
//!   `R120` orbits and scaling the rotation-fixed center hex `(0, 0)` volume/faces by `1/3`.
//!   Quotient lookups use flat sorted `Vec` tables + binary search (single allocation,
//!   deterministic order, zero tree-node overhead).
//! - `HexZMesh` extrudes the 2D base across `z_edges` with cell layout `iz * n2d + i2d`
//!   (`atome_kernel::hexgeom`).

use atome_kernel::cast::{i64_to_f64, u32_to_usize, usize_to_f64, usize_to_u32};
use atome_kernel::hexsym::{
    hex_ring_checked, hex_sector120_canonical, sector120_contains,
};

use crate::engine::{FastMap, new_fast_map};
use crate::{
    BoundaryCond, FaceDescriptor, FaceKind, GeometryEngine, MeshError,
    PlanarExpansionBounds, VtkGeometryData, extrude_planar_geometry_3d,
    resolve_extruded_regions, scale_extruded_3d_in_place,
    scale_planar_expansion_in_place, validate_extruded_axial_expansion,
    validate_extruded_z_edges, validate_planar_expansion,
};

// - enumerations section                                                             - //

/// Sub-assembly tessellation level within each hexagonal assembly.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HexSubdivision {
    /// Whole hexagon control volume (6 lateral faces).
    Hex1,
    /// `6 * k * k` equilateral triangles per hexagon (`k = 1 => 6`, `k = 2 => 24`, `k = 4 => 96`).
    Tri(usize),
}

// - structures section                                                               - //

/// Cube/axial hexagonal lattice coordinate `(q, r)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct AxialCoord {
    /// Axial column coordinate `q`.
    pub q: i32,
    /// Axial row coordinate `r`.
    pub r: i32,
}

// - functions section                                                                - //

/// Generates all hexagonal axial coordinates within `n_rings` (`max(|q|, |r|, |q+r|) <= n_rings`).
///
/// # Examples
/// ```
/// use atome_mesh::hex_ring_coords;
///
/// assert_eq!(hex_ring_coords(0).len(), 1);
/// assert_eq!(hex_ring_coords(2).len(), 19);
/// ```
#[must_use]
pub fn hex_ring_coords(n_rings: usize) -> Vec<AxialCoord> {
    let Ok(n) = i32::try_from(n_rings) else {
        return Vec::new();
    };
    let cap = n_rings
        .saturating_mul(n_rings.saturating_add(1))
        .saturating_mul(3)
        .saturating_add(1);
    let mut coords = Vec::with_capacity(cap);
    for q in -n..=n {
        let r1 = (-n).max(-q - n);
        let r2 = n.min(-q + n);
        for r in r1..=r2 {
            coords.push(AxialCoord { q, r });
        }
    }
    coords
}

/// Generates connected 120° rotational symmetry sector coordinates (`307` for `R = 17`),
/// matching [`atome_kernel::hexgeom::hex_sector120_count`].
///
/// # Examples
/// ```
/// use atome_mesh::hex_sector120_coords;
///
/// assert_eq!(hex_sector120_coords(17).len(), 307);
/// ```
#[must_use]
pub fn hex_sector120_coords(n_rings: usize) -> Vec<AxialCoord> {
    let Ok(n) = i32::try_from(n_rings) else {
        return Vec::new();
    };
    let cap = n_rings
        .saturating_mul(n_rings.saturating_add(1))
        .saturating_add(1);
    let mut coords = Vec::with_capacity(cap);
    for q in -n..=n {
        let r1 = (-n).max(-q - n);
        let r2 = n.min(-q + n);
        for r in r1..=r2 {
            if in_sector120_fundamental(q, r) {
                coords.push(AxialCoord { q, r });
            }
        }
    }
    coords
}

/// Rounds fractional axial coordinates `(xf, yf)` to the nearest integer hex via cube-coordinate
/// rounding preserving `rx + ry + rz == 0`.
fn cube_round_axial(xf: f64, yf: f64) -> AxialCoord {
    let zf = -xf - yf;
    let mut rx = xf.round();
    let mut ry = yf.round();
    let rz = zf.round();
    let x_diff = (rx - xf).abs();
    let y_diff = (ry - yf).abs();
    let z_diff = (rz - zf).abs();
    // Recompute whichever axis had the largest rounding residual to restore `rx + ry + rz == 0`.
    if x_diff > y_diff && x_diff > z_diff {
        rx = -ry - rz;
    } else if y_diff > z_diff {
        ry = -rx - rz;
    }
    #[allow(
        clippy::as_conversions,
        clippy::cast_possible_truncation,
        reason = "cube-rounded coordinates for bounded finite reactor rings fit easily within i32"
    )]
    AxialCoord {
        q: rx as i32,
        r: ry as i32,
    }
}

/// Returns `true` if `(q, r)` belongs to the connected 120° fundamental wedge
/// (`r > 0 && q + r >= 0`, or center `(0, 0)`), whose 3-fold orbits `R120(q, r) = (-q - r, q)`
/// tile the entire hexagon (verified in `atome_kernel::hexsym`). Total on `i32`.
#[must_use]
pub fn in_sector120_fundamental(q: i32, r: i32) -> bool {
    sector120_contains(q, r)
}

/// Hexagonal ring index `max(|q|, |r|, |q + r|)` (verified in `atome_kernel::hexsym`),
/// or `usize::MAX` for coordinates outside `|q|, |r| <= HEX_COORD_MAX`.
#[must_use]
pub fn hex_ring_of(q: i32, r: i32) -> usize {
    hex_ring_checked(q, r)
        .map_or(usize::MAX, |m| usize::try_from(m).unwrap_or(usize::MAX))
}

/// Canonical 120° fundamental representative `(fq, fr)` of the orbit of `(q, r)` under
/// `R120(q, r) = (-q - r, q)` (verified in `atome_kernel::hexsym`), or `None` outside
/// `|q|, |r| <= HEX_COORD_MAX`.
#[must_use]
pub fn canonical_sector120_coord(q: i32, r: i32) -> Option<(i32, i32)> {
    hex_sector120_canonical(q, r)
}

/// Six CCW unit corner offsets `(du, dv)` in the scaled triangular lattice (`u` along `+x`,
/// `v` along `60°`).
const CORNER_DIRS: [(i64, i64); 6] = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)];

/// Overflow-safe fast 2D Euclidean norm (uses `sqrt` in normal range, `hypot` on extremes).
#[inline]
fn dist2_fast(dx: f64, dy: f64) -> f64 {
    let n2 = dx * dx + dy * dy;
    if (1.0e-150..1.0e150).contains(&n2) {
        n2.sqrt()
    } else {
        dx.hypot(dy)
    }
}

/// Deduplicates a vertex at integer lattice key `(iu, iv)` (scaled by `k_i64`) and maps it to
/// Cartesian `[x, y]` `[cm]`, preventing floating-point seam cracks between neighbors.
#[inline]
fn intern_lattice_point(
    pt_map: &mut FastMap<(i64, i64), u32>,
    points_2d: &mut Vec<[f64; 2]>,
    key: (i64, i64),
    side_inv_k: f64,
    half_pitch_inv_k: f64,
) -> Result<u32, MeshError> {
    if let Some(&idx) = pt_map.get(&key) {
        return Ok(idx);
    }
    let idx = u32::try_from(points_2d.len()).map_err(|_| {
        MeshError::InvalidGeometry("hex lattice vertex count exceeds u32".to_string())
    })?;
    let u = i64_to_f64(key.0);
    let v = i64_to_f64(key.1);
    let x = side_inv_k * (u + 0.5 * v);
    let y = half_pitch_inv_k * v;
    points_2d.push([x, y]);
    pt_map.insert(key, idx);
    Ok(idx)
}

/// Flat-topped hexagonal 2D lattice mesh (`Hex1` or `6 * k^2` equilateral triangles per hex).
#[derive(Clone, Debug, PartialEq)]
pub struct Hex2dMesh {
    subdivision: HexSubdivision,
    cold_pitch_cm: f64,
    pitch_cm: f64,
    axial_buckling_sq: Option<f64>,
    regions: Vec<usize>,
    cold_points_2d: Vec<[f64; 2]>,
    points_2d: Vec<[f64; 2]>,
    verts_per_cell: usize,
    cell_vertices: Vec<u32>,
    cold_volumes: Vec<f64>,
    volumes: Vec<f64>,
    cold_centroids: Vec<[f64; 3]>,
    centroids: Vec<[f64; 3]>,
    faces: Vec<FaceDescriptor>,
    cold_face_areas: Vec<f64>,
    cold_face_d_owner: Vec<f64>,
    cold_face_d_neighbor: Vec<Option<f64>>,
    cold_face_centers: Vec<[f64; 3]>,
    /// Number of cells belonging to each input hex assembly (`1` for `Hex1`, `6*k*k` for `Tri(k)`).
    cells_per_hex: usize,
    /// Guard ensuring `apply_sector120_symmetry_bcs` is idempotent (never scales center hex twice).
    sector120_applied: bool,
}

/// Output tuple `(points_2d, cell_vertices, regions, volumes, centroids, cell_d_norm)`.
type HexCellBuild = (
    Vec<[f64; 2]>,
    Vec<u32>,
    Vec<usize>,
    Vec<f64>,
    Vec<[f64; 3]>,
    Vec<f64>,
);

/// Maps sub-triangle centroid keys `(su, sv)` to cell indices plus the central `(0, 0)` hex range.
type TriQuotientMaps = (Vec<((i64, i64), usize)>, Option<(usize, usize)>);

/// Assembled 2D face descriptors paired with immutable cold-reference metrics for expansion.
struct HexFaceBuild {
    faces: Vec<FaceDescriptor>,
    cold_face_areas: Vec<f64>,
    cold_face_d_owner: Vec<f64>,
    cold_face_d_neighbor: Vec<Option<f64>>,
    cold_face_centers: Vec<[f64; 3]>,
}

impl Hex2dMesh {
    /// Builds a 2D hexagonal lattice mesh from `(q, r)` assembly coordinates and per-hex region IDs.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` if `coords` is empty, duplicates exist, `pitch_cm <= 0`,
    /// or non-manifold polygon edges are encountered.
    #[allow(
        clippy::needless_pass_by_value,
        reason = "ergonomic public constructor takes owned BoundaryCond matching RzMesh::new"
    )]
    pub fn new(
        coords: &[AxialCoord],
        hex_regions: &[usize],
        pitch_cm: f64,
        subdivision: HexSubdivision,
        axial_buckling_sq: Option<f64>,
        default_bc: BoundaryCond,
    ) -> Result<Self, MeshError> {
        let (k_sub, cells_per_hex, verts_per_cell) = Self::validate_hex2d_inputs(
            coords,
            hex_regions,
            pitch_cm,
            subdivision,
            axial_buckling_sq,
        )?;

        let (mut points_2d, cell_vertices, regions, volumes, centroids, cell_d_norm) =
            Self::build_hex2d_cells(
                coords,
                hex_regions,
                pitch_cm,
                subdivision,
                k_sub,
                cells_per_hex,
                verts_per_cell,
            )?;
        points_2d.shrink_to_fit();

        let face_build = Self::build_hex2d_faces(
            &points_2d,
            &cell_vertices,
            verts_per_cell,
            &cell_d_norm,
            &default_bc,
        )?;
        drop(cell_d_norm);

        let mesh = Self {
            subdivision,
            cold_pitch_cm: pitch_cm,
            pitch_cm,
            axial_buckling_sq,
            regions,
            cold_points_2d: points_2d.clone(),
            points_2d,
            verts_per_cell,
            cell_vertices,
            cold_volumes: volumes.clone(),
            volumes,
            cold_centroids: centroids.clone(),
            centroids,
            faces: face_build.faces,
            cold_face_areas: face_build.cold_face_areas,
            cold_face_d_owner: face_build.cold_face_d_owner,
            cold_face_d_neighbor: face_build.cold_face_d_neighbor,
            cold_face_centers: face_build.cold_face_centers,
            cells_per_hex,
            sector120_applied: false,
        };
        mesh.validate_topology()?;
        Ok(mesh)
    }

    /// Applies exact `C_3` (`120°`) rotational quotient boundary conditions on `Hex1` and `Tri(k)`
    /// sectors (pairing interior cut faces directly across `R120` orbits and scaling the fixed
    /// central hex `(0, 0)` volume and internal/adjacent cut face areas by `1/3`), while leaving
    /// true outer core perimeter faces at vacuum (`Albedo(0.0)`).
    ///
    /// Idempotent: repeat calls after the quotient has already been stitched are a no-op so the
    /// fixed central hex volume is never divided by `3` a second time.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` or `MeshError::Topology` if `num_groups == 0`,
    /// periodic partner lookup fails, or topology validation fails.
    pub fn apply_sector120_symmetry_bcs(
        &mut self,
        outer_ring: usize,
        num_groups: usize,
    ) -> Result<(), MeshError> {
        if num_groups == 0 {
            return Err(MeshError::InvalidGeometry(
                "num_groups must be >= 1 for symmetry BCs".to_string(),
            ));
        }
        if self.sector120_applied {
            return Ok(());
        }
        match self.subdivision {
            HexSubdivision::Hex1 => {
                self.apply_sector120_quotient_hex1(outer_ring)?;
            }
            HexSubdivision::Tri(k_sub) => {
                self.apply_sector120_quotient_tri(k_sub, outer_ring)?;
            }
        }
        self.sector120_applied = true;
        Ok(())
    }

    /// Maps a `Tri(k_sub)` cell centroid `(cx, cy)` `[cm]` to `((q, r), (su, sv))`, where `(su, sv)`
    /// is its unique integer coordinate on the `3 * k_sub`-refined `(u, v)` triangular lattice.
    fn tri_lattice_coords(
        &self,
        k_sub: usize,
        cx: f64,
        cy: f64,
    ) -> ((i32, i32), (i64, i64)) {
        let sqrt3 = 3.0_f64.sqrt();
        let side = self.pitch_cm / sqrt3;
        let kf = usize_to_f64(k_sub);
        let qf = (2.0 / 3.0) * cx / side;
        let rf = (cy / self.pitch_cm) - 0.5 * qf;
        let a = cube_round_axial(qf, rf);
        #[allow(
            clippy::as_conversions,
            clippy::cast_possible_truncation,
            reason = "rounded integer sub-triangle lattice sum coordinates fit cleanly in i64"
        )]
        let sv = (6.0 * cy * kf / self.pitch_cm).round() as i64;
        #[allow(
            clippy::as_conversions,
            clippy::cast_possible_truncation,
            reason = "rounded integer sub-triangle lattice sum coordinates fit cleanly in i64"
        )]
        let su = (3.0 * cx * kf / side - 0.5 * i64_to_f64(sv)).round() as i64;
        ((a.q, a.r), (su, sv))
    }

    /// Indexes every `Tri(k_sub)` cell by its integer `(su, sv)` centroid key and locates the
    /// contiguous cell range of the central `(0, 0)` hex if present in the sector.
    fn build_tri_quotient_maps(
        &self,
        k_sub: usize,
    ) -> Result<TriQuotientMaps, MeshError> {
        let cph = self.cells_per_hex;
        let mut tri_key_to_cell: Vec<((i64, i64), usize)> =
            Vec::with_capacity(self.centroids.len());
        for (c, cen) in self.centroids.iter().enumerate() {
            let (_, key) = self.tri_lattice_coords(k_sub, cen[0], cen[1]);
            tri_key_to_cell.push((key, c));
        }
        tri_key_to_cell.sort_unstable_by_key(|&(key, _)| key);
        if let Some(dup) = tri_key_to_cell.windows(2).find(|w| w[0].0 == w[1].0) {
            return Err(MeshError::InvalidGeometry(format!(
                "duplicate Tri({k_sub}) centroid key {:?}",
                dup[0].0
            )));
        }
        let n_hex = self.centroids.len() / cph;
        let inv_cph = 1.0 / usize_to_f64(cph);
        let mut center_range = None;
        for h in 0..n_hex {
            let start = h * cph;
            let end = start + cph;
            let (mut sx, mut sy) = (0.0_f64, 0.0_f64);
            for cen in &self.centroids[start..end] {
                sx += cen[0];
                sy += cen[1];
            }
            let (qr, _) = self.tri_lattice_coords(k_sub, sx * inv_cph, sy * inv_cph);
            if qr == (0, 0) {
                center_range = Some((start, end));
                break;
            }
        }
        Ok((tri_key_to_cell, center_range))
    }

    /// Converts a `Tri(k)` sector cut face at `f_idx` into a periodic interior face paired with
    /// `target`, keeping only canonical `owner < target` entries (or scaling central `(0, 0)`
    /// self-orbit faces by `1/3` and summing coincident pairs into `add_areas`).
    fn link_tri_cut_face(
        &mut self,
        f_idx: usize,
        target: usize,
        in_center: bool,
        pair_to_face: &mut FastMap<(usize, usize), usize>,
        keep: &mut [bool],
        add_areas: &mut Vec<(usize, f64)>,
    ) {
        let owner = self.faces[f_idx].owner;
        if in_center {
            let area_scaled = self.faces[f_idx].area_cm2 / 3.0;
            self.faces[f_idx].area_cm2 = area_scaled;
            self.cold_face_areas[f_idx] /= 3.0;
            let pair = (owner.min(target), owner.max(target));
            if let Some(&existing_idx) = pair_to_face.get(&pair) {
                add_areas.push((existing_idx, area_scaled));
                keep[f_idx] = false;
            } else {
                let d_own = self.faces[f_idx].d_owner_cm;
                self.faces[f_idx].kind = FaceKind::Interior {
                    neighbor: target,
                    d_neighbor_cm: d_own,
                };
                self.cold_face_d_neighbor[f_idx] = Some(self.cold_face_d_owner[f_idx]);
                pair_to_face.insert(pair, f_idx);
            }
        } else if owner < target {
            if let Some(&existing_idx) = pair_to_face.get(&(owner, target)) {
                let area_add = self.faces[f_idx].area_cm2;
                add_areas.push((existing_idx, area_add));
                keep[f_idx] = false;
            } else {
                let d_own = self.faces[f_idx].d_owner_cm;
                self.faces[f_idx].kind = FaceKind::Interior {
                    neighbor: target,
                    d_neighbor_cm: d_own,
                };
                self.cold_face_d_neighbor[f_idx] = Some(self.cold_face_d_owner[f_idx]);
                pair_to_face.insert((owner, target), f_idx);
            }
        } else {
            keep[f_idx] = false;
        }
    }

    /// Applies exact `120°` (`C_3`) rotational quotient stitching on a `Tri(k_sub)` sector mesh,
    /// leaving outer core perimeter faces at [`BoundaryCond::Vacuum`].
    fn apply_sector120_quotient_tri(
        &mut self,
        k_sub: usize,
        outer_ring: usize,
    ) -> Result<(), MeshError> {
        let (tri_key_to_cell, center_range) = self.build_tri_quotient_maps(k_sub)?;
        if let Some((cs, ce)) = center_range {
            for c in cs..ce {
                self.volumes[c] /= 3.0;
                self.cold_volumes[c] /= 3.0;
            }
            for (f_idx, f) in self.faces.iter_mut().enumerate() {
                if let FaceKind::Interior { neighbor, .. } = f.kind
                    && ((cs..ce).contains(&f.owner) || (cs..ce).contains(&neighbor))
                {
                    f.area_cm2 /= 3.0;
                    self.cold_face_areas[f_idx] /= 3.0;
                }
            }
        }

        let mut pair_to_face: FastMap<(usize, usize), usize> =
            new_fast_map(self.faces.len());
        for (idx, f) in self.faces.iter().enumerate() {
            if let FaceKind::Interior { neighbor, .. } = f.kind {
                pair_to_face.insert((f.owner.min(neighbor), f.owner.max(neighbor)), idx);
            }
        }

        let mut keep = vec![true; self.faces.len()];
        let mut add_areas: Vec<(usize, f64)> = Vec::new();
        for f_idx in 0..self.faces.len() {
            let FaceKind::Boundary(_) = self.faces[f_idx].kind else {
                continue;
            };
            let owner = self.faces[f_idx].owner;
            let oc = self.centroids[owner];
            let fc = self.faces[f_idx].center_cm;
            // Reflect centroid across the face midpoint to identify the virtual neighbor cell.
            let px = 2.0 * fc[0] - oc[0];
            let py = 2.0 * fc[1] - oc[1];
            let (nbr_qr, (su, sv)) = self.tri_lattice_coords(k_sub, px, py);
            let nbr_ring = hex_ring_of(nbr_qr.0, nbr_qr.1);
            if nbr_ring > outer_ring || in_sector120_fundamental(nbr_qr.0, nbr_qr.1) {
                self.faces[f_idx].kind = FaceKind::Boundary(BoundaryCond::Vacuum);
                continue;
            }
            // `(u, v)` shares the exact `R120(a, b) = (-a - b, a)` / `R240(a, b) = (b, -a - b)`
            // rotation law with axial `(q, r)`.
            let r1 = (-nbr_qr.0 - nbr_qr.1, nbr_qr.0);
            let canon_key = if in_sector120_fundamental(r1.0, r1.1) {
                (-su - sv, su)
            } else {
                let r2 = (nbr_qr.1, -nbr_qr.0 - nbr_qr.1);
                if !in_sector120_fundamental(r2.0, r2.1) {
                    return Err(MeshError::InvalidGeometry(
                        "Tri(k) sector120 canonical rotation failed".to_string(),
                    ));
                }
                (sv, -su - sv)
            };
            let Ok(pos) = tri_key_to_cell.binary_search_by_key(&canon_key, |&(k, _)| k)
            else {
                return Err(MeshError::InvalidGeometry(format!(
                    "Tri({k_sub}) sector120 periodic partner {canon_key:?} missing"
                )));
            };
            let target = tri_key_to_cell[pos].1;
            let in_center =
                center_range.is_some_and(|(cs, ce)| (cs..ce).contains(&owner));
            self.link_tri_cut_face(
                f_idx,
                target,
                in_center,
                &mut pair_to_face,
                &mut keep,
                &mut add_areas,
            );
        }
        for (idx, add_a) in add_areas {
            self.faces[idx].area_cm2 += add_a;
            self.cold_face_areas[idx] += add_a;
        }
        self.compact_faces_by_mask(&keep);
        self.validate_topology()
    }

    /// Compacts `faces` and parallel cold-reference metric arrays in place according to `keep`
    /// using swap-and-truncate (does not preserve face order).
    fn compact_faces_by_mask(&mut self, keep: &[bool]) {
        let mut w = 0_usize;
        for (i, &keep_flag) in keep.iter().enumerate() {
            if keep_flag {
                if w != i {
                    self.faces.swap(w, i);
                    self.cold_face_areas.swap(w, i);
                    self.cold_face_d_owner.swap(w, i);
                    self.cold_face_d_neighbor.swap(w, i);
                    self.cold_face_centers.swap(w, i);
                }
                w += 1;
            }
        }
        self.faces.truncate(w);
        self.cold_face_areas.truncate(w);
        self.cold_face_d_owner.truncate(w);
        self.cold_face_d_neighbor.truncate(w);
        self.cold_face_centers.truncate(w);
    }

    /// Applies exact `120°` (`C_3`) rotational quotient stitching on a `Hex1` sector mesh,
    /// scaling the fixed `(0, 0)` hex volume by `1/3` and setting its cut faces reflective.
    fn apply_sector120_quotient_hex1(
        &mut self,
        outer_ring: usize,
    ) -> Result<(), MeshError> {
        let sqrt3 = 3.0_f64.sqrt();
        let side = self.pitch_cm / sqrt3;
        let to_axial = |cx: f64, cy: f64| -> (i32, i32) {
            let qf = (2.0 / 3.0) * cx / side;
            let rf = (cy / self.pitch_cm) - 0.5 * qf;
            let a = cube_round_axial(qf, rf);
            (a.q, a.r)
        };
        // Flat sorted `(q, r) -> cell` and `(owner, neighbor) -> face` tables avoid per-node
        // BTreeMap allocations while preserving O(log N) lookup and deterministic ordering.
        let mut qr_to_cell: Vec<((i32, i32), usize)> =
            Vec::with_capacity(self.centroids.len());
        for (c, cen) in self.centroids.iter().enumerate() {
            qr_to_cell.push((to_axial(cen[0], cen[1]), c));
        }
        qr_to_cell.sort_unstable_by_key(|&(qr, _)| qr);
        let lookup_qr = |key: (i32, i32)| -> Option<usize> {
            qr_to_cell
                .binary_search_by_key(&key, |&(qr, _)| qr)
                .ok()
                .map(|i| qr_to_cell[i].1)
        };
        let center_cell = lookup_qr((0, 0));
        if let Some(cc) = center_cell {
            self.volumes[cc] /= 3.0;
            self.cold_volumes[cc] /= 3.0;
        }
        let mut pair_to_face: Vec<((usize, usize), usize)> =
            Vec::with_capacity(self.faces.len());
        for (idx, f) in self.faces.iter().enumerate() {
            if let FaceKind::Interior { neighbor, .. } = f.kind {
                pair_to_face.push(((f.owner.min(neighbor), f.owner.max(neighbor)), idx));
            }
        }
        pair_to_face.sort_unstable_by_key(|&(p, _)| p);
        let mut keep = vec![true; self.faces.len()];
        let mut double_area_faces = Vec::new();
        for (f_idx, keep_flag) in keep.iter_mut().enumerate() {
            let FaceKind::Boundary(_) = self.faces[f_idx].kind else {
                continue;
            };
            let owner = self.faces[f_idx].owner;
            let oc = self.centroids[owner];
            let fc = self.faces[f_idx].center_cm;
            let nbr = to_axial(fc[0] + (fc[0] - oc[0]), fc[1] + (fc[1] - oc[1]));
            let nbr_ring = hex_ring_of(nbr.0, nbr.1);
            let is_cut =
                nbr_ring <= outer_ring && !in_sector120_fundamental(nbr.0, nbr.1);
            if !is_cut {
                self.faces[f_idx].kind = FaceKind::Boundary(BoundaryCond::Vacuum);
                continue;
            }
            if center_cell == Some(owner) {
                // Center hex is fixed under C_3, so its cut faces act as zero-net-current walls.
                self.faces[f_idx].kind = FaceKind::Boundary(BoundaryCond::Reflective);
                continue;
            }
            let Some(canon) = canonical_sector120_coord(nbr.0, nbr.1) else {
                return Err(MeshError::InvalidGeometry(
                    "sector120 canonical coordinate lookup failed".to_string(),
                ));
            };
            let Some(target) = lookup_qr(canon) else {
                return Err(MeshError::InvalidGeometry(format!(
                    "sector120 periodic partner {canon:?} missing"
                )));
            };
            if owner < target {
                if let Ok(pos) =
                    pair_to_face.binary_search_by_key(&(owner, target), |&(p, _)| p)
                {
                    double_area_faces.push(pair_to_face[pos].1);
                    *keep_flag = false;
                } else {
                    let d_own = self.faces[f_idx].d_owner_cm;
                    self.faces[f_idx].kind = FaceKind::Interior {
                        neighbor: target,
                        d_neighbor_cm: d_own,
                    };
                    self.cold_face_d_neighbor[f_idx] =
                        Some(self.cold_face_d_owner[f_idx]);
                }
            } else {
                *keep_flag = false;
            }
        }
        for idx in double_area_faces {
            self.faces[idx].area_cm2 *= 2.0;
            self.cold_face_areas[idx] *= 2.0;
        }
        self.compact_faces_by_mask(&keep);
        self.validate_topology()
    }

    /// Validates `Hex2dMesh` constructor inputs and returns `(k_sub, cells_per_hex, verts_per_cell)`.
    fn validate_hex2d_inputs(
        coords: &[AxialCoord],
        hex_regions: &[usize],
        pitch_cm: f64,
        subdivision: HexSubdivision,
        axial_buckling_sq: Option<f64>,
    ) -> Result<(usize, usize, usize), MeshError> {
        if coords.is_empty() {
            return Err(MeshError::InvalidGeometry(
                "coords must contain at least one hexagon".to_string(),
            ));
        }
        if coords.len() != hex_regions.len() {
            return Err(MeshError::InvalidGeometry(format!(
                "coords len ({}) != hex_regions len ({})",
                coords.len(),
                hex_regions.len()
            )));
        }
        if !pitch_cm.is_finite() || pitch_cm <= 0.0 {
            return Err(MeshError::InvalidGeometry(format!(
                "pitch_cm={pitch_cm} must be finite and > 0"
            )));
        }
        if let Some(bz2) = axial_buckling_sq
            && (!bz2.is_finite() || bz2 < 0.0)
        {
            return Err(MeshError::InvalidGeometry(
                "axial_buckling_sq must be finite and >= 0.0".to_string(),
            ));
        }
        let mut seen_coords: Vec<AxialCoord> = coords.to_vec();
        seen_coords.sort_unstable();
        if let Some(dup) = seen_coords.windows(2).find(|w| w[0] == w[1]) {
            return Err(MeshError::InvalidGeometry(format!(
                "duplicate AxialCoord ({}, {})",
                dup[0].q, dup[0].r
            )));
        }
        match subdivision {
            HexSubdivision::Hex1 => Ok((1_usize, 1_usize, 6_usize)),
            HexSubdivision::Tri(0) => Err(MeshError::InvalidGeometry(
                "HexSubdivision::Tri(k) requires k >= 1".to_string(),
            )),
            HexSubdivision::Tri(k) => {
                let cph =
                    k.checked_mul(k)
                        .and_then(|v| v.checked_mul(6))
                        .ok_or_else(|| {
                            MeshError::InvalidGeometry(
                                "HexSubdivision::Tri(k) cell count overflow".to_string(),
                            )
                        })?;
                Ok((k, cph, 3_usize))
            }
        }
    }

    /// Tessellates input hexagons into interned `Hex1` or contiguous `6 * k^2` `Tri(k)` cells
    /// (`m` in `0..6` sextant order), returning cell geometry and uniform normal distances
    /// (`0.5 * pitch_cm` for `Hex1`, inradius `s_tri / (2 * sqrt(3))` for `Tri(k)`).
    #[allow(
        clippy::too_many_lines,
        reason = "hexagonal and trigonal cell tessellation slightly exceeds 120 lines after 80-col wrapping"
    )]
    fn build_hex2d_cells(
        coords: &[AxialCoord],
        hex_regions: &[usize],
        pitch_cm: f64,
        subdivision: HexSubdivision,
        k_sub: usize,
        cells_per_hex: usize,
        verts_per_cell: usize,
    ) -> Result<HexCellBuild, MeshError> {
        let sqrt3 = 3.0_f64.sqrt();
        let side = pitch_cm / sqrt3;
        let hex_area = 0.5 * sqrt3 * pitch_cm * pitch_cm;
        let k_i64 = i64::try_from(k_sub).map_err(|_| {
            MeshError::InvalidGeometry("HexSubdivision k exceeds i64".to_string())
        })?;
        let total_cells = coords.len().checked_mul(cells_per_hex).ok_or_else(|| {
            MeshError::InvalidGeometry("hex total cell count overflow".to_string())
        })?;

        let inv_k = 1.0 / i64_to_f64(k_i64);
        let side_inv_k = side * inv_k;
        let half_pitch_inv_k = 0.5 * pitch_cm * inv_k;
        let est_pts = total_cells.min(coords.len().saturating_mul(cells_per_hex));
        let mut pt_map: FastMap<(i64, i64), u32> = new_fast_map(est_pts);
        let mut points_2d: Vec<[f64; 2]> = Vec::with_capacity(est_pts);
        let mut cell_vertices: Vec<u32> =
            Vec::with_capacity(total_cells * verts_per_cell);
        let mut regions: Vec<usize> = Vec::with_capacity(total_cells);
        let mut volumes: Vec<f64> = Vec::with_capacity(total_cells);
        let mut centroids: Vec<[f64; 3]> = Vec::with_capacity(total_cells);
        let mut cell_d_norm: Vec<f64> = Vec::with_capacity(total_cells);
        // Reuse one flat `(k_sub + 1)^2` index grid across all assemblies and sextants.
        let tri_stride = k_sub + 1;
        let mut tri_grid: Vec<u32> = if matches!(subdivision, HexSubdivision::Tri(_)) {
            vec![0_u32; tri_stride * tri_stride]
        } else {
            Vec::new()
        };

        for (h_idx, &coord) in coords.iter().enumerate() {
            let qi = i64::from(coord.q);
            let ri = i64::from(coord.r);
            let iu_c = k_i64.checked_mul(qi - ri).ok_or_else(|| {
                MeshError::InvalidGeometry("hex lattice coordinate overflow".to_string())
            })?;
            let iv_c = k_i64.checked_mul(qi + 2 * ri).ok_or_else(|| {
                MeshError::InvalidGeometry("hex lattice coordinate overflow".to_string())
            })?;
            let q = f64::from(coord.q);
            let r = f64::from(coord.r);
            let cx = 1.5 * side * q;
            let cy = pitch_cm * (r + 0.5 * q);

            match subdivision {
                HexSubdivision::Hex1 => {
                    for &(du, dv) in &CORNER_DIRS {
                        let key = (iu_c + k_i64 * du, iv_c + k_i64 * dv);
                        let v_idx = intern_lattice_point(
                            &mut pt_map,
                            &mut points_2d,
                            key,
                            side_inv_k,
                            half_pitch_inv_k,
                        )?;
                        cell_vertices.push(v_idx);
                    }
                    regions.push(hex_regions[h_idx]);
                    volumes.push(hex_area);
                    centroids.push([cx, cy, 0.0]);
                    cell_d_norm.push(0.5 * pitch_cm);
                }
                HexSubdivision::Tri(k) => {
                    let s_tri = side / usize_to_f64(k);
                    let tri_area = 0.25 * sqrt3 * s_tri * s_tri;
                    let d_tri = s_tri / (2.0 * sqrt3);
                    for m in 0..6 {
                        let d1 = CORNER_DIRS[m];
                        let d2 = CORNER_DIRS[(m + 1) % 6];
                        for a in 0..=k {
                            let ai = i64::try_from(a).map_err(|_| {
                                MeshError::InvalidGeometry(
                                    "tri index overflow".to_string(),
                                )
                            })?;
                            let row_off = a * tri_stride;
                            for b in 0..=(k - a) {
                                let bi = i64::try_from(b).map_err(|_| {
                                    MeshError::InvalidGeometry(
                                        "tri index overflow".to_string(),
                                    )
                                })?;
                                let key = (
                                    iu_c + ai * d1.0 + bi * d2.0,
                                    iv_c + ai * d1.1 + bi * d2.1,
                                );
                                tri_grid[row_off + b] = intern_lattice_point(
                                    &mut pt_map,
                                    &mut points_2d,
                                    key,
                                    side_inv_k,
                                    half_pitch_inv_k,
                                )?;
                            }
                        }
                        let mut push_tri = |i0: u32, i1: u32, i2: u32| {
                            let p0 = points_2d[u32_to_usize(i0)];
                            let p1 = points_2d[u32_to_usize(i1)];
                            let p2 = points_2d[u32_to_usize(i2)];
                            let tc = [
                                (p0[0] + p1[0] + p2[0]) / 3.0,
                                (p0[1] + p1[1] + p2[1]) / 3.0,
                                0.0,
                            ];
                            cell_vertices.extend_from_slice(&[i0, i1, i2]);
                            regions.push(hex_regions[h_idx]);
                            volumes.push(tri_area);
                            centroids.push(tc);
                            cell_d_norm.push(d_tri);
                        };
                        // Each sextant emits k^2 contiguous triangles (upward + downward pairs)
                        // with consistent CCW winding so coarse-mesh blocks align with hex layers.
                        for a in 0..k {
                            let row_a = a * tri_stride;
                            let row_next = (a + 1) * tri_stride;
                            for b in 0..(k - a) {
                                let g_ab = tri_grid[row_a + b];
                                let g_a1b = tri_grid[row_next + b];
                                let g_ab1 = tri_grid[row_a + b + 1];
                                push_tri(g_ab, g_a1b, g_ab1);
                                if a + b + 2 <= k {
                                    push_tri(g_a1b, tri_grid[row_next + b + 1], g_ab1);
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok((
            points_2d,
            cell_vertices,
            regions,
            volumes,
            centroids,
            cell_d_norm,
        ))
    }

    /// Builds unique undirected face descriptors from `cell_vertices`, rejecting non-manifold
    /// edges shared by more than two cells.
    fn build_hex2d_faces(
        points_2d: &[[f64; 2]],
        cell_vertices: &[u32],
        verts_per_cell: usize,
        cell_d_norm: &[f64],
        default_bc: &BoundaryCond,
    ) -> Result<HexFaceBuild, MeshError> {
        let mut edges: Vec<(u64, u32)> = Vec::with_capacity(cell_vertices.len());
        for (cell_id, verts) in cell_vertices.chunks_exact(verts_per_cell).enumerate() {
            let cid = usize_to_u32(cell_id)?;
            for e in 0..verts_per_cell {
                let u = verts[e];
                let v = verts[(e + 1) % verts_per_cell];
                let (lo, hi) = if u < v { (u, v) } else { (v, u) };
                edges.push(((u64::from(lo) << 32) | u64::from(hi), cid));
            }
        }
        edges.sort_unstable();

        // Count unique undirected edges once so every output Vec allocates exact capacity.
        let mut n_faces = 0_usize;
        let mut k = 0_usize;
        while k < edges.len() {
            let key = edges[k].0;
            k += 1;
            while k < edges.len() && edges[k].0 == key {
                k += 1;
            }
            n_faces += 1;
        }
        let mut faces = Vec::with_capacity(n_faces);
        let mut cold_face_areas = Vec::with_capacity(n_faces);
        let mut cold_face_d_owner = Vec::with_capacity(n_faces);
        let mut cold_face_d_neighbor = Vec::with_capacity(n_faces);
        let mut cold_face_centers = Vec::with_capacity(n_faces);

        let mut i = 0_usize;
        while i < edges.len() {
            let (key, owner_u32) = edges[i];
            let mut j = i + 1;
            while j < edges.len() && edges[j].0 == key {
                j += 1;
            }
            let count = j - i;
            let owner = u32_to_usize(owner_u32);
            let u = u32_to_usize(u32::try_from(key >> 32).unwrap_or(0));
            let v = u32_to_usize(u32::try_from(key & 0xffff_ffff).unwrap_or(0));
            let pu = points_2d[u];
            let pv = points_2d[v];
            let area = dist2_fast(pv[0] - pu[0], pv[1] - pu[1]);
            let center = [
                f64::midpoint(pu[0], pv[0]),
                f64::midpoint(pu[1], pv[1]),
                0.0,
            ];
            match count {
                1 => {
                    let d_own = cell_d_norm[owner];
                    faces.push(FaceDescriptor {
                        owner,
                        kind: FaceKind::Boundary(default_bc.clone()),
                        area_cm2: area,
                        d_owner_cm: d_own,
                        center_cm: center,
                    });
                    cold_face_areas.push(area);
                    cold_face_d_owner.push(d_own);
                    cold_face_d_neighbor.push(None);
                    cold_face_centers.push(center);
                }
                2 => {
                    let neighbor = u32_to_usize(edges[i + 1].1);
                    let d_own = cell_d_norm[owner];
                    let d_nei = cell_d_norm[neighbor];
                    faces.push(FaceDescriptor {
                        owner,
                        kind: FaceKind::Interior {
                            neighbor,
                            d_neighbor_cm: d_nei,
                        },
                        area_cm2: area,
                        d_owner_cm: d_own,
                        center_cm: center,
                    });
                    cold_face_areas.push(area);
                    cold_face_d_owner.push(d_own);
                    cold_face_d_neighbor.push(Some(d_nei));
                    cold_face_centers.push(center);
                }
                _ => {
                    return Err(MeshError::InvalidGeometry(format!(
                        "non-manifold hex edge ({u}, {v}) shared by {count} cells"
                    )));
                }
            }
            i = j;
        }
        Ok(HexFaceBuild {
            faces,
            cold_face_areas,
            cold_face_d_owner,
            cold_face_d_neighbor,
            cold_face_centers,
        })
    }

    /// Number of 2D cells belonging to each hexagonal assembly (`1` or `6*k*k`).
    #[must_use]
    pub fn cells_per_hex(&self) -> usize {
        self.cells_per_hex
    }

    /// Flat-to-flat assembly pitch `[cm]`.
    #[must_use]
    pub fn pitch_cm(&self) -> f64 {
        self.pitch_cm
    }

    /// Sub-assembly tessellation mode (`Hex1` or `Tri(k)`).
    #[must_use]
    pub fn subdivision(&self) -> HexSubdivision {
        self.subdivision
    }

    /// Unique 2D vertex coordinates `(x, y)` `[cm]`.
    #[must_use]
    pub fn points_2d(&self) -> &[[f64; 2]] {
        &self.points_2d
    }

    /// Number of vertices per polygon cell (`6` for `Hex1`, `3` for `Tri(k)`).
    #[must_use]
    pub fn verts_per_cell(&self) -> usize {
        self.verts_per_cell
    }

    /// Flat cell-vertex index list (`len == num_cells() * verts_per_cell()`).
    #[must_use]
    pub fn cell_vertices(&self) -> &[u32] {
        &self.cell_vertices
    }
    /// Pre-flight read-only validation of planar radial expansion (zero allocations).
    fn validate_expansion(
        &self,
        eps_r: f64,
        eps_z: &[f64],
    ) -> Result<PlanarExpansionBounds, MeshError> {
        validate_planar_expansion(
            "Hex2dMesh",
            eps_r,
            eps_z,
            self.cold_pitch_cm,
            &self.cold_points_2d,
            &self.cold_volumes,
            &self.cold_centroids,
            &self.faces,
            &self.cold_face_areas,
            &self.cold_face_d_owner,
            &self.cold_face_d_neighbor,
            &self.cold_face_centers,
        )
    }

    /// Scales planar metrics in place from cold-reference arrays after validation (zero alloc).
    fn scale_in_place(&mut self, eps_r: f64) {
        scale_planar_expansion_in_place(
            eps_r,
            self.cold_pitch_cm,
            &mut self.pitch_cm,
            &self.cold_points_2d,
            &mut self.points_2d,
            &self.cold_volumes,
            &mut self.volumes,
            &self.cold_centroids,
            &mut self.centroids,
            &mut self.faces,
            &self.cold_face_areas,
            &self.cold_face_d_owner,
            &self.cold_face_d_neighbor,
            &self.cold_face_centers,
        );
    }
}

impl GeometryEngine for Hex2dMesh {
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
        self.axial_buckling_sq
    }

    fn cmfd_spatial_block(&self) -> usize {
        self.cells_per_hex()
    }

    fn apply_expansion(&mut self, eps_r: f64, eps_z: &[f64]) -> Result<(), MeshError> {
        let _ = self.validate_expansion(eps_r, eps_z)?;
        self.scale_in_place(eps_r);
        Ok(())
    }

    fn export_vtk_geometry(&self) -> VtkGeometryData {
        let points: Vec<[f64; 3]> =
            self.points_2d.iter().map(|p| [p[0], p[1], 0.0]).collect();
        let n_cells = self.volumes.len();
        let mut connectivity = Vec::with_capacity(self.cell_vertices.len());
        let mut offsets = Vec::with_capacity(n_cells);
        let mut cell_types = Vec::with_capacity(n_cells);
        let vtk_ty = match self.subdivision {
            HexSubdivision::Hex1 => 7_u8,   // VTK_POLYGON
            HexSubdivision::Tri(_) => 5_u8, // VTK_TRIANGLE
        };
        for verts in self.cell_vertices.chunks_exact(self.verts_per_cell) {
            connectivity.extend_from_slice(verts);
            offsets.push(usize_to_u32(connectivity.len()).unwrap_or(u32::MAX));
            cell_types.push(vtk_ty);
        }
        VtkGeometryData {
            points,
            connectivity,
            offsets,
            cell_types,
        }
    }
}

/// 3D extruded Hexagonal-Z mesh combining a `Hex2dMesh` base with axial layers `z_edges`.
#[derive(Clone, Debug, PartialEq)]
pub struct HexZMesh {
    base_2d: Hex2dMesh,
    cold_z_edges: Vec<f64>,
    z_edges: Vec<f64>,
    regions: Vec<usize>,
    volumes: Vec<f64>,
    centroids: Vec<[f64; 3]>,
    faces: Vec<FaceDescriptor>,
    n_lateral_faces_per_layer: usize,
}

impl HexZMesh {
    /// Builds a 3D Hex-Z mesh extruded across `z_edges`.
    /// `cell_regions_3d` (optional): if `None`, extrudes `base_2d.cell_regions()` uniformly in `z`;
    /// if `Some(r)`, must have length `(z_edges.len() - 1) * base_2d.num_cells()`.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` if `z_edges` has fewer than 2 ascending edges or
    /// `cell_regions_3d` mismatches `nz * n2d`.
    #[allow(
        clippy::needless_pass_by_value,
        reason = "ergonomic public constructor takes owned BoundaryCond matching RzMesh::new"
    )]
    pub fn new(
        base_2d: Hex2dMesh,
        z_edges: Vec<f64>,
        cell_regions_3d: Option<Vec<usize>>,
        axial_bc: BoundaryCond,
    ) -> Result<Self, MeshError> {
        let nz = validate_extruded_z_edges(&z_edges)?;
        let regions = resolve_extruded_regions(
            "HexZMesh",
            base_2d.cell_regions(),
            nz,
            cell_regions_3d,
            MeshError::InvalidGeometry,
        )?;
        let cold_z_edges = z_edges.clone();
        let n_lateral_faces_per_layer = base_2d.faces().len();
        let (volumes, centroids, faces) =
            extrude_planar_geometry_3d(&base_2d, &z_edges, &axial_bc);

        let mesh = Self {
            base_2d,
            cold_z_edges,
            z_edges,
            regions,
            volumes,
            centroids,
            faces,
            n_lateral_faces_per_layer,
        };
        mesh.validate_topology()?;
        Ok(mesh)
    }

    /// Underlying 2D planar base mesh extruded into 3D.
    #[must_use]
    pub fn base_2d(&self) -> &Hex2dMesh {
        &self.base_2d
    }

    /// Number of extruded axial layers `N_z`.
    #[must_use]
    pub fn nz(&self) -> usize {
        self.z_edges.len() - 1
    }

    /// Axial layer edge coordinates `[cm]` (`len == nz() + 1`).
    #[must_use]
    pub fn z_edges(&self) -> &[f64] {
        &self.z_edges
    }
}

impl GeometryEngine for HexZMesh {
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

    fn cmfd_spatial_block(&self) -> usize {
        self.base_2d.cells_per_hex()
    }

    fn apply_expansion(&mut self, eps_r: f64, eps_z: &[f64]) -> Result<(), MeshError> {
        let nz = self.nz();
        let n2d = self.base_2d.num_cells();
        if self.n_lateral_faces_per_layer != self.base_2d.faces().len()
            || self.faces.len() != nz * self.n_lateral_faces_per_layer + (nz + 1) * n2d
        {
            return Err(MeshError::Topology(
                "HexZMesh face layout mismatch during in-place expansion".to_string(),
            ));
        }
        let planar = self.base_2d.validate_expansion(eps_r, eps_z)?;
        validate_extruded_axial_expansion(
            "HexZMesh",
            &self.cold_z_edges,
            eps_z,
            &planar,
        )?;
        self.base_2d.scale_in_place(eps_r);
        scale_extruded_3d_in_place(
            &self.cold_z_edges,
            eps_z,
            &mut self.z_edges,
            self.base_2d.cell_volumes(),
            self.base_2d.cell_centroids(),
            self.base_2d.faces(),
            &mut self.volumes,
            &mut self.centroids,
            &mut self.faces,
        );
        Ok(())
    }

    fn export_vtk_geometry(&self) -> VtkGeometryData {
        let n_pts_2d = self.base_2d.points_2d.len();
        let nz = self.nz();
        let mut points = Vec::with_capacity((nz + 1) * n_pts_2d);
        for &z in &self.z_edges {
            for &p2 in &self.base_2d.points_2d {
                points.push([p2[0], p2[1], z]);
            }
        }
        let n2d = self.base_2d.num_cells();
        let n_cells = nz * n2d;
        let mut connectivity =
            Vec::with_capacity(2 * nz * self.base_2d.cell_vertices.len());
        let mut offsets = Vec::with_capacity(n_cells);
        let mut cell_types = Vec::with_capacity(n_cells);
        let vtk_ty = match self.base_2d.subdivision {
            HexSubdivision::Hex1 => 16_u8,   // VTK_HEXAGONAL_PRISM
            HexSubdivision::Tri(_) => 13_u8, // VTK_WEDGE
        };

        for iz in 0..nz {
            let bot = usize_to_u32(iz * n_pts_2d).unwrap_or(u32::MAX);
            let top = usize_to_u32((iz + 1) * n_pts_2d).unwrap_or(u32::MAX);
            for verts in self
                .base_2d
                .cell_vertices
                .chunks_exact(self.base_2d.verts_per_cell)
            {
                match self.base_2d.subdivision {
                    HexSubdivision::Hex1 => {
                        for &v in verts {
                            connectivity.push(bot + v);
                        }
                        for &v in verts {
                            connectivity.push(top + v);
                        }
                    }
                    HexSubdivision::Tri(_) => {
                        // VTK_WEDGE (13) in VTK <= 9.6 / ParaView 5.x requires CW bottom (0,1,2)
                        // so RHR normal points away from top (3,4,5) (-z).
                        connectivity.extend_from_slice(&[
                            bot + verts[0],
                            bot + verts[2],
                            bot + verts[1],
                            top + verts[0],
                            top + verts[2],
                            top + verts[1],
                        ]);
                    }
                }
                offsets.push(usize_to_u32(connectivity.len()).unwrap_or(u32::MAX));
                cell_types.push(vtk_ty);
            }
        }

        VtkGeometryData {
            points,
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

    #[test]
    fn hexz_apply_expansion_preserves_custom_per_layer_lateral_and_axial_bcs() {
        let base = Hex2dMesh::new(
            &[AxialCoord { q: 0, r: 0 }],
            &[0],
            16.0,
            HexSubdivision::Hex1,
            None,
            BoundaryCond::DirichletZero,
        )
        .unwrap();
        let mut hz = HexZMesh::new(
            base,
            vec![0.0, 20.0, 50.0],
            None,
            BoundaryCond::DirichletZero,
        )
        .unwrap();

        let n_lat = hz.n_lateral_faces_per_layer;
        let axial_start = hz.nz() * n_lat;
        // Assign distinct custom BCs per layer on lateral faces and per end on axial faces
        for (idx, f) in hz.faces_mut().iter_mut().enumerate() {
            if let FaceKind::Boundary(bc) = &mut f.kind {
                if idx < axial_start {
                    let layer = idx / n_lat;
                    *bc = if layer == 0 {
                        BoundaryCond::albedo([0.15])
                    } else {
                        BoundaryCond::mms_flux([1.0 + usize_to_f64(idx)])
                    };
                } else {
                    *bc = BoundaryCond::albedo([0.42]);
                }
            }
        }

        let bcs_before: Vec<Option<BoundaryCond>> = hz
            .faces()
            .iter()
            .map(|f| match &f.kind {
                FaceKind::Boundary(bc) => Some(bc.clone()),
                FaceKind::Interior { .. } => None,
            })
            .collect();

        hz.apply_expansion(0.02, &[0.01, 0.03]).unwrap();
        let vols_after_first = hz.cell_volumes().to_vec();
        hz.apply_expansion(0.02, &[0.01, 0.03]).unwrap();
        assert_eq!(vols_after_first, hz.cell_volumes());

        let bcs_after: Vec<Option<BoundaryCond>> = hz
            .faces()
            .iter()
            .map(|f| match &f.kind {
                FaceKind::Boundary(bc) => Some(bc.clone()),
                FaceKind::Interior { .. } => None,
            })
            .collect();
        assert_eq!(bcs_before, bcs_after);
    }

    #[test]
    fn hex2d_no_internal_boundary_crack_at_sfr_pitch() {
        let coords = hex_ring_coords(2);
        let regs = vec![0usize; coords.len()];
        for (sub, expected_outer_bcs) in [
            (HexSubdivision::Hex1, 30usize),
            (HexSubdivision::Tri(2), 60usize),
        ] {
            let mesh = Hex2dMesh::new(
                &coords,
                &regs,
                19.0702,
                sub,
                Some(1.0e-4),
                BoundaryCond::DirichletZero,
            )
            .expect("hex2d at SFR pitch");
            let n_bc = mesh
                .faces()
                .iter()
                .filter(|f| matches!(f.kind, FaceKind::Boundary(_)))
                .count();
            assert_eq!(
                n_bc, expected_outer_bcs,
                "exact lattice must produce {expected_outer_bcs} outer BCs for {sub:?}, got {n_bc}"
            );
        }

        let neg_bz2 = Hex2dMesh::new(
            &coords,
            &regs,
            19.0702,
            HexSubdivision::Hex1,
            Some(-1.0),
            BoundaryCond::DirichletZero,
        )
        .unwrap_err();
        assert!(matches!(neg_bz2, MeshError::InvalidGeometry(_)));
    }

    #[test]
    fn hexz_vtk_wedge_bottom_face_normal_points_outward_minus_z() {
        let base = Hex2dMesh::new(
            &[AxialCoord { q: 0, r: 0 }],
            &[0],
            16.0,
            HexSubdivision::Tri(1),
            None,
            BoundaryCond::DirichletZero,
        )
        .unwrap();
        let hz = HexZMesh::new(base, vec![0.0, 10.0], None, BoundaryCond::DirichletZero)
            .unwrap();
        let vtk = hz.export_vtk_geometry();
        assert!(vtk.cell_types.iter().all(|&t| t == 13));
        let p0 = vtk.points[u32_to_usize(vtk.connectivity[0])];
        let p1 = vtk.points[u32_to_usize(vtk.connectivity[1])];
        let p2 = vtk.points[u32_to_usize(vtk.connectivity[2])];
        let u = [p1[0] - p0[0], p1[1] - p0[1]];
        let v = [p2[0] - p0[0], p2[1] - p0[1]];
        let cross_z = u[0] * v[1] - u[1] * v[0];
        assert!(
            cross_z < 0.0,
            "VTK_WEDGE bottom face (0,1,2) must be CW (-z normal) for VTK<=9.6, got cross_z={cross_z}"
        );
    }

    #[test]
    fn hex_sector_307_symmetry_bcs() {
        let coords = hex_sector120_coords(17);
        assert_eq!(coords.len(), 307);
        let regs = vec![0_usize; coords.len()];
        let mut sec = Hex2dMesh::new(
            &coords,
            &regs,
            17.90,
            HexSubdivision::Hex1,
            None,
            BoundaryCond::Vacuum,
        )
        .unwrap();
        sec.apply_sector120_symmetry_bcs(17, 2).unwrap();
        let n_refl = sec
            .faces()
            .iter()
            .filter(|f| matches!(&f.kind, FaceKind::Boundary(bc) if bc.is_reflective()))
            .count();
        let n_vac = sec
            .faces()
            .iter()
            .filter(|f| matches!(&f.kind, FaceKind::Boundary(bc) if bc.is_vacuum()))
            .count();
        let reg_vol = 0.5 * 3.0_f64.sqrt() * 17.90 * 17.90;
        let cc_vol = sec
            .cell_volumes()
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        assert!((cc_vol - reg_vol / 3.0).abs() < 1.0e-10);
        // Exact C_3 quotient leaves 4 reflective cut faces on (0,0) and 70 outer R=17 vacuum faces.
        assert_eq!(
            n_refl, 4,
            "expected 4 reflective faces on center hex, got {n_refl}"
        );
        assert_eq!(
            n_vac, 70,
            "expected 1/3 of 210 outer R=17 faces = 70, got {n_vac}"
        );
        sec.apply_expansion(0.01, &[0.0]).unwrap();
    }

    #[test]
    fn hex_sector_307_tri_quotient_volumes_and_bcs() {
        let coords = hex_sector120_coords(17);
        let regs = vec![0_usize; coords.len()];
        let reg_vol = 0.5 * 3.0_f64.sqrt() * 17.90 * 17.90;
        let expected_sec_vol = (919.0 / 3.0) * reg_vol;
        for k_sub in [1_usize, 2_usize] {
            let mut sec = Hex2dMesh::new(
                &coords,
                &regs,
                17.90,
                HexSubdivision::Tri(k_sub),
                None,
                BoundaryCond::Vacuum,
            )
            .unwrap();
            sec.apply_sector120_symmetry_bcs(17, 2).unwrap();
            let total_vol: f64 = sec.cell_volumes().iter().sum();
            assert!(
                (total_vol - expected_sec_vol).abs() / expected_sec_vol < 1.0e-12,
                "Tri({k_sub}) sector total volume {total_vol} != 1/3 full 919 ({expected_sec_vol})"
            );
            let n_refl = sec
                .faces()
                .iter()
                .filter(
                    |f| matches!(&f.kind, FaceKind::Boundary(bc) if bc.is_reflective()),
                )
                .count();
            let n_vac = sec
                .faces()
                .iter()
                .filter(|f| matches!(&f.kind, FaceKind::Boundary(bc) if bc.is_vacuum()))
                .count();
            assert_eq!(
                n_refl, 0,
                "Tri({k_sub}) quotient must have zero reflective BCs"
            );
            assert_eq!(
                n_vac,
                70 * k_sub,
                "Tri({k_sub}) outer R=17 vacuum face count mismatch"
            );
            // Calling apply_sector120_symmetry_bcs twice must be strictly idempotent.
            let vols_before = sec.cell_volumes().to_vec();
            let faces_before = sec.faces().len();
            sec.apply_sector120_symmetry_bcs(17, 2).unwrap();
            assert_eq!(sec.cell_volumes(), vols_before.as_slice());
            assert_eq!(sec.faces().len(), faces_before);
            sec.apply_expansion(0.01, &[0.0]).unwrap();
        }
    }
}
