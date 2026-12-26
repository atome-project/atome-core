// SPDX-License-Identifier: MIT

//! Conformal embedded explicit pin-mesh cutout geometry (`PinCutoutHex2dMesh`,
//! `PinCutoutHexZMesh`).
//!
//! Embeds one or more 7-cell explicit-lattice cutouts (e.g. hexagonal pin bundles and
//! truncated-corner rod bundles) inside a larger hexagonal finite-volume mesh. Each cutout
//! partitions its exact regular hexagonal footprint into Voronoi pin hexagons plus
//! `6 * (R + 1)` boundary rim polygons, stitched conformally to surrounding `Hex1` or
//! `Tri(1)` cells via Creusot-verified [`overlay_flat_intervals`] and indexed via
//! `atome_kernel::{aggregate, cutout}`.
//!
//! Coordinates are deduplicated via integer quantization (`VERT_QUANT_SCALE = 1e8`, `1e-8 cm`
//! resolution) and flat interface partitions are discretized on `[0, TICK_SCALE_U64]` (`1e12`
//! ticks per hex flat). Pin-lattice lookups use a dense `(2 * R + 1)^2` array
//! (`PinLatticeGrid`) and rim/flat builders reuse caller scratch buffers to eliminate
//! per-slot heap allocations. Thermal expansion scales cold-reference geometry idempotently
//! while preserving face-graph topology and boundary conditions.

use atome_kernel::aggregate::{build_cell_to_node, validate_node_indptr};
use atome_kernel::cast::{u32_to_usize, usize_to_f64, usize_to_u32};
use atome_kernel::cutout::{
    cutout_3d_cell_index, cutout_pin_count, cutout_rim_count, cutout_sa_3d_range,
    cutout_sa_cell_count, overlay_flat_intervals, validate_flat_ticks,
};

use crate::engine::{FastMap, new_fast_map};
use crate::{
    AxialCoord, BoundaryCond, FaceDescriptor, FaceKind, GeometryEngine, HexSubdivision,
    MeshError, PlanarExpansionBounds, VtkGeometryData, extrude_planar_geometry_3d,
    hex_ring_coords, hex_ring_of, resolve_extruded_regions, scale_extruded_3d_in_place,
    scale_planar_expansion_in_place, validate_extruded_axial_expansion,
    validate_extruded_z_edges, validate_planar_expansion,
};

// - constants section                                                                - //

/// Fixed-point tick count spanning one full hexagonal assembly flat for conformal overlay.
const TICK_SCALE_U64: u64 = 1_000_000_000_000;
/// Floating-point counterpart of [`TICK_SCALE_U64`] (`1.0e12`).
const TICK_SCALE_F64: f64 = 1.0e12;
/// Spatial vertex quantization scale (`1e8` -> `1e-8 cm` deduplication resolution).
const VERT_QUANT_SCALE: f64 = 1.0e8;

/// Six CCW axial direction steps matching flat indices `0..6` of a flat-topped hex (also used
/// for pointy-topped pin-lattice ring neighbors).
const CORNER_DIRS: [(i32, i32); 6] = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)];

// - functions section                                                                - //

/// Unit vertices of a pointy-topped pin hexagon (identical to outward unit normals of flats `0..6`).
#[inline]
fn pin_corner_unit(k: usize) -> [f64; 2] {
    let s3h = 0.5 * 3.0_f64.sqrt();
    match k % 6 {
        0 => [s3h, 0.5],
        1 => [0.0, 1.0],
        2 => [-s3h, 0.5],
        3 => [-s3h, -0.5],
        4 => [0.0, -1.0],
        _ => [s3h, -0.5],
    }
}

/// Unit vertices of a flat-topped assembly hexagon, CCW starting at `+x`.
#[inline]
fn hex_corner_unit(k: usize) -> [f64; 2] {
    let s3h = 0.5 * 3.0_f64.sqrt();
    match k % 6 {
        0 => [1.0, 0.0],
        1 => [0.5, s3h],
        2 => [-0.5, s3h],
        3 => [-1.0, 0.0],
        4 => [-0.5, -s3h],
        _ => [0.5, -s3h],
    }
}

#[inline]
fn dot2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

#[inline]
fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

#[inline]
fn add2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] + b[0], a[1] + b[1]]
}

#[inline]
fn scale2(s: f64, a: [f64; 2]) -> [f64; 2] {
    [s * a[0], s * a[1]]
}

#[inline]
fn mid2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [f64::midpoint(a[0], b[0]), f64::midpoint(a[1], b[1])]
}

#[inline]
fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (b[0] - a[0]).hypot(b[1] - a[1])
}

/// Exact shoelace positive area and centroid of a simple CCW 2D polygon.
fn polygon_area_centroid(poly: &[[f64; 2]]) -> Result<(f64, [f64; 2]), MeshError> {
    if poly.len() < 3 {
        return Err(MeshError::InvalidGeometry(
            "cutout polygon must have >= 3 vertices".to_string(),
        ));
    }
    let mut double_area = 0.0_f64;
    let mut cx6 = 0.0_f64;
    let mut cy6 = 0.0_f64;
    for i in 0..poly.len() {
        let p = poly[i];
        let q = poly[(i + 1) % poly.len()];
        let cross = p[0] * q[1] - q[0] * p[1];
        double_area += cross;
        cx6 += (p[0] + q[0]) * cross;
        cy6 += (p[1] + q[1]) * cross;
    }
    if !double_area.is_finite() || double_area <= 0.0 {
        return Err(MeshError::InvalidGeometry(format!(
            "degenerate or clockwise cutout polygon (2*area={double_area})"
        )));
    }
    let area = 0.5 * double_area;
    let inv3 = 1.0 / (3.0 * double_area);
    Ok((area, [cx6 * inv3, cy6 * inv3]))
}

/// Physical pin-lattice cutout family for one hexagonal assembly.
///
/// # Examples
/// ```
/// use atome_mesh::CutoutKind;
///
/// assert_eq!(CutoutKind::Mox271.n_pins(), 271);
/// assert_eq!(CutoutKind::Mox271.n_rim(), 60);
/// assert_eq!(CutoutKind::Mox271.n_cells(), 331);
/// assert_eq!(CutoutKind::Scp31.n_pins(), 31);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CutoutKind {
    /// 271-pin fissile MOX bundle (`R = 9`, pitch `0.980 cm`) + `60` rim cells = `331` cells/plane.
    Mox271,
    /// 91-pin radial blanket UO2 bundle (`R = 5`, pitch `1.690 cm`) + `36` rim cells = `127` cells/plane.
    Blanket91,
    /// 31-pin `B4C` main control rod absorber bundle (`R = 3` corner-truncated, pitch `2.350 cm`)
    /// + `24` guide-tube/wrapper rim cells = `55` cells/plane.
    Scp31,
    /// 85-rod steel diluent `DIMEP` bundle (`R = 5` corner-truncated, pitch `1.690 cm`)
    /// + `36` wrapper/coolant rim cells = `121` cells/plane.
    Dimep85,
}

impl CutoutKind {
    /// Outermost hexagonal pin ring index `R`.
    #[must_use]
    pub const fn outer_ring(self) -> usize {
        match self {
            Self::Mox271 => 9,
            Self::Blanket91 | Self::Dimep85 => 5,
            Self::Scp31 => 3,
        }
    }

    /// Whether the 6 extreme ring-`R` corners are truncated (`Scp31`, `Dimep85`).
    #[must_use]
    pub const fn truncate_corners(self) -> bool {
        matches!(self, Self::Scp31 | Self::Dimep85)
    }

    /// Center-to-center triangular pin pitch `[cm]`.
    #[must_use]
    pub const fn pin_pitch_cm(self) -> f64 {
        match self {
            Self::Mox271 => 0.980,
            Self::Blanket91 | Self::Dimep85 => 1.690,
            Self::Scp31 => 2.350,
        }
    }

    /// Explicit interior + boundary pins in this assembly (`271`, `91`, `31`, `85`).
    #[must_use]
    pub fn n_pins(self) -> usize {
        cutout_pin_count(self.outer_ring(), self.truncate_corners())
    }

    /// Pin-matched hexcan/edge-coolant/inter-wrapper rim cells (`60`, `36`, `24`, `36`).
    #[must_use]
    pub fn n_rim(self) -> usize {
        cutout_rim_count(self.outer_ring())
    }

    /// Total 2D cells (`n_pins + n_rim`) in this assembly (`331`, `127`, `55`, `121`).
    #[must_use]
    pub fn n_cells(self) -> usize {
        cutout_sa_cell_count(self.outer_ring(), self.truncate_corners())
    }

    /// Rim slots along each outer hex flat (`outer_ring + 1`).
    #[must_use]
    pub const fn slots_per_flat(self) -> usize {
        self.outer_ring() + 1
    }
}

/// Structural role of each 2D cell in [`PinCutoutHex2dMesh`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CutoutCellRole {
    /// Homogenized background assembly cell (`Hex1` whole-SA or `Tri(1)` 1/6 wedge).
    BackgroundHomog,
    /// Explicit hexagonal Voronoi pin cell `pin_idx` (`0..kind.n_pins()`) in local pin order.
    Pin {
        /// Owning assembly index in input `coords`.
        sa_idx: usize,
        /// Pin index in `0..kind.n_pins()` (matches `SubchannelGraph` for `Mox271`/`Blanket91`).
        pin_idx: usize,
        /// Cutout family.
        kind: CutoutKind,
    },
    /// Hexcan/edge-coolant/inter-wrapper rim polygon bordering assembly outer flat `flat`.
    Rim {
        /// Owning assembly index in input `coords`.
        sa_idx: usize,
        /// Outer flat index `0..6`.
        flat: usize,
        /// Slot index `0..=kind.outer_ring()` along `flat`.
        slot: usize,
        /// Cutout family.
        kind: CutoutKind,
    },
}

/// Summary metadata for each pin-resolved cutout assembly in [`PinCutoutHex2dMesh`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CutoutSaInfo {
    /// Assembly index in input `coords`.
    pub sa_idx: usize,
    /// Assembly coordinate `(q, r)`.
    pub coord: AxialCoord,
    /// Explicit pin-lattice family.
    pub kind: CutoutKind,
    /// Starting 2D cell index of this assembly (`pins` occupy `cell_2d_start..+n_pins`).
    pub cell_2d_start: usize,
    /// Number of explicit pins (`271`, `91`, `31`, or `85`).
    pub n_pins: usize,
    /// Number of surrounding rim polygons (`60`, `36`, `24`, or `36`).
    pub n_rim: usize,
    /// Area of one explicit pin Voronoi cell `[cm^2]`.
    pub pin_area_cm2: f64,
    /// Total area of all rim cells in this assembly `[cm^2]`.
    pub rim_total_area_cm2: f64,
}

/// Boundary cell indices grouped by assembly outer flat `0..6`.
type FlatEdges = [Vec<usize>; 6];
/// Ascending dimensionless tick partitions (`0..=TICK_SCALE_U64`) per outer flat `0..6`.
type FlatTicks = [Vec<u64>; 6];
/// Orthogonal centroid-to-flat distances `[cm]` parallel to [`FlatEdges`].
type FlatDist = [Vec<f64>; 6];
/// Dense axial grid `(2 * R + 1)^2` mapping pointy-topped pin coords `(pq, pr)` to
/// `(cell_id, center_xy)` `[cm]` with O(1) lookup and zero tree-node allocations.
struct PinLatticeGrid {
    half: i32,
    stride: usize,
    cells: Vec<Option<(usize, [f64; 2])>>,
}

impl PinLatticeGrid {
    fn new(outer_ring: usize) -> Result<Self, MeshError> {
        let half = i32::try_from(outer_ring).map_err(|_| {
            MeshError::InvalidGeometry("cutout outer_ring exceeds i32".to_string())
        })?;
        let stride = outer_ring
            .checked_mul(2)
            .and_then(|v| v.checked_add(1))
            .ok_or_else(|| {
                MeshError::InvalidGeometry("cutout pin grid stride overflow".to_string())
            })?;
        let cap = stride.checked_mul(stride).ok_or_else(|| {
            MeshError::InvalidGeometry("cutout pin grid size overflow".to_string())
        })?;
        Ok(Self {
            half,
            stride,
            cells: vec![None; cap],
        })
    }

    fn slot(&self, q: i32, r: i32) -> Option<usize> {
        let iq = q.checked_add(self.half)?;
        let ir = r.checked_add(self.half)?;
        let sq = usize::try_from(iq).ok()?;
        let sr = usize::try_from(ir).ok()?;
        if sq >= self.stride || sr >= self.stride {
            return None;
        }
        sq.checked_mul(self.stride)?.checked_add(sr)
    }

    fn insert(
        &mut self,
        q: i32,
        r: i32,
        val: (usize, [f64; 2]),
    ) -> Result<(), MeshError> {
        let idx = self.slot(q, r).ok_or_else(|| {
            MeshError::InvalidGeometry(format!(
                "pin coord ({q}, {r}) outside dense grid half-width {}",
                self.half
            ))
        })?;
        self.cells[idx] = Some(val);
        Ok(())
    }

    fn get(&self, q: i32, r: i32) -> Option<(usize, [f64; 2])> {
        let idx = self.slot(q, r)?;
        *self.cells.get(idx)?
    }

    fn require(&self, coord: (i32, i32)) -> Result<(usize, [f64; 2]), MeshError> {
        self.get(coord.0, coord.1).ok_or_else(|| {
            MeshError::InvalidGeometry(format!(
                "missing pin coord ({}, {}) in cutout lattice",
                coord.0, coord.1
            ))
        })
    }

    fn iter(&self) -> impl Iterator<Item = ((i32, i32), (usize, [f64; 2]))> + '_ {
        let stride = self.stride;
        let half = self.half;
        self.cells.iter().enumerate().filter_map(move |(idx, &v)| {
            let entry = v?;
            let q = i32::try_from(idx / stride).ok()? - half;
            let r = i32::try_from(idx % stride).ok()? - half;
            Some(((q, r), entry))
        })
    }
}

/// Extracted 2D mixed-polygon subset `(points_2d, cell_vert_offsets, cell_vertices, orig_cells)`.
pub type PolygonSubset2d = (Vec<[f64; 2]>, Vec<u32>, Vec<u32>, Vec<usize>);

/// Per-flat boundary descriptors emitted by each assembly builder for conformal flat stitching.
struct AssemblyGeomAcc {
    cells: FlatEdges,
    ticks: FlatTicks,
    d_own: FlatDist,
}

/// Shared mutable mesh arena populated across background and explicit-pin cutout assemblies.
struct CutoutBuildCtx<'a> {
    pt_map: &'a mut FastMap<(i64, i64), u32>,
    points_2d: &'a mut Vec<[f64; 2]>,
    cell_vert_offsets: &'a mut Vec<u32>,
    cell_vertices: &'a mut Vec<u32>,
    regions: &'a mut Vec<usize>,
    volumes: &'a mut Vec<f64>,
    centroids: &'a mut Vec<[f64; 3]>,
    roles: &'a mut Vec<CutoutCellRole>,
    faces: &'a mut Vec<FaceDescriptor>,
}

/// Interns a 2D coordinate `[cm]` into `points_2d` using `i64` keys quantized at
/// `VERT_QUANT_SCALE` (`1e-8 cm`), returning its unique `u32` vertex index.
#[inline]
fn intern_vertex(
    pt_map: &mut FastMap<(i64, i64), u32>,
    points_2d: &mut Vec<[f64; 2]>,
    xy: [f64; 2],
) -> Result<u32, MeshError> {
    #[allow(
        clippy::as_conversions,
        clippy::cast_possible_truncation,
        reason = "quantizing spatial coordinates in [cm] at 1e-8 cm precision fits comfortably in i64"
    )]
    let key = (
        (xy[0] * VERT_QUANT_SCALE).round() as i64,
        (xy[1] * VERT_QUANT_SCALE).round() as i64,
    );
    if let Some(&idx) = pt_map.get(&key) {
        return Ok(idx);
    }
    let idx = u32::try_from(points_2d.len()).map_err(|_| {
        MeshError::InvalidGeometry("cutout vertex count exceeds u32".to_string())
    })?;
    points_2d.push(xy);
    pt_map.insert(key, idx);
    Ok(idx)
}

/// Appends a single cell polygon (CSR offsets + interned vertex IDs) and its metadata to `ctx`,
/// returning the assigned 2D cell index.
fn push_cell_polygon(
    ctx: &mut CutoutBuildCtx<'_>,
    poly: &[[f64; 2]],
    reg: usize,
    area: f64,
    cen: [f64; 2],
    role: CutoutCellRole,
) -> Result<usize, MeshError> {
    let cell_id = ctx.volumes.len();
    for &xy in poly {
        let vid = intern_vertex(ctx.pt_map, ctx.points_2d, xy)?;
        ctx.cell_vertices.push(vid);
    }
    ctx.cell_vert_offsets
        .push(usize_to_u32(ctx.cell_vertices.len())?);
    ctx.regions.push(reg);
    ctx.volumes.push(area);
    ctx.centroids.push([cen[0], cen[1], 0.0]);
    ctx.roles.push(role);
    Ok(cell_id)
}

/// Cartesian center `[x, y]` `[cm]` of flat-topped assembly `(q, r)`.
fn assembly_center_xy(coord: AxialCoord, pitch_cm: f64) -> [f64; 2] {
    let side = pitch_cm / 3.0_f64.sqrt();
    let q = f64::from(coord.q);
    let r = f64::from(coord.r);
    [1.5 * side * q, pitch_cm * (r + 0.5 * q)]
}

/// Relative center `[dx, dy]` `[cm]` of pointy-topped lattice pin `(pq, pr)` at pitch `p_pin`.
fn pin_center_rel(pq: i32, pr: i32, p_pin: f64) -> [f64; 2] {
    let qf = f64::from(pq);
    let rf = f64::from(pr);
    [p_pin * (qf + 0.5 * rf), p_pin * (0.5 * 3.0_f64.sqrt()) * rf]
}

fn pin_poly_vertex(pin_c: [f64; 2], s_pin: f64, k: usize) -> [f64; 2] {
    add2(pin_c, scale2(s_pin, pin_corner_unit(k)))
}

/// Projects point `p` onto flat edge starting at `v0` with unit tangent `t` and length `side`,
/// quantizing to a strictly interior tick in `(0, TICK_SCALE_U64)`.
fn tick_from_proj(
    p: [f64; 2],
    v0: [f64; 2],
    t: [f64; 2],
    side: f64,
) -> Result<u64, MeshError> {
    let frac = (dot2(sub2(p, v0), t) / side).clamp(0.0, 1.0);
    #[allow(
        clippy::as_conversions,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped dimensionless fraction [0, 1] scaled by 1e12 fits in u64"
    )]
    let tick = (frac * TICK_SCALE_F64).round() as u64;
    if tick == 0 || tick >= TICK_SCALE_U64 {
        return Err(MeshError::InvalidGeometry(format!(
            "valley projection tick {tick} out of open interval (0, {TICK_SCALE_U64})"
        )));
    }
    Ok(tick)
}

/// Emits a homogenized background assembly (`Hex1` whole hex or `Tri(1)` six-wedge fan with
/// internal radial faces) and returns its single-interval flat descriptors for stitching.
fn build_background_sa(
    sa_idx: usize,
    center: [f64; 2],
    pitch_cm: f64,
    reg: usize,
    subdiv: HexSubdivision,
    ctx: &mut CutoutBuildCtx<'_>,
) -> Result<AssemblyGeomAcc, MeshError> {
    let sqrt3 = 3.0_f64.sqrt();
    let side = pitch_cm / sqrt3;
    let corners: [[f64; 2]; 6] =
        std::array::from_fn(|m| add2(center, scale2(side, hex_corner_unit(m))));
    match subdiv {
        HexSubdivision::Hex1 => {
            let area = 0.5 * sqrt3 * pitch_cm * pitch_cm;
            let cell_id = push_cell_polygon(
                ctx,
                &corners,
                reg,
                area,
                center,
                CutoutCellRole::BackgroundHomog,
            )?;
            let flat_cells = std::array::from_fn(|_| vec![cell_id]);
            let flat_ticks = std::array::from_fn(|_| vec![0_u64, TICK_SCALE_U64]);
            let flat_d_own = std::array::from_fn(|_| vec![0.5 * pitch_cm]);
            Ok(AssemblyGeomAcc {
                cells: flat_cells,
                ticks: flat_ticks,
                d_own: flat_d_own,
            })
        }
        HexSubdivision::Tri(1) => {
            let tri_area = 0.25 * sqrt3 * side * side;
            let d_tri = side / (2.0 * sqrt3);
            let mut tri_ids = [0_usize; 6];
            for m in 0..6 {
                let p0 = center;
                let p1 = corners[m];
                let p2 = corners[(m + 1) % 6];
                let tc = [(p0[0] + p1[0] + p2[0]) / 3.0, (p0[1] + p1[1] + p2[1]) / 3.0];
                let cid = push_cell_polygon(
                    ctx,
                    &[p0, p1, p2],
                    reg,
                    tri_area,
                    tc,
                    CutoutCellRole::BackgroundHomog,
                )?;
                tri_ids[m] = cid;
            }
            for m in 0..6 {
                let c_cur = tri_ids[m];
                let c_next = tri_ids[(m + 1) % 6];
                let edge_mid = mid2(center, corners[(m + 1) % 6]);
                let (owner, neighbor) = if c_cur < c_next {
                    (c_cur, c_next)
                } else {
                    (c_next, c_cur)
                };
                let _ = sa_idx;
                ctx.faces.push(FaceDescriptor {
                    owner,
                    kind: FaceKind::Interior {
                        neighbor,
                        d_neighbor_cm: d_tri,
                    },
                    area_cm2: side,
                    d_owner_cm: d_tri,
                    center_cm: [edge_mid[0], edge_mid[1], 0.0],
                });
            }
            let flat_cells = std::array::from_fn(|m| vec![tri_ids[m]]);
            let flat_ticks = std::array::from_fn(|_| vec![0_u64, TICK_SCALE_U64]);
            let flat_d_own = std::array::from_fn(|_| vec![d_tri]);
            Ok(AssemblyGeomAcc {
                cells: flat_cells,
                ticks: flat_ticks,
                d_own: flat_d_own,
            })
        }
        HexSubdivision::Tri(k) => Err(MeshError::InvalidGeometry(format!(
            "PinCutoutHex2dMesh background supports only Hex1 or Tri(1), got Tri({k})"
        ))),
    }
}

/// Generates Voronoi hexagonal pin cells for a cutout assembly (skipping ring-`R` corners when
/// `truncate_corners()` is true), verifies hexcan clearance, and creates pin-to-pin faces.
fn build_pin_lattice_for_sa(
    sa_idx: usize,
    center: [f64; 2],
    pitch_cm: f64,
    kind: CutoutKind,
    reg: usize,
    ctx: &mut CutoutBuildCtx<'_>,
) -> Result<(PinLatticeGrid, f64), MeshError> {
    let r_outer = kind.outer_ring();
    let r_i32 = i32::try_from(r_outer).map_err(|_| {
        MeshError::InvalidGeometry("cutout outer_ring exceeds i32".to_string())
    })?;
    let p_pin = kind.pin_pitch_cm();
    let s_pin = p_pin / 3.0_f64.sqrt();
    let pin_area = 0.5 * 3.0_f64.sqrt() * p_pin * p_pin;
    let half_pitch = 0.5 * pitch_cm;

    let mut pin_map = PinLatticeGrid::new(r_outer)?;
    let all_coords = hex_ring_coords(r_outer);
    let mut pin_idx = 0_usize;

    for pc in all_coords {
        if kind.truncate_corners() && hex_ring_of(pc.q, pc.r) == r_outer {
            let is_corner = CORNER_DIRS
                .iter()
                .any(|&(cq, cr)| pc.q == r_i32 * cq && pc.r == r_i32 * cr);
            if is_corner {
                continue;
            }
        }
        let c_rel = pin_center_rel(pc.q, pc.r, p_pin);
        let c_xy = add2(center, c_rel);
        let poly: [[f64; 2]; 6] =
            std::array::from_fn(|k| pin_poly_vertex(c_xy, s_pin, k));
        for (m, &v) in poly.iter().enumerate() {
            let d_flat = dot2(sub2(v, center), pin_corner_unit(m));
            if d_flat >= half_pitch - 1.0e-5 {
                return Err(MeshError::InvalidGeometry(format!(
                    "cutout pin ({},{}) vertex protrudes to/past hexcan boundary ({d_flat:.5} >= {half_pitch:.5})",
                    pc.q, pc.r
                )));
            }
        }
        let cell_id = push_cell_polygon(
            ctx,
            &poly,
            reg,
            pin_area,
            c_xy,
            CutoutCellRole::Pin {
                sa_idx,
                pin_idx,
                kind,
            },
        )?;
        pin_map.insert(pc.q, pc.r, (cell_id, c_xy))?;
        pin_idx += 1;
    }

    if pin_idx != kind.n_pins() {
        return Err(MeshError::InvalidGeometry(format!(
            "cutout SA {sa_idx} pin count {pin_idx} != expected {}",
            kind.n_pins()
        )));
    }

    // Internal pin-to-pin interior faces.
    let half_p = 0.5 * p_pin;
    for ((pq, pr), (c_a, xy_a)) in pin_map.iter() {
        for (dq, dr) in CORNER_DIRS {
            if let Some((c_b, xy_b)) = pin_map.get(pq + dq, pr + dr)
                && c_a < c_b
            {
                let xm = mid2(xy_a, xy_b);
                ctx.faces.push(FaceDescriptor {
                    owner: c_a,
                    kind: FaceKind::Interior {
                        neighbor: c_b,
                        d_neighbor_cm: half_p,
                    },
                    area_cm2: s_pin,
                    d_owner_cm: half_p,
                    center_cm: [xm[0], xm[1], 0.0],
                });
            }
        }
    }

    Ok((pin_map, pin_area))
}

/// Immutable per-assembly geometry shared while building each outer flat's rim cells.
struct RimFlatCtx<'a> {
    sa_idx: usize,
    pitch_cm: f64,
    kind: CutoutKind,
    reg: usize,
    corners: &'a [[f64; 2]; 6],
    pin_map: &'a PinLatticeGrid,
}

/// Returns the ring-`R` pin axial coordinate at slot index `j` (`0..=R`) along flat `m`.
fn cutout_g_coord(kind: CutoutKind, m: usize, j: usize) -> (i32, i32) {
    let r_i32 = i32::try_from(kind.outer_ring()).unwrap_or(0);
    let ji = i32::try_from(j).unwrap_or(0);
    let c0 = CORNER_DIRS[m];
    let c1 = CORNER_DIRS[(m + 1) % 6];
    (
        (r_i32 - ji) * c0.0 + ji * c1.0,
        (r_i32 - ji) * c0.1 + ji * c1.1,
    )
}

/// Returns the outermost pin axial coordinate facing hex corner `m` (ring `R - 1` when truncated).
fn cutout_corner_pin_coord(kind: CutoutKind, m: usize) -> (i32, i32) {
    let r_i32 = i32::try_from(kind.outer_ring()).unwrap_or(0);
    let rm = if kind.truncate_corners() {
        r_i32 - 1
    } else {
        r_i32
    };
    let cm = CORNER_DIRS[m];
    (rm * cm.0, rm * cm.1)
}

/// Midpoint of the corner-facing pin edge where adjacent rim corner polygons meet along ray `m`.
fn cutout_corner_ray_mid(
    kind: CutoutKind,
    pin_map: &PinLatticeGrid,
    m: usize,
) -> Result<[f64; 2], MeshError> {
    let s_pin = kind.pin_pitch_cm() / 3.0_f64.sqrt();
    let (_, cp_xy) = pin_map.require(cutout_corner_pin_coord(kind, m))?;
    Ok(mid2(
        pin_poly_vertex(cp_xy, s_pin, (m + 5) % 6),
        pin_poly_vertex(cp_xy, s_pin, m),
    ))
}

/// Fills `poly` and `chain` with one CCW rim polygon along flat `m` and returns the
/// coupled pin cell index (supports both full-ring and corner-truncated families).
fn fill_rim_slot_polygon(
    kind: CutoutKind,
    pin_map: &PinLatticeGrid,
    m: usize,
    slot: usize,
    (v0, v1, m_start, m_end): ([f64; 2], [f64; 2], [f64; 2], [f64; 2]),
    (w_pts, u_pts): (&[[f64; 2]], &[[f64; 2]]),
    (poly, chain): (&mut Vec<[f64; 2]>, &mut Vec<[f64; 2]>),
) -> Result<usize, MeshError> {
    poly.clear();
    chain.clear();
    let r_outer = kind.outer_ring();
    let s_pin = kind.pin_pitch_cm() / 3.0_f64.sqrt();
    if !kind.truncate_corners() {
        let (pid, pxy) = pin_map.require(cutout_g_coord(kind, m, slot))?;
        let peak = pin_poly_vertex(pxy, s_pin, m);
        if slot == 0 {
            poly.extend_from_slice(&[m_start, v0, u_pts[0], w_pts[0], peak]);
            chain.extend_from_slice(&[m_start, peak, w_pts[0]]);
        } else if slot == r_outer {
            poly.extend_from_slice(&[
                w_pts[r_outer - 1],
                u_pts[r_outer - 1],
                v1,
                m_end,
                peak,
            ]);
            chain.extend_from_slice(&[w_pts[r_outer - 1], peak, m_end]);
        } else {
            poly.extend_from_slice(&[
                w_pts[slot - 1],
                u_pts[slot - 1],
                u_pts[slot],
                w_pts[slot],
                peak,
            ]);
            chain.extend_from_slice(&[w_pts[slot - 1], peak, w_pts[slot]]);
        }
        return Ok(pid);
    }
    if slot == 0 {
        let (pid, _) = pin_map.require(cutout_corner_pin_coord(kind, m))?;
        poly.extend_from_slice(&[m_start, v0, u_pts[0], w_pts[0]]);
        chain.extend_from_slice(&[m_start, w_pts[0]]);
        return Ok(pid);
    }
    if slot == r_outer {
        let (pid, _) = pin_map.require(cutout_corner_pin_coord(kind, (m + 1) % 6))?;
        poly.extend_from_slice(&[w_pts[r_outer - 1], u_pts[r_outer - 1], v1, m_end]);
        chain.extend_from_slice(&[w_pts[r_outer - 1], m_end]);
        return Ok(pid);
    }
    let (pid, pxy) = pin_map.require(cutout_g_coord(kind, m, slot))?;
    let peak = pin_poly_vertex(pxy, s_pin, m);
    poly.extend_from_slice(&[w_pts[slot - 1], u_pts[slot - 1], u_pts[slot], w_pts[slot]]);
    chain.push(w_pts[slot - 1]);
    // Extra corner-pin vertices `ab`/`ba` close the notch left by the truncated ring-R corner pin.
    if slot == r_outer - 1 {
        let ab = pin_poly_vertex(pxy, s_pin, (m + 1) % 6);
        poly.push(ab);
    }
    poly.push(peak);
    if slot == 1 {
        let ba = pin_poly_vertex(pxy, s_pin, (m + 5) % 6);
        poly.push(ba);
        chain.push(ba);
    }
    chain.push(peak);
    if slot == r_outer - 1 {
        let ab = pin_poly_vertex(pxy, s_pin, (m + 1) % 6);
        chain.push(ab);
    }
    chain.push(w_pts[slot]);
    Ok(pid)
}

/// Creates an interior face between a pin cell and its adjacent rim cell using the length-weighted
/// centroid of the piecewise-linear `pin_chain` interface and distances projected onto `pin -> rim`.
fn push_pin_rim_face(
    sa_idx: usize,
    coupled_pin: usize,
    rim_id: usize,
    cen: [f64; 2],
    pin_chain: &[[f64; 2]],
    ctx: &mut CutoutBuildCtx<'_>,
) -> Result<(), MeshError> {
    let c_pin = [ctx.centroids[coupled_pin][0], ctx.centroids[coupled_pin][1]];
    let (mut iface_len, mut iface_cen) = (0.0_f64, [0.0_f64; 2]);
    for seg in pin_chain.windows(2) {
        let l = dist2(seg[0], seg[1]);
        let sm = mid2(seg[0], seg[1]);
        iface_len += l;
        iface_cen[0] += l * sm[0];
        iface_cen[1] += l * sm[1];
    }
    iface_cen[0] /= iface_len;
    iface_cen[1] /= iface_len;
    let dir_vec = sub2(cen, c_pin);
    let unit_dir = scale2(1.0 / dir_vec[0].hypot(dir_vec[1]), dir_vec);
    let d_pin = dot2(sub2(iface_cen, c_pin), unit_dir);
    let d_rim = dot2(sub2(cen, iface_cen), unit_dir);
    if d_pin <= 1.0e-6 || d_rim <= 1.0e-6 {
        return Err(MeshError::InvalidGeometry(format!(
            "cutout SA {sa_idx} pin-rim distance invalid (d_pin={d_pin}, d_rim={d_rim})"
        )));
    }
    ctx.faces.push(FaceDescriptor {
        owner: coupled_pin,
        kind: FaceKind::Interior {
            neighbor: rim_id,
            d_neighbor_cm: d_rim,
        },
        area_cm2: iface_len,
        d_owner_cm: d_pin,
        center_cm: [iface_cen[0], iface_cen[1], 0.0],
    });
    Ok(())
}

/// Projects inner pin-corner dividers onto outer flat `m`, validates flat ticks, emits `R + 1`
/// rim polygons, and adds pin-to-rim plus `R` rim-to-rim divider faces.
#[allow(
    clippy::too_many_arguments,
    reason = "single-flat rim builder populates flat edges, ticks, and pin-rim/rim-rim couplings"
)]
fn build_flat_rim_cells(
    fc: &RimFlatCtx<'_>,
    m: usize,
    rim_cells: &mut [usize; 12],
    rim_cens: &mut [[f64; 2]; 12],
    acc: &mut AssemblyGeomAcc,
    rim_total_area: &mut f64,
    ctx: &mut CutoutBuildCtx<'_>,
) -> Result<(), MeshError> {
    let sqrt3 = 3.0_f64.sqrt();
    let side = fc.pitch_cm / sqrt3;
    let r_outer = fc.kind.outer_ring();
    let s_pin = fc.kind.pin_pitch_cm() / sqrt3;
    let v0 = fc.corners[m];
    let v1 = fc.corners[(m + 1) % 6];
    let nm = pin_corner_unit(m);
    // CCW unit tangent running along flat `m` from `v0` to `v1`.
    let tm = [-nm[1], nm[0]];
    let m_start = cutout_corner_ray_mid(fc.kind, fc.pin_map, m)?;
    let m_end = cutout_corner_ray_mid(fc.kind, fc.pin_map, (m + 1) % 6)?;

    let mut w_pts = Vec::with_capacity(r_outer);
    for j in 0..r_outer {
        let w = if fc.kind.truncate_corners() && j == 0 {
            let (_, cp_xy) = fc.pin_map.require(cutout_corner_pin_coord(fc.kind, m))?;
            pin_poly_vertex(cp_xy, s_pin, m)
        } else if fc.kind.truncate_corners() && j == r_outer - 1 {
            let (_, cp_xy) = fc
                .pin_map
                .require(cutout_corner_pin_coord(fc.kind, (m + 1) % 6))?;
            pin_poly_vertex(cp_xy, s_pin, m)
        } else {
            let (_, pj_xy) = fc.pin_map.require(cutout_g_coord(fc.kind, m, j))?;
            pin_poly_vertex(pj_xy, s_pin, (m + 1) % 6)
        };
        w_pts.push(w);
    }

    let mut u_pts = Vec::with_capacity(r_outer);
    let mut ticks = Vec::with_capacity(r_outer + 2);
    ticks.push(0_u64);
    for &w in &w_pts {
        let tick = tick_from_proj(w, v0, tm, side)?;
        u_pts.push(add2(v0, scale2(dot2(sub2(w, v0), tm), tm)));
        ticks.push(tick);
    }
    ticks.push(TICK_SCALE_U64);
    if !validate_flat_ticks(&ticks, TICK_SCALE_U64) {
        return Err(MeshError::InvalidGeometry(format!(
            "cutout SA {} flat {m} ticks failed validate_flat_ticks check",
            fc.sa_idx
        )));
    }

    let mut poly = Vec::with_capacity(8);
    let mut pin_chain = Vec::with_capacity(6);
    for slot in 0..=r_outer {
        let coupled_pin = fill_rim_slot_polygon(
            fc.kind,
            fc.pin_map,
            m,
            slot,
            (v0, v1, m_start, m_end),
            (&w_pts, &u_pts),
            (&mut poly, &mut pin_chain),
        )?;
        let (area, cen) = polygon_area_centroid(&poly)?;
        *rim_total_area += area;
        let rim_id = push_cell_polygon(
            ctx,
            &poly,
            fc.reg,
            area,
            cen,
            CutoutCellRole::Rim {
                sa_idx: fc.sa_idx,
                flat: m,
                slot,
                kind: fc.kind,
            },
        )?;
        rim_cells[slot] = rim_id;
        rim_cens[slot] = cen;
        acc.cells[m].push(rim_id);

        let d_flat = dot2(sub2(v0, cen), nm);
        if !d_flat.is_finite() || d_flat <= 1.0e-6 {
            return Err(MeshError::InvalidGeometry(format!(
                "cutout SA {} flat {m} slot {slot} d_flat={d_flat} non-positive",
                fc.sa_idx
            )));
        }
        acc.d_own[m].push(d_flat);
        push_pin_rim_face(fc.sa_idx, coupled_pin, rim_id, cen, &pin_chain, ctx)?;
    }

    for j in 0..r_outer {
        let xf = mid2(w_pts[j], u_pts[j]);
        let area = dist2(w_pts[j], u_pts[j]);
        let d_a = dot2(sub2(xf, rim_cens[j]), tm);
        let d_b = dot2(sub2(rim_cens[j + 1], xf), tm);
        if area <= 1.0e-6 || d_a <= 1.0e-6 || d_b <= 1.0e-6 {
            return Err(MeshError::InvalidGeometry(format!(
                "cutout SA {} flat {m} rim divider invalid",
                fc.sa_idx
            )));
        }
        ctx.faces.push(FaceDescriptor {
            owner: rim_cells[j],
            kind: FaceKind::Interior {
                neighbor: rim_cells[j + 1],
                d_neighbor_cm: d_b,
            },
            area_cm2: area,
            d_owner_cm: d_a,
            center_cm: [xf[0], xf[1], 0.0],
        });
    }

    acc.ticks[m] = ticks;
    Ok(())
}

/// Builds one explicit-pin cutout assembly (Voronoi pin lattice, 6 flats of rim polygons, and
/// 6 radial corner rim seams) and verifies area conservation to `1e-11` relative tolerance.
fn build_cutout_sa(
    sa_idx: usize,
    coord: AxialCoord,
    center: [f64; 2],
    pitch_cm: f64,
    kind: CutoutKind,
    reg: usize,
    ctx: &mut CutoutBuildCtx<'_>,
) -> Result<(AssemblyGeomAcc, CutoutSaInfo), MeshError> {
    let sqrt3 = 3.0_f64.sqrt();
    let side = pitch_cm / sqrt3;
    let cell_2d_start = ctx.volumes.len();
    let (pin_map, pin_area) =
        build_pin_lattice_for_sa(sa_idx, center, pitch_cm, kind, reg, ctx)?;
    let r_outer = kind.outer_ring();
    let corners: [[f64; 2]; 6] =
        std::array::from_fn(|m| add2(center, scale2(side, hex_corner_unit(m))));

    let mut rim_cells_by_flat: [[usize; 12]; 6] = [[0; 12]; 6];
    let mut rim_cen_by_flat: [[[f64; 2]; 12]; 6] = [[[0.0; 2]; 12]; 6];
    let mut acc = AssemblyGeomAcc {
        cells: std::array::from_fn(|_| Vec::new()),
        ticks: std::array::from_fn(|_| Vec::new()),
        d_own: std::array::from_fn(|_| Vec::new()),
    };
    let mut rim_total_area = 0.0_f64;
    let fc = RimFlatCtx {
        sa_idx,
        pitch_cm,
        kind,
        reg,
        corners: &corners,
        pin_map: &pin_map,
    };

    for m in 0..6 {
        build_flat_rim_cells(
            &fc,
            m,
            &mut rim_cells_by_flat[m],
            &mut rim_cen_by_flat[m],
            &mut acc,
            &mut rim_total_area,
            ctx,
        )?;
    }

    for (m, &v_pt) in corners.iter().enumerate() {
        let prev = (m + 5) % 6;
        let c_a = rim_cells_by_flat[prev][r_outer];
        let c_b = rim_cells_by_flat[m][0];
        let cen_a = rim_cen_by_flat[prev][r_outer];
        let cen_b = rim_cen_by_flat[m][0];
        let m_pt = cutout_corner_ray_mid(kind, &pin_map, m)?;
        let ray = sub2(v_pt, m_pt);
        let area = ray[0].hypot(ray[1]);
        let perp = [-ray[1] / area, ray[0] / area];
        let xf = mid2(m_pt, v_pt);
        let d_a = dot2(sub2(xf, cen_a), perp);
        let d_b = dot2(sub2(cen_b, xf), perp);
        if area <= 1.0e-6 || d_a <= 1.0e-6 || d_b <= 1.0e-6 {
            return Err(MeshError::InvalidGeometry(format!(
                "cutout SA {sa_idx} corner {m} rim seam invalid (area={area}, d_a={d_a}, d_b={d_b})"
            )));
        }
        let (owner, neighbor, d_own, d_nei) = if c_a < c_b {
            (c_a, c_b, d_a, d_b)
        } else {
            (c_b, c_a, d_b, d_a)
        };
        ctx.faces.push(FaceDescriptor {
            owner,
            kind: FaceKind::Interior {
                neighbor,
                d_neighbor_cm: d_nei,
            },
            area_cm2: area,
            d_owner_cm: d_own,
            center_cm: [xf[0], xf[1], 0.0],
        });
    }

    let sa_area = 0.5 * sqrt3 * pitch_cm * pitch_cm;
    let rel_area_err =
        ((usize_to_f64(kind.n_pins()) * pin_area + rim_total_area) - sa_area).abs()
            / sa_area;
    if rel_area_err > 1.0e-11 {
        return Err(MeshError::InvalidGeometry(format!(
            "cutout SA {sa_idx} failed area conservation (rel_err={rel_area_err:.3e})"
        )));
    }

    let info = CutoutSaInfo {
        sa_idx,
        coord,
        kind,
        cell_2d_start,
        n_pins: kind.n_pins(),
        n_rim: kind.n_rim(),
        pin_area_cm2: pin_area,
        rim_total_area_cm2: rim_total_area,
    };
    Ok((acc, info))
}

/// 2D hybrid hexagonal mesh combining homogenized background assemblies (`Hex1` or `Tri(1)`)
/// with conformal explicit pin+rim cutout assemblies ([`CutoutKind`]).
#[derive(Clone, Debug, PartialEq)]
pub struct PinCutoutHex2dMesh {
    coords: Vec<AxialCoord>,
    bg_subdivision: HexSubdivision,
    cold_pitch_cm: f64,
    pitch_cm: f64,
    axial_buckling_sq: Option<f64>,
    cutout_infos: Vec<CutoutSaInfo>,
    sa_2d_indptr: Vec<usize>,
    sa_to_cutout: Vec<Option<usize>>,
    cell_roles: Vec<CutoutCellRole>,
    regions: Vec<usize>,
    cold_points_2d: Vec<[f64; 2]>,
    points_2d: Vec<[f64; 2]>,
    cell_vert_offsets: Vec<u32>,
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
}

/// Conformally stitches adjacent assembly flats using Creusot-verified `overlay_flat_intervals`
/// and emits exterior boundary faces for unmatched outer flats.
fn stitch_assembly_flats(
    coords: &[AxialCoord],
    coord_to_sa: &[((i32, i32), usize)],
    sa_accs: &[AssemblyGeomAcc],
    pitch_cm: f64,
    default_bc: &BoundaryCond,
    faces: &mut Vec<FaceDescriptor>,
) -> Result<(), MeshError> {
    let side = pitch_cm / 3.0_f64.sqrt();
    // Reuse scratch buffers across every shared flat instead of allocating per interface.
    let mut ticks_b_rev = Vec::new();
    let mut cells_b_rev = Vec::new();
    let mut d_b_rev = Vec::new();
    let mut oa = Vec::new();
    let mut ob = Vec::new();
    let mut olo = Vec::new();
    let mut ohi = Vec::new();
    for (sa_a, &coord_a) in coords.iter().enumerate() {
        let center_a = assembly_center_xy(coord_a, pitch_cm);
        let corners_a: [[f64; 2]; 6] =
            std::array::from_fn(|m| add2(center_a, scale2(side, hex_corner_unit(m))));
        for m in 0..6 {
            let v0 = corners_a[m];
            let v1 = corners_a[(m + 1) % 6];
            let nbr_coord = (coord_a.q + CORNER_DIRS[m].0, coord_a.r + CORNER_DIRS[m].1);
            let ticks_a = &sa_accs[sa_a].ticks[m];
            let cells_a = &sa_accs[sa_a].cells[m];
            let d_a = &sa_accs[sa_a].d_own[m];
            let ka = cells_a.len();

            if let Ok(pos) = coord_to_sa.binary_search_by_key(&nbr_coord, |&(c, _)| c) {
                let sa_b = coord_to_sa[pos].1;
                if sa_a < sa_b {
                    let mb = (m + 3) % 6;
                    let ticks_b_fwd = &sa_accs[sa_b].ticks[mb];
                    let kb = ticks_b_fwd.len() - 1;
                    // Adjacent assemblies traverse their shared flat in opposite CCW directions,
                    // so reverse `sa_b`'s ticks (`TICK_SCALE_U64 - t`), cells, and distances.
                    ticks_b_rev.clear();
                    ticks_b_rev
                        .extend(ticks_b_fwd.iter().rev().map(|&t| TICK_SCALE_U64 - t));
                    cells_b_rev.clear();
                    cells_b_rev.extend(sa_accs[sa_b].cells[mb].iter().copied().rev());
                    d_b_rev.clear();
                    d_b_rev.extend(sa_accs[sa_b].d_own[mb].iter().copied().rev());

                    let cap = ka + kb;
                    oa.resize(cap, 0);
                    ob.resize(cap, 0);
                    olo.resize(cap, 0);
                    ohi.resize(cap, 0);
                    let count = overlay_flat_intervals(
                        ticks_a,
                        &ticks_b_rev,
                        TICK_SCALE_U64,
                        &mut oa,
                        &mut ob,
                        &mut olo,
                        &mut ohi,
                    )
                    .ok_or_else(|| {
                        MeshError::InvalidGeometry(
                            "overlay_flat_intervals failed on shared assembly flat"
                                .to_string(),
                        )
                    })?;
                    for k in 0..count {
                        let ca = cells_a[oa[k]];
                        let cb = cells_b_rev[ob[k]];
                        let da = d_a[oa[k]];
                        let db = d_b_rev[ob[k]];
                        let frac_len = u64_to_f64_ratio(ohi[k] - olo[k]);
                        let frac_mid = 0.5 * u64_to_f64_ratio(olo[k] + ohi[k]);
                        let center_pt = [
                            v0[0] + frac_mid * (v1[0] - v0[0]),
                            v0[1] + frac_mid * (v1[1] - v0[1]),
                            0.0,
                        ];
                        let (owner, neighbor, d_own, d_nei) = if ca < cb {
                            (ca, cb, da, db)
                        } else {
                            (cb, ca, db, da)
                        };
                        faces.push(FaceDescriptor {
                            owner,
                            kind: FaceKind::Interior {
                                neighbor,
                                d_neighbor_cm: d_nei,
                            },
                            area_cm2: side * frac_len,
                            d_owner_cm: d_own,
                            center_cm: center_pt,
                        });
                    }
                }
            } else {
                for k in 0..ka {
                    let frac_len = u64_to_f64_ratio(ticks_a[k + 1] - ticks_a[k]);
                    let frac_mid = 0.5 * u64_to_f64_ratio(ticks_a[k] + ticks_a[k + 1]);
                    let center_pt = [
                        v0[0] + frac_mid * (v1[0] - v0[0]),
                        v0[1] + frac_mid * (v1[1] - v0[1]),
                        0.0,
                    ];
                    faces.push(FaceDescriptor {
                        owner: cells_a[k],
                        kind: FaceKind::Boundary(default_bc.clone()),
                        area_cm2: side * frac_len,
                        d_owner_cm: d_a[k],
                        center_cm: center_pt,
                    });
                }
            }
        }
    }
    Ok(())
}

/// Parsed `(sorted coord_to_sa_idx, per_sa_cutout_kind)` returned by [`validate_cutout_2d_inputs`].
type CutoutInputsParsed = (Vec<((i32, i32), usize)>, Vec<Option<CutoutKind>>);

/// Validates `PinCutoutHex2dMesh` inputs, rejects duplicate coords/cutouts, and builds lookup maps.
fn validate_cutout_2d_inputs(
    coords: &[AxialCoord],
    hex_regions: &[usize],
    pitch_cm: f64,
    cutouts: &[(usize, CutoutKind)],
    axial_buckling_sq: Option<f64>,
) -> Result<CutoutInputsParsed, MeshError> {
    if coords.is_empty() || coords.len() != hex_regions.len() {
        return Err(MeshError::InvalidGeometry(
            "PinCutoutHex2dMesh coords and hex_regions must be non-empty and equal length"
                .to_string(),
        ));
    }
    if !pitch_cm.is_finite() || pitch_cm <= 0.0 {
        return Err(MeshError::InvalidGeometry(format!(
            "invalid pitch_cm={pitch_cm}"
        )));
    }
    if let Some(bz2) = axial_buckling_sq
        && (!bz2.is_finite() || bz2 < 0.0)
    {
        return Err(MeshError::InvalidGeometry(format!(
            "invalid axial_buckling_sq={bz2}"
        )));
    }
    let n_sa = coords.len();
    let mut coord_to_sa: Vec<((i32, i32), usize)> = Vec::with_capacity(n_sa);
    for (idx, &c) in coords.iter().enumerate() {
        coord_to_sa.push(((c.q, c.r), idx));
    }
    coord_to_sa.sort_unstable_by_key(|&(c, _)| c);
    if let Some(dup) = coord_to_sa.windows(2).find(|w| w[0].0 == w[1].0) {
        return Err(MeshError::InvalidGeometry(format!(
            "duplicate assembly coord ({}, {})",
            dup[0].0.0, dup[0].0.1
        )));
    }
    let mut cutout_map = vec![None; n_sa];
    for &(sa_idx, kind) in cutouts {
        if sa_idx >= n_sa {
            return Err(MeshError::InvalidGeometry(format!(
                "cutout sa_idx={sa_idx} >= n_sa ({n_sa})"
            )));
        }
        if cutout_map[sa_idx].replace(kind).is_some() {
            return Err(MeshError::InvalidGeometry(format!(
                "duplicate cutout specification for sa_idx={sa_idx}"
            )));
        }
    }
    Ok((coord_to_sa, cutout_map))
}

/// Captures cold-state face geometry snapshots in one linear pass for idempotent thermal scaling.
#[allow(
    clippy::type_complexity,
    reason = "internal 4-tuple mirrors cold_face_* fields of PinCutoutHex2dMesh"
)]
fn snapshot_cold_faces(
    faces: &[FaceDescriptor],
) -> (Vec<f64>, Vec<f64>, Vec<Option<f64>>, Vec<[f64; 3]>) {
    let mut areas = Vec::with_capacity(faces.len());
    let mut d_owner = Vec::with_capacity(faces.len());
    let mut d_neighbor = Vec::with_capacity(faces.len());
    let mut centers = Vec::with_capacity(faces.len());
    for f in faces {
        areas.push(f.area_cm2);
        d_owner.push(f.d_owner_cm);
        d_neighbor.push(match f.kind {
            FaceKind::Interior { d_neighbor_cm, .. } => Some(d_neighbor_cm),
            FaceKind::Boundary(_) => None,
        });
        centers.push(f.center_cm);
    }
    (areas, d_owner, d_neighbor, centers)
}

impl PinCutoutHex2dMesh {
    /// Builds a conformal 2D hybrid mesh with explicit pin+rim cutouts at `cutouts`.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` if coordinates duplicate, background subdivision exceeds
    /// `Tri(1)`, cutout indices conflict, or any geometric/topological invariant fails.
    #[allow(
        clippy::needless_pass_by_value,
        reason = "ergonomic constructor matches Hex2dMesh::new"
    )]
    pub fn new(
        coords: &[AxialCoord],
        hex_regions: &[usize],
        pitch_cm: f64,
        bg_subdivision: HexSubdivision,
        cutouts: &[(usize, CutoutKind)],
        axial_buckling_sq: Option<f64>,
        default_bc: BoundaryCond,
    ) -> Result<Self, MeshError> {
        let (coord_to_sa, cutout_map) = validate_cutout_2d_inputs(
            coords,
            hex_regions,
            pitch_cm,
            cutouts,
            axial_buckling_sq,
        )?;
        let n_sa = coords.len();
        let bg_cells_per_sa = match bg_subdivision {
            HexSubdivision::Tri(1) => 6_usize,
            HexSubdivision::Hex1 | HexSubdivision::Tri(_) => 1_usize,
        };
        let est_cells: usize = cutout_map
            .iter()
            .map(|opt| opt.map_or(bg_cells_per_sa, CutoutKind::n_cells))
            .sum();
        let mut pt_map: FastMap<(i64, i64), u32> = new_fast_map(est_cells * 3);
        let mut points_2d = Vec::with_capacity(est_cells * 3);
        let mut cell_vert_offsets = Vec::with_capacity(est_cells + 1);
        cell_vert_offsets.push(0_u32);
        let mut cell_vertices = Vec::with_capacity(est_cells * 6);
        let mut regions = Vec::with_capacity(est_cells);
        let mut volumes = Vec::with_capacity(est_cells);
        let mut centroids = Vec::with_capacity(est_cells);
        let mut cell_roles = Vec::with_capacity(est_cells);
        let mut faces = Vec::with_capacity(est_cells * 3);
        let mut ctx = CutoutBuildCtx {
            pt_map: &mut pt_map,
            points_2d: &mut points_2d,
            cell_vert_offsets: &mut cell_vert_offsets,
            cell_vertices: &mut cell_vertices,
            regions: &mut regions,
            volumes: &mut volumes,
            centroids: &mut centroids,
            roles: &mut cell_roles,
            faces: &mut faces,
        };
        let mut sa_2d_indptr = Vec::with_capacity(n_sa + 1);
        sa_2d_indptr.push(0_usize);
        let mut sa_accs = Vec::with_capacity(n_sa);
        let mut cutout_infos = Vec::with_capacity(cutouts.len());
        let mut sa_to_cutout = vec![None; n_sa];

        for (sa_idx, &coord) in coords.iter().enumerate() {
            let center = assembly_center_xy(coord, pitch_cm);
            let reg = hex_regions[sa_idx];
            let acc = if let Some(kind) = cutout_map[sa_idx] {
                let (acc, info) = build_cutout_sa(
                    sa_idx, coord, center, pitch_cm, kind, reg, &mut ctx,
                )?;
                sa_to_cutout[sa_idx] = Some(cutout_infos.len());
                cutout_infos.push(info);
                acc
            } else {
                build_background_sa(
                    sa_idx,
                    center,
                    pitch_cm,
                    reg,
                    bg_subdivision,
                    &mut ctx,
                )?
            };
            sa_2d_indptr.push(ctx.volumes.len());
            sa_accs.push(acc);
        }

        stitch_assembly_flats(
            coords,
            &coord_to_sa,
            &sa_accs,
            pitch_cm,
            &default_bc,
            &mut faces,
        )?;
        // Drop construction-only maps before cloning immutable cold geometry.
        drop(pt_map);
        drop(sa_accs);
        drop(coord_to_sa);
        drop(cutout_map);
        points_2d.shrink_to_fit();
        cell_vertices.shrink_to_fit();
        faces.shrink_to_fit();

        let n2d = volumes.len();
        if !validate_node_indptr(n2d, n_sa, &sa_2d_indptr) {
            return Err(MeshError::InvalidGeometry(
                "PinCutoutHex2dMesh assembly partition failed validate_node_indptr"
                    .to_string(),
            ));
        }

        let (cold_face_areas, cold_face_d_owner, cold_face_d_neighbor, cold_face_centers) =
            snapshot_cold_faces(&faces);

        let mesh = Self {
            coords: coords.to_vec(),
            bg_subdivision,
            cold_pitch_cm: pitch_cm,
            pitch_cm,
            axial_buckling_sq,
            cutout_infos,
            sa_2d_indptr,
            sa_to_cutout,
            cell_roles,
            regions,
            cold_points_2d: points_2d.clone(),
            points_2d,
            cell_vert_offsets,
            cell_vertices,
            cold_volumes: volumes.clone(),
            volumes,
            cold_centroids: centroids.clone(),
            centroids,
            faces,
            cold_face_areas,
            cold_face_d_owner,
            cold_face_d_neighbor,
            cold_face_centers,
        };
        mesh.validate_topology()?;
        Ok(mesh)
    }

    /// Number of hexagonal assemblies in the core (e.g. `919` for an `R = 17` core).
    #[must_use]
    pub fn n_assemblies(&self) -> usize {
        self.coords.len()
    }

    /// Input assembly lattice coordinates `(q, r)`.
    #[must_use]
    pub fn coords(&self) -> &[AxialCoord] {
        &self.coords
    }

    /// Homogenized background assembly subdivision (`Hex1` or `Tri(1)`).
    #[must_use]
    pub fn bg_subdivision(&self) -> HexSubdivision {
        self.bg_subdivision
    }

    /// Current flat-to-flat assembly pitch `[cm]`.
    #[must_use]
    pub fn pitch_cm(&self) -> f64 {
        self.pitch_cm
    }

    /// Metadata of all pin-resolved cutout assemblies in construction order.
    #[must_use]
    pub fn cutout_infos(&self) -> &[CutoutSaInfo] {
        &self.cutout_infos
    }

    /// CSR offsets partitioning `0..num_cells()` by assembly `0..n_assemblies()`.
    #[must_use]
    pub fn sa_2d_indptr(&self) -> &[usize] {
        &self.sa_2d_indptr
    }

    /// Cutout metadata lookup for assembly `sa_idx`, or `None` if homogenized.
    #[must_use]
    pub fn cutout_for_sa(&self, sa_idx: usize) -> Option<&CutoutSaInfo> {
        let pos = (*self.sa_to_cutout.get(sa_idx)?)?;
        self.cutout_infos.get(pos)
    }

    /// Per-2D-cell role (`BackgroundHomog`, `Pin`, or `Rim`).
    #[must_use]
    pub fn cell_roles(&self) -> &[CutoutCellRole] {
        &self.cell_roles
    }

    /// Unique 2D vertex coordinates `(x, y)` `[cm]`.
    #[must_use]
    pub fn points_2d(&self) -> &[[f64; 2]] {
        &self.points_2d
    }

    /// CSR offsets into [`Self::cell_vertices`] (`len == num_cells() + 1`).
    #[must_use]
    pub fn cell_vert_offsets(&self) -> &[u32] {
        &self.cell_vert_offsets
    }

    /// Flattened 2D polygon vertex indices.
    #[must_use]
    pub fn cell_vertices(&self) -> &[u32] {
        &self.cell_vertices
    }

    /// Extracts an axis-aligned subset of 2D cells matching `predicate` into a contiguous
    /// mixed-polygon mesh `(points_2d, cell_vert_offsets, cell_vertices, orig_cell_indices)` for
    /// zoomed SVG visualization (`atome-viz`).
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` on `u32` vertex overflow.
    pub fn extract_cell_subset_polygons(
        &self,
        mut predicate: impl FnMut(usize) -> bool,
    ) -> Result<PolygonSubset2d, MeshError> {
        let mut pt_remap = vec![u32::MAX; self.points_2d.len()];
        let mut out_pts = Vec::new();
        let mut offsets = vec![0_u32];
        let mut verts = Vec::new();
        let mut orig_cells = Vec::new();
        for c in 0..self.num_cells() {
            if !predicate(c) {
                continue;
            }
            orig_cells.push(c);
            let s = u32_to_usize(self.cell_vert_offsets[c]);
            let e = u32_to_usize(self.cell_vert_offsets[c + 1]);
            for &old_v in &self.cell_vertices[s..e] {
                let old_idx = u32_to_usize(old_v);
                let new_v = if pt_remap[old_idx] == u32::MAX {
                    let nv = u32::try_from(out_pts.len()).map_err(|_| {
                        MeshError::InvalidGeometry(
                            "subset polygon vertex overflow".to_string(),
                        )
                    })?;
                    out_pts.push(self.points_2d[old_idx]);
                    pt_remap[old_idx] = nv;
                    nv
                } else {
                    pt_remap[old_idx]
                };
                verts.push(new_v);
            }
            offsets.push(usize_to_u32(verts.len())?);
        }
        Ok((out_pts, offsets, verts, orig_cells))
    }

    /// Pre-flight read-only validation of planar radial expansion (zero allocations).
    fn validate_expansion(
        &self,
        eps_r: f64,
        eps_z: &[f64],
    ) -> Result<PlanarExpansionBounds, MeshError> {
        validate_planar_expansion(
            "PinCutoutHex2dMesh",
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

/// Converts a dimensionless flat tick span back to a fraction in `[0.0, 1.0]`.
#[allow(
    clippy::as_conversions,
    clippy::cast_precision_loss,
    reason = "dimensionless tick deltas <= 1e12 convert cleanly to f64 with full IEEE-754 precision"
)]
#[inline]
fn u64_to_f64_ratio(ticks: u64) -> f64 {
    (ticks as f64) / TICK_SCALE_F64
}

impl GeometryEngine for PinCutoutHex2dMesh {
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
        let cell_types = vec![7_u8; n_cells];
        for c in 0..n_cells {
            let s = u32_to_usize(self.cell_vert_offsets[c]);
            let e = u32_to_usize(self.cell_vert_offsets[c + 1]);
            connectivity.extend_from_slice(&self.cell_vertices[s..e]);
            offsets.push(usize_to_u32(connectivity.len()).unwrap_or(u32::MAX));
        }
        VtkGeometryData {
            points,
            connectivity,
            offsets,
            cell_types,
        }
    }
}

/// Extruded 3D conformal pin-cutout Hex-Z mesh combining [`PinCutoutHex2dMesh`] with `z_edges`.
#[derive(Clone, Debug, PartialEq)]
pub struct PinCutoutHexZMesh {
    base_2d: PinCutoutHex2dMesh,
    cold_z_edges: Vec<f64>,
    z_edges: Vec<f64>,
    regions: Vec<usize>,
    volumes: Vec<f64>,
    centroids: Vec<[f64; 3]>,
    faces: Vec<FaceDescriptor>,
    n_lateral_faces_per_layer: usize,
}

impl PinCutoutHexZMesh {
    /// Builds a 3D extruded hybrid pin-cutout Hex-Z mesh across `z_edges`.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` if `z_edges` is invalid, `cell_regions_3d` has wrong
    /// length, or face-graph topology validation fails.
    #[allow(
        clippy::needless_pass_by_value,
        reason = "ergonomic constructor matches HexZMesh::new"
    )]
    pub fn new(
        base_2d: PinCutoutHex2dMesh,
        z_edges: Vec<f64>,
        cell_regions_3d: Option<Vec<usize>>,
        axial_bc: BoundaryCond,
    ) -> Result<Self, MeshError> {
        let nz = validate_extruded_z_edges(&z_edges)?;
        let regions = resolve_extruded_regions(
            "PinCutoutHexZMesh",
            base_2d.cell_regions(),
            nz,
            cell_regions_3d,
            MeshError::Cutout,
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

    /// Underlying 2D hybrid cutout mesh.
    #[must_use]
    pub fn base_2d(&self) -> &PinCutoutHex2dMesh {
        &self.base_2d
    }

    /// Number of axial layers `N_z`.
    #[must_use]
    pub fn nz(&self) -> usize {
        self.z_edges.len() - 1
    }

    /// Axial layer edge coordinates `[cm]` (`len == nz() + 1`).
    #[must_use]
    pub fn z_edges(&self) -> &[f64] {
        &self.z_edges
    }

    /// Builds the assembly-level variable-partition CSR offsets `node_indptr` (`len = n_sa * nz + 1`)
    /// validated by `atome_kernel::aggregate` for coarse-mesh acceleration over `PinCutoutHexZMesh`.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` if any partition invariant fails.
    pub fn sa_assembly_partition_3d(&self) -> Result<(usize, Vec<usize>), MeshError> {
        let nz = self.nz();
        let n_sa = self.base_2d.n_assemblies();
        let n2d = self.base_2d.num_cells();
        let n_nodes = n_sa * nz;
        let sa_2d = self.base_2d.sa_2d_indptr();
        let mut indptr = Vec::with_capacity(n_nodes + 1);
        indptr.push(0_usize);
        for iz in 0..nz {
            let base = iz * n2d;
            for sa in 0..n_sa {
                indptr.push(base + sa_2d[sa + 1]);
            }
        }
        let total = self.num_cells();
        if !validate_node_indptr(total, n_nodes, &indptr) {
            return Err(MeshError::InvalidGeometry(
                "3D assembly partition failed validate_node_indptr".to_string(),
            ));
        }
        let mut c2n = vec![0_usize; total];
        if !build_cell_to_node(total, n_nodes, &indptr, &mut c2n) {
            return Err(MeshError::InvalidGeometry(
                "3D build_cell_to_node partition check failed".to_string(),
            ));
        }
        Ok((n_nodes, indptr))
    }

    /// Checked 3D cell range `(start, end)` for assembly `sa_idx` in axial `layer`.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` on out-of-range layer/SA index or overflow.
    pub fn sa_cell_range_3d(
        &self,
        layer: usize,
        sa_idx: usize,
    ) -> Result<(usize, usize), MeshError> {
        cutout_sa_3d_range(
            layer,
            sa_idx,
            self.base_2d.n_assemblies(),
            self.base_2d.num_cells(),
            self.base_2d.sa_2d_indptr(),
        )
        .ok_or_else(|| {
            MeshError::InvalidGeometry(format!(
                "cutout_sa_3d_range out of bounds (layer={layer}, sa={sa_idx})"
            ))
        })
    }

    /// Exact 3D cell index for explicit pin `pin_idx` of cutout assembly `sa_idx` in `layer`.
    ///
    /// # Errors
    /// Returns `MeshError::InvalidGeometry` if `sa_idx` is not a cutout or `pin_idx >= info.n_pins`.
    pub fn pin_cell_3d(
        &self,
        layer: usize,
        sa_idx: usize,
        pin_idx: usize,
    ) -> Result<usize, MeshError> {
        let info = self.base_2d.cutout_for_sa(sa_idx).ok_or_else(|| {
            MeshError::Cutout(format!("SA {sa_idx} is not an explicit-pin cutout"))
        })?;
        if pin_idx >= info.n_pins {
            return Err(MeshError::Cutout(format!(
                "pin_idx={pin_idx} >= n_pins ({}) for SA {sa_idx}",
                info.n_pins
            )));
        }
        if layer >= self.nz() {
            return Err(MeshError::Cutout(format!(
                "layer={layer} >= nz ({})",
                self.nz()
            )));
        }
        cutout_3d_cell_index(
            layer,
            self.base_2d.num_cells(),
            info.cell_2d_start + pin_idx,
        )
        .ok_or_else(|| MeshError::Cutout("cutout_3d_cell_index overflow".to_string()))
    }
}

impl GeometryEngine for PinCutoutHexZMesh {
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
        let nz = self.nz();
        let n2d = self.base_2d.num_cells();
        if self.n_lateral_faces_per_layer != self.base_2d.faces().len()
            || self.faces.len() != nz * self.n_lateral_faces_per_layer + (nz + 1) * n2d
        {
            return Err(MeshError::Topology(
                "PinCutoutHexZMesh face layout mismatch during in-place expansion"
                    .to_string(),
            ));
        }
        let planar = self.base_2d.validate_expansion(eps_r, eps_z)?;
        validate_extruded_axial_expansion(
            "PinCutoutHexZMesh",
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

        for iz in 0..nz {
            let bot = usize_to_u32(iz * n_pts_2d).unwrap_or(u32::MAX);
            let top = usize_to_u32((iz + 1) * n_pts_2d).unwrap_or(u32::MAX);
            for c2 in 0..n2d {
                let s = u32_to_usize(self.base_2d.cell_vert_offsets[c2]);
                let e = u32_to_usize(self.base_2d.cell_vert_offsets[c2 + 1]);
                let verts = &self.base_2d.cell_vertices[s..e];
                match verts.len() {
                    3 => {
                        // VTK_WEDGE (13) requires CW bottom (0,1,2) so RHR normal points along `-z`.
                        connectivity.extend_from_slice(&[
                            bot + verts[0],
                            bot + verts[2],
                            bot + verts[1],
                            top + verts[0],
                            top + verts[2],
                            top + verts[1],
                        ]);
                        cell_types.push(13_u8); // VTK_WEDGE
                    }
                    4 => {
                        for &v in verts {
                            connectivity.push(bot + v);
                        }
                        for &v in verts {
                            connectivity.push(top + v);
                        }
                        cell_types.push(12_u8); // VTK_HEXAHEDRON
                    }
                    5 => {
                        for &v in verts {
                            connectivity.push(bot + v);
                        }
                        for &v in verts {
                            connectivity.push(top + v);
                        }
                        cell_types.push(15_u8); // VTK_PENTAGONAL_PRISM
                    }
                    6 => {
                        for &v in verts {
                            connectivity.push(bot + v);
                        }
                        for &v in verts {
                            connectivity.push(top + v);
                        }
                        cell_types.push(16_u8); // VTK_HEXAGONAL_PRISM
                    }
                    _ => {
                        // Fallback triangle prism using first 3 verts if an exotic polygon occurred.
                        connectivity.extend_from_slice(&[
                            bot + verts[0],
                            bot + verts[2],
                            bot + verts[1],
                            top + verts[0],
                            top + verts[2],
                            top + verts[1],
                        ]);
                        cell_types.push(13_u8);
                    }
                }
                offsets.push(usize_to_u32(connectivity.len()).unwrap_or(u32::MAX));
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BoundaryCond, HexSubdivision, hex_ring_coords};

    #[test]
    fn pin_cutout_conserves_area_symmetry_and_topology() {
        let coords = hex_ring_coords(1); // 7-SA cluster
        for kind in [
            CutoutKind::Mox271,
            CutoutKind::Blanket91,
            CutoutKind::Scp31,
            CutoutKind::Dimep85,
        ] {
            for bg in [HexSubdivision::Hex1, HexSubdivision::Tri(1)] {
                let regs = vec![0_usize; coords.len()];
                let cutouts = vec![(3_usize, kind), (4_usize, CutoutKind::Mox271)];
                let mesh = PinCutoutHex2dMesh::new(
                    &coords,
                    &regs,
                    17.90,
                    bg,
                    &cutouts,
                    None,
                    BoundaryCond::Vacuum,
                )
                .unwrap();

                let expected_area = 7.0 * 0.5 * 3.0_f64.sqrt() * 17.90 * 17.90;
                let total_area: f64 = mesh.cell_volumes().iter().sum();
                assert!((total_area - expected_area).abs() / expected_area < 1.0e-12);

                // Every cutout SA volume-weighted centroid matches its assembly center.
                for info in mesh.cutout_infos() {
                    let s = mesh.sa_2d_indptr()[info.sa_idx];
                    let e = mesh.sa_2d_indptr()[info.sa_idx + 1];
                    let mut sa_v = 0.0_f64;
                    let mut cx = 0.0_f64;
                    let mut cy = 0.0_f64;
                    for c in s..e {
                        let v = mesh.cell_volumes()[c];
                        let cc = mesh.cell_centroids()[c];
                        sa_v += v;
                        cx += v * cc[0];
                        cy += v * cc[1];
                    }
                    let target = assembly_center_xy(info.coord, 17.90);
                    assert!((cx / sa_v - target[0]).abs() < 1.0e-11);
                    assert!((cy / sa_v - target[1]).abs() < 1.0e-11);
                }

                // Expansion scales areas & distances cleanly.
                let mut m3 = PinCutoutHexZMesh::new(
                    mesh,
                    vec![0.0, 50.0, 150.0],
                    None,
                    BoundaryCond::Vacuum,
                )
                .unwrap();
                let v0: f64 = m3.cell_volumes().iter().sum();
                m3.apply_expansion(0.01, &[0.02]).unwrap();
                let v1: f64 = m3.cell_volumes().iter().sum();
                assert!((v1 / v0 - 1.01 * 1.01 * 1.02).abs() < 1.0e-12);
                // Overflowing expansion must return Err(Expansion) and leave `m3` unchanged.
                let snap_vols = m3.cell_volumes().to_vec();
                let snap_z = m3.z_edges().to_vec();
                assert!(matches!(
                    m3.apply_expansion(1.0e200, &[0.0]),
                    Err(MeshError::Expansion(_))
                ));
                assert!(matches!(
                    m3.apply_expansion(0.0, &[f64::MAX]),
                    Err(MeshError::Expansion(_))
                ));
                assert_eq!(m3.cell_volumes(), snap_vols.as_slice());
                assert_eq!(m3.z_edges(), snap_z.as_slice());
                let (n_nodes, indptr) = m3.sa_assembly_partition_3d().unwrap();
                assert_eq!(n_nodes, 7 * 2);
                assert_eq!(indptr.len(), n_nodes + 1);
            }
        }
    }
}
