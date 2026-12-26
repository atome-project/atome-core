// SPDX-License-Identifier: MIT

//! Integration tests for `Xyz3dMesh`: VTU round-trip (`VTK_HEXAHEDRON = 12`) and 3D MMS
//! order-2 finite-volume + order-4 Richardson-extrapolated convergence on uniform and
//! non-uniform stretched grids (`4^3`, `8^3`, `16^3`).

use std::error::Error;
use std::f64::consts::PI;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use atome_kernel::cast::{u32_to_usize, usize_to_f64};
use atome_mesh::{
    BoundaryCond, FaceKind, GeometryEngine, Xyz3dMesh, XyzBoundaryConds, XyzBoundarySide,
};
use atome_viz::vtk::{CellFieldView, UnstructuredMeshView, VtkCellType, write_vtu};

// - helper functions section                                                         - //

/// Returns a unique temporary directory path under `std::env::temp_dir()`.
fn unique_temp_dir(tag: &str) -> PathBuf {
    static COUNTER: AtomicU64 = AtomicU64::new(0);
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!("atome_mesh_xyz_{tag}_{}_{id}", std::process::id()))
}

/// Extracts the inner text of `<DataArray ... Name="name" ...>...</DataArray>`.
fn extract_data_array<'a>(xml: &'a str, name: &str) -> Result<&'a str, String> {
    let marker = format!("Name=\"{name}\"");
    let start_pos = xml
        .find(&marker)
        .ok_or_else(|| format!("missing DataArray {name}"))?;
    let after_tag = xml[start_pos..]
        .find('>')
        .ok_or_else(|| format!("unclosed DataArray tag for {name}"))?;
    let body_start = start_pos + after_tag + 1;
    let body_end = xml[body_start..]
        .find("</DataArray>")
        .ok_or_else(|| format!("missing closing </DataArray> for {name}"))?;
    Ok(xml[body_start..body_start + body_end].trim())
}

/// Extracts the whitespace-delimited body of the `<Points>` `<DataArray>`.
fn extract_points_array(xml: &str) -> Result<&str, String> {
    let pts_pos = xml
        .find("<Points>")
        .ok_or_else(|| "missing <Points> section".to_string())?;
    let da_pos = xml[pts_pos..]
        .find("<DataArray")
        .ok_or_else(|| "missing <DataArray> inside <Points>".to_string())?;
    let tag_end = xml[pts_pos + da_pos..]
        .find('>')
        .ok_or_else(|| "unclosed <DataArray> inside <Points>".to_string())?;
    let body_start = pts_pos + da_pos + tag_end + 1;
    let body_end = xml[body_start..]
        .find("</DataArray>")
        .ok_or_else(|| "missing </DataArray> inside <Points>".to_string())?;
    Ok(xml[body_start..body_start + body_end].trim())
}

/// Parses whitespace-separated `f64` values from an XML data array body.
fn parse_f64_list(body: &str) -> Result<Vec<f64>, String> {
    body.split_whitespace()
        .map(|s| s.parse::<f64>().map_err(|e| e.to_string()))
        .collect()
}

/// Parses whitespace-separated `u8` values from an XML data array body.
fn parse_u8_list(body: &str) -> Result<Vec<u8>, String> {
    body.split_whitespace()
        .map(|s| s.parse::<u8>().map_err(|e| e.to_string()))
        .collect()
}

/// Parses whitespace-separated `u32` values from an XML data array body.
fn parse_u32_list(body: &str) -> Result<Vec<u32>, String> {
    body.split_whitespace()
        .map(|s| s.parse::<u32>().map_err(|e| e.to_string()))
        .collect()
}

/// Manufactured solution `u(x, y, z) = sin(pi x) sin(pi y) sin(pi z)` on `[0, 1]^3`.
fn mms_exact_u(p: [f64; 3]) -> f64 {
    (PI * p[0]).sin() * (PI * p[1]).sin() * (PI * p[2]).sin()
}

/// Exact 1D integral `int_{a}^{b} sin(pi t) dt`.
fn integrate_sin_pi(a: f64, b: f64) -> f64 {
    ((PI * a).cos() - (PI * b).cos()) / PI
}

/// Builds 1D cell widths on `[0, 1]` using either uniform spacing or smooth symmetric
/// stretching `g(xi) = xi + alpha * sin(2 * pi * xi) / (2 * pi)`.
fn build_axis_widths(n: usize, stretch_alpha: f64) -> Vec<f64> {
    let nf = usize_to_f64(n);
    let mut edges = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let xi = usize_to_f64(i) / nf;
        let x = xi + stretch_alpha * (2.0 * PI * xi).sin() / (2.0 * PI);
        edges.push(x);
    }
    edges.windows(2).map(|w| w[1] - w[0]).collect()
}

/// Computes `y = A * x` for the SPD finite-volume matrix assembled from `mesh.faces()`.
fn apply_fvm_op(mesh: &Xyz3dMesh, diff: f64, sigma_a: f64, x: &[f64], y: &mut [f64]) {
    let vols = mesh.cell_volumes();
    for (dst, (&v, &xc)) in y.iter_mut().zip(vols.iter().zip(x.iter())) {
        *dst = sigma_a * v * xc;
    }
    for f in mesh.faces() {
        match &f.kind {
            FaceKind::Interior {
                neighbor,
                d_neighbor_cm,
            } => {
                let trans = diff * f.area_cm2 / (f.d_owner_cm + *d_neighbor_cm);
                let flux = trans * (x[f.owner] - x[*neighbor]);
                y[f.owner] += flux;
                y[*neighbor] -= flux;
            }
            FaceKind::Boundary(_) => {
                let trans = diff * f.area_cm2 / f.d_owner_cm;
                y[f.owner] += trans * x[f.owner];
            }
        }
    }
}

/// Solves `A * u = rhs` using Jacobi-preconditioned Conjugate Gradient to relative `1e-13`.
fn solve_cg(
    mesh: &Xyz3dMesh,
    diff: f64,
    sigma_a: f64,
    rhs: &[f64],
) -> Result<Vec<f64>, String> {
    let n = mesh.num_cells();
    let vols = mesh.cell_volumes();
    let mut diag = vec![0.0_f64; n];
    for (d, &v) in diag.iter_mut().zip(vols.iter()) {
        *d = sigma_a * v;
    }
    for f in mesh.faces() {
        match &f.kind {
            FaceKind::Interior {
                neighbor,
                d_neighbor_cm,
            } => {
                let trans = diff * f.area_cm2 / (f.d_owner_cm + *d_neighbor_cm);
                diag[f.owner] += trans;
                diag[*neighbor] += trans;
            }
            FaceKind::Boundary(_) => {
                diag[f.owner] += diff * f.area_cm2 / f.d_owner_cm;
            }
        }
    }

    let mut x = vec![0.0_f64; n];
    let mut r = rhs.to_vec();
    let mut z: Vec<f64> = r
        .iter()
        .zip(diag.iter())
        .map(|(&ri, &di)| ri / di)
        .collect();
    let mut p = z.clone();
    let mut ap = vec![0.0_f64; n];

    let rhs_norm = rhs.iter().map(|&v| v * v).sum::<f64>().sqrt().max(1.0e-30);
    let mut rz_old: f64 = r.iter().zip(z.iter()).map(|(&ri, &zi)| ri * zi).sum();

    for _iter in 0..2_000 {
        apply_fvm_op(mesh, diff, sigma_a, &p, &mut ap);
        let p_ap: f64 = p.iter().zip(ap.iter()).map(|(&pi, &api)| pi * api).sum();
        if !p_ap.is_finite() || p_ap <= 0.0 {
            return Err("CG encountered non-positive curvature".to_string());
        }
        let alpha = rz_old / p_ap;
        let mut r2 = 0.0_f64;
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
            r2 += r[i] * r[i];
        }
        if r2.sqrt() / rhs_norm < 1.0e-13 {
            return Ok(x);
        }
        let mut rz_new = 0.0_f64;
        for i in 0..n {
            z[i] = r[i] / diag[i];
            rz_new += r[i] * z[i];
        }
        let beta = rz_new / rz_old;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        rz_old = rz_new;
    }
    Err("CG failed to converge within 2000 iterations".to_string())
}

/// Runs the 3D MMS solve on an `n^3` mesh and returns `(l2_centroid_err, integral_u_h)`.
fn run_mms_level(n: usize, stretch_alpha: f64) -> Result<(f64, f64), Box<dyn Error>> {
    let diff = 1.2_f64;
    let sigma_a = 0.8_f64;
    let reaction_coeff = 3.0 * PI * PI * diff + sigma_a;

    let dx = build_axis_widths(n, stretch_alpha);
    let dy = build_axis_widths(n, stretch_alpha);
    let dz = build_axis_widths(n, stretch_alpha);
    let mesh = Xyz3dMesh::new(
        dx.clone(),
        dy.clone(),
        dz.clone(),
        [0.0, 0.0, 0.0],
        vec![0_usize; n * n * n],
        &BoundaryCond::DirichletZero,
    )?;
    mesh.validate_topology()?;

    let mut x_edges = vec![0.0_f64; n + 1];
    let mut y_edges = vec![0.0_f64; n + 1];
    let mut z_edges = vec![0.0_f64; n + 1];
    for i in 0..n {
        x_edges[i + 1] = x_edges[i] + dx[i];
        y_edges[i + 1] = y_edges[i] + dy[i];
        z_edges[i + 1] = z_edges[i] + dz[i];
    }

    let mut rhs = vec![0.0_f64; mesh.num_cells()];
    for k in 0..n {
        let iz = integrate_sin_pi(z_edges[k], z_edges[k + 1]);
        for j in 0..n {
            let iy = integrate_sin_pi(y_edges[j], y_edges[j + 1]);
            for i in 0..n {
                let ix = integrate_sin_pi(x_edges[i], x_edges[i + 1]);
                let c = mesh.cell_index(i, j, k).ok_or("cell index out of bounds")?;
                rhs[c] = reaction_coeff * ix * iy * iz;
            }
        }
    }

    let u_h = solve_cg(&mesh, diff, sigma_a, &rhs)?;
    let vols = mesh.cell_volumes();
    let centroids = mesh.cell_centroids();
    let mut l2_sq = 0.0_f64;
    let mut integral = 0.0_f64;
    for (i, (&uh, &vol)) in u_h.iter().zip(vols.iter()).enumerate() {
        let err = uh - mms_exact_u(centroids[i]);
        l2_sq += vol * err * err;
        integral += vol * uh;
    }
    Ok((l2_sq.sqrt(), integral))
}

// - tests section                                                                    - //

#[test]
fn xyz_vtk_roundtrip_expansion_and_idempotence() -> Result<(), Box<dyn Error>> {
    let bcs = XyzBoundaryConds::uniform(&BoundaryCond::Vacuum)
        .with_side(XyzBoundarySide::Left, BoundaryCond::Reflective)
        .with_side(XyzBoundarySide::Top, BoundaryCond::DirichletZero);
    let mut mesh = Xyz3dMesh::with_boundaries(
        vec![1.0, 2.0, 1.5],
        vec![2.0, 3.0],
        vec![4.0, 5.0],
        [0.5, -1.0, 2.0],
        vec![0_usize; 12],
        bcs,
    )?;
    mesh.validate_topology()?;

    // Uniform expansion is idempotent.
    mesh.apply_expansion(0.02, &[0.01, 0.03])?;
    let snap_u = mesh.clone();
    mesh.apply_expansion(0.02, &[0.01, 0.03])?;
    assert_eq!(mesh, snap_u);
    mesh.validate_topology()?;

    // Anisotropic expansion overrides cleanly from cold reference and is idempotent.
    mesh.apply_anisotropic_expansion(&[0.05, 0.02, 0.04], &[0.01, 0.03], &[0.02, 0.06])?;
    let snap_a = mesh.clone();
    mesh.apply_anisotropic_expansion(&[0.05, 0.02, 0.04], &[0.01, 0.03], &[0.02, 0.06])?;
    assert_eq!(mesh, snap_a);
    mesh.validate_topology()?;

    let vtk = mesh.export_vtk_geometry();
    assert_eq!(vtk.points.len(), 4 * 3 * 3);
    assert_eq!(vtk.offsets.len(), 12);
    assert_eq!(vtk.connectivity.len(), 12 * 8);
    assert!(vtk.cell_types.iter().all(|&t| t == 12));

    let cell_types: Vec<VtkCellType> = vtk
        .cell_types
        .iter()
        .map(|&code| VtkCellType::from_vtk_code(code))
        .collect::<Result<Vec<_>, _>>()?;
    assert!(cell_types.iter().all(|&t| t == VtkCellType::Hexahedron));

    let view = UnstructuredMeshView {
        points: &vtk.points,
        connectivity: &vtk.connectivity,
        offsets: &vtk.offsets,
        cell_types: &cell_types,
    };
    let volumes = mesh.cell_volumes();
    let power: Vec<f64> = (0..12).map(|i| 100.0 + 12.5 * usize_to_f64(i)).collect();

    let dir = unique_temp_dir("roundtrip");
    let vtu_path = dir.join("xyz_hex.vtu");
    write_vtu(
        &vtu_path,
        &view,
        &[
            CellFieldView {
                name: "volume_cm3",
                values: volumes,
            },
            CellFieldView {
                name: "power_w",
                values: &power,
            },
        ],
    )?;

    let xml = fs::read_to_string(&vtu_path)?;
    assert!(xml.contains("NumberOfPoints=\"36\""));
    assert!(xml.contains("NumberOfCells=\"12\""));

    let parsed_pts = parse_f64_list(extract_points_array(&xml)?)?;
    assert_eq!(parsed_pts.len(), vtk.points.len() * 3);
    for (i, p) in vtk.points.iter().enumerate() {
        for axis in 0..3 {
            assert!((parsed_pts[3 * i + axis] - p[axis]).abs() < 1.0e-10);
        }
    }

    let parsed_conn = parse_u32_list(extract_data_array(&xml, "connectivity")?)?;
    assert_eq!(parsed_conn, vtk.connectivity);
    for &idx in &parsed_conn {
        assert!(u32_to_usize(idx) < vtk.points.len());
    }

    let parsed_offsets = parse_u32_list(extract_data_array(&xml, "offsets")?)?;
    assert_eq!(parsed_offsets, vtk.offsets);

    let parsed_types = parse_u8_list(extract_data_array(&xml, "types")?)?;
    assert_eq!(parsed_types, vec![12_u8; 12]);

    let parsed_vols = parse_f64_list(extract_data_array(&xml, "volume_cm3")?)?;
    for (&got, &exp) in parsed_vols.iter().zip(volumes.iter()) {
        assert!((got - exp).abs() < 1.0e-10);
    }

    let parsed_power = parse_f64_list(extract_data_array(&xml, "power_w")?)?;
    for (&got, &exp) in parsed_power.iter().zip(power.iter()) {
        assert!((got - exp).abs() < 1.0e-10);
    }

    fs::remove_dir_all(&dir)?;
    Ok(())
}

#[test]
fn xyz_mms_order2_and_richardson_order4_uniform_and_stretched()
-> Result<(), Box<dyn Error>> {
    let exact_integral = (2.0 / PI).powi(3);
    for (label, alpha) in [("uniform", 0.0_f64), ("stretched", 0.12_f64)] {
        let (e4, i4) = run_mms_level(4, alpha)?;
        let (e8, i8) = run_mms_level(8, alpha)?;
        let (e16, i16) = run_mms_level(16, alpha)?;

        let p_fvm_4_8 = (e4 / e8).log2();
        let p_fvm_8_16 = (e8 / e16).log2();
        assert!(
            p_fvm_4_8 >= 1.90,
            "{label}: FVM L2 order 4->8 = {p_fvm_4_8:.3} < 1.90 (e4={e4:.3e}, e8={e8:.3e})"
        );
        assert!(
            p_fvm_8_16 >= 1.90,
            "{label}: FVM L2 order 8->16 = {p_fvm_8_16:.3} < 1.90 (e8={e8:.3e}, e16={e16:.3e})"
        );

        let r_4_8 = (4.0 * i8 - i4) / 3.0;
        let r_8_16 = (4.0 * i16 - i8) / 3.0;
        let re_4_8 = (r_4_8 - exact_integral).abs();
        let re_8_16 = (r_8_16 - exact_integral).abs();
        let p_rich = (re_4_8 / re_8_16).log2();
        assert!(
            re_8_16 < (i16 - exact_integral).abs(),
            "{label}: Richardson error {re_8_16:.3e} did not improve on finest grid"
        );
        assert!(
            p_rich >= 3.50,
            "{label}: Richardson order = {p_rich:.3} < 3.50 (re_4_8={re_4_8:.3e}, re_8_16={re_8_16:.3e})"
        );
    }
    Ok(())
}
