// SPDX-License-Identifier: MIT

//! Integration round-trip tests for `atome-viz` VTU/PVD and SVG chart exporters.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    reason = "integration tests verify generated VTK XML and SVG files on disk"
)]

use std::fs;
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use atome_viz::charts::{
    LineSeriesSpec, write_line_chart_svg, write_multi_line_chart_svg,
};
use atome_viz::vtk::{
    CellFieldView, PvdSeriesWriter, UnstructuredMeshView, VtkCellType, write_vtu,
    write_vtu_binary,
};

// - helpers section                                                                  - //

/// Creates a unique temporary directory under `std::env::temp_dir()`.
fn unique_temp_dir(tag: &str) -> PathBuf {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("monotonic clock")
        .as_nanos();
    let dir = std::env::temp_dir()
        .join(format!("atome_viz_{tag}_{}_{nanos}", std::process::id()));
    fs::create_dir_all(&dir).expect("create temp dir");
    dir
}

/// Returns a single 12-node hexagonal prism mesh fixture for VTU export tests.
fn single_hex_prism() -> (Vec<[f64; 3]>, Vec<u32>, Vec<u32>, Vec<VtkCellType>) {
    let mut pts = Vec::with_capacity(12);
    for z in [0.0_f64, 1.0_f64] {
        for k in 0..6_u32 {
            let angle = f64::from(k) * std::f64::consts::FRAC_PI_3;
            pts.push([angle.cos(), angle.sin(), z]);
        }
    }
    let conn: Vec<u32> = (0..12_u32).collect();
    let offsets = vec![12_u32];
    let cell_types = vec![VtkCellType::HexagonalPrism];
    (pts, conn, offsets, cell_types)
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[test]
fn vtu_ascii_binary_and_pvd_roundtrip() {
    let dir = unique_temp_dir("vtk");
    let (pts, conn, offsets, cell_types) = single_hex_prism();
    let mesh = UnstructuredMeshView {
        points: &pts,
        connectivity: &conn,
        offsets: &offsets,
        cell_types: &cell_types,
    };
    let values = [42.5_f64];
    let fields = [CellFieldView {
        name: "power_density",
        values: &values,
    }];

    let ascii_path = dir.join("hex_ascii.vtu");
    write_vtu(&ascii_path, &mesh, &fields).expect("write ASCII VTU");
    let ascii = fs::read_to_string(&ascii_path).expect("read ASCII VTU");
    assert!(ascii.contains("<VTKFile") && ascii.contains("UnstructuredGrid"));
    assert!(ascii.contains("power_density") && ascii.contains("4.250000000000e1"));

    let bin_path = dir.join("hex_bin.vtu");
    write_vtu_binary(&bin_path, &mesh, &fields).expect("write binary VTU");
    let bin = fs::read(&bin_path).expect("read binary VTU");
    assert!(bin.len() > 100);
    let bin_text = String::from_utf8_lossy(&bin);
    assert!(bin_text.contains("<VTKFile") && bin_text.contains("<AppendedData"));

    let mut pvd = PvdSeriesWriter::new(&dir, "core_series").expect("create PVD writer");
    pvd.push_step(0.0, &mesh, &fields).expect("push step 0");
    pvd.push_step(1.5, &mesh, &fields).expect("push step 1");
    let pvd_text = fs::read_to_string(pvd.pvd_path()).expect("read PVD XML");
    assert!(pvd_text.contains("<Collection>") && pvd_text.contains("timestep=\"1.5"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn svg_single_and_multi_line_roundtrip() {
    let dir = unique_temp_dir("svg");
    let pts_a = [(0.0, 1.0), (1.0, 2.5), (2.0, 1.8), (3.0, 3.2)];
    let pts_b = [(0.0, 0.5), (1.0, 1.2), (2.0, 2.9), (3.0, 2.4)];

    let single = dir.join("single.svg");
    write_line_chart_svg(&single, "Power vs Time", "Time [s]", "Power [MW]", &pts_a)
        .expect("write single-line SVG");
    let s1 = fs::read_to_string(&single).expect("read single SVG");
    assert!(s1.contains("<svg") && s1.contains("</svg>"));
    assert!(s1.contains("Power vs Time") && s1.contains("<polyline"));

    let multi = dir.join("multi.svg");
    let specs = [
        LineSeriesSpec {
            label: "Nominal",
            color: "#1f77b4",
            points: &pts_a,
        },
        LineSeriesSpec {
            label: "Perturbed",
            color: "#d62728",
            points: &pts_b,
        },
    ];
    write_multi_line_chart_svg(&multi, "Comparison", "Time [s]", "Value", &specs)
        .expect("write multi-line SVG");
    let s2 = fs::read_to_string(&multi).expect("read multi SVG");
    assert!(s2.contains("<svg") && s2.contains("</svg>"));
    assert!(s2.contains("Nominal") && s2.contains("Perturbed"));

    let _ = fs::remove_dir_all(&dir);
}
