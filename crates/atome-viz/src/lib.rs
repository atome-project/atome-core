// SPDX-License-Identifier: MIT

//! Hybrid visualization and telemetry export for Atome:
//! - `vtk`: pure-Rust `.vtu` + `.pvd` series writer for 3D `ParaView` cutaways and MP4 animations.
//! - `charts`: pure-Rust vector SVG line/multi-line charts and `HiDPI` `plotters` PNG outputs.
//! - `heatmap`: pure-Rust vector SVG 2D heatmaps for `RZ` `(r, z)` and hexagonal `(x, y)` cores.
//! - `telemetry`: synchronized 1D scalar `timeseries.csv`, `kinetics.csv`, and `run_meta.csv` outputs.
//!
//! Crate root also owns shared print typography constants, `_{...}`/`^{...}` SVG rich-text
//! parsing, width estimation, nice-tick snapping, and colorbar tick placement.
//!
//! # Examples
//!
//! ```
//! use atome_viz::vtk::VtkCellType;
//! use atome_viz::VizError;
//!
//! # fn main() -> Result<(), VizError> {
//! let cell = VtkCellType::from_vtk_code(16)?;
//! assert_eq!(cell, VtkCellType::HexagonalPrism);
//! assert_eq!(cell.vtk_code(), 16);
//! # Ok(())
//! # }
//! ```
//!
//! Write a vector SVG line chart:
//!
//! ```
//! use atome_viz::charts::write_line_chart_svg;
//! use atome_viz::VizError;
//!
//! # fn main() -> Result<(), VizError> {
//! let path = std::env::temp_dir().join("atome_viz_doctest_chart.svg");
//! write_line_chart_svg(&path, "Trend", "t [s]", "y", &[(0.0, 1.0), (1.0, 2.0)])?;
//! let svg = std::fs::read_to_string(&path)?;
//! assert!(svg.contains("<svg") && svg.contains("</svg>"));
//! let _ = std::fs::remove_file(&path);
//! # Ok(())
//! # }
//! ```
//!
//! Export a single-triangle unstructured `.vtu` file:
//!
//! ```
//! use atome_viz::vtk::{CellFieldView, UnstructuredMeshView, VtkCellType, write_vtu};
//! use atome_viz::VizError;
//!
//! # fn main() -> Result<(), VizError> {
//! let pts = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
//! let mesh = UnstructuredMeshView {
//!     points: &pts,
//!     connectivity: &[0, 1, 2],
//!     offsets: &[3],
//!     cell_types: &[VtkCellType::Triangle],
//! };
//! let path = std::env::temp_dir().join("atome_viz_doctest_tri.vtu");
//! write_vtu(&path, &mesh, &[CellFieldView { name: "flux", values: &[1.0] }])?;
//! assert!(std::fs::read_to_string(&path)?.contains("UnstructuredGrid"));
//! let _ = std::fs::remove_file(&path);
//! # Ok(())
//! # }
//! ```

use std::fs;
use std::path::Path;

// - constants section                                                                - //

/// Crate identifier string.
pub const CRATE_NAME: &str = "atome-viz";

pub(crate) mod cast;
pub mod charts;
pub mod error;
pub mod heatmap;
pub mod telemetry;
mod typography;
pub mod vtk;

pub use error::{Result as VizResult, VizError};
pub use typography::SERIES_COLORS;
pub(crate) use typography::{
    FONT_AXIS_TITLE, FONT_LEGEND, FONT_MIN, FONT_SUBTITLE, FONT_TICK, FONT_TITLE,
    GRID_STROKE, NO_DATA_RGB, SVG_FONT_STACK, colorbar_ticks, escape_xml,
    estimate_text_width, fit_font_size, fit_nice_x_ticks, format_tick_label, nice_ticks,
    push_escaped_xml, render_svg_rich_text, strip_rich_text_plain,
};

// - functions section                                                                - //

/// Creates missing parent directories for `path` (no-op when `path` has no directory component).
pub(crate) fn ensure_parent_dir(path: &Path) -> Result<(), VizError> {
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent)?;
    }
    Ok(())
}

// ------------------------------------------------------------------------------------ //
// - tests section                                                                    - //
// ------------------------------------------------------------------------------------ //

#[cfg(test)]
pub(crate) fn unique_temp_dir(label: &str) -> std::path::PathBuf {
    use std::time::{SystemTime, UNIX_EPOCH};
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let dir = std::env::temp_dir().join(format!(
        "atome_viz_{label}_{}_{}",
        std::process::id(),
        nanos
    ));
    fs::create_dir_all(&dir).expect("create temp dir");
    dir
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tick_and_colorbar_formatting_coherence() {
        assert_eq!(format_tick_label(0.0, 0.5), "0");
        assert_eq!(format_tick_label(0.76, 0.005), "0.760");
        assert_eq!(format_tick_label(2.0, 0.5), "2.0");
        assert_eq!(format_tick_label(3.0e15, 1.0e15), "3×10^{15}");
        assert_eq!(format_tick_label(1.25e-4, 1.0e-5), "1.25×10^{−4}");

        assert_eq!(format_tick_label(-0.4, 0.2), "−0.4");

        // Colorbar ticks are round values placed at their true position along the bar.
        let labels =
            |v: &[(f64, String)]| v.iter().map(|(_, l)| l.clone()).collect::<Vec<_>>();
        let cb_sci = colorbar_ticks(1809.0, 9.54e4);
        assert_eq!(
            labels(&cb_sci),
            ["2×10^{4}", "4×10^{4}", "6×10^{4}", "8×10^{4}"]
        );
        let cb_div = colorbar_ticks(-0.5, 0.5);
        assert_eq!(labels(&cb_div), ["−0.4", "−0.2", "0", "0.2", "0.4"]);
        assert!((cb_div[2].0 - 0.5).abs() < 1.0e-12);
        let cb_temp = colorbar_ticks(669.0, 901.0);
        assert_eq!(labels(&cb_temp), ["700", "750", "800", "850", "900"]);
        assert!(cb_temp.iter().all(|(f, _)| (0.0..=1.0).contains(f)));

        // Rich text renderer + plain stripper + width scaling
        let rich = render_svg_rich_text("φ_{0,0}^{†} [n/(cm^{2}·s)]", 18.0);
        assert!(rich.contains(r#"baseline-shift="sub">0,0</tspan>"#));
        assert!(rich.contains(r#"baseline-shift="super">†</tspan>"#));
        assert!(rich.contains(r#"baseline-shift="super">2</tspan>"#));
        assert_eq!(
            strip_rich_text_plain("φ_{0,0}^{†} [n/(cm^{2}·s)]"),
            "φ0,0† [n/(cm2·s)]"
        );
        assert!(
            estimate_text_width("φ_{0,0}", 18.0, false)
                < estimate_text_width("φ0,0", 18.0, false)
        );

        // Font auto-fit shrinks long strings to fit max width
        let fitted = fit_font_size(
            "3.0 GW_{th} critical TransportSP_{3} eigenmode (Central MOX / Outer Blanket)",
            20.0,
            12.0,
            600.0,
            false,
        );
        assert!((12.0..20.0).contains(&fitted));
        assert!(
            estimate_text_width(
                "3.0 GW_{th} critical TransportSP_{3} eigenmode (Central MOX / Outer Blanket)",
                fitted,
                false
            ) <= 605.0
        );
    }

    #[test]
    fn nice_ticks_guards_extreme_and_non_finite_spans() {
        let (ext_ticks, _) = nice_ticks(-1.0e308, 1.0e308, 6);
        assert_eq!(ext_ticks.len(), 2);
        let (nan_ticks, _) = nice_ticks(f64::NAN, 1.0, 6);
        assert_eq!(nan_ticks.len(), 1);
    }

    /// Report-figure floor: on the 760 px canvas printed at half the text width, 19 px is about
    /// 5.5 pt and 13.5 px (sub/superscripts) about 3.9 pt. Long labels shrink, never below these.
    #[test]
    fn report_figures_keep_the_typography_floor() {
        use crate::charts::{LineSeriesSpec, write_multi_line_chart_svg};
        use crate::heatmap::{ColorMap, HeatmapSpec, write_rz_heatmap_svg};

        let dir = unique_temp_dir("typography_floor");
        let pts: Vec<(f64, f64)> = (0..12)
            .map(|i| (cast::usize_to_f64(i), 0.1 * cast::usize_to_f64(i)))
            .collect();
        let chart = dir.join("chart.svg");
        write_multi_line_chart_svg(
            &chart,
            "A deliberately long chart title that must shrink to fit the canvas width somehow",
            "A long horizontal axis title with a unit and a subscript T_{fuel,max} [K]",
            "A long vertical axis title that has to shrink a lot [W/cm^{3}]",
            &[
                LineSeriesSpec {
                    label: "first series with a long legend label",
                    color: SERIES_COLORS[0],
                    points: &pts,
                },
                LineSeriesSpec {
                    label: "second series with a long legend label",
                    color: SERIES_COLORS[1],
                    points: &pts,
                },
                LineSeriesSpec {
                    label: "third",
                    color: SERIES_COLORS[2],
                    points: &pts,
                },
            ],
        )
        .expect("chart");
        let map = dir.join("map.svg");
        let (r, z) = ([0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 2.0]);
        write_rz_heatmap_svg(
            &map,
            &r,
            &z,
            &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            &HeatmapSpec {
                title: "A deliberately long heatmap title that must shrink to fit the canvas",
                subtitle: "and a long subtitle with sub- and superscripts: ^{239}Pu buildup in W/cm^{3}",
                x_label: "r [cm]",
                y_label: "z [cm]",
                colorbar_label: "Power density P_{fission} [W/cm^{3}]",
                colormap: ColorMap::Inferno,
                show_cell_edges: true,
            },
        )
        .expect("map");
        for path in [&chart, &map] {
            let svg = fs::read_to_string(path).expect("read");
            assert!(
                !svg.contains("stroke-dasharray=\"3,3\""),
                "gridlines are solid"
            );
            let mut rest = svg.as_str();
            while let Some(i) = rest.find("font-size=\"") {
                rest = &rest[i + 11..];
                let end = rest.find('"').expect("closing quote");
                let size: f64 = rest[..end].parse().expect("numeric font size");
                // Sub/superscript tspans carry baseline-shift; everything else is a full label.
                let is_script = rest[end..].starts_with("\" baseline-shift");
                let floor = if is_script { 13.5 } else { FONT_MIN - 2.0 };
                assert!(
                    size >= floor,
                    "{} has font-size {size} < {floor}",
                    path.display()
                );
            }
        }
        fs::remove_dir_all(&dir).expect("cleanup");
    }
}
