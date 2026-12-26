# atome-viz

Pure-Rust scientific charts, vector SVG 2D heatmaps, deterministic 3D VTK/ParaView export, and synchronized CSV telemetry for **[`atome-core`](https://github.com/atome-project/atome-core)**.

## Crate Boundary & Architecture

- **Dependencies:** standalone pure-Rust visualization crate (`plotters`, `png`, `rayon`, `thiserror`) with zero dependency on `atome-kernel`, `atome-mesh`, or physics crates. Meshes pass borrowed slice views (`UnstructuredMeshView`, `PolygonMesh2d`, `MixedPolygonMesh2d`).
- **Determinism & memory efficiency:**
  - `.vtu` ASCII arrays format in parallel `rayon` line-aligned waves (`VTU_LINES_PER_TASK × VTU_TASKS_PER_WAVE`) flushed in strict index order for byte-identical output with bounded RAM.
  - Polygon heatmaps use in-place `2×` supersampled RGBA downsampling, flat sorted edge/sweep-line buffers (no `BTreeMap` overhead) for T-junction-free inter-region borders, and zero-allocation `#rrggbb` formatting.
- **Safety & tests:** `#![forbid(unsafe_code)]`; `27` automated tests (`18` unit + `2` round-trip integration + `7` doc-tests).

## Capabilities & Modules

| Module | Key Types & Functions | Purpose |
| :--- | :--- | :--- |
| `vtk` | `VtkCellType`, `UnstructuredMeshView`, `CellFieldView`, `write_vtu`, `write_pvd` | Validated VTK XML `.vtu` and ParaView `.pvd` series export supporting `Triangle` (`5`), `Polygon` (`7`), `Quad` (`9`), `Hexahedron` (`12`), `Wedge` (`13`), `PentagonalPrism` (`15`), and `HexagonalPrism` (`16`) |
| `charts` | `LineSeriesSpec`, `BandSpec`, `VLineSpec`, `EcdfSpec`, `write_line_chart_svg`, `write_multi_line_chart_svg`, `write_line_chart_png` | Unified print-typography SVG charts (curves, uncertainty bands, ECDF staircases, reference lines, `_{...}`/`^{...}` rich text) and HiDPI `plotters` PNG output |
| `heatmap` | `ColorMap`, `HeatmapSpec`, `CategoricalMapSpec`, `PolygonMesh2d`, `MixedPolygonMesh2d`, `write_rz_heatmap_svg`, `write_polygon_heatmap_svg`, `write_mixed_polygon_heatmap_svg`, `write_categorical_polygon_map_svg`, `quantile_lower_range` | Perceptually uniform colormaps (`Viridis`, `Inferno`, `Plasma`, `RdBu`, Okabe–Ito `Categorical`), adaptive `RZ` output (vector, RLE, or rasterized PNG-in-SVG), fixed- and mixed-arity 2D polygon maps with clean inter-region borders |
| `telemetry` | `TelemetryRow`, `TelemetryWriter`, `KineticsSummary`, `RunMetadata` | Validated streaming `timeseries.csv`, steady-state `kinetics.csv`, and hardware/runtime provenance `run_meta.csv` writers |
| `error` | `VizError`, `VizResult` | Fail-closed data validation, XML safety, and I/O errors |

## Quick Example

```rust
use atome_viz::vtk::{CellFieldView, UnstructuredMeshView, VtkCellType, write_vtu};
use atome_viz::VizError;

fn export_hex_vtu(path: &std::path::Path) -> Result<(), VizError> {
    let pts = [
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
    ];
    let mesh = UnstructuredMeshView {
        points: &pts,
        connectivity: &[0, 1, 2, 3, 4, 5, 6, 7],
        offsets: &[8],
        cell_types: &[VtkCellType::Hexahedron],
    };
    write_vtu(path, &mesh, &[CellFieldView { name: "temp_k", values: &[650.0] }])
}
```

## Verification Commands (from repo root)

```bash
cargo test -p atome-viz --locked
cargo clippy -p atome-viz --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc -p atome-viz --no-deps
```

## Documentation & Links

- API reference: <https://docs.rs/atome-viz>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`../../LICENSE`)
- Documentation: CC-BY 4.0 (`../../doc/LICENSE`)
