# atome-viz

Hybrid visualization and deterministic telemetry export for **[`atome-core`](https://github.com/atome-project/atome-core)**.

Provides a pure-Rust VTK XML `.vtu`/`.pvd` writer (`vtk`), vector SVG and HiDPI PNG `plotters` charts (`charts`) and 2D heatmaps (`heatmap`), and synchronized CSV telemetry (`telemetry`).

## Example

```rust
use atome_viz::vtk::VtkCellType;
use atome_viz::VizError;

fn parse_hex_prism() -> Result<VtkCellType, VizError> {
    let cell = VtkCellType::from_vtk_code(16)?;
    assert_eq!(cell, VtkCellType::HexagonalPrism);
    Ok(cell)
}
```

## Documentation & Links

- API reference: <https://docs.rs/atome-viz>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`LICENSE`)
- Documentation: CC-BY 4.0 (`doc/LICENSE`)
