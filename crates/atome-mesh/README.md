# atome-mesh

Unified polyhedral cell-face mesh topology and idempotent thermal expansion for **[`atome-core`](https://github.com/atome-project/atome-core)**.

Provides the `GeometryEngine` trait implemented by `RzMesh`, `Hex2dMesh`, `HexZMesh`, `PinCutoutHex2dMesh`, and `PinCutoutHexZMesh`, plus pure `VtkGeometryData` export for visualization.

## Example

```rust
use atome_mesh::{BoundaryCond, GeometryEngine, MeshError, RzMesh};

fn build_mesh() -> Result<RzMesh, MeshError> {
    let mesh = RzMesh::new(
        vec![0.0, 1.0, 2.0],
        vec![0.0, 1.0],
        vec![0, 1],
        BoundaryCond::Vacuum,
    )?;
    mesh.validate_topology()?;
    Ok(mesh)
}
```

## Documentation & Links

- API reference: <https://docs.rs/atome-mesh>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`LICENSE`)
- Documentation: CC-BY 4.0 (`doc/LICENSE`)
