# atome-kernel

Physics-agnostic, formally verified discrete indexing, sparse graph/CSR/BSR, hexagonal geometry, interpolation, TDMA, Anderson acceleration, UQ sampler, Wilks statistics, GPU launch layout, and tensor-compression (`ATG`) invariant kernels for **[`atome-core`](https://github.com/atome-project/atome-core)**.

- **Deductive proofs:** `229` Creusot `0.16` / Why3 proof files (`make creusot`).
- **Bounded model checking:** `11` Kani symbolic harnesses (`make kani`).
- **Safety:** zero `unsafe` code; checked `f64`/`usize`/`i32` runtime helpers shared with downstream solvers.

## Example

```rust
use atome_kernel::prefix::exclusive_prefix_sum_opt;

let offsets = exclusive_prefix_sum_opt(&[2, 3, 1]);
assert_eq!(offsets, Some(vec![0, 2, 5, 6]));
```

## Documentation & Links

- API reference: <https://docs.rs/atome-kernel>
- Repository: <https://github.com/atome-project/atome-core>
- MSRV: Rust `1.89` (Edition `2024`)

## Licenses

- Source code: MIT (`LICENSE`)
- Documentation: CC-BY 4.0 (`doc/LICENSE`)
