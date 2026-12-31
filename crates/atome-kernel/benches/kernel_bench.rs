// SPDX-License-Identifier: MIT

//! Criterion microbenchmarks for core `atome-kernel` operations
//! (CSR transpose, TDMA solve, hexagonal symmetry, and isotonic PAV projection).

use std::hint::black_box;

use atome_kernel::atg_pav::pav_increasing_f64;
use atome_kernel::hexsym::{
    hex_ring_checked, hex_sector120_canonical, hex_sector120_index,
};
use atome_kernel::tdma::{solve_tdma_batch4_f64, solve_tdma_f64};
use atome_kernel::transpose::csr_transpose_u32_map;
use criterion::{Criterion, criterion_group, criterion_main};

// - fixture builders section                                                         - //

fn build_2d_five_point_csr(nx: usize, ny: usize) -> (usize, Vec<u32>, Vec<u32>) {
    let n = nx * ny;
    let mut indptr = Vec::with_capacity(n + 1);
    let mut indices = Vec::with_capacity(n * 5);
    indptr.push(0_u32);
    for j in 0..ny {
        for i in 0..nx {
            let id = j * nx + i;
            if j > 0
                && let Ok(col) = u32::try_from(id - nx)
            {
                indices.push(col);
            }
            if i > 0
                && let Ok(col) = u32::try_from(id - 1)
            {
                indices.push(col);
            }
            if let Ok(col) = u32::try_from(id) {
                indices.push(col);
            }
            if i + 1 < nx
                && let Ok(col) = u32::try_from(id + 1)
            {
                indices.push(col);
            }
            if j + 1 < ny
                && let Ok(col) = u32::try_from(id + nx)
            {
                indices.push(col);
            }
            if let Ok(ptr) = u32::try_from(indices.len()) {
                indptr.push(ptr);
            }
        }
    }
    (n, indptr, indices)
}

fn build_hex_patch_coords(max_ring: i32) -> Vec<(i32, i32)> {
    let mut coords = Vec::new();
    for q in -max_ring..=max_ring {
        for r in -max_ring..=max_ring {
            if let Some(ring) = hex_ring_checked(q, r)
                && ring <= max_ring
            {
                coords.push((q, r));
            }
        }
    }
    coords
}

fn build_noisy_monotone_signal(n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(n);
    let denom = f64::from(u32::try_from(n).unwrap_or(1));
    for i in 0..n {
        let idx = f64::from(u32::try_from(i).unwrap_or(0));
        let wave = (idx * 0.17).sin() * 0.08 + (idx * 0.53).cos() * 0.04;
        out.push(idx / denom + wave);
    }
    out
}

// - benchmark functions section                                                      - //

fn bench_csr_transpose(c: &mut Criterion) {
    let (n, indptr, indices) = build_2d_five_point_csr(32, 32);
    c.bench_function("csr_transpose", |b| {
        b.iter(|| {
            let res = csr_transpose_u32_map(
                black_box(n),
                black_box(n),
                black_box(&indptr),
                black_box(&indices),
            );
            let _ = black_box(res);
        });
    });
}

fn bench_tdma_solve(c: &mut Criterion) {
    let n = 256_usize;
    let mut a = vec![-1.0_f64; n];
    a[0] = 0.0;
    let b = vec![4.0_f64; n];
    let mut c_diag = vec![-1.0_f64; n];
    c_diag[n - 1] = 0.0;
    let d: Vec<f64> = (0..n)
        .map(|i| 1.0 + 0.01 * f64::from(u32::try_from(i).unwrap_or(0)))
        .collect();
    let mut x = vec![0.0_f64; n];
    let mut cp = vec![0.0_f64; n];
    let mut dp = vec![0.0_f64; n];

    c.bench_function("tdma_solve", |bench| {
        bench.iter(|| {
            let res = solve_tdma_f64(
                black_box(&a),
                black_box(&b),
                black_box(&c_diag),
                black_box(&d),
                black_box(&mut x),
                black_box(&mut cp),
                black_box(&mut dp),
            );
            let _ = black_box(res);
        });
    });

    let mut a4 = vec![[-1.0_f64; 4]; n];
    a4[0] = [0.0; 4];
    let b4 = vec![[4.0_f64; 4]; n];
    let mut c4 = vec![[-1.0_f64; 4]; n];
    c4[n - 1] = [0.0; 4];
    let d4: Vec<[f64; 4]> = (0..n)
        .map(|i| {
            let base = 1.0 + 0.01 * f64::from(u32::try_from(i).unwrap_or(0));
            [base, base + 0.1, base + 0.2, base + 0.3]
        })
        .collect();
    let mut x4 = vec![[0.0_f64; 4]; n];
    let mut cp4 = vec![[0.0_f64; 4]; n];
    let mut dp4 = vec![[0.0_f64; 4]; n];

    c.bench_function("tdma_solve_batch4", |bench| {
        bench.iter(|| {
            let res = solve_tdma_batch4_f64(
                black_box(&a4),
                black_box(&b4),
                black_box(&c4),
                black_box(&d4),
                black_box(&mut x4),
                black_box(&mut cp4),
                black_box(&mut dp4),
            );
            let _ = black_box(res);
        });
    });
}

fn bench_hex_ring_coords(c: &mut Criterion) {
    let coords = build_hex_patch_coords(17);
    c.bench_function("hex_ring_coords", |bench| {
        bench.iter(|| {
            let mut acc = 0_i64;
            for &(q, r) in black_box(&coords) {
                if let Some(ring) = hex_ring_checked(q, r)
                    && let Some((cq, cr)) = hex_sector120_canonical(q, r)
                    && let Some(idx) = hex_sector120_index(cq, cr)
                {
                    acc += i64::from(ring) + i64::from(idx);
                }
            }
            let _ = black_box(acc);
        });
    });
}

fn bench_pav_increasing_f64(c: &mut Criterion) {
    let signal = build_noisy_monotone_signal(1024);
    c.bench_function("pav_increasing_f64", |bench| {
        bench.iter(|| {
            let res = pav_increasing_f64(black_box(&signal));
            let _ = black_box(res);
        });
    });
}

criterion_group!(
    kernel_benches,
    bench_csr_transpose,
    bench_tdma_solve,
    bench_hex_ring_coords,
    bench_pav_increasing_f64
);
criterion_main!(kernel_benches);
