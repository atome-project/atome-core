// SPDX-License-Identifier: MIT

//! Creusot-verified general polyhedral face-graph validation (`C49`).
//!
//! Builds on `C4` ([`crate::graph::validate_mesh_graph`]) to verify:
//! - uniqueness of undirected interior face pairs (no duplicate `(u, v)` or `(v, u)`);
//! - incidence completeness (every cell has at least one incident face);
//! - runtime positivity and finiteness of face areas `[cm^2]` and cell volumes `[cm^3]`
//!   (`O(n_faces + n_cells)`).
//!
//! # Examples
//!
//! ```
//! use atome_kernel::face_graph::validate_polyhedral_face_graph;
//! use atome_kernel::graph::BOUNDARY_NEIGHBOR;
//!
//! let owners = [0_u32, 0, 1];
//! let neighbors = [1_u32, BOUNDARY_NEIGHBOR, BOUNDARY_NEIGHBOR];
//! assert!(validate_polyhedral_face_graph(2, &owners, &neighbors, &[1.0; 3], &[2.0; 2]));
//! ```

use creusot_std::prelude::*;

#[cfg(creusot)]
use crate::graph::mesh_graph_valid;
use crate::graph::{BOUNDARY_NEIGHBOR, validate_mesh_graph};

// - logic specs section                                                              - //

/// Logic predicate asserting that no two distinct interior faces connect the same
/// unordered pair of cells.
#[logic(open)]
pub fn face_graph_unique_interior_pairs(owners: Seq<u32>, neighbors: Seq<u32>) -> bool {
    pearlite! {
        forall<a: Int, b: Int> 0 <= a && a < b && b < owners.len() ==>
            neighbors[a]@ == u32::MAX@
                || neighbors[b]@ == u32::MAX@
                || (!(owners[a] == owners[b] && neighbors[a] == neighbors[b])
                    && !(owners[a] == neighbors[b] && neighbors[a] == owners[b]))
    }
}

/// Logic predicate asserting that every cell `c` in `0..n_cells` is incident to at least
/// one face (as either `owner` or interior `neighbor`).
#[logic(open)]
pub fn cells_all_incident(n_cells: Int, owners: Seq<u32>, neighbors: Seq<u32>) -> bool {
    pearlite! {
        forall<c: Int> 0 <= c && c < n_cells ==>
            exists<f: Int> 0 <= f && f < owners.len()
                && (owners[f]@ == c
                    || (neighbors[f]@ != u32::MAX@ && neighbors[f]@ == c))
    }
}

// - functions section                                                                - //

/// Validates that a face graph satisfies `C4` (`mesh_graph_valid`) and contains no
/// duplicate undirected interior face pairs.
#[requires(n_cells@ < u32::MAX@)]
#[ensures(result == (mesh_graph_valid(n_cells@, owners@, neighbors@)
    && face_graph_unique_interior_pairs(owners@, neighbors@)))]
#[must_use]
pub fn validate_unique_interior_faces(
    n_cells: usize,
    owners: &[u32],
    neighbors: &[u32],
) -> bool {
    if !validate_mesh_graph(n_cells, owners, neighbors) {
        return false;
    }
    let nf = owners.len();
    let mut a: usize = 0;
    #[invariant(a@ <= nf@)]
    #[invariant(forall<p: Int, q: Int> 0 <= p && p < a@ && p < q && q < nf@ ==>
        neighbors@[p]@ == u32::MAX@
            || neighbors@[q]@ == u32::MAX@
            || (!(owners@[p] == owners@[q] && neighbors@[p] == neighbors@[q])
                && !(owners@[p] == neighbors@[q] && neighbors@[p] == owners@[q])))]
    #[variant(nf@ - a@)]
    while a < nf {
        let na = neighbors[a];
        if na != BOUNDARY_NEIGHBOR {
            let oa = owners[a];
            let mut b: usize = a + 1;
            #[invariant(a@ < b@ && b@ <= nf@)]
            #[invariant(forall<q: Int> a@ < q && q < b@ ==>
                neighbors@[q]@ == u32::MAX@
                    || (!(owners@[a@] == owners@[q]
                            && neighbors@[a@] == neighbors@[q])
                        && !(owners@[a@] == neighbors@[q]
                            && neighbors@[a@] == owners@[q])))]
            #[variant(nf@ - b@)]
            while b < nf {
                let nb = neighbors[b];
                if nb != BOUNDARY_NEIGHBOR {
                    let ob = owners[b];
                    if (oa == ob && na == nb) || (oa == nb && na == ob) {
                        return false;
                    }
                }
                b += 1;
            }
        }
        a += 1;
    }
    true
}

/// Validates that a face graph satisfies `C4` (`mesh_graph_valid`) and every cell in
/// `0..n_cells` is incident to at least one face.
#[requires(n_cells@ < u32::MAX@)]
#[ensures(result == (mesh_graph_valid(n_cells@, owners@, neighbors@)
    && cells_all_incident(n_cells@, owners@, neighbors@)))]
#[must_use]
#[allow(
    clippy::as_conversions,
    reason = "Creusot proof session matches graph.rs direct u32-to-usize widening cast"
)]
pub fn validate_cells_have_faces(
    n_cells: usize,
    owners: &[u32],
    neighbors: &[u32],
) -> bool {
    if !validate_mesh_graph(n_cells, owners, neighbors) {
        return false;
    }
    let nf = owners.len();
    let mut seen = std::vec![false; n_cells];
    let mut f: usize = 0;
    #[invariant(f@ <= nf@)]
    #[invariant(seen@.len() == n_cells@)]
    #[invariant(forall<c: Int> 0 <= c && c < n_cells@ ==>
        seen@[c] == exists<j: Int> 0 <= j && j < f@
            && (owners@[j]@ == c
                || (neighbors@[j]@ != u32::MAX@ && neighbors@[j]@ == c)))]
    #[variant(nf@ - f@)]
    while f < nf {
        let own = owners[f] as usize;
        seen[own] = true;
        let nb_u32 = neighbors[f];
        if nb_u32 != BOUNDARY_NEIGHBOR {
            let nb = nb_u32 as usize;
            seen[nb] = true;
        }
        f += 1;
    }
    let mut c: usize = 0;
    #[invariant(c@ <= n_cells@)]
    #[invariant(forall<k: Int> 0 <= k && k < c@ ==> seen@[k])]
    #[variant(n_cells@ - c@)]
    while c < n_cells {
        if !seen[c] {
            return false;
        }
        c += 1;
    }
    true
}

/// Fast `O(n_faces + n_cells)` runtime validator for general polyhedral face graphs.
///
/// Checks `n_cells > 0`, `C4` bounds/no-self-loops, strictly positive finite `face_areas`
/// and `cell_volumes`, canonical undirected uniqueness of interior face pairs, and
/// complete per-cell face incidence.
#[cfg(not(creusot))]
#[must_use]
pub fn validate_polyhedral_face_graph(
    n_cells: usize,
    owners: &[u32],
    neighbors: &[u32],
    face_areas: &[f64],
    cell_volumes: &[f64],
) -> bool {
    if n_cells == 0 || n_cells >= crate::cast::u32_to_usize(u32::MAX) {
        return false;
    }
    let nf = owners.len();
    if neighbors.len() != nf || face_areas.len() != nf || cell_volumes.len() != n_cells {
        return false;
    }
    if !validate_mesh_graph(n_cells, owners, neighbors) {
        return false;
    }
    if cell_volumes.iter().any(|&v| !v.is_finite() || v <= 0.0) {
        return false;
    }
    let mut incident = std::vec![false; n_cells];
    let mut lo_counts = std::vec![0_usize; n_cells];
    let mut total_int = 0_usize;
    for ((&o, &nb), &a) in owners.iter().zip(neighbors.iter()).zip(face_areas.iter()) {
        if !a.is_finite() || a <= 0.0 {
            return false;
        }
        let ou = crate::cast::u32_to_usize(o);
        incident[ou] = true;
        if nb != BOUNDARY_NEIGHBOR {
            let nu = crate::cast::u32_to_usize(nb);
            incident[nu] = true;
            lo_counts[ou.min(nu)] += 1;
            total_int += 1;
        }
    }
    if !incident.into_iter().all(|has_face| has_face) {
        return false;
    }
    if total_int <= 1 {
        return true;
    }
    // Bucket canonical undirected `(lo, hi)` interior pairs by `lo` in O(n_cells + n_faces)
    // time, avoiding an O(F log F) global sort on sparse polyhedral FVM graphs.
    let mut acc = 0_usize;
    for slot in &mut lo_counts {
        let c = *slot;
        *slot = acc;
        acc += c;
    }
    let mut his = std::vec![0_u32; total_int];
    for (&o, &nb) in owners.iter().zip(neighbors.iter()) {
        if nb != BOUNDARY_NEIGHBOR {
            let (lo, hi) = if o < nb { (o, nb) } else { (nb, o) };
            let lo_u = crate::cast::u32_to_usize(lo);
            let pos = lo_counts[lo_u];
            his[pos] = hi;
            lo_counts[lo_u] = pos + 1;
        }
    }
    // After scatter, `lo_counts[c]` holds the exclusive end offset of cell `c`'s bucket.
    let mut start = 0_usize;
    for end in lo_counts {
        let bucket = &mut his[start..end];
        let len = bucket.len();
        if len == 2 {
            if bucket[0] == bucket[1] {
                return false;
            }
        } else if len == 3 {
            if bucket[0] == bucket[1] || bucket[0] == bucket[2] || bucket[1] == bucket[2]
            {
                return false;
            }
        } else if len > 3 {
            if len <= 16 {
                for i in 0..len {
                    for j in (i + 1)..len {
                        if bucket[i] == bucket[j] {
                            return false;
                        }
                    }
                }
            } else {
                bucket.sort_unstable();
                if bucket.windows(2).any(|w| w[0] == w[1]) {
                    return false;
                }
            }
        }
        start = end;
    }
    true
}

// - kani harnesses section                                                           - //

#[cfg(kani)]
mod kani_proofs {
    use super::*;

    /// Verifies `validate_unique_interior_faces` and `validate_cells_have_faces` on
    /// symbolic 3-cell / 4-face graphs (catching self-loops, duplicates, isolated cells).
    #[kani::proof]
    fn check_face_graph_validator_kani() {
        let n_cells = 3_usize;
        let owners = [
            kani::any::<u32>(),
            kani::any::<u32>(),
            kani::any::<u32>(),
            kani::any::<u32>(),
        ];
        let neighbors = [
            kani::any::<u32>(),
            kani::any::<u32>(),
            kani::any::<u32>(),
            kani::any::<u32>(),
        ];
        let uniq = validate_unique_interior_faces(n_cells, &owners, &neighbors);
        if uniq {
            for f in 0..4 {
                assert!((owners[f] as usize) < n_cells);
                if neighbors[f] != BOUNDARY_NEIGHBOR {
                    assert!((neighbors[f] as usize) < n_cells);
                    assert_ne!(owners[f], neighbors[f]);
                }
            }
            for a in 0..4 {
                for b in (a + 1)..4 {
                    if neighbors[a] != BOUNDARY_NEIGHBOR
                        && neighbors[b] != BOUNDARY_NEIGHBOR
                    {
                        let p1 = (owners[a], neighbors[a]);
                        let p2 = (owners[b], neighbors[b]);
                        assert!(p1 != p2 && p1 != (p2.1, p2.0));
                    }
                }
            }
        }
        let inc = validate_cells_have_faces(n_cells, &owners, &neighbors);
        if inc {
            for c in 0..n_cells {
                let c_u32 = c as u32;
                assert!((0..4).any(|f| owners[f] == c_u32
                    || (neighbors[f] != BOUNDARY_NEIGHBOR && neighbors[f] == c_u32)));
            }
        }
    }
}

// - tests section                                                                    - //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::*;

    #[test]
    fn c49_face_graph_accepts_valid_and_rejects_defects() {
        // 3 cells in a line: interior (0,1), (1,2), boundaries on 0 and 2.
        let owners = [0_u32, 1, 0, 2];
        let neighbors = [1_u32, 2, BOUNDARY_NEIGHBOR, BOUNDARY_NEIGHBOR];
        let areas = [1.0, 1.0, 1.0, 1.0];
        let vols = [2.0, 2.0, 2.0];

        assert!(validate_unique_interior_faces(3, &owners, &neighbors));
        assert!(validate_cells_have_faces(3, &owners, &neighbors));
        assert!(validate_polyhedral_face_graph(
            3, &owners, &neighbors, &areas, &vols
        ));

        // Duplicate reversed interior face (1, 0).
        let dup_o = [0_u32, 1, 2];
        let dup_n = [1_u32, 0, BOUNDARY_NEIGHBOR];
        assert!(!validate_unique_interior_faces(3, &dup_o, &dup_n));
        assert!(!validate_polyhedral_face_graph(
            3,
            &dup_o,
            &dup_n,
            &[1.0, 1.0, 1.0],
            &vols
        ));

        // Self-loop on cell 0.
        let sl_o = [0_u32];
        let sl_n = [0_u32];
        assert!(!validate_unique_interior_faces(2, &sl_o, &sl_n));
        assert!(!validate_cells_have_faces(2, &sl_o, &sl_n));

        // Isolated cell 2.
        let iso_o = [0_u32, 1];
        let iso_n = [1_u32, BOUNDARY_NEIGHBOR];
        assert!(validate_unique_interior_faces(3, &iso_o, &iso_n));
        assert!(!validate_cells_have_faces(3, &iso_o, &iso_n));
        assert!(!validate_polyhedral_face_graph(
            3,
            &iso_o,
            &iso_n,
            &[1.0, 1.0],
            &vols
        ));

        // Invalid metric values.
        assert!(!validate_polyhedral_face_graph(
            3,
            &owners,
            &neighbors,
            &[1.0, 0.0, 1.0, 1.0],
            &vols
        ));
        assert!(!validate_polyhedral_face_graph(
            3,
            &owners,
            &neighbors,
            &areas,
            &[2.0, f64::NAN, 2.0]
        ));
    }
}
