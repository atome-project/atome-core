// SPDX-License-Identifier: MIT

//! Creusot-verified CSR structural predicates and bounds-safe row slice extraction (`C3`).
//!
//! Scope: `C3` proves that `validate_csr` is equivalent to the structural predicate `csr_valid`
//! (`indptr` monotonicity, `indptr[0] == 0`, `indptr[n_rows] == indices.len()`, and `indices[k] < n_cols`)
//! and that `csr_row_range` returns valid, ordered slice bounds `(start, end)` without panicking.
//! Downstream solver loops consuming those bounds in `atome-data` and `atome-neutronics` rely on these
//! validated preconditions rather than being verified inside Creusot directly.

use creusot_std::prelude::*;

// - types section                                                                    - //

mod witness {
    #[cfg(creusot)]
    use super::{csr_indptr_le, csr_valid};
    use super::{csr_row_range, validate_csr};
    use creusot_std::prelude::*;

    /// Witness token guaranteeing CSR structural validity (`csr_valid`).
    ///
    /// Fields are private to this submodule so sibling code in `csr` cannot forge or
    /// mutate validated CSR slices outside [`ValidatedCsr::new`].
    #[derive(core::clone::Clone, Copy, Debug)]
    pub struct ValidatedCsr<'a> {
        n_rows: usize,
        n_cols: usize,
        indptr: &'a [u32],
        indices: &'a [u32],
    }

    #[cfg(creusot)]
    impl Invariant for ValidatedCsr<'_> {
        #[logic(open(self))]
        fn invariant(self) -> bool {
            pearlite! {
                self.n_rows@ < usize::MAX@
                    && self.n_cols@ <= u32::MAX@
                    && csr_valid(self.n_rows@, self.n_cols@, self.indptr@, self.indices@)
            }
        }
    }

    impl<'a> ValidatedCsr<'a> {
        /// Logical row count for specification contracts.
        #[logic(open(self))]
        #[must_use]
        pub fn n_rows_spec(self) -> Int {
            pearlite! { self.n_rows@ }
        }

        /// Logical column count for specification contracts.
        #[logic(open(self))]
        #[must_use]
        pub fn n_cols_spec(self) -> Int {
            pearlite! { self.n_cols@ }
        }

        /// Logical view of the `indptr` slice.
        #[logic(open(self))]
        #[must_use]
        pub fn indptr_spec(self) -> Seq<u32> {
            pearlite! { self.indptr@ }
        }

        /// Logical view of the `indices` slice.
        #[logic(open(self))]
        #[must_use]
        pub fn indices_spec(self) -> Seq<u32> {
            pearlite! { self.indices@ }
        }

        /// Validates CSR arrays and returns a witness token if structurally valid.
        #[ensures(match result {
            Some(csr) => n_rows@ < usize::MAX@
                && n_cols@ <= u32::MAX@
                && csr_valid(n_rows@, n_cols@, indptr@, indices@)
                && csr.n_rows_spec() == n_rows@
                && csr.n_cols_spec() == n_cols@
                && csr.indptr_spec() == indptr@
                && csr.indices_spec() == indices@,
            None => !(n_rows@ < usize::MAX@
                && n_cols@ <= u32::MAX@
                && csr_valid(n_rows@, n_cols@, indptr@, indices@)),
        })]
        #[inline]
        #[must_use]
        #[allow(
            clippy::as_conversions,
            reason = "Creusot Coma proof session requires direct u32-to-usize widening cast"
        )]
        pub fn new(
            n_rows: usize,
            n_cols: usize,
            indptr: &'a [u32],
            indices: &'a [u32],
        ) -> Option<Self> {
            if n_rows == usize::MAX || n_cols > (u32::MAX as usize) {
                return None;
            }
            if validate_csr(n_rows, n_cols, indptr, indices) {
                Some(Self {
                    n_rows,
                    n_cols,
                    indptr,
                    indices,
                })
            } else {
                None
            }
        }

        /// Returns the validated number of rows.
        #[ensures(result@ == self.n_rows_spec())]
        #[inline]
        #[must_use]
        pub fn n_rows(&self) -> usize {
            self.n_rows
        }

        /// Returns the validated number of columns.
        #[ensures(result@ == self.n_cols_spec())]
        #[inline]
        #[must_use]
        pub fn n_cols(&self) -> usize {
            self.n_cols
        }

        /// Returns the validated number of nonzero entries (`indices.len()`).
        #[ensures(result@ == self.indices_spec().len())]
        #[inline]
        #[must_use]
        pub fn nnz(&self) -> usize {
            self.indices.len()
        }

        /// Returns the validated `indptr` slice.
        #[ensures(result@ == self.indptr_spec())]
        #[inline]
        #[must_use]
        pub fn indptr(&self) -> &'a [u32] {
            self.indptr
        }

        /// Returns the validated `indices` slice.
        #[ensures(result@ == self.indices_spec())]
        #[inline]
        #[must_use]
        pub fn indices(&self) -> &'a [u32] {
            self.indices
        }

        /// Returns panic-free CSR slice bounds `(start, end)` for row `row`.
        #[requires(row@ < self.n_rows_spec())]
        #[ensures(result.0@ == self.indptr_spec()[row@]@)]
        #[ensures(result.1@ == self.indptr_spec()[row@ + 1]@)]
        #[ensures(result.0@ <= result.1@)]
        #[ensures(result.1@ <= self.indices_spec().len())]
        #[inline]
        #[must_use]
        pub fn row_range(&self, row: usize) -> (usize, usize) {
            #[cfg(creusot)]
            let _ = snapshot! {
                csr_indptr_le(
                    self.n_rows@,
                    self.n_cols@,
                    self.indptr@,
                    self.indices@,
                    row@ + 1,
                    self.n_rows@,
                )
            };
            csr_row_range(self.indptr, row)
        }
    }
}

pub use witness::ValidatedCsr;

// - functions section                                                                - //

/// Logic predicate asserting CSR structural validity (`n_rows`, `n_cols`, `indptr`, `indices`).
#[logic(open)]
pub fn csr_valid(n_rows: Int, n_cols: Int, indptr: Seq<u32>, indices: Seq<u32>) -> bool {
    pearlite! {
        indptr.len() == n_rows + 1
            && indptr[0]@ == 0
            && indptr[n_rows]@ == indices.len()
            && (forall<r: Int> 0 <= r && r < n_rows ==> indptr[r]@ <= indptr[r + 1]@)
            && (forall<k: Int> 0 <= k && k < indices.len() ==> indices[k]@ < n_cols)
    }
}

/// Ghost lemma proving monotonicity across non-adjacent `indptr` entries from `csr_valid`.
#[logic]
#[requires(csr_valid(n_rows, n_cols, indptr, indices))]
#[requires(0 <= a && a <= b && b <= n_rows)]
#[ensures(indptr[a]@ <= indptr[b]@)]
#[variant(b - a)]
pub fn csr_indptr_le(
    n_rows: Int,
    n_cols: Int,
    indptr: Seq<u32>,
    indices: Seq<u32>,
    a: Int,
    b: Int,
) {
    if a < b {
        csr_indptr_le(n_rows, n_cols, indptr, indices, a + 1, b);
    }
}

/// Validates CSR arrays in `O(n_rows + nnz)` time and proves equivalence to `csr_valid`.
#[requires(n_rows@ < usize::MAX@)]
#[requires(n_cols@ <= u32::MAX@)]
#[ensures(result == csr_valid(n_rows@, n_cols@, indptr@, indices@))]
#[must_use]
#[allow(
    clippy::as_conversions,
    reason = "Creusot Coma proof session requires direct u32-to-usize widening casts"
)]
pub fn validate_csr(
    n_rows: usize,
    n_cols: usize,
    indptr: &[u32],
    indices: &[u32],
) -> bool {
    if indptr.len() != n_rows + 1 {
        return false;
    }
    if indptr[0] != 0 {
        return false;
    }
    if (indptr[n_rows] as usize) != indices.len() {
        return false;
    }
    let mut r: usize = 0;
    #[invariant(r@ <= n_rows@)]
    #[invariant(forall<j: Int> 0 <= j && j < r@ ==> indptr@[j]@ <= indptr@[j + 1]@)]
    #[variant(n_rows@ - r@)]
    while r < n_rows {
        if indptr[r] > indptr[r + 1] {
            return false;
        }
        r += 1;
    }
    let nnz = indices.len();
    let mut k: usize = 0;
    #[invariant(k@ <= nnz@)]
    #[invariant(forall<j: Int> 0 <= j && j < k@ ==> indices@[j]@ < n_cols@)]
    #[variant(nnz@ - k@)]
    while k < nnz {
        if (indices[k] as usize) >= n_cols {
            return false;
        }
        k += 1;
    }
    true
}

/// Returns panic-free CSR slice bounds `(start, end)` for row `row`.
#[requires(row@ + 1 < indptr@.len())]
#[requires(indptr@[row@]@ <= indptr@[row@ + 1]@)]
#[ensures(result.0@ == indptr@[row@]@)]
#[ensures(result.1@ == indptr@[row@ + 1]@)]
#[ensures(result.0@ <= result.1@)]
#[inline]
#[must_use]
#[allow(
    clippy::as_conversions,
    reason = "Creusot Coma proof session requires direct u32-to-usize widening casts"
)]
pub fn csr_row_range(indptr: &[u32], row: usize) -> (usize, usize) {
    (indptr[row] as usize, indptr[row + 1] as usize)
}

// - tests section                                                                    - //

#[cfg(all(test, not(creusot)))]
mod tests {
    use super::*;

    #[test]
    fn validated_csr_witness_and_row_range() {
        let indptr = [0_u32, 2, 3, 5];
        let indices = [0_u32, 2, 1, 0, 2];
        let csr = ValidatedCsr::new(3, 3, &indptr, &indices).expect("valid CSR");
        assert_eq!(csr.n_rows(), 3);
        assert_eq!(csr.n_cols(), 3);
        assert_eq!(csr.nnz(), 5);
        assert_eq!(csr.indptr(), &indptr);
        assert_eq!(csr.indices(), &indices);
        assert_eq!(csr.row_range(0), (0, 2));
        assert_eq!(csr.row_range(1), (2, 3));
        assert_eq!(csr.row_range(2), (3, 5));

        assert!(ValidatedCsr::new(3, 3, &[0, 3, 2, 5], &indices).is_none());
        assert!(ValidatedCsr::new(3, 2, &indptr, &indices).is_none());
        assert!(ValidatedCsr::new(usize::MAX, 1, &[0], &[]).is_none());
    }
}
