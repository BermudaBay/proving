//! SIMD-backend bindings for the Keccak256 and Keccak192 merkle paths: scalar Keccak, rows in
//! parallel (with the `parallel` feature). A future stage may use the 8-lane permutation
//! (`keccak256_permutation`).

use itertools::Itertools;
#[cfg(feature = "parallel")]
use rayon::prelude::*;

use super::SimdBackend;
use super::column::BaseColumn;
use crate::core::fields::m31::BaseField;
use crate::core::vcs::keccak256_hash::Keccak256Hash;
use crate::core::vcs_lifted::keccak192_merkle::{Keccak192Hash, Keccak192MerkleHasher};
use crate::core::vcs_lifted::keccak256_merkle::Keccak256MerkleHasher;
use crate::core::vcs_lifted::merkle_hasher::MerkleHasherLifted;
use crate::parallel_iter;
use crate::prover::backend::{Col, Column, ColumnOps, CpuBackend};
use crate::prover::vcs_lifted::ops::MerkleOpsLifted;

/// The leaves of `CpuBackend::build_leaves`, each row hashed independently (in parallel): a column
/// of log size `l` is read at row `((r >> (L - l + 1)) << 1) | (r & 1)` of the lifted row `r`
/// (`L = lifting_log_size`), and the hasher is fed exactly the same `update_leaf` chunks.
fn build_leaves_by_row<H: MerkleHasherLifted>(
    columns: &[&BaseColumn],
    lifting_log_size: u32,
) -> Vec<H::Hash> {
    if columns.is_empty() {
        return vec![H::default().finalize()];
    }
    assert!(columns[0].len() >= 2, "A column must be of length >= 2.");
    // As in `CpuBackend::build_leaves`: per log size (ascending), chunks of 16 columns.
    const COLS_PER_CHUNK: usize = 16;
    let by_log_size = columns.iter().group_by(|c| c.len().ilog2());
    let groups = by_log_size
        .into_iter()
        .map(|(log_size, group)| {
            let columns = group.map(|c| c.as_slice()).collect_vec();
            let chunks = columns.chunks(COLS_PER_CHUNK).map(<[_]>::to_vec).collect_vec();
            (lifting_log_size - log_size + 1, chunks)
        })
        .collect_vec();
    parallel_iter!(0..1_usize << lifting_log_size)
        .map(|row| {
            let mut hasher = H::default();
            let mut values = [BaseField::default(); COLS_PER_CHUNK];
            for (shift, chunks) in &groups {
                let index = ((row >> shift) << 1) | (row & 1);
                for chunk in chunks {
                    for (value, column) in values.iter_mut().zip(chunk) {
                        *value = column[index];
                    }
                    hasher.update_leaf(&values[..chunk.len()]);
                }
            }
            hasher.finalize()
        })
        .collect()
}

/// `MerkleOpsLifted` for `SimdBackend`: leaves from [`build_leaves_by_row`], inner layers from the
/// generic (parallel) `CpuBackend` impl.
macro_rules! impl_keccak_merkle_ops {
    ($hasher:ty, $hash:ty) => {
        impl ColumnOps<$hash> for SimdBackend {
            type Column = Vec<$hash>;

            fn bit_reverse_column(_column: &mut Self::Column) {
                unimplemented!()
            }
        }

        impl MerkleOpsLifted<$hasher> for SimdBackend {
            fn build_leaves(
                columns: &[&Col<Self, BaseField>],
                lifting_log_size: u32,
            ) -> Col<Self, $hash> {
                build_leaves_by_row::<$hasher>(columns, lifting_log_size)
            }

            fn build_next_layer(prev_layer: &Vec<$hash>) -> Vec<$hash> {
                <CpuBackend as MerkleOpsLifted<$hasher>>::build_next_layer(prev_layer)
            }
        }
    };
}

impl_keccak_merkle_ops!(Keccak256MerkleHasher, Keccak256Hash);
impl_keccak_merkle_ops!(Keccak192MerkleHasher, Keccak192Hash);

#[cfg(test)]
mod tests {
    use itertools::Itertools;
    use rand::rngs::SmallRng;
    use rand::{Rng, SeedableRng};

    use super::*;

    /// The row-parallel leaves equal the CPU reference, columns of several sizes, lifted.
    #[test]
    fn test_build_leaves_matches_cpu() {
        let mut rng = SmallRng::seed_from_u64(0);
        let log_sizes = [3, 3, 4, 4, 4, 6].into_iter().chain([7; 20]).collect_vec();
        let columns = log_sizes
            .iter()
            .map(|&log_size| {
                (0..1 << log_size)
                    .map(|_| BaseField::from(rng.random_range(0..1 << 30)))
                    .collect_vec()
            })
            .collect_vec();
        let simd_columns = columns.iter().map(|c| BaseColumn::from_cpu(c)).collect_vec();
        let cpu = columns.iter().collect_vec();
        let simd = simd_columns.iter().collect_vec();
        for lifting_log_size in [7, 9] {
            assert_eq!(
                <SimdBackend as MerkleOpsLifted<Keccak192MerkleHasher>>::build_leaves(
                    &simd,
                    lifting_log_size
                ),
                <CpuBackend as MerkleOpsLifted<Keccak192MerkleHasher>>::build_leaves(
                    &cpu,
                    lifting_log_size
                ),
            );
            assert_eq!(
                <SimdBackend as MerkleOpsLifted<Keccak256MerkleHasher>>::build_leaves(
                    &simd,
                    lifting_log_size
                ),
                <CpuBackend as MerkleOpsLifted<Keccak256MerkleHasher>>::build_leaves(
                    &cpu,
                    lifting_log_size
                ),
            );
        }
    }
}
