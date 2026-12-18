// Hand-ported to mirror `crates/circuit_verifier/src/components/verify_bitwise_xor_12.rs`.
//
// The 12-bit XOR table, at 2^19 rows: `a = a_low + (k << 9)` with `k < 8`, and
// `b = b_low + (j << 10)` with `j < 4`. Row `r` holds `a_low = r >> 10` and `b_low = r & 1023`
// (`bitwise_xor_12_0`, `_1`); multiplicity column `k * 4 + j` counts the lookups of
// `(a, b, a ^ b)`, where `a ^ b = c_low + (((k >> 1) ^ j) << 10)` and `c_low` is
// `a_low ^ b_low` (`_2`) for even `k`, `(a_low | 2^9) ^ b_low` (`_3`) for odd `k`. The 32
// lookups are batched in pairs (`finalize_logup_in_pairs`) into 16 interaction batches.

use crate::prelude::*;

pub const A_LIMB_BITS: u32 = 9;
pub const B_LIMB_BITS: u32 = 10;
pub const A_EXPAND_BITS: u32 = 3;
pub const B_EXPAND_BITS: u32 = 2;
pub const LOG_SIZE: u32 = 19; // A_LIMB_BITS + B_LIMB_BITS
pub const N_MULT_COLUMNS: usize = 32; // 1 << (A_EXPAND_BITS + B_EXPAND_BITS)
pub const N_TRACE_COLUMNS: usize = N_MULT_COLUMNS;
pub const N_INTERACTION_COLUMNS: usize = 64; // QM31_EXTENSION_DEGREE * N_MULT_COLUMNS / 2
/// The table only yields into relations, so it uses none.
pub const RELATION_USES_PER_ROW: [(felt252, u32); 0] = [];

pub impl AirComponentImpl of AirComponent {
    fn evaluate_constraints_at_point(
        self: @Component,
        ref sum: QM31,
        ref preprocessed_mask_values: PreprocessedMaskValues,
        ref trace_mask_values: ColumnSpan<Span<QM31>>,
        ref interaction_trace_mask_values: ColumnSpan<Span<QM31>>,
        random_coeff: QM31,
        common_lookup_elements: @CommonLookupElements,
    ) {
        let claimed_sum = *self.claimed_sum;
        let column_size = m31(pow2(LOG_SIZE));
        let a_low = preprocessed_mask_values.get(BITWISE_XOR_12_0_IDX);
        let b_low = preprocessed_mask_values.get(BITWISE_XOR_12_1_IDX);
        let c_even = preprocessed_mask_values.get(BITWISE_XOR_12_2_IDX);
        let c_odd = preprocessed_mask_values.get(BITWISE_XOR_12_3_IDX);
        let relation_id = qm31_const::<relations::VERIFY_BITWISE_XOR_12_RELATION_ID, 0, 0, 0>();

        // The lookup denominators and multiplicities, in multiplicity-column order `k * 4 + j`.
        let mut denominators: Array<QM31> = array![];
        let mut multiplicities: Array<QM31> = array![];
        for k in 0..pow2(A_EXPAND_BITS) {
            for j in 0..pow2(B_EXPAND_BITS) {
                let [multiplicity]: [QM31; 1] = (*(*trace_mask_values.pop_front().unwrap())
                    .try_into()
                    .unwrap())
                    .unbox();
                let a = a_low + m31(k * pow2(A_LIMB_BITS)).into();
                let b = b_low + m31(j * pow2(B_LIMB_BITS)).into();
                let c_low = if k % 2 == 0 {
                    c_even
                } else {
                    c_odd
                };
                let c = c_low + m31(((k / 2) ^ j) * pow2(B_LIMB_BITS)).into();
                denominators.append(common_lookup_elements.combine([relation_id, a, b, c].span()));
                multiplicities.append(multiplicity);
            }
        }

        core::internal::revoke_ap_tracking();

        // Each batch fuses lookups `(2i, 2i + 1)`; its cumulative sum is one QM31 over 4
        // interaction columns. The numerators are `-multiplicity` (the table yields), hence the
        // `+` signs. The last batch is a running sum: it subtracts its previous row's value and
        // adds the `claimed_sum / column_size` shift.
        let n_batches = N_MULT_COLUMNS / 2;
        let mut prev_batch: QM31 = Zero::zero();
        for i in 0..n_batches {
            let [c0, c1, c2, c3]: [Span<QM31>; 4] = (*interaction_trace_mask_values
                .multi_pop_front()
                .unwrap())
                .unbox();
            let (d0, d1) = (*denominators[2 * i], *denominators[2 * i + 1]);
            let (m0, m1) = (*multiplicities[2 * i], *multiplicities[2 * i + 1]);
            let mut diff = if i + 1 < n_batches {
                let [c0]: [QM31; 1] = (*c0.try_into().unwrap()).unbox();
                let [c1]: [QM31; 1] = (*c1.try_into().unwrap()).unbox();
                let [c2]: [QM31; 1] = (*c2.try_into().unwrap()).unbox();
                let [c3]: [QM31; 1] = (*c3.try_into().unwrap()).unbox();
                let cur = QM31Impl::from_partial_evals([c0, c1, c2, c3]);
                let diff = cur - prev_batch;
                prev_batch = cur;
                diff
            } else {
                let [c0_prev, c0]: [QM31; 2] = (*c0.try_into().unwrap()).unbox();
                let [c1_prev, c1]: [QM31; 2] = (*c1.try_into().unwrap()).unbox();
                let [c2_prev, c2]: [QM31; 2] = (*c2.try_into().unwrap()).unbox();
                let [c3_prev, c3]: [QM31; 2] = (*c3.try_into().unwrap()).unbox();
                let cur = QM31Impl::from_partial_evals([c0, c1, c2, c3]);
                let cur_prev_row = QM31Impl::from_partial_evals(
                    [c0_prev, c1_prev, c2_prev, c3_prev],
                );
                cur - prev_batch - cur_prev_row + claimed_sum * column_size.inverse().into()
            };
            sum = sum * random_coeff + diff * d0 * d1 + d0 * m1 + d1 * m0;
        }
    }
}

#[cfg(test)]
mod tests {
    use core::num::traits::Zero;
    use stwo_constraint_framework::test_utils::{make_interaction_trace, new_preprocessed_mask};
    use stwo_constraint_framework::{AirComponent, CommonLookupElements, Component};
    use stwo_verifier_core::fields::m31::{M31, m31};
    use stwo_verifier_core::fields::qm31::{QM31, QM31Trait, qm31_const};
    use crate::preprocessed_columns::{
        BITWISE_XOR_12_0_IDX, BITWISE_XOR_12_1_IDX, BITWISE_XOR_12_2_IDX, BITWISE_XOR_12_3_IDX,
        NUM_PREPROCESSED_COLUMNS,
    };
    use super::{AirComponentImpl, N_TRACE_COLUMNS};

    /// The evaluation result of `verify_bitwise_xor_12_point_evaluation` in
    /// `crates/circuit_prover/src/circuit_air/components/verify_bitwise_xor_12.rs`.
    const VERIFY_BITWISE_XOR_12_EVAL_RESULT: [M31; 4] = [
        M31 { inner: 1877225589 }, M31 { inner: 1179811198 }, M31 { inner: 1910028975 },
        M31 { inner: 83430221 },
    ];

    /// The `i`-th sample value, as `value` in the Rust test.
    fn value(i: u32) -> QM31 {
        QM31Trait::from_fixed_array(
            [
                m31(1000003 * i + 1), m31(1000033 * i + 2), m31(1000037 * i + 3),
                m31(1000039 * i + 4),
            ],
        )
    }

    /// Checks this hand-written component against the prover's Rust component on the same
    /// inputs (see `verify_bitwise_xor_12_point_evaluation`). Keep the two tests in sync.
    #[test]
    fn test_evaluation_matches_rust() {
        let component = Component { log_size: super::LOG_SIZE, claimed_sum: value(53) };
        let mut sum: QM31 = Zero::zero();
        let mut preprocessed_trace = new_preprocessed_mask(
            array![
                (BITWISE_XOR_12_0_IDX, value(0)), (BITWISE_XOR_12_1_IDX, value(1)),
                (BITWISE_XOR_12_2_IDX, value(2)), (BITWISE_XOR_12_3_IDX, value(3)),
            ]
                .span(),
            NUM_PREPROCESSED_COLUMNS,
        );
        let mut trace_columns: Array<Span<QM31>> = array![];
        for i in 4..4 + N_TRACE_COLUMNS {
            trace_columns.append([value(i)].span());
        }
        let mut trace_columns = trace_columns.span();
        let mut interaction_values = array![];
        for i in 36..52_u32 {
            interaction_values.append(value(i));
        }
        let mut interaction_columns = make_interaction_trace(interaction_values, value(52));
        component
            .evaluate_constraints_at_point(
                ref sum,
                ref preprocessed_trace,
                ref trace_columns,
                ref interaction_columns,
                value(54),
                // `CommonLookupElements::dummy()` in Rust.
                @CommonLookupElements {
                    z: qm31_const::<1, 2, 3, 4>(), alpha: qm31_const::<4, 3, 2, 1>(),
                },
            );
        assert!(trace_columns.is_empty());
        assert!(interaction_columns.is_empty());
        assert_eq!(sum, QM31Trait::from_fixed_array(VERIFY_BITWISE_XOR_12_EVAL_RESULT));
    }
}
