//! The 12-bit XOR table, at `2^19` rows: `a = a_low + (k << 9)` with `k < 8`, and
//! `b = b_low + (j << 10)` with `j < 4`. Row `r` holds `a_low = r >> 10` and `b_low = r & 1023`
//! (`bitwise_xor_12_0`, `_1`); multiplicity column `k * 4 + j` counts the lookups of
//! `(a, b, a ^ b)`, where `a ^ b = c_low + (((k >> 1) ^ j) << 10)` and `c_low` is
//! `a_low ^ b_low` (`_2`) for even `k`, `(a_low | 2^9) ^ b_low` (`_3`) for odd `k`.

use crate::circuit_air::components::prelude::*;
pub const A_LIMB_BITS: u32 = 9;
pub const B_LIMB_BITS: u32 = 10;
pub const A_EXPAND_BITS: u32 = 3;
pub const B_EXPAND_BITS: u32 = 2;
pub const LOG_SIZE: u32 = A_LIMB_BITS + B_LIMB_BITS;
pub const N_MULT_COLUMNS: usize = 1 << (A_EXPAND_BITS + B_EXPAND_BITS);
pub const N_TRACE_COLUMNS: usize = N_MULT_COLUMNS;

pub struct Eval {
    pub claim: Claim,
    pub common_lookup_elements: relations::CommonLookupElements,
}

#[derive(Copy, Clone, Serialize, Deserialize)]
pub struct Claim {}
impl Claim {
    pub fn log_sizes(&self) -> TreeVec<Vec<u32>> {
        let trace_log_sizes = vec![LOG_SIZE; N_TRACE_COLUMNS];
        let interaction_log_sizes =
            vec![LOG_SIZE; SECURE_EXTENSION_DEGREE * N_MULT_COLUMNS.div_ceil(2)];
        TreeVec::new(vec![vec![], trace_log_sizes, interaction_log_sizes])
    }

    pub fn mix_into(&self, _channel: &mut impl Channel) {}
}

#[derive(Copy, Clone, Serialize, Deserialize)]
pub struct InteractionClaim {
    pub claimed_sum: SecureField,
}
impl InteractionClaim {
    pub fn mix_into(&self, channel: &mut impl Channel) {
        channel.mix_felts(&[self.claimed_sum]);
    }
}

pub type Component = FrameworkComponent<Eval>;

impl FrameworkEval for Eval {
    fn log_size(&self) -> u32 {
        LOG_SIZE
    }

    fn max_constraint_log_degree_bound(&self) -> u32 {
        self.log_size() + 1
    }

    fn evaluate<E: EvalAtRow>(&self, mut eval: E) -> E {
        let relation_id = E::F::from(relations::VERIFY_BITWISE_XOR_12_RELATION_ID);
        let [a_low, b_low, c_even, c_odd] = [0, 1, 2, 3].map(|i| {
            eval.get_preprocessed_column(PreProcessedColumnId { id: format!("bitwise_xor_12_{i}") })
        });

        for k in 0..1u32 << A_EXPAND_BITS {
            for j in 0..1u32 << B_EXPAND_BITS {
                let multiplicity = eval.next_trace_mask();

                let a = a_low.clone() + E::F::from(M31(k << A_LIMB_BITS));
                let b = b_low.clone() + E::F::from(M31(j << B_LIMB_BITS));
                let c_low = if k & 1 == 0 { c_even.clone() } else { c_odd.clone() };
                let c = c_low + E::F::from(M31(((k >> 1) ^ j) << B_LIMB_BITS));

                eval.add_to_relation(RelationEntry::new(
                    &self.common_lookup_elements,
                    -E::EF::from(multiplicity),
                    &[relation_id.clone(), a, b, c],
                ));
            }
        }

        eval.finalize_logup_in_pairs();
        eval
    }
}

#[cfg(test)]
mod tests {
    use rand::rngs::SmallRng;
    use rand::{Rng, SeedableRng};
    use stwo::core::air::accumulation::PointEvaluationAccumulator;
    use stwo::core::fields::m31::P;
    use stwo::core::fields::qm31::QM31;
    use stwo_constraint_framework::PointEvaluator;

    use super::*;

    /// Evaluates the constraints at seeded random mask values: a regression test of the AIR.
    #[test]
    fn verify_bitwise_xor_12_point_evaluation() {
        let mut rng = SmallRng::seed_from_u64(12);
        let mut qm31 = || {
            QM31::from_u32_unchecked(
                rng.random_range(0..P),
                rng.random_range(0..P),
                rng.random_range(0..P),
                rng.random_range(0..P),
            )
        };
        let preprocessed_mask = [(); 4].map(|_| vec![qm31()]);
        let trace_mask = [(); N_TRACE_COLUMNS].map(|_| vec![qm31()]);
        // One value per interaction column; the last batch's columns are also sampled at the
        // previous row.
        let n_interaction_columns = SECURE_EXTENSION_DEGREE * N_MULT_COLUMNS / 2;
        let interaction_mask = (0..n_interaction_columns)
            .map(|i| match i >= n_interaction_columns - SECURE_EXTENSION_DEGREE {
                true => vec![qm31(), qm31()],
                false => vec![qm31()],
            })
            .collect::<Vec<_>>();
        let claimed_sum = qm31();
        let random_coeff = qm31();
        let mask = TreeVec::new(vec![
            preprocessed_mask.iter().collect(),
            trace_mask.iter().collect(),
            interaction_mask.iter().collect(),
        ]);

        let eval = Eval {
            claim: Claim {},
            common_lookup_elements: relations::CommonLookupElements::dummy(),
        };
        let mut accumulator = PointEvaluationAccumulator::new(random_coeff);
        // A denominator inverse of 1 gives the plain random linear combination of the constraints.
        eval.evaluate(PointEvaluator::new(
            mask,
            &mut accumulator,
            QM31::one(),
            LOG_SIZE,
            claimed_sum,
        ));

        assert_eq!(
            accumulator.finalize(),
            QM31::from_u32_unchecked(604613404, 2135121316, 959642771, 1337346850)
        );
    }
}
