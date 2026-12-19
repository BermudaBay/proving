//! The 12-bit XOR table, at `2^18` rows (R96): `a = a_low + (k << 9)`, `b = b_low + (j << 9)`,
//! `k, j < 8`. Row `r` holds `a_low = r >> 9`, `b_low = r & 511` and `a_low ^ b_low`
//! (`bitwise_xor_12_{0,1,2}`); multiplicity column `k * 8 + j` counts the lookups of
//! `(a, b, a ^ b)`, where `a ^ b = (a_low ^ b_low) + ((k ^ j) << 9)`.

use super::prelude::*;

pub const A_LIMB_BITS: u32 = 9;
pub const B_LIMB_BITS: u32 = 9;
pub const A_EXPAND_BITS: u32 = 3;
pub const B_EXPAND_BITS: u32 = 3;
pub const LOG_SIZE: u32 = A_LIMB_BITS + B_LIMB_BITS;
pub const N_MULT_COLUMNS: usize = 1 << (A_EXPAND_BITS + B_EXPAND_BITS);
pub const N_TRACE_COLUMNS: usize = N_MULT_COLUMNS;
pub const N_INTERACTION_COLUMNS: usize = SECURE_EXTENSION_DEGREE * N_MULT_COLUMNS.div_ceil(2);

pub const RELATION_USES_PER_ROW: [RelationUse; 0] = [];

pub struct Component {}
impl<Value: IValue> CircuitEval<Value> for Component {
    fn name(&self) -> String {
        "verify_bitwise_xor_12".to_string()
    }

    fn evaluate(
        &self,
        context: &mut Context<Value>,
        component_data: &dyn ComponentDataTrait<Value>,
        acc: &mut CompositionConstraintAccumulator,
    ) {
        let relation_id = context.constant(relations::VERIFY_BITWISE_XOR_12_RELATION_ID.into());

        let [a_low, b_low, c_low] = [0, 1, 2].map(|i| {
            acc.get_preprocessed_column(&PreProcessedColumnId { id: format!("bitwise_xor_12_{i}") })
        });

        let mut trace_cols = component_data.trace_columns().iter();
        for k in 0..1u32 << A_EXPAND_BITS {
            for j in 0..1u32 << B_EXPAND_BITS {
                let multiplicity = *trace_cols.next().unwrap();

                let a = eval!(
                    context,
                    (a_low) + (context.constant(M31::from(k << A_LIMB_BITS).into()))
                );
                let b = eval!(
                    context,
                    (b_low) + (context.constant(M31::from(j << B_LIMB_BITS).into()))
                );
                let c = eval!(
                    context,
                    (c_low) + (context.constant(M31::from((k ^ j) << A_LIMB_BITS).into()))
                );

                let neg_multiplicity = eval!(context, (context.zero()) - (multiplicity));
                acc.add_to_relation(context, neg_multiplicity, &[relation_id, a, b, c]);
            }
        }
        assert!(trace_cols.as_slice().is_empty());
    }

    fn trace_columns(&self) -> usize {
        N_TRACE_COLUMNS
    }

    fn interaction_columns(&self) -> usize {
        N_INTERACTION_COLUMNS
    }

    fn relation_uses_per_row(&self) -> &[RelationUse] {
        &RELATION_USES_PER_ROW
    }

    fn log_size(
        &self,
        _preprocessed_column_log_sizes: &OrderedHashMap<PreProcessedColumnId, u32>,
    ) -> Option<u32> {
        Some(LOG_SIZE)
    }
}
