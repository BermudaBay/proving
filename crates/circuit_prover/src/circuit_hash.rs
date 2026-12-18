use circuit_common::preprocessed::PreprocessedCircuit;
use circuit_verifier::circuit_components::PerComponent;
use circuit_verifier::circuit_hash::config_words;
use circuit_verifier::statement::{all_circuit_components, circuit_component_log_sizes};
use stwo::core::channel::MerkleChannel;
use stwo::core::fields::qm31::QM31;
use stwo::core::vcs::blake2_hash::Blake2sHash;
use stwo::core::vcs_lifted::Hasher;
use stwo::core::vcs_lifted::blake2_merkle::{Blake2sMerkleChannel, Blake2sMerkleHasher};
use stwo::prover::backend::BackendForChannel;
use stwo::prover::backend::simd::SimdBackend;

/// Computes the circuit hash: `H(log_blowup_factor || component_log_sizes || preprocessed_root)`,
/// where `H` is the hash function the circuit is proven with, so that the circuit's identity is
/// committed to under the same hash function as the rest of the transcript.
///
/// This is the non-circuit version of [`circuit_verifier::circuit_hash::compute_circuit_hash`],
/// used by the prover to mix the circuit hash into the channel.
pub fn compute_circuit_hash<H: Hasher>(
    component_log_sizes: &PerComponent<u32>,
    log_blowup_factor: u32,
    preprocessed_root: H::Hash,
) -> H::Hash {
    let config_words = config_words(log_blowup_factor, component_log_sizes);

    H::hash_u32s_followed_by_digest(&config_words, preprocessed_root)
}

/// The circuit hash identifying `preprocessed_circuit` when proven with `log_blowup_factor` under
/// the Merkle channel `MC`. Both the preprocessed root and the hash over it are `MC`'s.
pub fn preprocessed_circuit_hash<MC: MerkleChannel>(
    preprocessed_circuit: &PreprocessedCircuit,
    log_blowup_factor: u32,
) -> <MC::H as Hasher>::Hash
where
    SimdBackend: BackendForChannel<MC>,
{
    let component_log_sizes = circuit_component_log_sizes(
        &all_circuit_components::<QM31>(),
        &preprocessed_circuit.preprocessed_trace.log_sizes(),
    );
    compute_circuit_hash::<MC::H>(
        &component_log_sizes,
        log_blowup_factor,
        preprocessed_circuit.preprocessed_root::<MC>(log_blowup_factor),
    )
}

/// Compute the Blake2s circuit hash and preprocessed root together.
///
/// More efficient than computing each one separately since computing the circuit
/// hash requires computing the preprocessed root.
pub fn circuit_hash_and_preprocessed_root(
    circuit: &PreprocessedCircuit,
    log_blowup_factor: u32,
) -> (Blake2sHash, Blake2sHash) {
    let component_log_sizes = circuit_component_log_sizes(
        &all_circuit_components::<QM31>(),
        &circuit.preprocessed_trace.log_sizes(),
    );
    let preprocessed_root = circuit.preprocessed_root::<Blake2sMerkleChannel>(log_blowup_factor);
    let circuit_hash = compute_circuit_hash::<Blake2sMerkleHasher>(
        &component_log_sizes,
        log_blowup_factor,
        preprocessed_root,
    );
    (circuit_hash, preprocessed_root)
}

#[cfg(test)]
mod tests {
    use circuit_verifier::circuit_hash::compute_circuit_hash as compute_circuit_hash_in_circuit;
    use circuits::context::TraceContext;
    use circuits::hash::{DIGEST_N_WORDS, HashValue};
    use circuits::ivalue::IValue;
    use circuits::ops::Guess;
    use circuits::utils::le_u32s_from_bytes;
    use expect_test::expect;
    use stwo::core::fields::qm31::QM31;

    use super::*;

    /// The host `compute_circuit_hash` (mixed into the channel by the prover) must produce the
    /// same digest as the in-circuit `compute_circuit_hash` (recomputed by the verifier circuit),
    /// over the same config. A divergence would silently break the Fiat-Shamir transcript.
    #[test]
    fn host_matches_in_circuit() {
        let component_log_sizes = PerComponent {
            eq: 0,
            qm_31_ops: 1,
            triple_xor: 2,
            m_31_to_u_32: 3,
            blake_g_gate: 4,
            verify_bitwise_xor_8: 5,
            verify_bitwise_xor_12: 6,
            verify_bitwise_xor_4: 7,
            verify_bitwise_xor_7: 8,
            verify_bitwise_xor_9: 9,
            range_check_16: 10,
        };
        let log_blowup_factor = 3;
        let preprocessed_root = Blake2sHash(std::array::from_fn(|i| i as u8));

        // Host version, unpacked into eight little-endian u32 words.
        let host: [u32; DIGEST_N_WORDS] = le_u32s_from_bytes(
            compute_circuit_hash::<Blake2sMerkleHasher>(
                &component_log_sizes,
                log_blowup_factor,
                preprocessed_root,
            )
            .into(),
        );

        // In-circuit version: build in a fresh context and read back the output words.
        let mut context = TraceContext::default();
        let root = HashValue::<QM31>::from(preprocessed_root).guess(&mut context);
        let hash = compute_circuit_hash_in_circuit(
            &mut context,
            &component_log_sizes,
            log_blowup_factor,
            &root,
        );
        let in_circuit: [u32; DIGEST_N_WORDS] =
            std::array::from_fn(|i| hash[i].get_value(&context).raw().unpack_u32());

        assert_eq!(host, in_circuit);
    }

    /// The production component log sizes, as `COMPONENT_LOG_SIZES` in the Cairo verifier's
    /// `multiverifier_consts.cairo`.
    const PRODUCTION_LOG_SIZES: PerComponent<u32> = PerComponent {
        eq: 20,
        qm_31_ops: 23,
        triple_xor: 19,
        m_31_to_u_32: 20,
        blake_g_gate: 23,
        verify_bitwise_xor_8: 16,
        verify_bitwise_xor_12: 19,
        verify_bitwise_xor_4: 8,
        verify_bitwise_xor_7: 14,
        verify_bitwise_xor_9: 18,
        range_check_16: 16,
    };

    /// The known answer of the Cairo `compute_circuit_hash_matches_reference` (Blake2s).
    #[test]
    fn blake2s_root() {
        // The little-endian words `[0, 1, .., 7]`.
        let root = Blake2sHash(std::array::from_fn(|i| if i % 4 == 0 { (i / 4) as u8 } else { 0 }));
        let hash = compute_circuit_hash::<Blake2sMerkleHasher>(&PRODUCTION_LOG_SIZES, 1, root);
        let words: [u32; DIGEST_N_WORDS] = le_u32s_from_bytes(hash.into());
        expect!["[3372f768, 1ac4043f, 1655a81d, cd745fa5, aed5b910, 1f806f6d, ae9728ea, 23714d47]"]
            .assert_eq(&format!("{:x?}", words));
    }

    /// The known answer of the Cairo `compute_circuit_hash_matches_reference` (Poseidon252).
    #[test]
    fn poseidon252_root() {
        use starknet_types_core::felt::Felt as FieldElement252;
        use stwo::core::vcs::poseidon252_hash::Poseidon252Hash;
        use stwo::core::vcs_lifted::poseidon252_merkle::Poseidon252MerkleHasher;

        let component_log_sizes = PRODUCTION_LOG_SIZES;
        let hash = compute_circuit_hash::<Poseidon252MerkleHasher>(
            &component_log_sizes,
            1,
            Poseidon252Hash(
                FieldElement252::from_hex(
                    "0x0172b6763ef45133e1d1d1a507f14fe24702c221cdbbc7ca7c0e5d654b008d27",
                )
                .unwrap(),
            ),
        );

        expect!["6ce7f9255965696268378d0ca5ecb161cd2f52a2362c42e3b85a1b3fa0fe0a5"]
            .assert_eq(&format!("{hash:x}"));
    }
}
