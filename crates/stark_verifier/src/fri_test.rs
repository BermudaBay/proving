use circuits::context::TraceContext;
use circuits::hash::HashValue;
use circuits::ivalue::qm31_from_u32s;
use circuits::ops::Guess;
use itertools::Itertools;
use rstest::rstest;
use stwo::core::channel::{Blake2sChannel, Channel as StwoChannel, MerkleChannel};
use stwo::core::circle::Coset;
use stwo::core::fields::qm31::SecureField;
use stwo::core::fri::fold_coset as stwo_fold_coset;
use stwo::core::poly::line::LineDomain;
use stwo::core::utils::bit_reverse_index;
use stwo::core::vcs::blake2_hash::Blake2sHasher;
use stwo::core::vcs_lifted::blake2_merkle::Blake2sMerkleChannel;

use super::fri_commit;
use crate::channel::{Channel, pow_nonce_words};
use crate::fri::{fold_coset, validate_query_position_in_coset};
use crate::fri_proof::FriCommitProof;

#[test]
fn test_fri_commit_regression() {
    let mut context = TraceContext::default();

    let init_digest = [
        375224163, 1270824854, 44060607, 991529112, 1068130924, 1630210318, 1632828025, 1983481471,
    ];

    let mut channel = Channel::from_digest(&mut context, init_digest);

    let proof = FriCommitProof {
        layer_commitments: vec![
            HashValue::from([
                370372302, 356302922, 2040089875, 232934191, 1279830905, 1240360672, 1788604172,
                465814885,
            ]),
            HashValue::from([
                1558212721, 609186473, 1554074721, 1956195301, 1243917617, 135256448, 1193318416,
                1792104990,
            ]),
            HashValue::from([
                1017503040, 1411053946, 1805475392, 1906875756, 2035075097, 617472393, 571220918,
                1577790110,
            ]),
            HashValue::from([
                1290083578, 670256590, 203247471, 492011214, 353269841, 1619070080, 770215254,
                1663098736,
            ]),
        ],
        fold_pow_nonces: vec![],
        last_layer_coefs: vec![qm31_from_u32s(1802004671, 1018373769, 131996621, 1575090881)],
    };
    let proof_vars = proof.guess(&mut context);

    let alphas = fri_commit(&mut context, &mut channel, &proof_vars, 0);
    assert_eq!(alphas.len(), 4);
    assert_eq!(context.get(alphas[0]), qm31_from_u32s(2095340924, 55847775, 622739305, 1487645426));
    assert_eq!(context.get(alphas[1]), qm31_from_u32s(1841835271, 88682846, 943566863, 1832748979));
    assert_eq!(context.get(alphas[2]), qm31_from_u32s(1664316906, 1745746238, 36831430, 295953716));
    assert_eq!(
        context.get(alphas[3]),
        qm31_from_u32s(1927326284, 635617732, 1578432644, 197802647)
    );

    let expected_digest = HashValue::from([
        2011654111, 999476491, 2151765299, 3983010386, 1800159642, 1178117815, 245568689,
        1900177583,
    ]);
    for i in 0..8 {
        assert_eq!(context.get(*channel.digest()[i].raw()), *expected_digest[i].raw());
    }

    context.validate_circuit();
}

/// With fold grinding the circuit's commit phase draws the same alphas as stwo's transcript (mix
/// root, check and mix the nonce, draw), and rejects a bad nonce.
#[rstest]
#[case::success(true)]
#[case::bad_nonce(false)]
fn test_fri_commit_with_grinding_matches_stwo(#[case] success: bool) {
    const POW_BITS: u32 = 8;
    let mut context = TraceContext::default();
    let mut channel = Channel::new(&mut context);
    let mut stwo_channel = Blake2sChannel::default();

    let roots = (0..3_u8).map(|i| Blake2sHasher::hash(&[i])).collect_vec();
    let mut nonces = vec![];
    let mut expected_alphas = vec![];
    for (i, root) in roots.iter().enumerate() {
        Blake2sMerkleChannel::mix_hash(&mut stwo_channel, *root);
        let passes = |nonce: &u64| stwo_channel.verify_pow_nonce(POW_BITS, *nonce);
        let nonce = (0..).find(passes).unwrap();
        // The bad case gives the second layer the first nonce that fails.
        nonces.push(if success || i != 1 { nonce } else { (0..).find(|n| !passes(n)).unwrap() });
        stwo_channel.mix_u64(nonce);
        expected_alphas.push(stwo_channel.draw_secure_felt());
    }

    let proof = FriCommitProof {
        layer_commitments: roots.iter().map(|root| HashValue::from(*root)).collect(),
        fold_pow_nonces: nonces.iter().map(|nonce| pow_nonce_words(*nonce)).collect(),
        last_layer_coefs: vec![qm31_from_u32s(1, 2, 3, 4)],
    };
    let proof_vars = proof.guess(&mut context);
    let alphas = fri_commit(&mut context, &mut channel, &proof_vars, POW_BITS);

    assert_eq!(context.is_circuit_valid(), success);
    if success {
        assert_eq!(alphas.iter().map(|alpha| context.get(*alpha)).collect_vec(), expected_alphas);
    }
}

#[test]
fn test_fold_coset() {
    let mut context = TraceContext::default();
    let coset_log_size = 3_u32;

    let coset_values_qm31: Vec<_> = (0..(1 << coset_log_size))
        .map(|i| qm31_from_u32s(4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3))
        .collect();
    let coset_values: Vec<_> = coset_values_qm31.iter().map(|x| context.constant(*x)).collect();

    let alpha_qm31 = qm31_from_u32s(98, 76, 54, 32);
    let mut alpha_pow = alpha_qm31;
    let mut alphas = Vec::with_capacity(coset_log_size as usize);
    for _ in 0..coset_log_size {
        alphas.push(context.constant(alpha_pow));
        alpha_pow = alpha_pow * alpha_pow;
    }

    let mut fold_domain = LineDomain::new(Coset::half_odds(coset_log_size));
    let mut twiddles_per_fold = Vec::with_capacity(coset_log_size as usize);
    for i in 0..coset_log_size {
        let twiddles_len = 1 << (coset_log_size - i - 1);
        let twiddles = (0..twiddles_len)
            .map(|k| {
                let j = 2 * k;
                let x = fold_domain.at(bit_reverse_index(j, fold_domain.log_size()));
                context.constant(SecureField::from(x.inverse()))
            })
            .collect::<Vec<_>>();
        twiddles_per_fold.push(twiddles);
        fold_domain = fold_domain.double();
    }

    let actual = fold_coset(&mut context, &coset_values, &twiddles_per_fold, &alphas);
    let expected = stwo_fold_coset(
        coset_values_qm31,
        LineDomain::new(Coset::half_odds(coset_log_size)),
        alpha_qm31,
    );

    assert_eq!(context.get(actual), expected);
    context.validate_circuit();
}

#[rstest]
#[case::success(true)]
#[case::failure(false)]
fn test_validate_query_position_in_coset(#[case] success: bool) {
    let mut context = TraceContext::default();
    let mut const_var = |value: u32| context.constant(qm31_from_u32s(value, 0, 0, 0));

    // 3 queries, layer step = 2 (hence coset size = 2^2).
    let fri_coset_per_query = vec![
        vec![const_var(10), const_var(11), const_var(12), const_var(13)],
        vec![const_var(20), const_var(21), const_var(22), const_var(23)],
        vec![const_var(30), const_var(31), const_var(32), const_var(33)],
    ];

    let bits = vec![
        vec![const_var(0), const_var(1), const_var(0)],
        vec![const_var(0), const_var(0), const_var(1)],
    ];

    let mut fri_data = vec![const_var(10), const_var(21), const_var(32)];
    if !success {
        fri_data[2] = const_var(33);
    }

    validate_query_position_in_coset(&mut context, &fri_coset_per_query, &fri_data, &bits);
    assert_eq!(context.is_circuit_valid(), success);
}
