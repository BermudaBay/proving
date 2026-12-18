//! Keccak-192 Merkle hashing: Keccak-256 truncated to its first 24 bytes (96-bit collision
//! resistance), for layers whose proof size matters most (e.g. an on-chain root).
//!
//! A digest is held zero-padded to 32 bytes (an EVM word whose low 8 bytes are zero) and
//! serialized as its 24 bytes. Leaves hash the column values as [`Keccak256MerkleHasher`] does;
//! nodes hash the two padded children (64 bytes); the channel mixes the padded root as
//! [`Keccak256MerkleChannel`] does.
//!
//! [`Keccak256MerkleHasher`]: super::keccak256_merkle::Keccak256MerkleHasher
//! [`Keccak256MerkleChannel`]: super::keccak256_merkle::Keccak256MerkleChannel

use core::fmt;

use serde::{Deserialize, Serialize};

use super::hasher::Hasher;
use super::merkle_hasher::MerkleHasherLifted;
use crate::core::channel::{Keccak256Channel, MerkleChannel};
use crate::core::fields::m31::BaseField;
use crate::core::vcs::keccak256_hash::{Keccak256Hash, Keccak256Hasher};

/// Bytes of a digest that are hashed out and serialized.
pub const KECCAK192_DIGEST_BYTES: usize = 24;

/// A 24-byte digest, zero-padded to 32 bytes. The padding is an invariant of the type: the only
/// constructors truncate.
#[repr(C, align(32))]
#[derive(Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(from = "Keccak192Wire", into = "Keccak192Wire")]
pub struct Keccak192Hash([u8; 32]);

/// The serialized form: the 24 digest bytes.
#[derive(Serialize, Deserialize)]
#[serde(rename = "Keccak192Hash")]
struct Keccak192Wire([u8; KECCAK192_DIGEST_BYTES]);

impl Keccak192Hash {
    /// Truncates a Keccak-256 digest to its first [`KECCAK192_DIGEST_BYTES`] bytes.
    pub fn truncate(digest: Keccak256Hash) -> Self {
        let mut padded = digest.0;
        padded[KECCAK192_DIGEST_BYTES..].fill(0);
        Self(padded)
    }

    /// The digest zero-padded to 32 bytes: what nodes and the channel hash.
    pub const fn padded(&self) -> &[u8; 32] {
        &self.0
    }

    /// The 24 digest bytes.
    pub fn digest(&self) -> &[u8] {
        &self.0[..KECCAK192_DIGEST_BYTES]
    }
}

impl From<[u8; KECCAK192_DIGEST_BYTES]> for Keccak192Hash {
    fn from(bytes: [u8; KECCAK192_DIGEST_BYTES]) -> Self {
        let mut padded = [0; 32];
        padded[..KECCAK192_DIGEST_BYTES].copy_from_slice(&bytes);
        Self(padded)
    }
}

impl From<Keccak192Wire> for Keccak192Hash {
    fn from(Keccak192Wire(bytes): Keccak192Wire) -> Self {
        bytes.into()
    }
}

impl From<Keccak192Hash> for Keccak192Wire {
    fn from(hash: Keccak192Hash) -> Self {
        Self(hash.digest().try_into().unwrap())
    }
}

impl fmt::Display for Keccak192Hash {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&hex::encode(self.digest()))
    }
}

impl fmt::Debug for Keccak192Hash {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, f)
    }
}

impl crate::core::vcs::hash::Hash for Keccak192Hash {
    const ENCODED_SIZE: usize = KECCAK192_DIGEST_BYTES;
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Keccak192MerkleHasher(Keccak256Hasher);

impl Hasher for Keccak192MerkleHasher {
    type Hash = Keccak192Hash;

    fn hash_u32s(words: &[u32]) -> Self::Hash {
        Keccak192Hash::truncate(Keccak256Hasher::hash_u32s(words))
    }

    fn hash_u32s_followed_by_digest(words: &[u32], digest: Self::Hash) -> Self::Hash {
        let mut hasher = Keccak256Hasher::default();
        words.iter().for_each(|word| hasher.update(&word.to_be_bytes()));
        hasher.update(digest.padded());
        Keccak192Hash::truncate(hasher.finalize())
    }
}

impl MerkleHasherLifted for Keccak192MerkleHasher {
    fn hash_children((left, right): (Self::Hash, Self::Hash)) -> Self::Hash {
        let mut hasher = Keccak256Hasher::default();
        hasher.update(left.padded());
        hasher.update(right.padded());
        Keccak192Hash::truncate(hasher.finalize())
    }

    fn update_leaf(&mut self, column_values: &[BaseField]) {
        self.0.update_leaf(column_values)
    }

    fn finalize(self) -> Self::Hash {
        Keccak192Hash::truncate(self.0.finalize())
    }
}

/// [`Keccak256Channel`] with Keccak-192 Merkle trees.
#[derive(Default)]
pub struct Keccak192MerkleChannel;

impl MerkleChannel for Keccak192MerkleChannel {
    type C = Keccak256Channel;
    type H = Keccak192MerkleHasher;

    fn mix_hash(channel: &mut Self::C, hash: Keccak192Hash) {
        let root = Keccak256Hash(*hash.padded());
        channel.update_digest(Keccak256Hasher::concat_and_hash(&channel.digest(), &root));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::vcs::hash::Hash;
    use crate::core::vcs_lifted::keccak256_merkle::Keccak256MerkleHasher;
    use crate::core::vcs_lifted::test_utils::prepare_merkle;
    use crate::core::vcs_lifted::verifier::MerkleVerificationError;

    #[test]
    fn digest_is_truncated_keccak256() {
        let full = Keccak256MerkleHasher::hash_u32s(&[1, 2, 3]);
        let hash = Keccak192MerkleHasher::hash_u32s(&[1, 2, 3]);
        assert_eq!(hash.digest(), &full.0[..24]);
        assert_eq!(hash.padded()[24..], [0; 8]);

        let node = Keccak192MerkleHasher::hash_children((hash, hash));
        let padded = Keccak256Hash(*hash.padded());
        let expected = Keccak256Hasher::concat_and_hash(&padded, &padded);
        assert_eq!(node, Keccak192Hash::truncate(expected));
    }

    #[test]
    fn serializes_24_bytes() {
        let hash = Keccak192MerkleHasher::hash_u32s(&[7]);
        assert_eq!(Keccak192Hash::ENCODED_SIZE, 24);
        let json = serde_json::to_value(hash).unwrap();
        assert_eq!(json, serde_json::to_value(hash.digest()).unwrap());
        assert_eq!(serde_json::from_value::<Keccak192Hash>(json).unwrap(), hash);
    }

    #[test]
    fn merkle_success() {
        let (queries, decommitment, values, verifier) = prepare_merkle::<Keccak192MerkleHasher>();
        verifier.verify(&queries, values, decommitment).unwrap();
    }

    #[test]
    fn merkle_bad_digest_rejected() {
        let (queries, mut decommitment, values, verifier) =
            prepare_merkle::<Keccak192MerkleHasher>();
        let mut bytes: [u8; 24] = decommitment.hash_witness[0].digest().try_into().unwrap();
        bytes[23] ^= 1;
        decommitment.hash_witness[0] = bytes.into();
        assert_eq!(
            verifier.verify(&queries, values, decommitment).unwrap_err(),
            MerkleVerificationError::RootMismatch
        );
    }
}
