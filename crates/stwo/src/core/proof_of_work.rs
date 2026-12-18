//! Proof of work (grinding) in the Fiat-Shamir transcript.
//!
//! A grind of `b` bits checks the nonce `n` with the channel's `verify_pow_nonce(b, n)` and then
//! mixes `n` (`mix_u64`). With `g = FriParams::commit_pow_bits`, the channel operations after the
//! trace commitments are, in order:
//! 1. mix the composition root; grind `OODS_POW_BITS`; draw the OODS point;
//! 2. mix the sampled values; grind `g`; draw the OODS quotient coefficient;
//! 3. mix the first FRI layer root; grind `g`; draw its fold alpha; the same for each inner layer;
//! 4. mix the last layer coefficients; grind `pow_bits`; draw the queries.
//!
//! At `g = 0` steps 2 and 3 have no grind and the transcript is unchanged (`FriParams::mix_into`
//! also mixes `g` only when nonzero).

use crate::core::channel::Channel;

/// Number of proof of work bits ground into the channel before the OODS point is drawn.
///
/// This grind raises the cost for a malicious prover to re-roll the OODS (DEEP) challenge in
/// search of a favorable point. It is independent of the FRI query-phase proof of work
/// (`FriParams::pow_bits`).
pub const OODS_POW_BITS: u32 = 16;

pub trait GrindOps<C: Channel> {
    /// Searches for a nonce s.t. mixing it to the channel makes the digest have `pow_bits` leading
    /// zero bits.
    fn grind(channel: &C, pow_bits: u32) -> u64;
}

/// Grinds a commit-phase nonce (see `FriParams::commit_pow_bits`) and mixes it into the channel.
/// At zero bits nothing is ground or mixed, and the nonce is 0.
pub fn grind_commit<C: Channel, B: GrindOps<C>>(channel: &mut C, pow_bits: u32) -> u64 {
    if pow_bits == 0 {
        return 0;
    }
    let nonce = B::grind(channel, pow_bits);
    channel.mix_u64(nonce);
    nonce
}

/// The verifier side of [`grind_commit`]: checks the nonce, then mixes it. At zero bits the nonce
/// must be 0 and nothing is mixed.
pub fn verify_commit_pow<C: Channel>(channel: &mut C, pow_bits: u32, nonce: u64) -> bool {
    if pow_bits == 0 {
        return nonce == 0;
    }
    if !channel.verify_pow_nonce(pow_bits, nonce) {
        return false;
    }
    channel.mix_u64(nonce);
    true
}
