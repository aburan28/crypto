//! secp256k1 sampling-budget ledger, verified with exact big integers.
//!
//! The audited SqDH note cited a non-existent `SqDHSecp256k1Ledger.lean` for these
//! integers. They are in fact exactly correct, so this module turns the fabricated
//! citation into a genuine, re-derivable certificate. It asserts ONLY the integer
//! identities and the one collision inequality the note states; it is NOT a cost
//! or security claim about the (uncharged) weighted-contraction oracle.

use crate::bigint::BigUint;

#[derive(Clone, Debug)]
pub struct Ledger {
    pub q: BigUint,
    pub l0: BigUint,
    pub b0: BigUint,
    pub n_rows: BigUint,        // N        = 16 * B0            (accepted rows / batch)
    pub n_cycles: BigUint,      // n        = 2 * L0 + 1          (cycle rows in recovery)
    pub mu_num: BigUint,        // mu_lo    = (B0-1)^2 (L0-1) / q (numerator)
    pub attempts: BigUint,      // attempts = ceil(8 N / mu_lo)  (target attempts / trial)
    pub collision_lhs: BigUint, //            32 (B0+1)^2 (L0+1)
    pub collision_ok: bool,     //            collision_lhs <= q
    pub inv_mu_floor: BigUint,  // floor(q / mu_num) ~ 1 / mu_lo  (expect ~64)
}

/// secp256k1 group order n (SEC 2 section 2.4.1), just below 2^256.
pub fn secp256k1_order() -> BigUint {
    BigUint::from_hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141")
}

pub fn build() -> Ledger {
    let q = secp256k1_order();
    let one = BigUint::one();

    // L0 = floor((q/64)^{1/5}),  B0 = L0^2.
    let l0 = q.shr_bits(6).iroot(5);
    let b0 = l0.mul(&l0);

    // N = 16 B0 ;  n = 2 L0 + 1.
    let n_rows = BigUint::from_u64(16).mul(&b0);
    let n_cycles = l0.mul(&BigUint::from_u64(2)).add(&one);

    // mu_lo = (B0-1)^2 (L0-1) / q ; attempts = ceil(8 N / mu_lo) = ceil(8 N q / mu_num).
    let b0m1 = b0.sub(&one);
    let l0m1 = l0.sub(&one);
    let mu_num = b0m1.mul(&b0m1).mul(&l0m1);
    let attempts = BigUint::from_u64(8).mul(&n_rows).mul(&q).div_ceil(&mu_num);

    // collision condition: 32 (B0+1)^2 (L0+1) <= q.
    let b0p1 = b0.add(&one);
    let l0p1 = l0.add(&one);
    let collision_lhs = BigUint::from_u64(32).mul(&b0p1).mul(&b0p1).mul(&l0p1);
    let collision_ok = collision_lhs <= q;

    let inv_mu_floor = q.divmod(&mu_num).0;

    Ledger {
        q,
        l0,
        b0,
        n_rows,
        n_cycles,
        mu_num,
        attempts,
        collision_lhs,
        collision_ok,
        inv_mu_floor,
    }
}

impl Ledger {
    /// All structural identities + the collision inequality the note asserts.
    pub fn verify(&self) -> bool {
        let one = BigUint::one();
        let n_ok = self.n_rows == BigUint::from_u64(16).mul(&self.b0);
        let n_cyc_ok = self.n_cycles == self.l0.mul(&BigUint::from_u64(2)).add(&one);
        let b0_ok = self.b0 == self.l0.mul(&self.l0);
        // mu_lo in (1/128, 1/32): the note keeps mu a small constant.
        let mu_small = self.inv_mu_floor >= BigUint::from_u64(32)
            && self.inv_mu_floor <= BigUint::from_u64(128);
        n_ok && n_cyc_ok && b0_ok && self.collision_ok && mu_small
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ledger_is_internally_consistent() {
        let led = build();
        assert!(led.verify(), "ledger relations failed: {led:?}");
        assert!(led.collision_ok, "32(B0+1)^2(L0+1) <= q must hold");
    }

    #[test]
    fn sizes_match_the_note_table() {
        let led = build();
        // The note's approximate sizes: L0 ~ 2^50, N ~ 2^104, n ~ 2^51, attempts ~ 2^113.
        assert!((49..=51).contains(&led.l0.bit_len()), "L0 bits {}", led.l0.bit_len());
        assert!((103..=105).contains(&led.n_rows.bit_len()), "N bits {}", led.n_rows.bit_len());
        assert!((50..=52).contains(&led.n_cycles.bit_len()), "n bits {}", led.n_cycles.bit_len());
        assert!(
            (112..=114).contains(&led.attempts.bit_len()),
            "attempts bits {}",
            led.attempts.bit_len()
        );
    }
}
