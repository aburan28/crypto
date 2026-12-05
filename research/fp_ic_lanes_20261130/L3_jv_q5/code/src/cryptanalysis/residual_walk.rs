// Minimal shims for the helpers glv_invariant_base's root finder imports.
pub fn pow_mod(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
    b %= p;
    while e > 0 {
        if e & 1 == 1 { r = ((r as u128 * b as u128) % p as u128) as u64; }
        b = ((b as u128 * b as u128) % p as u128) as u64;
        e >>= 1;
    }
    r
}
pub fn inv_mod(a: u64, p: u64) -> u64 { pow_mod(a, p - 2, p) }
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 { return false; }
    let mut d = 2u64;
    while d * d <= n { if n % d == 0 { return false; } d += 1; }
    true
}
pub fn sqrt_mod(_n: u64, _p: u64) -> Option<u64> { unimplemented!("unused shim") }
