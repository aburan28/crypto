//! F₁₇ field arithmetic: pure-std, u64-backed, canonical values 0..16.
//!
//! Part of `research/s3_reduced_normalization_20261210/` — the reduced-S₃
//! normalization study for the Kummer m=2 tower over F₁₇ (fixes the broken
//! S₃ measurement of PR #7622; tracks the A4/H_T gap card). Every number
//! produced here is toy tier and tagged `[pcc:unverified]`.

pub const P: u64 = 17;

/// Canonical field element: an integer in `0..P`.
pub type F = u64;

#[inline]
pub fn add(a: F, b: F) -> F {
    (a + b) % P
}

#[inline]
pub fn sub(a: F, b: F) -> F {
    (a + P - b % P) % P
}

#[inline]
pub fn mul(a: F, b: F) -> F {
    (a % P) * (b % P) % P
}

#[inline]
pub fn neg(a: F) -> F {
    (P - a % P) % P
}

#[inline]
pub fn sqr(a: F) -> F {
    mul(a, a)
}

/// Square by repeated squaring-multiply. Exponent 0 returns 1.
pub fn pow(a: F, e: u64) -> F {
    let mut r: F = 1;
    let mut base = a % P;
    let mut e = e;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(r, base);
        }
        base = mul(base, base);
        e >>= 1;
    }
    r
}

/// Multiplicative inverse via Fermat (P is prime). inv(0) = 0.
#[inline]
pub fn inv(a: F) -> F {
    if a % P == 0 {
        0
    } else {
        pow(a, P - 2)
    }
}

/// Legendre symbol as an element: 1 for nonzero QR, P-1 for non-QR, 0 for 0.
#[inline]
pub fn legendre(a: F) -> F {
    pow(a, (P - 1) / 2)
}

#[inline]
pub fn is_qr(a: F) -> bool {
    a % P != 0 && legendre(a) == 1
}

/// A square root of `a` in F₁₇, or None if `a` is a non-QR. P ≡ 1 (mod 4),
/// so no simple exponent formula; P is tiny, so a lookup table is exact.
pub fn sqrt(a: F) -> Option<F> {
    if a % P == 0 {
        return Some(0);
    }
    if !is_qr(a) {
        return None;
    }
    for r in 1..P {
        if sqr(r) == a % P {
            return Some(r);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_axioms_on_all_pairs() {
        for a in 0..P {
            for b in 0..P {
                assert_eq!(add(a, b), add(b, a));
                assert_eq!(mul(a, b), mul(b, a));
                assert_eq!(add(a, neg(b)), sub(a, b));
            }
            assert_eq!(add(a, 0), a);
            assert_eq!(mul(a, 1), a);
            if a != 0 {
                assert_eq!(mul(a, inv(a)), 1);
            }
            assert_eq!(pow(a, 0), 1);
            assert_eq!(pow(a, 1), a % P);
        }
    }

    #[test]
    fn fermat_little_theorem() {
        for a in 1..P {
            assert_eq!(pow(a, P - 1), 1);
        }
    }

    #[test]
    fn sqrt_matches_squares() {
        let mut seen = vec![false; P as usize];
        for r in 0..P {
            let s = sqr(r);
            seen[s as usize] = true;
            // sqrt returns *a* square root (the smaller one); check the
            // defining property rather than a fixed branch.
            assert_eq!(sqrt(s).map(|q| sqr(q)), Some(s));
        }
        // Every QR has a square root; every non-QR does not.
        for a in 0..P {
            match sqrt(a) {
                Some(r) => assert_eq!(sqr(r), a % P),
                None => assert!(!is_qr(a)),
            }
        }
        assert_eq!(seen.iter().filter(|v| **v).count() as u64, (P + 1) / 2);
    }
}
