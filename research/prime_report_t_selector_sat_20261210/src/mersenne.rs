pub fn modulus(bits: u32) -> Result<u64, String> {
    if bits == 0 || bits >= 63 {
        return Err("Mersenne word width must be in 1..63".into());
    }
    Ok((1_u64 << bits) - 1)
}

pub fn add(bits: u32, left: u64, right: u64) -> u64 {
    let p = modulus(bits).unwrap();
    debug_assert!(left < p && right < p);
    let sum = left + right;
    let folded = (sum & p) + (sum >> bits);
    if folded == p {
        0
    } else {
        folded
    }
}

pub fn neg(bits: u32, value: u64) -> u64 {
    let p = modulus(bits).unwrap();
    debug_assert!(value < p);
    if value == 0 {
        0
    } else {
        p - value
    }
}

pub fn sub(bits: u32, left: u64, right: u64) -> u64 {
    add(bits, left, neg(bits, right))
}

pub fn mul(bits: u32, left: u64, right: u64) -> u64 {
    let p = u128::from(modulus(bits).unwrap());
    debug_assert!(u128::from(left) < p && u128::from(right) < p);
    let product = u128::from(left) * u128::from(right);
    let first = (product & p) + (product >> bits);
    let second = (first & p) + (first >> bits);
    if second == p {
        0
    } else {
        second as u64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exhaustive_small_mersenne_arithmetic_matches_integer_modulus() {
        for bits in [3, 5, 7] {
            let p = modulus(bits).unwrap();
            for left in 0..p {
                for right in 0..p {
                    assert_eq!(add(bits, left, right), (left + right) % p);
                    assert_eq!(sub(bits, left, right), (left + p - right) % p);
                    assert_eq!(
                        mul(bits, left, right),
                        (u128::from(left) * u128::from(right) % u128::from(p)) as u64
                    );
                }
            }
        }
    }
}
