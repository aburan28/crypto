//! Structural H122 panel selector.  This file never constructs F_(p^3), a
//! Frobenius determinant, a candidate bit, or a scalar label.

use std::collections::BTreeSet;

fn pow_mod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut z = 1_u64;
    while e != 0 {
        if e & 1 == 1 {
            z = ((z as u128 * a as u128) % p as u128) as u64;
        }
        e >>= 1;
        if e != 0 {
            a = ((a as u128 * a as u128) % p as u128) as u64;
        }
    }
    z
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let mut d = 3_u64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

fn legendre(x: u64, p: u64) -> i8 {
    if x % p == 0 {
        0
    } else if pow_mod(x % p, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

fn curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut n = 1_u64;
    for x in 0..p {
        let rhs = (((x as u128 * x as u128 % p as u128) * x as u128
            + a as u128 * x as u128
            + b as u128)
            % p as u128) as u64;
        n += match legendre(rhs, p) {
            0 => 1,
            1 => 2,
            _ => 0,
        };
    }
    n
}

fn j_invariant(p: u64, a: u64, b: u64) -> u64 {
    let four_a3 = (4_u128 * pow_mod(a, 3, p) as u128 % p as u128) as u64;
    let twenty_seven_b2 = (27_u128 * pow_mod(b, 2, p) as u128 % p as u128) as u64;
    let den = (four_a3 + twenty_seven_b2) % p;
    let num = (1728_u128 * four_a3 as u128 % p as u128) as u64;
    (num as u128 * pow_mod(den, p - 2, p) as u128 % p as u128) as u64
}

fn main() {
    let mut emitted = 0_u32;
    let mut fingerprints = BTreeSet::new();
    for p in 43_u64..128 {
        if p % 4 != 3 || !is_prime(p) {
            continue;
        }
        'curves: for a in 1..p {
            for b in 1..p {
                let disc = (4_u128 * pow_mod(a, 3, p) as u128
                    + 27_u128 * pow_mod(b, 2, p) as u128)
                    % p as u128;
                if disc == 0 {
                    continue;
                }
                let r = curve_order(p, a, b);
                if r <= 31 || r == 3 || !is_prime(r) {
                    continue;
                }
                let j = j_invariant(p, a, b);
                let fingerprint = (p, j);
                if !fingerprints.insert(fingerprint) {
                    continue;
                }
                let trace = p as i64 + 1 - r as i64;
                let trace3 = trace * trace * trace - 3 * p as i64 * trace;
                let order3 = p * p * p + 1 - trace3 as u64;
                assert_eq!(order3 % r, 0);
                println!(
                    "p={p} a={a} b={b} r={r} trace={trace} j={j} order3={order3} kernel={}",
                    order3 / r
                );
                emitted += 1;
                break 'curves;
            }
        }
        if emitted == 4 {
            break;
        }
    }
    assert_eq!(emitted, 4);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_order_check() {
        assert_eq!(curve_order(5, 2, 1), 7);
        assert!(is_prime(43));
        assert!(!is_prime(49));
    }
}
