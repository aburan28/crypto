//! Check cached Rust solver helpers against independent arithmetic references.
use crypto_lib::{
    cryptanalysis::{
        challenge_ladder::is_prime_u64,
        f4_fp::{normalise, Ordering, Poly},
    },
    gcd::int::inv_mod_u64,
};
use std::collections::BTreeMap;

const FIELDS: [u64; 6] = [2, 3, 4099, 65519, 2147483647, 4294967291];
const MODULI: [u64; 9] = [0, 1, 2, 3, 4099, 65519, 2147483647, 4294967291, 4294967294];
const SEED: u64 = 0xc729_8f31_46da_50b7;

fn next(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn reference_inverse(a: u64, m: u64) -> Option<u64> {
    if m == 0 {
        return None;
    }
    if m == 1 {
        return Some(0);
    }
    let (mut old_r, mut r) = (m as i128, (a % m) as i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_t, t) = (t, old_t - q * t);
    }
    if old_r != 1 {
        return None;
    }
    Some(old_t.rem_euclid(m as i128) as u64)
}

fn reference_normalise(terms: &[(Vec<u32>, u64)], p: u64) -> Poly {
    let mut merged = BTreeMap::<Vec<u32>, u64>::new();
    for (e, c) in terms {
        let v = merged.entry(e.clone()).or_insert(0);
        *v = ((*v as u128 + *c as u128) % p as u128) as u64;
    }
    merged.retain(|_, c| *c != 0);
    let Some((_, &leading)) = merged.last_key_value() else {
        return Vec::new();
    };
    let inverse = reference_inverse(leading, p).expect("prime field inverse");
    merged
        .into_iter()
        .rev()
        .map(|(e, c)| (e, ((c as u128 * inverse as u128) % p as u128) as u64))
        .collect()
}

fn main() {
    let mut args = std::env::args().skip(1);
    let mutation = match args.next().as_deref() {
        None => false,
        Some("--inject-normalisation-error") => true,
        _ => panic!("unknown argument"),
    };
    assert!(args.next().is_none());
    let mut sieve = vec![true; 100_001];
    sieve[0] = false;
    sieve[1] = false;
    for p in 2..=316 {
        if sieve[p] {
            for n in (p * p..sieve.len()).step_by(p) {
                sieve[n] = false;
            }
        }
    }
    for (n, &expected) in sieve.iter().enumerate() {
        assert_eq!(is_prime_u64(n as u64), expected, "primality n={n}");
    }
    for p in FIELDS {
        assert!(is_prime_u64(p), "declared field {p}");
    }
    let mut state = SEED;
    let mut inverse_checks = 0usize;
    for m in MODULI {
        for a in [0, 1, m.saturating_sub(1), m, m.saturating_add(1), u64::MAX] {
            assert_eq!(
                inv_mod_u64(a, m),
                reference_inverse(a, m),
                "inverse a={a} m={m}"
            );
            inverse_checks += 1;
        }
        for _ in 0..10_000 {
            let a = next(&mut state);
            assert_eq!(
                inv_mod_u64(a, m),
                reference_inverse(a, m),
                "inverse a={a} m={m}"
            );
            inverse_checks += 1;
        }
    }
    let mut normalisation_checks = 0usize;
    let mut injected = false;
    for p in FIELDS {
        for _ in 0..4096 {
            let variables = (next(&mut state) % 4 + 1) as usize;
            let count = (next(&mut state) % 25) as usize;
            let mut terms = Vec::with_capacity(count);
            for _ in 0..count {
                let e = (0..variables)
                    .map(|_| (next(&mut state) % 4) as u32)
                    .collect();
                let choice = next(&mut state) % 6;
                let c = match choice {
                    0 => 0,
                    1 => 1,
                    2 => p - 1,
                    3 => p,
                    4 => u64::MAX,
                    _ => next(&mut state),
                };
                terms.push((e, c));
            }
            let mut expected = reference_normalise(&terms, p);
            if mutation && !injected && !expected.is_empty() {
                expected[0].1 = (expected[0].1 + 1) % p;
                injected = true;
            }
            assert_eq!(
                normalise(&terms, p, Ordering::Lex),
                expected,
                "normalisation p={p}"
            );
            normalisation_checks += 1;
        }
    }
    assert!(!mutation || injected, "mutation was not exercised");
    println!(
        "primality_checks={} inverse_checks={} normalisation_checks={} fields={} seed={SEED:016x}",
        sieve.len(),
        inverse_checks,
        normalisation_checks,
        FIELDS.len()
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reference_inverse_handles_composites_and_edge_moduli() {
        assert_eq!(reference_inverse(0, 0), None);
        assert_eq!(reference_inverse(0, 1), Some(0));
        assert_eq!(reference_inverse(6, 15), None);
        assert_eq!(reference_inverse(7, 15), Some(13));
    }
    #[test]
    fn reference_normalisation_merges_cancels_and_makes_monic() {
        let terms = vec![
            (vec![2], 3),
            (vec![2], 4),
            (vec![0], 6),
            (vec![1], 5),
            (vec![1], 2),
        ];
        assert_eq!(reference_normalise(&terms, 7), vec![(vec![0], 1)]);
    }
}
