// Scratch differential check for the tuned inv_mod (i64 fast path vs the
// original i128 body).  Not landed.

fn inv_mod_old(a: u64, m: u64) -> u64 {
    let (mut old_r, mut r) = ((a % m) as i128, m as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s - q * s);
    }
    debug_assert_eq!(old_r, 1, "{a} is not invertible modulo {m}");
    old_s.rem_euclid(m as i128) as u64
}

fn inv_mod_new(a: u64, m: u64) -> u64 {
    if m < (1u64 << 32) {
        let (mut old_r, mut r) = ((a % m) as i64, m as i64);
        let (mut old_s, mut s) = (1i64, 0i64);
        while r != 0 {
            let q = old_r / r;
            (old_r, r) = (r, old_r - q * r);
            (old_s, s) = (s, old_s - q * s);
        }
        debug_assert_eq!(old_r, 1, "{a} is not invertible modulo {m}");
        return old_s.rem_euclid(m as i64) as u64;
    }
    inv_mod_old(a, m)
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    true
}

fn main() {
    // Every prime m < 300_000, every residue a in [1, m), plus adversarial
    // pairs (Fibonacci-like quotients, a = 1, a = m-1, quotients near m).
    let mut checked = 0u64;
    for m in (2..300_000u64).filter(|&m| is_prime(m)) {
        for a in 1..m {
            let got = inv_mod_new(a, m);
            let want = inv_mod_old(a, m);
            assert_eq!(got, want, "mismatch m={m} a={a}");
            assert_eq!(got * a % m, 1, "not inverse m={m} a={a}");
            checked += 1;
        }
    }
    // Fibonacci quotients up to 2^32 and near-boundary primes.
    let mut fib = [1u64, 2u64];
    for _ in 0..46 {
        let next = fib[0].wrapping_add(fib[1]);
        fib = [fib[1], next];
    }
    let big = [
        fib[1],             // ~2^32
        (1u64 << 32) - 1,   // largest below the boundary (composite)
        4_294_967_291u64,   // 2^32 - 5, prime just below the boundary
        8_191, 47, 59, 12_289,
    ];
    for &m in &big {
        if m < 3 {
            continue;
        }
        for &a in &[1u64, 2, m - 1, m / 2, m - 2] {
            if a == 0 || a >= m {
                continue;
            }
            if is_prime(m) && !m.is_multiple_of(a) {
                let got = inv_mod_new(a, m);
                let want = inv_mod_old(a, m);
                assert_eq!(got, want, "big mismatch m={m} a={a}");
                assert_eq!(got * a % m, 1, "big not inverse m={m} a={a}");
                checked += 1;
            }
        }
    }
    println!("OK: {checked} cases agree");
}