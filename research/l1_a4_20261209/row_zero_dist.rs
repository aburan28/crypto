// Iteration 19: row-zero distribution measurement for the KEY LEMMA
// (max Z_row <= 3). For each (t, p) configuration: per-row zero counts of
// the reduced x-only S_3 on the Kummer grid, distribution, max, and the
// resulting per-row degree bound d >= K - max Z_row. Raw output is recorded
// in A4-START.md (iteration 19 addendum).
//
// Toy tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 row_zero_dist.rs -o row_zero_dist && ./row_zero_dist

fn pow_mod(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    r
}

fn f_elim(z1: u64, z2: u64, xr: u64, a: u64, b: u64, p: u64) -> u64 {
    let u1 = (pow_mod(z1, 3, p) + a * z1 % p + b) % p;
    let u2 = (pow_mod(z2, 3, p) + a * z2 % p + b) % p;
    let lhs = ((xr + z1 + z2) % p * ((z2 + p - z1) % p) % p
        * ((z2 + p - z1) % p) % p
        + p - (u1 + u2) % p)
        % p;
    let sq = lhs * lhs % p;
    let prod = 4 * u1 % p * u2 % p;
    (sq + p - prod) % p
}

fn is_curve_x(x: u64, a: u64, b: u64, p: u64) -> bool {
    let rhs = (pow_mod(x, 3, p) + a * x % p + b) % p;
    rhs != 0 && pow_mod(rhs, (p - 1) / 2, p) == 1
}

const CONFIGS: &[(u32, u64)] = &[
    (2, 17), (3, 17), (4, 17), (5, 97), (6, 193),
    (4, 97), (4, 193), (2, 97), (3, 97),
];

fn main() {
    println!("t p K | max Zrow dist(Z_row: count) | Zoff | d >= K-maxZrow");
    for &(t, p) in CONFIGS {
        let k = 1u64 << t;
        let mu: Vec<u64> = (1..p).filter(|z| pow_mod(*z, k, p) == 1).collect();
        let (a, b) = (2u64, 3u64);
        let xr = if p == 17 && is_curve_x(5, a, b, p) {
            5
        } else {
            (0..p).find(|x| is_curve_x(*x, a, b, p)).expect("no curve point")
        };
        let mut dist: Vec<(u64, usize)> = Vec::new();
        let mut mx = 0u64;
        let mut zoff = 0u64;
        for &z in &mu {
            let c = mu.iter()
                .filter(|z2| f_elim(z, **z2, xr, a, b, p) == 0)
                .count() as u64;
            mx = mx.max(c);
            zoff += c - 1; // the diagonal is always a zero
            match dist.iter_mut().find(|(v, _)| *v == c) {
                Some(e) => e.1 += 1,
                None => dist.push((c, 1)),
            }
        }
        dist.sort();
        println!("t={} p={} K={} | max={} dist={:?} | Zoff={} | d >= K-{} = {}",
                 t, p, k, mx, dist, zoff, mx, k - mx);
    }
}
