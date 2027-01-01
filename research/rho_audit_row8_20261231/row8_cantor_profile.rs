//! ROW8 PROFILE: where a Cantor group operation spends its field work.
//!
//! Study `research/rho_audit_row8_20261231`.  Reads the instrument's own
//! counters (`JCurve::row8_profile`) around a lock-step r-adding walk of
//! generic additions -- the group-operation mix of the executed negation
//! rho walk that prices row 8's rho reference -- and around doublings.
//!
//! Emits one JSON object per line on stdout.  No verdict is computed here.

use crypto_lib::cryptanalysis::genus_ladder as gl;
use gl::{random_f, JCurve};

fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn curve_for(p: u64, g: u32, mut seed: u64) -> Option<(JCurve, u64)> {
    for _ in 0..4096 {
        let f = random_f(p, g, seed);
        if let Ok(c) = JCurve::new(p, g, &f) {
            return Some((c, seed));
        }
        seed += 1;
    }
    None
}

fn row(tag: &str, p: u64, g: u32, cseed: u64, n: u64, d: &[u64; 17], calls: (u64, u64)) {
    let f = JCurve::ROW8_PROFILE_FIELDS;
    let mut parts: Vec<String> = Vec::new();
    parts.push(format!("\"kind\":\"{tag}\""));
    parts.push(format!("\"p\":{p},\"genus\":{g},\"curve_seed\":{cseed}"));
    parts.push(format!("\"ops_requested\":{n}"));
    parts.push(format!(
        "\"cantor_calls\":{},\"coprime_calls\":{}",
        calls.0, calls.1
    ));
    for i in 0..17 {
        parts.push(format!("\"{}\":{}", f[i], d[i]));
    }
    println!("{{{}}}", parts.join(","));
}

fn main() {
    let grid: Vec<(u32, Vec<u64>)> = vec![
        (3, vec![31, 8209]),
        (4, vec![31, 8209]),
        (6, vec![31, 53, 101, 211]),
        (7, vec![17, 31, 53]),
        (8, vec![11, 17, 31]),
        (10, vec![11, 13]),
    ];
    let n_ops: u64 = std::env::var("ROW8_OPS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20_000);
    for (g, primes) in &grid {
        for &p in primes {
            for base_seed in [3u64, 13, 64] {
                let Some((c, cseed)) = curve_for(p, *g, base_seed) else {
                    continue;
                };
                let mut st = 0xA5A5_0000u64 ^ cseed;
                // ADDENDUM 2026-12-31 (IC2 repair): generic group elements.
                // `random_divisor` at p = 11-53 returns a degenerate, low
                // degree divisor too often (cancelling repeated points), and
                // a table of those prices a group operation well below the
                // one row 8's recorded rho walk performs. The jump table of
                // an r-adding walk is [k_i] D0 for random k_i; built that way
                // the entries are generic elements of the Jacobian.
                let d0 = c.random_divisor(&mut st);
                let table: Vec<_> = (0..32)
                    .map(|_| {
                        st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                        c.mul_ltr(d0, mix64(st) | 1)
                    })
                    .collect();
                st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let mut a = c.mul_ltr(d0, mix64(st) | 1);
                // generic additions, r-adding walk shape
                let b0 = c.row8_profile();
                let k0 = c.row8_calls();
                for _ in 0..n_ops {
                    let j = (mix64(c.key_of(&a)) % 32) as usize;
                    a = c.cantor(a, table[j]);
                }
                let b1 = c.row8_profile();
                let k1 = c.row8_calls();
                let mut d = [0u64; 17];
                for i in 0..17 {
                    d[i] = b1[i] - b0[i];
                }
                row("walk_add", p, *g, cseed, n_ops, &d, (k1.0 - k0.0, k1.1 - k0.1));
                // doublings
                st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let mut a = c.mul_ltr(d0, mix64(st) | 1);
                let b0 = c.row8_profile();
                let k0 = c.row8_calls();
                for _ in 0..n_ops {
                    a = c.cantor(a, a);
                }
                let b1 = c.row8_profile();
                let k1 = c.row8_calls();
                let mut d = [0u64; 17];
                for i in 0..17 {
                    d[i] = b1[i] - b0[i];
                }
                row("double", p, *g, cseed, n_ops, &d, (k1.0 - k0.0, k1.1 - k0.1));
                std::hint::black_box(a);
            }
        }
    }
}
