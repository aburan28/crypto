//! ROW8 PHASE 2: the genus-generic `NagaoJ` law against Cantor, on the
//! identical walk, at the row-8 cells.  Study
//! `research/rho_audit_row8_20261231`, `PROTOCOL_PHASE2.md`.
//!
//! Emits one JSON object per line on stdout: the identity control (C1), the
//! Cantor arm with its stage profile, the `NagaoJ` arm, and at genus 3 and 4
//! the `FastJ` anchor (C3).  No verdict is computed here.

use crypto_lib::cryptanalysis::genus_ladder as gl;
use crypto_lib::cryptanalysis::genus_ladder_fastgroup::FastJ;
use crypto_lib::cryptanalysis::genus_ladder_nagao::NagaoJ;
use gl::{random_f, JCurve, JDiv};
use sha2::{Digest, Sha256};

fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn curve_for(p: u64, g: u32, mut seed: u64) -> Option<(NagaoJ, u64)> {
    for _ in 0..4096 {
        let f = random_f(p, g, seed);
        if let Ok(nj) = NagaoJ::new(p, g, &f) {
            return Some((nj, seed));
        }
        seed += 1;
    }
    None
}

/// Affine points of the curve, in increasing `x`, at most `want` of them.
fn points(c: &JCurve, want: usize) -> Vec<JDiv> {
    let mut out = Vec::new();
    for x in 0..c.p() {
        for y in 0..c.p() {
            if let Some(d) = c.point(x, y) {
                out.push(d);
                break;
            }
        }
        if out.len() >= want {
            break;
        }
    }
    out
}

/// Control C1's degenerate battery at one curve: returns (cases, mismatches).
fn battery(nj: &NagaoJ, g: usize) -> (u64, u64) {
    let c = nj.curve();
    let mut st = 0xC1C1_0000u64 ^ 0xBEEF;
    let d0 = c.random_divisor(&mut st);
    let d = c.mul_ltr(d0, 0xDEAD_BEEF | 1);
    let nd = c.negate(d);
    let mut cases: Vec<(JDiv, JDiv)> = vec![
        (JDiv::IDENTITY, d),
        (d, JDiv::IDENTITY),
        (JDiv::IDENTITY, JDiv::IDENTITY),
        (d, nd),
        (nd, d),
        (d, d),
        (nd, nd),
    ];
    for k in 1..5u64 {
        for m in 1..5u64 {
            cases.push((c.mul_ltr(d0, k), c.mul_ltr(d0, m)));
        }
    }
    // divisors of degree below g, and pairs sharing one or all of their
    // support, built from lifted affine points
    let pts = points(c, 2 * g + 2);
    if pts.len() >= 2 * g {
        let mut low = JDiv::IDENTITY;
        for pt in pts.iter().take(g - 1) {
            low = c.cantor(low, *pt);
        }
        let mut full_a = JDiv::IDENTITY;
        for pt in pts.iter().take(g) {
            full_a = c.cantor(full_a, *pt);
        }
        // shares exactly the first point with full_a
        let mut share1 = *pts.first().expect("a lifted point");
        for pt in pts.iter().skip(g).take(g - 1) {
            share1 = c.cantor(share1, *pt);
        }
        // the same support as full_a, one point negated
        let mut share_all = JDiv::IDENTITY;
        for (i, pt) in pts.iter().take(g).enumerate() {
            let q = if i == 0 { c.negate(*pt) } else { *pt };
            share_all = c.cantor(share_all, q);
        }
        for pair in [
            (low, full_a),
            (full_a, low),
            (low, low),
            (full_a, share1),
            (share1, full_a),
            (full_a, share_all),
            (share_all, full_a),
            (share1, share_all),
        ] {
            cases.push(pair);
        }
    }
    let mut bad = 0u64;
    for (x, y) in &cases {
        if nj.add(*x, *y) != c.cantor(*x, *y) {
            bad += 1;
        }
    }
    (cases.len() as u64, bad)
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
    let n_id: u64 = std::env::var("ROW8_ID_PAIRS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20_000);
    let fields = JCurve::ROW8_PROFILE_FIELDS;

    for (g, primes) in &grid {
        for &p in primes {
            for base_seed in [3u64, 13, 64] {
                let Some((nj, cseed)) = curve_for(p, *g, base_seed) else {
                    continue;
                };
                let c = nj.curve();

                // ── control C1: identity on random generic pairs ───────
                nj.reset_tally();
                let mut st_id = 0xC1C1_0000u64 ^ cseed;
                let d0_id = c.random_divisor(&mut st_id);
                let mut mism = 0u64;
                for _ in 0..n_id {
                    st_id = st_id.wrapping_add(0x9E37_79B9_7F4A_7C15);
                    let x = c.mul_ltr(d0_id, mix64(st_id) | 1);
                    st_id = st_id.wrapping_add(0x9E37_79B9_7F4A_7C15);
                    let y = c.mul_ltr(d0_id, mix64(st_id) | 1);
                    if nj.add(x, y) != c.cantor(x, y) {
                        mism += 1;
                    }
                }
                let t = nj.tally();
                let (bcases, bbad) = battery(&nj, *g as usize);
                println!(
                    "{{\"kind\":\"identity\",\"p\":{p},\"genus\":{g},\"curve_seed\":{cseed},\
\"pairs\":{n_id},\"mismatches\":{mism},\"fast_ops\":{},\"fallback_ops\":{},\
\"trivial_ops\":{},\"battery_cases\":{bcases},\"battery_mismatches\":{bbad}}}",
                    t.fast_ops, t.fallback_ops, t.trivial_ops
                );

                // ── the measured walk (the phase-1 stream, unchanged) ──
                let mut st = 0xA5A5_0000u64 ^ cseed;
                let d0 = c.random_divisor(&mut st);
                let table: Vec<_> = (0..32)
                    .map(|_| {
                        st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                        c.mul_ltr(d0, mix64(st) | 1)
                    })
                    .collect();
                st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let start = c.mul_ltr(d0, mix64(st) | 1);

                // Cantor arm
                let mut a = start;
                let mut h = Sha256::new();
                let b0 = c.row8_profile();
                let k0 = c.row8_calls();
                for _ in 0..n_ops {
                    let j = (mix64(c.key_of(&a)) % 32) as usize;
                    a = c.cantor(a, table[j]);
                    h.update(c.key_of(&a).to_le_bytes());
                }
                let b1 = c.row8_profile();
                let k1 = c.row8_calls();
                let fp_c = format!("{:x}", h.finalize());
                let mut parts = vec![
                    format!("\"kind\":\"cantor\",\"p\":{p},\"genus\":{g},\"curve_seed\":{cseed}"),
                    format!("\"ops_requested\":{n_ops}"),
                    format!(
                        "\"cantor_calls\":{},\"coprime_calls\":{}",
                        k1.0 - k0.0,
                        k1.1 - k0.1
                    ),
                    format!("\"walk_fp\":\"{fp_c}\""),
                ];
                for i in 0..17 {
                    parts.push(format!("\"{}\":{}", fields[i], b1[i] - b0[i]));
                }
                println!("{{{}}}", parts.join(","));

                // NagaoJ arm, the identical walk
                nj.reset_tally();
                let mut a = start;
                let mut h = Sha256::new();
                for _ in 0..n_ops {
                    let j = (mix64(c.key_of(&a)) % 32) as usize;
                    a = nj.add(a, table[j]);
                    h.update(c.key_of(&a).to_le_bytes());
                }
                let fp_n = format!("{:x}", h.finalize());
                let t = nj.tally();
                println!(
                    "{{\"kind\":\"nagao\",\"p\":{p},\"genus\":{g},\"curve_seed\":{cseed},\
\"ops_requested\":{n_ops},\"walk_fp\":\"{fp_n}\",\"fast_ops\":{},\"fast_mul\":{},\
\"fast_inv\":{},\"fallback_ops\":{},\"fallback_mul\":{},\"fallback_inv\":{},\
\"trivial_ops\":{},\"reduce_iters\":{}}}",
                    t.fast_ops,
                    t.fast_mul,
                    t.fast_inv,
                    t.fallback_ops,
                    t.fallback_mul,
                    t.fallback_inv,
                    t.trivial_ops,
                    t.reduce_iters
                );
                std::hint::black_box(a);

                // FastJ anchor where it exists (control C3)
                if let Ok(fj) = FastJ::new(p, *g, &c.f_coeffs()) {
                    let mut a = start;
                    let mut h = Sha256::new();
                    fj.reset_tally();
                    for _ in 0..n_ops {
                        let j = (mix64(c.key_of(&a)) % 32) as usize;
                        a = fj.add(a, table[j]);
                        h.update(c.key_of(&a).to_le_bytes());
                    }
                    let fp_f = format!("{:x}", h.finalize());
                    let tf = fj.tally();
                    println!(
                        "{{\"kind\":\"fastj\",\"p\":{p},\"genus\":{g},\"curve_seed\":{cseed},\
\"ops_requested\":{n_ops},\"walk_fp\":\"{fp_f}\",\"fast_ops\":{},\"fast_mul\":{},\
\"fast_inv\":{},\"fallback_ops\":{},\"fallback_mul\":{},\"fallback_inv\":{}}}",
                        tf.fast_ops, tf.fast_mul, tf.fast_inv, tf.fallback_ops, tf.fallback_mul,
                        tf.fallback_inv
                    );
                    std::hint::black_box(a);
                }
            }
        }
    }
}
