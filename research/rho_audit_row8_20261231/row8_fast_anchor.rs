//! ROW8 ANCHOR: per-group-operation field work of `FastJ` and of `JCurve`
//! Cantor at the genera where a faster law exists (3 and 4), on the same
//! curves and the same walk, for the calibration and the out-of-sample
//! check of the bound.  Study `research/rho_audit_row8_20261231`.
//!
//! Emits one JSON object per line on stdout.  No verdict is computed here.

use crypto_lib::cryptanalysis::genus_ladder as gl;
use crypto_lib::cryptanalysis::genus_ladder_fastgroup::FastJ;
use gl::random_f;

fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn main() {
    let n_ops: u64 = std::env::var("ROW8_OPS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20_000);
    for g in [3u32, 4] {
        for p in [31u64, 8209] {
            for base in [3u64, 13, 64] {
                let mut cseed = base;
                let fj = loop {
                    let f = random_f(p, g, cseed);
                    match FastJ::new(p, g, &f) {
                        Ok(fj) => break Some(fj),
                        Err(_) => {
                            cseed += 1;
                            if cseed > base + 4096 {
                                break None;
                            }
                        }
                    }
                };
                let Some(fj) = fj else { continue };
                let c = fj.curve();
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
                let start = c.mul_ltr(d0, mix64(st) | 1);
                // Cantor arm, with the stage profile
                let mut a = start;
                let b0 = c.row8_profile();
                let k0 = c.row8_calls();
                for _ in 0..n_ops {
                    let j = (mix64(c.key_of(&a)) % 32) as usize;
                    a = c.cantor(a, table[j]);
                }
                let b1 = c.row8_profile();
                let k1 = c.row8_calls();
                let f = crypto_lib::cryptanalysis::genus_ladder::JCurve::ROW8_PROFILE_FIELDS;
                let mut parts = vec![
                    format!("\"kind\":\"cantor\",\"p\":{p},\"genus\":{g},\"curve_seed\":{cseed}"),
                    format!("\"ops_requested\":{n_ops}"),
                    format!(
                        "\"cantor_calls\":{},\"coprime_calls\":{}",
                        k1.0 - k0.0,
                        k1.1 - k0.1
                    ),
                ];
                for i in 0..17 {
                    parts.push(format!("\"{}\":{}", f[i], b1[i] - b0[i]));
                }
                println!("{{{}}}", parts.join(","));
                // FastJ arm, same walk
                fj.reset_tally();
                let mut a = start;
                for _ in 0..n_ops {
                    let j = (mix64(c.key_of(&a)) % 32) as usize;
                    a = fj.add(a, table[j]);
                }
                let t = fj.tally();
                println!(
                    "{{\"kind\":\"fastj\",\"p\":{p},\"genus\":{g},\"curve_seed\":{cseed},\
\"ops_requested\":{n_ops},\"fast_ops\":{},\"fast_mul\":{},\"fast_inv\":{},\
\"fallback_ops\":{},\"fallback_mul\":{},\"fallback_inv\":{}}}",
                    t.fast_ops, t.fast_mul, t.fast_inv, t.fallback_ops, t.fallback_mul, t.fallback_inv
                );
                std::hint::black_box(a);
            }
        }
    }
}
