//! What the promoted Nagao law costs at **genus 5**, the one genus where it is
//! the only faster-than-Cantor option inside this crate.
//!
//! Why this exists.  `research/rho_audit_row8_20261231` measured the law at
//! g3, g4, g6, g7, g8 and g10.  It never measured **g5**.  In the crate
//! `MAX_GENUS = 5` with fixed-size `[u32; MAX_GENUS]` arrays, so g6-10 -- the
//! range where the study's 1.06x-1.87x was measured -- cannot be represented
//! at all, and FastJ already covers g3 and g4 faster than NagaoJ does.  That
//! leaves g5 carrying the whole in-crate case for the promotion, with no
//! measured number behind it.  This fills that gap.
//!
//! Method, copied from the study so the controls are comparable
//! (`PROTOCOL_PHASE2.md` §4, `RESULTS.md` §11): `FPM_1 = mul + 10 * inv`,
//! totals over 3 curve seeds x 20000 generic additions per cell, fallback
//! work included.  Both arms divide by the SAME denominator -- the number of
//! operations actually charged -- which is the defect `ADDENDUM.md` §20
//! found in the study's own analysis script and which is avoided here.
//!
//! g3 and g4 are measured too, as controls: if this harness is sound it must
//! land near the study's published 2.30x (g3 p8209 2.297) and 2.10x.  They
//! are controls, not new results.
//!
//! Everything printed is `[pcc:unverified]`: producer-run, no replay.

use crypto_lib::cryptanalysis::genus_ladder::{random_f, JCurve, JDiv};
use crypto_lib::cryptanalysis::genus_ladder_nagao::NagaoJ;

fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn law(p: u64, g: u32, mut cseed: u64) -> NagaoJ {
    loop {
        match NagaoJ::new(p, g, &random_f(p, g, cseed)) {
            Ok(nj) => return nj,
            Err(_) => cseed += 1,
        }
    }
}

/// `FPM_1 = mul + 10 * inv`, the study's unit.
fn fpm(mul: u64, inv: u64) -> f64 {
    mul as f64 + 10.0 * inv as f64
}

fn main() {
    const ADDS: usize = 20_000;
    const SEEDS: [u64; 3] = [3, 11, 29];

    println!("# NagaoJ vs Cantor, field work per group operation  [pcc:unverified]");
    println!("# FPM_1 = mul + 10*inv; {ADDS} generic additions x {} curve seeds per cell", SEEDS.len());
    println!("# g3, g4 are CONTROLS against the study (2.30x, 2.10x); g5 is the new cell.");
    println!();
    println!("| cell | Cantor FPM/op | NagaoJ FPM/op | factor | fast path | ops charged |");
    println!("|:--|--:|--:|--:|--:|--:|");

    for g in [3u32, 4, 5] {
        for p in [31u64, 1021, 8209] {
            let (mut c_fpm, mut n_fpm) = (0.0f64, 0.0f64);
            let (mut charged, mut fastops) = (0u64, 0u64);

            for (si, &cs) in SEEDS.iter().enumerate() {
                let nj = law(p, g, cs);
                let cv: &JCurve = nj.curve();
                cv.reset_tally();
                nj.reset_tally();

                let mut st = 0xC0FFEEu64 ^ ((g as u64) << 32) ^ (p << 8) ^ si as u64;
                let d0 = cv.random_divisor(&mut st);
                let pairs: Vec<(JDiv, JDiv)> = (0..ADDS)
                    .map(|_| {
                        st = mix64(st);
                        let x = cv.mul_ltr(d0, mix64(st) | 1);
                        st = mix64(st);
                        let y = cv.mul_ltr(d0, mix64(st) | 1);
                        (x, y)
                    })
                    .collect();

                // Cantor arm, measured on its own tally.
                cv.reset_tally();
                let c_before = cv.tally();
                for &(x, y) in &pairs {
                    std::hint::black_box(cv.cantor(x, y));
                }
                let c_after = cv.tally();
                let c_mul = c_after.mul.wrapping_sub(c_before.mul);
                let c_inv = c_after.inv.wrapping_sub(c_before.inv);

                // NagaoJ arm, identical pairs.
                nj.reset_tally();
                cv.reset_tally();
                for &(x, y) in &pairs {
                    std::hint::black_box(nj.add(x, y));
                }
                let t = nj.tally();

                // Same denominator for both arms: operations that did field
                // work.  Identity operands do none and are excluded from both.
                let ops = t.fast_ops + t.fallback_ops;
                if ops == 0 {
                    continue;
                }
                c_fpm += fpm(c_mul, c_inv);
                n_fpm += fpm(t.fast_mul + t.fallback_mul, t.fast_inv + t.fallback_inv);
                charged += ops;
                fastops += t.fast_ops;
            }

            if charged == 0 {
                println!("| g{g} p{p} | - | - | - | - | 0 (all trivial) |");
                continue;
            }
            let c_per = c_fpm / charged as f64;
            let n_per = n_fpm / charged as f64;
            println!(
                "| g{g} p{p} | {c_per:.1} | {n_per:.1} | {:.3} | {:.1}% | {charged} |",
                c_per / n_per,
                100.0 * fastops as f64 / charged as f64,
            );
        }
    }
}
