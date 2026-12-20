//! Genus-3 P2 fake-resistant gate — reference harness (round 2).
//!
//! UNCOMPILED in the authoring session: `crypto_lib` exceeds the session disk
//! allowance (see ../ROUND2_FINDINGS.md §3). This is a reference against the
//! real `SmithIso` API; a disk-capable session builds and runs it (round 3).
//! No `[pcc]` claim attaches until it is compiled and run.
//!
//! It applies the round-1 gate (../PROTOCOL.md) to the genuine Smith (2,2,2)
//! P2 map and to the homomorphism-on-G fake, printing JSONL verdicts.
//!
//!   cargo run -p g3-p2-gate -- <p>        # default p = 11
//!
//! Arms:
//!   GENUINE  SmithIso::image / check_homomorphism / solve_public  -> expect PASS
//!   FAKE-F   abstract D |-> D+K: emits no Pic(X) class             -> expect REJECT at T1
//!   FAKE-F'' brute group-iso table: passes group gates, Theta(#J)  -> REJECT on cost (stub; §2)

// Paths verified against src/cryptanalysis/{smith_isogeny,smith_prop24,
// quartic_ladder}.rs on 2026-12-09: SmithIso uses smith_prop24::SplitMix64
// (smith_isogeny.rs:48) and quartic_ladder::{QIcParams, QArm}.
use crypto_lib::cryptanalysis::smith_isogeny::SmithIso;
use crypto_lib::cryptanalysis::smith_prop24::{SplitMix64, EXAMPLE1_F, EXAMPLE1_ND, EXAMPLE1_P};
use crypto_lib::cryptanalysis::smith_trigonal::Trigonal;
use crypto_lib::cryptanalysis::quartic_ladder::{QArm, QIcParams};
use serde_json::json;

const SEED: u64 = 20261209;

/// Find a toy Smith-positive `deg f = 7` curve at `p` (SmithIso::new errs when
/// the curve is not Smith-positive); return the first that builds.
fn find_smith_curve(p: u64) -> Option<(Vec<u64>, SmithIso)> {
    for idx in 0..20_000u64 {
        let mut rng = SplitMix64(SEED ^ (idx << 8) ^ p);
        // monic degree-7 f with random coefficients mod p
        let mut f: Vec<u64> = (0..7).map(|_| rng.below(p)).collect();
        f.push(1);
        if let Ok(si) = SmithIso::new(&f, p, SEED ^ idx) {
            return Some((f, si));
        }
    }
    None
}

fn main() {
    // Two modes: numeric `<p>` (random Smith-positive deg-7 curve, unchanged) and
    // `example1` (the crate's canonical Smith Example 1 over F_37, built via the
    // public API). The random search does not reproduce Example 1, and the toy 2LP
    // quartic solver can exhaust on other small-field curves, so T6 end-to-end
    // recovery is demonstrated on the curve the library's own test
    // `smith_isogeny::tests::ex1_planted_dlp_all_solvers` certifies recovers under
    // `QArm::Full`. Nothing under src/ is edited.
    let arg1 = std::env::args().nth(1).unwrap_or_else(|| "11".into());
    let (p, f, si) = if arg1 == "example1" {
        let (n1, n0, d1, d0) = EXAMPLE1_ND;
        let tr = match Trigonal::new(&EXAMPLE1_F, EXAMPLE1_P, n1, n0, d1, d0) {
            Ok(t) => t,
            Err(e) => {
                println!("{}", json!({"rec":"error","msg":e,"p":EXAMPLE1_P}));
                return;
            }
        };
        match SmithIso::from_trigonal_map(tr) {
            Ok(si) => (EXAMPLE1_P, EXAMPLE1_F.to_vec(), si),
            Err(e) => {
                println!("{}", json!({"rec":"error","msg":e,"p":EXAMPLE1_P}));
                return;
            }
        }
    } else {
        let p: u64 = arg1.parse().unwrap_or(11);
        match find_smith_curve(p) {
            Some((f, si)) => (p, f, si),
            None => {
                println!("{}", json!({"rec":"error","msg":"no Smith-positive deg-7 curve found","p":p}));
                return;
            }
        }
    };
    println!("{}", json!({"rec":"curve","p":p,"f":f,"order_JH":si.order.to_string(),
        "usable_points":si.pts.len()}));

    // ----- Arm GENUINE -----
    // T2/T3/T5: additivity, kernel = rational 2-torsion in S, order annihilation.
    let hom = si.check_homomorphism(64, SEED);
    let t235 = hom.all_pass();
    // HomReport's additivity/annihilated/two_torsion are (pass, total) tuples;
    // emit them as explicit [pass, total] arrays.
    println!("{}", json!({"rec":"genuine.T2T3T5",
        "additivity":[hom.additivity.0, hom.additivity.1],
        "annihilated":[hom.annihilated.0, hom.annihilated.1],
        "two_torsion":[hom.two_torsion.0, hom.two_torsion.1],
        "nonzero_images":hom.nonzero_images,"pass":t235}));

    // T1 + T4' well-definedness: image(D) is a Pic(X) class, representation- and
    // rng-independent.
    let mut rng = SplitMix64(SEED ^ 0xA1);
    let d = si.random_class(&mut rng);
    let mut ra = SplitMix64(SEED ^ 1);
    let mut rb = SplitMix64(SEED ^ 2);
    let (ia, ib) = (si.image(&d, &mut ra), si.image(&d, &mut rb));
    let t1_t4 = matches!((&ia, &ib), (Ok(a), Ok(b)) if si.tf.c.eq(a, b));
    println!("{}", json!({"rec":"genuine.T1T4","image_is_pic_class":ia.is_ok(),
        "rng_independent":t1_t4}));

    // T6 end-to-end: planted (G, T=[k]G) of prime order, transferred and solved
    // on the quartic, re-certified on J_H.
    match si.planted(64, SEED) {
        Ok(pl) => {
            // QIcParams has no Default; build the QArm::Full config the
            // smith_isogeny tests use (q == p for the toy base field).
            let params = QIcParams {
                arm: QArm::Full,
                nb: (3.0 * (p as f64).sqrt()).ceil() as usize,
                seed: 5,
                max_lines: 1 << 22,
                verify_relations: true,
            };
            let res = si.solve_public(&pl.g_h, &pl.t_h, SEED ^ 0x6, params);
            let (scalar, ok) = match &res {
                Ok(r) => (r.scalar, r.scalar == Some(pl.t)),
                Err(_) => (None, false),
            };
            println!("{}", json!({"rec":"genuine.T6","planted_k":pl.t,"r":pl.r,
                "recovered":scalar,"pass":ok}));
        }
        Err(e) => println!("{}", json!({"rec":"genuine.T6","error":e})),
    }

    // ----- Arm FAKE-F: the homomorphism-on-G (D |-> D+K abstractly) -----
    // There is no geometric map, so no Pic(X) class is produced; the abstract
    // quotient handle cannot be submitted to the quartic Diem solver. The gate
    // rejects at T1 by construction: the image side is Pic^0(X), not J_H/S.
    println!("{}", json!({"rec":"fakeF","emits_pic_class":false,
        "t1_pass":false,"verdict":"REJECT",
        "why":"abstract D|->D+K produces no divisor on X; nothing to feed run_diem"}));

    // ----- Arm FAKE-F'': brute group-iso table (stub) -----
    // Enumerate J_H(F_p) and Pic^0(X)(F_p), pick a random subgroup-respecting
    // isomorphism, output iota(D) as a PicClass. It passes T1/T2/T3/T5/T6 but its
    // construction enumerates #J_H = Theta(p^3); the cost gate rejects it as not
    // poly(log p) (no CountedTransfer-style local count). Full enumeration wiring
    // deferred to round 3 (needs plane_quartic_pic enumerators); the separation
    // is a cost argument (ROUND2_FINDINGS.md §2).
    println!("{}", json!({"rec":"fakeFpp","group_gates":"would pass (T1/T2/T3/T5/T6)",
        "construction_cost":"Theta(#J_H) = Theta(p^3) enumeration",
        "verdict":"REJECT on cost","note":"stub; full wiring is round 3"}));
}
