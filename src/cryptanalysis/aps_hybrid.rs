//! EXP-AMO-RH mechanism B (frozen protocol
//! `experiments/EXP-AMO-RH-PROTOCOL.md`): the join-table-seeded hybrid
//! enumeration. Both `S_3` pair tables are built exactly as the L4 join arm
//! does; the common keys are iterated in sorted `RootKey` order with the same
//! dedup semantics as `join_and_verify`; every candidate tuple is decided
//! with the native (non-F4) RR-divisor solver `solve_subset` instead of the
//! join arm's affine verification.
//!
//! Structural analysis (frozen as prediction P2): the join arm's per-candidate
//! affine check and the native decision decide the same link system on the
//! same candidate set — the common-key condition is exactly the vanishing of
//! the Sylvester resultant (exact per the L4 theorem), and `solve_subset`
//! decides the existence of a zero-sum for the same 4-tuple. The hybrid
//! therefore has the same per-draw success set and supply, with a different
//! per-candidate constant. The run measures it.
//!
//! No PCC claim, leaderboard row or speed claim is produced here.

use std::collections::HashSet;

use serde::Serialize;

use super::aps_pair_root_join::{build_pair_table, BasePoint, Ledger, RootKey};
use super::aps_receipts::pair_table_digest;
use super::aps_rr_divisor::{DecodedRoot, RootClass};
use super::aps_rr_native::{solve_subset, NativeCounters};
use super::prime_fast::{FastCurve, Pt};

/// The result of one hybrid case: the verified informative candidate tuples,
/// all decoded roots, the pair tables with their canonical digests (A2), and
/// the common-key count.
#[derive(Clone, Debug, Serialize)]
pub struct HybridOutcome {
    pub verified_tuples: HashSet<[usize; 4]>,
    pub roots: Vec<DecodedRoot>,
    pub digest_t1: String,
    pub digest_t2: String,
    pub common_keys: u64,
}

/// The hybrid arm on one drawn base with the given part index lists:
///
/// 1. build both pair tables exactly as `join_base` does (parts 0–1 and
///    2–3), fully charged to the ledger;
/// 2. iterate common keys in sorted `RootKey` order; for each, emit the
///    unique candidate index tuples from the two payload lists, deduplicated
///    by `idx` (same dedup semantics as `join_and_verify`);
/// 3. decide each candidate with the native solver `solve_subset` (charged
///    per base), collecting every verified root;
/// 4. `stop_on_success` ends at the first verified informative relation
///    (ladder mode); otherwise every candidate is decided (exhaustive).
pub fn hybrid_solve(
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    base: &[BasePoint],
    parts_idx: &[Vec<usize>],
    r: u64,
    led: &mut Ledger,
    ctr: &mut NativeCounters,
    stop_on_success: bool,
) -> Result<HybridOutcome, String> {
    let part_x: Vec<Vec<u64>> = (0..4)
        .map(|p| parts_idx[p].iter().map(|&i| base[i].x).collect())
        .collect();
    let a = curve.f.from_mont(curve.a);
    let b = curve.f.from_mont(curve.b);
    let t1 = build_pair_table(curve, &part_x[0], &part_x[1], &parts_idx[0], &parts_idx[1], a, b, led);
    let t2 = build_pair_table(curve, &part_x[2], &part_x[3], &parts_idx[2], &parts_idx[3], a, b, led);

    let digest_t1 = pair_table_digest(&t1);
    let digest_t2 = pair_table_digest(&t2);

    let mut seen: HashSet<[usize; 4]> = HashSet::new();
    let mut verified: HashSet<[usize; 4]> = HashSet::new();
    let mut all_roots: Vec<DecodedRoot> = Vec::new();
    let mut common_keys: u64 = 0;

    let mut keys: Vec<&RootKey> = t1.keys().collect();
    keys.sort_unstable();
    'keys: for key in keys {
        let Some(p2) = t2.get(key) else { continue };
        let p1 = &t1[key];
        led.join_probes += 1;
        common_keys += 1;
        for &(i1, i2) in p1 {
            for &(i3, i4) in p2 {
                let idx = [i1, i2, i3, i4];
                if !seen.insert(idx) {
                    continue;
                }
                led.candidate_tuples += 1;
                let x = [base[idx[0]].x, base[idx[1]].x, base[idx[2]].x, base[idx[3]].x];
                for root in solve_subset(curve, g, q, base, r, x, led, ctr) {
                    if matches!(root.class, RootClass::Verified { informative: true }) {
                        verified.insert(idx);
                    }
                    all_roots.push(root);
                }
                if stop_on_success
                    && all_roots
                        .iter()
                        .any(|d| matches!(d.class, RootClass::Verified { informative: true }))
                {
                    // ladder mode: stop at the first verified informative
                    // relation (the join arm's convention).
                    break 'keys;
                }
            }
        }
    }

    Ok(HybridOutcome {
        verified_tuples: verified,
        roots: all_roots,
        digest_t1: digest_t1.iter().map(|b| format!("{b:02x}")).collect(),
        digest_t2: digest_t2.iter().map(|b| format!("{b:02x}")).collect(),
        common_keys,
    })
}

// ─────────────────────────────────────────────────────────────────────────
// Tests (frozen test plan: H-parity + join set equality)
// ─────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::aps_pair_root_join::{
        draw_base, join_base, ladder_base_size, ladder_fixtures, target_scalar, toy_fixtures,
        validate_fixture, Fixture, GroupCtx,
    };
    use super::super::aps_rr_native::native_solve_whole_v;

    fn fx(id: &str, fixtures: &[Fixture]) -> Fixture {
        fixtures.iter().find(|f| f.id == id).copied().expect("fixture")
    }

    fn target_q(curve: &FastCurve, g: Pt, fixture: &Fixture, replicate: u8) -> Pt {
        let d = target_scalar(fixture.id, replicate, fixture.r);
        let mut qled = Ledger::default();
        let mut ctx = GroupCtx { f: &curve.f, a: curve.a, led: &mut qled };
        ctx.mul(g, d).expect("target construction")
    }

    fn balanced_parts(s: usize) -> Vec<Vec<usize>> {
        let part = s / 4;
        (0..4).map(|i| (i * part..(i + 1) * part).collect()).collect()
    }

    /// H-parity (frozen): on the toy fixtures, the hybrid's exhaustive
    /// verified set equals the exhaustive whole-V oracle's verified set.
    #[test]
    fn hybrid_matches_whole_v_oracle_on_toy_fixtures() {
        let fixtures = toy_fixtures();
        for id in ["T101", "T211", "T1009"] {
            let fixture = fx(id, &fixtures);
            let mut led = Ledger::default();
            let curve = validate_fixture(&fixture, false, &mut led).expect("valid fixture");
            let g = curve.point(fixture.g.0, fixture.g.1);
            let q = target_q(&curve, g, &fixture, 0);
            let base = draw_base(&curve, g, q, 16, fixture.id, 0, 0, &mut led).expect("base");
            let parts = balanced_parts(16);

            let mut hctr = NativeCounters::default();
            let mut hled = Ledger::default();
            let hybrid = hybrid_solve(&curve, g, q, &base, &parts, fixture.r, &mut hled, &mut hctr, false)
                .expect("hybrid");

            let mut octr = NativeCounters::default();
            let mut oled = Ledger::default();
            let (oracle_tuples, _oracle_roots) =
                native_solve_whole_v(&curve, &base, g, q, fixture.r, &mut oled, &mut octr);

            assert_eq!(
                hybrid.verified_tuples, oracle_tuples,
                "{id}: hybrid verified set must equal the whole-V oracle"
            );
            assert!(hctr.ledger_complete(), "{id}: hybrid must leave no uncharged fallback");
        }
    }

    /// P3 mechanism check (frozen): on the T16 first base, the hybrid's
    /// verified informative set equals the join arm's exhaustive informative
    /// set (same per-draw success set).
    #[test]
    fn hybrid_matches_join_arm_verified_set_on_t16() {
        let fixtures = ladder_fixtures();
        let fixture = fx("T16", &fixtures);
        let mut led = Ledger::default();
        let curve = validate_fixture(&fixture, false, &mut led).expect("valid fixture");
        let g = curve.point(fixture.g.0, fixture.g.1);
        let q = target_q(&curve, g, &fixture, 0);
        let s = ladder_base_size(fixture.r) as usize;
        let base = draw_base(&curve, g, q, s, fixture.id, 0, 0, &mut led).expect("base");
        let parts = balanced_parts(s);

        let mut hctr = NativeCounters::default();
        let mut hled = Ledger::default();
        let hybrid = hybrid_solve(&curve, g, q, &base, &parts, fixture.r, &mut hled, &mut hctr, false)
            .expect("hybrid");

        let mut jled = Ledger::default();
        let (_t1, _t2, outcomes, _summary) =
            join_base(&curve, g, q, &base, &parts, fixture.r, &mut jled, false).expect("join_base");
        let join_verified: HashSet<[usize; 4]> = outcomes
            .iter()
            .filter(|o| o.informative)
            .map(|o| {
                let mut idx = o.idx;
                idx.sort();
                idx
            })
            .collect();

        assert_eq!(
            hybrid.verified_tuples, join_verified,
            "T16: hybrid verified set must equal the join arm's informative set"
        );
        assert!(hctr.ledger_complete(), "T16: hybrid must leave no uncharged fallback");
    }

    /// Ladder mode (stop_on_success): the hybrid stops at the first
    /// informative relation and its ledger is a prefix-consistent subset of
    /// the exhaustive run's (never larger per candidate).
    #[test]
    fn hybrid_stop_on_success_finds_first_informative() {
        let fixtures = ladder_fixtures();
        let fixture = fx("T16", &fixtures);
        let mut led = Ledger::default();
        let curve = validate_fixture(&fixture, false, &mut led).expect("valid fixture");
        let g = curve.point(fixture.g.0, fixture.g.1);
        let q = target_q(&curve, g, &fixture, 0);
        let s = ladder_base_size(fixture.r) as usize;
        let base = draw_base(&curve, g, q, s, fixture.id, 0, 0, &mut led).expect("base");
        let parts = balanced_parts(s);

        let mut ctr1 = NativeCounters::default();
        let mut led1 = Ledger::default();
        let stop = hybrid_solve(&curve, g, q, &base, &parts, fixture.r, &mut led1, &mut ctr1, true)
            .expect("hybrid stop");
        assert!(!stop.verified_tuples.is_empty(), "T16 first base must find a relation");

        let mut ctr2 = NativeCounters::default();
        let mut led2 = Ledger::default();
        let exhaustive =
            hybrid_solve(&curve, g, q, &base, &parts, fixture.r, &mut led2, &mut ctr2, false)
                .expect("hybrid exhaustive");
        assert!(stop.verified_tuples.len() <= exhaustive.verified_tuples.len());
        // the stopped run's ledger never exceeds the exhaustive run's
        assert!(led1.candidate_tuples <= led2.candidate_tuples);
    }
}
#[cfg(test)]
mod debug_tests {
    use super::*;
    use super::super::aps_pair_root_join::{
        draw_base, join_base, ladder_base_size, ladder_fixtures, target_scalar, validate_fixture,
        Fixture, GroupCtx,
    };

    fn target_q(curve: &FastCurve, g: Pt, fixture: &Fixture, replicate: u8) -> Pt {
        let d = target_scalar(fixture.id, replicate, fixture.r);
        let mut qled = Ledger::default();
        let mut ctx = GroupCtx { f: &curve.f, a: curve.a, led: &mut qled };
        ctx.mul(g, d).expect("target construction")
    }

    fn balanced_parts(s: usize) -> Vec<Vec<usize>> {
        let part = s / 4;
        (0..4).map(|i| (i * part..(i + 1) * part).collect()).collect()
    }

    #[test]
    fn dbg_t16_first_base() {
        let fixtures = ladder_fixtures();
        let fixture = *fixtures.iter().find(|f| f.id == "T16").expect("T16");
        let mut led = Ledger::default();
        let curve = validate_fixture(&fixture, false, &mut led).expect("valid");
        let g = curve.point(fixture.g.0, fixture.g.1);
        let q = target_q(&curve, g, &fixture, 0);
        let s = ladder_base_size(fixture.r) as usize;
        let base = draw_base(&curve, g, q, s, fixture.id, 0, 0, &mut led).expect("base");
        let parts = balanced_parts(s);

        let mut jled = Ledger::default();
        let (_t1, _t2, outcomes, summary) =
            join_base(&curve, g, q, &base, &parts, fixture.r, &mut jled, false).expect("join");
        println!("JOIN: common_keys={} candidates={} outcomes={} informative={}",
            summary.common_keys, summary.candidate_tuples, outcomes.len(),
            outcomes.iter().filter(|o| o.informative).count());
        for o in outcomes.iter().filter(|o| o.informative).take(3) {
            println!("  informative idx={:?} d={:?}", o.idx, o.recovered_scalar);
        }

        let mut hctr = NativeCounters::default();
        let mut hled = Ledger::default();
        let hybrid = hybrid_solve(&curve, g, q, &base, &parts, fixture.r, &mut hled, &mut hctr, false).expect("hybrid");
        println!("HYBRID: verified={} roots={} common_keys={} candidate_tuples={}",
            hybrid.verified_tuples.len(), hybrid.roots.len(), hybrid.common_keys, hled.candidate_tuples);
        for d in hybrid.roots.iter().take(5) {
            println!("  root class={:?} x={:?} d={}", d.class, d.x, d.d);
        }
        assert!(true);
    }
}
