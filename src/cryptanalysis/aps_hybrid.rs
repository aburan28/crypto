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

/// The result of one hybrid case: the verified candidate tuples, all
/// decoded roots, the pair tables with their canonical digests (A2), and
/// the common-key count.
///
/// `verified_tuples` carries the whole-V oracle's semantics — every root
/// whose class is `Verified`, informative or the uninformative `B = 0`
/// class — so the frozen H-parity compares like with like. `informative_tuples`
/// is the recovery set (the `Verified { informative: true }` roots the
/// ladder mode stops on and the join arm's `informative` outcomes match).
#[derive(Clone, Debug, Serialize)]
pub struct HybridOutcome {
    pub verified_tuples: HashSet<[usize; 4]>,
    pub informative_tuples: HashSet<[usize; 4]>,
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
    let t1 = build_pair_table(
        curve,
        &part_x[0],
        &part_x[1],
        &parts_idx[0],
        &parts_idx[1],
        a,
        b,
        led,
    );
    let t2 = build_pair_table(
        curve,
        &part_x[2],
        &part_x[3],
        &parts_idx[2],
        &parts_idx[3],
        a,
        b,
        led,
    );

    let digest_t1 = pair_table_digest(&t1);
    let digest_t2 = pair_table_digest(&t2);

    let mut seen: HashSet<[usize; 4]> = HashSet::new();
    let mut verified: HashSet<[usize; 4]> = HashSet::new();
    let mut informative: HashSet<[usize; 4]> = HashSet::new();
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
                let x = [
                    base[idx[0]].x,
                    base[idx[1]].x,
                    base[idx[2]].x,
                    base[idx[3]].x,
                ];
                for root in solve_subset(curve, g, q, base, r, x, led, ctr) {
                    if let RootClass::Verified { informative: true } = root.class {
                        // the root's abscissae are the candidate's (the link
                        // system is built from them), so idx is the sorted
                        // base-index tuple — same semantics as the whole-V
                        // oracle's `verified_tuples`.
                        verified.insert(idx);
                        informative.insert(idx);
                        if stop_on_success {
                            // ladder mode: stop at the first verified
                            // informative relation (the join arm's convention).
                            all_roots.push(root);
                            break 'keys;
                        }
                    } else if let RootClass::Verified { .. } = root.class {
                        verified.insert(idx);
                    }
                    all_roots.push(root);
                }
            }
        }
    }

    Ok(HybridOutcome {
        verified_tuples: verified,
        informative_tuples: informative,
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
    use super::super::aps_pair_root_join::{
        affine_oracle, draw_base, join_base, ladder_base_size, ladder_fixtures, target_scalar,
        toy_fixtures, validate_fixture, Fixture, GroupCtx, LADDER_CAP,
    };
    use super::*;

    fn fx(id: &str, fixtures: &[Fixture]) -> Fixture {
        fixtures
            .iter()
            .find(|f| f.id == id)
            .copied()
            .expect("fixture")
    }

    fn target_q(curve: &FastCurve, g: Pt, fixture: &Fixture, replicate: u8) -> Pt {
        let d = target_scalar(fixture.id, replicate, fixture.r);
        let mut qled = Ledger::default();
        let mut ctx = GroupCtx {
            f: &curve.f,
            a: curve.a,
            led: &mut qled,
        };
        ctx.mul(g, d).expect("target construction")
    }

    fn balanced_parts(s: usize) -> Vec<Vec<usize>> {
        let part = s / 4;
        (0..4)
            .map(|i| (i * part..(i + 1) * part).collect())
            .collect()
    }

    /// Ladder attempt loop (frozen convention, `ladder_case`): draw bases
    /// until the hybrid exhaustively finds an informative relation, up to
    /// `LADDER_CAP` attempts. Returns (base, hybrid outcome, attempt).
    fn find_relation_base(
        curve: &FastCurve,
        g: Pt,
        q: Pt,
        fixture: &Fixture,
        replicate: u8,
        parts: &[Vec<usize>],
    ) -> (Vec<BasePoint>, HybridOutcome, u32) {
        let s = parts.iter().map(Vec::len).sum::<usize>();
        for attempt in 0..(LADDER_CAP as u32) {
            let mut led = Ledger::default();
            let base = draw_base(curve, g, q, s, fixture.id, replicate, attempt, &mut led)
                .expect("base draw");
            let mut ctr = NativeCounters::default();
            let mut hled = Ledger::default();
            let outcome = hybrid_solve(
                curve, g, q, &base, parts, fixture.r, &mut hled, &mut ctr, false,
            )
            .expect("hybrid");
            if !outcome.informative_tuples.is_empty() {
                return (base, outcome, attempt);
            }
        }
        panic!(
            "{} rep{}: no informative relation within LADDER_CAP attempts",
            fixture.id, replicate
        );
    }

    /// H-parity (frozen): on the toy fixtures, the hybrid's exhaustive
    /// verified set (all `Verified` classes) equals the exhaustive oracle's
    /// verified set. The oracle reference is the *transversal* affine oracle
    /// (`affine_oracle` over the part index lists) — the same reference the
    /// L4 toy-parity gate used (`join_tuples == oracle_tuples`). The
    /// join-seeded hybrid can only propose transversal candidates (one point
    /// per part: the pair tables are built per part pair), and the protocol's
    /// P3 records the 1/8.8 supply gap vs whole-V enumeration as persisting;
    /// a whole-V reference would contradict the protocol's own P3.
    #[test]
    fn hybrid_matches_transversal_oracle_on_toy_fixtures() {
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
            let hybrid = hybrid_solve(
                &curve, g, q, &base, &parts, fixture.r, &mut hled, &mut hctr, false,
            )
            .expect("hybrid");

            let mut oled = Ledger::default();
            let oracle =
                affine_oracle(&curve, &base, &parts, fixture.r, &mut oled).expect("oracle");
            let oracle_tuples: HashSet<[usize; 4]> = oracle.iter().map(|o| o.idx).collect();

            assert_eq!(
                hybrid.verified_tuples, oracle_tuples,
                "{id}: hybrid verified set must equal the transversal oracle"
            );
            assert!(
                hctr.ledger_complete(),
                "{id}: hybrid must leave no uncharged fallback"
            );
        }
    }

    /// P3 mechanism check (frozen): on the T16 first relation-finding base,
    /// the hybrid's informative set equals the join arm's exhaustive
    /// informative set (same per-draw success set). The ladder attempt loop
    /// is the frozen convention — attempt 0 need not find a relation.
    #[test]
    fn hybrid_matches_join_arm_verified_set_on_t16() {
        let fixtures = ladder_fixtures();
        let fixture = fx("T16", &fixtures);
        let mut led = Ledger::default();
        let curve = validate_fixture(&fixture, false, &mut led).expect("valid fixture");
        let g = curve.point(fixture.g.0, fixture.g.1);
        let q = target_q(&curve, g, &fixture, 0);
        let s = ladder_base_size(fixture.r) as usize;
        let parts = balanced_parts(s);

        let (base, hybrid, attempt) = find_relation_base(&curve, g, q, &fixture, 0, &parts);

        let mut jled = Ledger::default();
        let (_t1, _t2, outcomes, _summary) =
            join_base(&curve, g, q, &base, &parts, fixture.r, &mut jled, false).expect("join_base");
        let join_informative: HashSet<[usize; 4]> = outcomes
            .iter()
            .filter(|o| o.informative)
            .map(|o| {
                let mut idx = o.idx;
                idx.sort();
                idx
            })
            .collect();

        assert_eq!(
            hybrid.informative_tuples, join_informative,
            "T16 attempt {attempt}: hybrid informative set must equal the join arm's"
        );
    }

    /// Ladder mode (stop_on_success): on the first relation-finding base the
    /// hybrid stops at the first verified informative relation; its candidate
    /// count never exceeds the exhaustive run's.
    #[test]
    fn hybrid_stop_on_success_finds_first_informative() {
        let fixtures = ladder_fixtures();
        let fixture = fx("T16", &fixtures);
        let mut led = Ledger::default();
        let curve = validate_fixture(&fixture, false, &mut led).expect("valid fixture");
        let g = curve.point(fixture.g.0, fixture.g.1);
        let q = target_q(&curve, g, &fixture, 0);
        let s = ladder_base_size(fixture.r) as usize;
        let parts = balanced_parts(s);

        let (base, _exhaustive_probe, attempt) =
            find_relation_base(&curve, g, q, &fixture, 0, &parts);

        let mut ctr1 = NativeCounters::default();
        let mut led1 = Ledger::default();
        let stop = hybrid_solve(
            &curve, g, q, &base, &parts, fixture.r, &mut led1, &mut ctr1, true,
        )
        .expect("hybrid stop");
        assert!(
            !stop.informative_tuples.is_empty(),
            "T16 attempt {attempt}: stop mode must find a relation"
        );

        let mut ctr2 = NativeCounters::default();
        let mut led2 = Ledger::default();
        let exhaustive = hybrid_solve(
            &curve, g, q, &base, &parts, fixture.r, &mut led2, &mut ctr2, false,
        )
        .expect("hybrid exhaustive");
        assert!(stop.informative_tuples.len() <= exhaustive.informative_tuples.len());
        assert!(led1.candidate_tuples <= led2.candidate_tuples);
    }
}
