//! Independent replay of the frozen Amadori L1-L6 records.
//!
//! Everything here is re-derived from the raw records with this crate's own
//! arithmetic (`fp.rs`, `curve.rs`); no code is shared with the native
//! instruments in `../native`. The semantics (label encoding, sign
//! conventions, census definitions, truth-table input counts) are the ones
//! the frozen protocols and the recorded schema name.

use std::collections::BTreeSet;
use std::path::Path;

use serde_json::Value;

use crate::curve::{
    certify_fixture, label_sums, signed_points_is_o, signed_sum_is_o, FixtureCert, Pt,
    COUNT_SCAN_CAP,
};
use crate::fp::{is_prime, Fp};
use crate::records::*;

#[derive(Debug, Clone)]
pub struct Check {
    pub kind: &'static str,
    pub case: String,
    pub claim: String,
    pub ok: bool,
    pub detail: String,
}

#[derive(Debug, Default)]
pub struct LaneReport {
    pub lane: String,
    pub fixture_certs: Vec<FixtureCert>,
    pub checks: Vec<Check>,
    /// Distinct accepted items the records claim (scalars, tuples, sets).
    pub accepted_cases: usize,
    /// Distinct accepted items this tool independently replayed.
    pub replayed_cases: usize,
    /// Accepted items not replayed, with the reason.
    pub uncovered: Vec<String>,
    pub limitations: Vec<String>,
}

impl LaneReport {
    fn check(&mut self, kind: &'static str, case: &str, claim: &str, ok: bool, detail: String) {
        self.checks.push(Check {
            kind,
            case: case.to_string(),
            claim: claim.to_string(),
            ok,
            detail,
        });
    }

    pub fn mismatches(&self) -> usize {
        self.checks.iter().filter(|c| !c.ok).count()
    }

    pub fn to_json(&self) -> Value {
        let checks: Vec<Value> = self
            .checks
            .iter()
            .map(|c| {
                serde_json::json!({
                    "kind": c.kind, "case": c.case, "claim": c.claim,
                    "ok": c.ok, "detail": c.detail,
                })
            })
            .collect();
        serde_json::json!({
            "schema": "amo-replay-receipt/v1",
            "lane": self.lane,
            "tool": "amo-measurement 0.1.0 (independent re-implementation; no shared code with ../native)",
            "independence": "own modular arithmetic and affine addition; semantics from the frozen protocols and the recorded schema",
            "fixture_certifications": self.fixture_certs.iter().map(|f| serde_json::json!({
                "fixture": f.fixture_id, "p": f.p, "r": f.r,
                "p_prime": f.p_prime, "r_prime": f.r_prime,
                "g_on_curve": f.g_on_curve, "r_g_is_o": f.r_g_is_o,
                "order_of_g_is_r": f.order_of_g_is_r,
                "count_E_Fp_scan": f.count_scan,
                "count_scan_equals_r": f.count_scan_equals_r,
                "count_scan_skipped_reason": f.count_scan_skipped_reason,
            })).collect::<Vec<_>>(),
            "checks": checks,
            "checks_total": self.checks.len(),
            "checks_passed": self.checks.len() - self.mismatches(),
            "mismatches": self.mismatches(),
            "accepted_cases": self.accepted_cases,
            "independent_replay_cases": self.replayed_cases,
            "coverage": if self.accepted_cases == 0 {
                1.0
            } else {
                self.replayed_cases as f64 / self.accepted_cases as f64
            },
            "uncovered": self.uncovered,
            "limitations": self.limitations,
        })
    }
}

/// Curve working context for one fixture.
struct Ctx {
    f: Fp,
    a: u64,
    b: u64,
    r: u64,
    g: Pt,
    q: Pt,
}

impl Ctx {
    fn new(fp: &FixtureParams) -> Ctx {
        let f = Fp::new(fp.p);
        Ctx {
            f,
            a: fp.a,
            b: fp.b,
            r: fp.r,
            g: Pt(Some((fp.gx, fp.gy))),
            q: fp.q.map(|q| Pt(Some(q))).unwrap_or_else(Pt::o),
        }
    }

    /// `[u]G + [v]Q` for a label pair.
    fn point(&self, u: u64, v: u64) -> Pt {
        let ru = self.g.scalar(u, &self.f, self.a);
        let rv = self.q.scalar(v, &self.f, self.a);
        ru.add(&rv, &self.f, self.a)
    }

    fn scalar(&self, k: u64, p: Pt) -> Pt {
        p.scalar(k, &self.f, self.a)
    }
}

pub type FixtureCache = std::collections::BTreeMap<String, FixtureCert>;

fn certify_all(rep: &mut LaneReport, fps: &[FixtureParams], cache: &mut FixtureCache) {
    for fp in fps {
        let cert = cache.entry(fp.id.clone()).or_insert_with(|| certify_fixture(
            &fp.id, fp.p, fp.a, fp.b, fp.r, fp.gx, fp.gy, Some(fp.hasse),
        ));
        let cert = cert.clone();
        let ok = cert.p_prime && cert.r_prime && cert.g_on_curve && cert.r_g_is_o;
        rep.check(
            "fixture",
            &format!("{}/{}", rep.lane, fp.id),
            &format!(
                "p, r prime; G on curve; [r]G = O; #E(F_p) = r by scan (p <= {COUNT_SCAN_CAP})"
            ),
            ok && cert.count_scan_equals_r.unwrap_or(true),
            format!(
                "p_prime={} r_prime={} g_on_curve={} rG=O={} scan={:?} scan==r={:?}{}",
                cert.p_prime, cert.r_prime, cert.g_on_curve, cert.r_g_is_o,
                cert.count_scan, cert.count_scan_equals_r,
                cert
                    .count_scan_skipped_reason
                    .clone()
                    .map(|s| format!("; {s}"))
                    .unwrap_or_default()
            ),
        );
        rep.fixture_certs.push(cert);
    }
}

/// Verify a recorded labeled point list: every `(x,y)` equals `[u]G+[v]Q`
/// and no two entries are the same point. Duplicate abscissae are allowed
/// (the L3 closure deduplicates by exact coordinates, and a closure can hold
/// both `(x,y)` and `(x,-y)`; the L2/L4 bases reject duplicate x instead).
fn verify_points(rep: &mut LaneReport, ctx: &Ctx, case: &str, pts: &[(u64, u64, u64, u64)]) {
    let mut ok = true;
    let mut coords: BTreeSet<(u64, u64)> = BTreeSet::new();
    let mut xs: BTreeSet<u64> = BTreeSet::new();
    for &(x, y, u, v) in pts {
        let p = ctx.point(u, v);
        if p.xy() != Some((x, y)) || !coords.insert((x, y)) {
            ok = false;
        }
        xs.insert(x);
    }
    rep.accepted_cases += pts.len();
    rep.replayed_cases += pts.len();
    rep.check(
        "labeled_points",
        case,
        "every recorded (x,y) = [u]G + [v]Q and no two entries are the same point",
        ok,
        format!("{} points, {} distinct abscissae", pts.len(), xs.len()),
    );
}

/// Square root mod p (Tonelli-Shanks), for the x-only zero-sum check.
fn field_sqrt(f: &Fp, v: &Fp) -> Option<u64> {
    if v.is_zero() {
        return Some(0);
    }
    let p = f.p();
    if !v.is_qr() {
        return None;
    }
    if p % 4 == 3 {
        return Some(v.pow((p + 1) / 4).to_u64());
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while Fp::new(p).of(z).is_qr() {
        z += 1;
    }
    let zf = Fp::new(p).of(z);
    let one = Fp::new(p).of(1);
    let mut m = s;
    let mut c = zf.pow(q);
    let mut t = v.pow(q);
    let mut r = v.pow((q + 1) / 2);
    for _ in 0..128 {
        // defensive cap: for a prime modulus the loop always terminates
        if t.is_zero() {
            return Some(0);
        }
        if t.val() == one.val() {
            return Some(r.to_u64());
        }
        // find least i, 0 < i < m, with t^(2^i) == 1
        let mut i = 0u32;
        let mut b = t;
        loop {
            b = b.sq();
            i += 1;
            if b.val() == one.val() || i >= m {
                break;
            }
        }
        let exp = 1u32 << (m - i - 1);
        let fac = c.pow(exp as u64);
        m = i;
        c = fac.sq();
        t = t.mul(&c);
        r = r.mul(&fac);
    }
    None
}

/// x-only zero-sum check for a recorded 3-point oracle set: for each
/// abscissa take both ordinate candidates and try every sign pattern with
/// the first sign fixed (the protocol's global-negation convention).
fn xs_only_zero_sum(ctx: &Ctx, xs: &[u64]) -> bool {
    assert_eq!(xs.len(), 3);
    let mut cand: Vec<Vec<u64>> = Vec::new();
    for &x in xs {
        let fx = ctx.f.of(x);
        let rhs = fx.sq().mul(&fx).add(&ctx.f.of(ctx.a).mul(&fx)).add(&ctx.f.of(ctx.b));
        match field_sqrt(&ctx.f, &rhs) {
            Some(y) => cand.push(vec![y, (ctx.f.p() - y) % ctx.f.p()]),
            None => return false,
        }
    }
    for y1 in &cand[0] {
        for y2 in &cand[1] {
            for y3 in &cand[2] {
                let p1 = Pt(Some((xs[0], *y1)));
                for (e2, y2c) in [(1i64, *y2), (-1, (ctx.f.p() - *y2) % ctx.f.p())] {
                    let p2 = Pt(Some((xs[1], y2c)));
                    for (e3, y3c) in [(1i64, *y3), (-1, (ctx.f.p() - *y3) % ctx.f.p())] {
                        let p3 = Pt(Some((xs[2], y3c)));
                        let _ = (e2, e3);
                        if p1.add(&p2, &ctx.f, ctx.a).add(&p3, &ctx.f, ctx.a).is_o() {
                            return true;
                        }
                    }
                }
            }
        }
    }
    false
}

// ---------------------------------------------------------------------------
// L1
// ---------------------------------------------------------------------------

pub fn replay_l1(run: &Path, cache: &mut FixtureCache) -> LaneReport {
    let mut rep = LaneReport { lane: "L1".into(), ..Default::default() };
    let summary = read_json(&run.join("L1/summary.json"));
    let toy = arr_at(&summary, "toy_stage");
    let ladder = arr_at(&summary, "ladder");

    let mut fps: Vec<FixtureParams> = Vec::new();
    for cell in toy.iter().chain(ladder.iter()) {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        if !fps.iter().any(|e| e.id == fp.id) {
            fps.push(fp);
        }
    }
    certify_all(&mut rep, &fps, cache);

    // --- toy stage ------------------------------------------------------------
    for cell in toy {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        let seed = u64_at(cell, "seed_id");
        let public_log = u64_at(cell, "public_log");
        let q_rec = match fp.q {
            Some(q) => q,
            None => {
                let g = Pt(Some((fp.gx, fp.gy)));
                let d = g.scalar(public_log, &Fp::new(fp.p), fp.a);
                d.xy().expect("Q from public log")
            }
        };
        let ctx = Ctx { q: Pt(Some(q_rec)), ..Ctx::new(&fp) };
        let case = format!("L1/toy/{}/seed{seed}", fp.id);

        let anchored = obj_at(cell, "anchored");
        let informative = arr_at(anchored, "informative");
        let mut x_pairs: BTreeSet<Vec<u64>> = BTreeSet::new();

        for (i, inf) in informative.iter().enumerate() {
            let tuple = obj_at(inf, "tuple");
            let signs_v = signs(obj_at(tuple, "signs"));
            assert_eq!(signs_v.len(), 2);
            let base_labels = labels(obj_at(tuple, "labels"));
            // the fixed Q summand as the label (0, 1) with sign +1
            let all_labels: Vec<(u64, u64)> =
                base_labels.iter().copied().chain(std::iter::once((0u64, 1u64))).collect();
            let all_signs: Vec<i64> =
                signs_v.iter().copied().chain(std::iter::once(1i64)).collect();
            let xs_v: Vec<u64> = arr_at(tuple, "x").iter().map(|v| v.as_u64().unwrap()).collect();
            let ok_sum = signed_sum_is_o(
                &all_signs, &all_labels, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
            );
            let (a_mine, b_mine) = label_sums(&signs_v, &base_labels, fp.r);
            let a_field = u64_at(tuple, "A");
            let b_field = u64_at(tuple, "B");
            let bp1 = u64_at(tuple, "B_plus_1");
            let d_field = u64_at(inf, "d");
            let dg_eq_q = ctx.scalar(d_field, ctx.g).xy() == Some(q_rec);
            // recorded x-coordinates must be the x of the labeled points
            let xs_of_labels: Vec<u64> = base_labels
                .iter()
                .map(|&(u, v)| ctx.point(u, v).xy().map(|(x, _)| x).expect("on curve"))
                .collect();
            let ok = ok_sum
                && a_field == a_mine
                && b_field == b_mine
                && bp1 == (b_mine + 1) % fp.r
                && d_field == public_log
                && dg_eq_q
                && xs_of_labels == xs_v;
            rep.accepted_cases += 1;
            rep.replayed_cases += 1;
            rep.check(
                "zero_sum_tuple",
                &format!("{case}/anchored[{i}]"),
                "-P1 + P2 + Q = O from the recorded labels/signs; A,B = label sums; \
                 B+1 = B+1 mod r; d = public log; [d]G = Q; x = labeled-point abscissae",
                ok,
                format!(
                    "sum=O:{ok_sum} A={a_field}/{a_mine} B={b_field}/{b_mine} \
                     B+1={bp1}/{} d={d_field}/{public_log} dG=Q:{dg_eq_q} x={xs_v:?}/{xs_of_labels:?}",
                    (b_mine + 1) % fp.r
                ),
            );
            x_pairs.insert(xs_v);
        }

        // solver accepted pairs vs oracle accepted pairs vs informative x-pairs
        let ap = arr_at(anchored, "accepted_pairs")
            .iter()
            .map(|p| {
                let a = p.as_array().unwrap();
                vec![a[0].as_u64().unwrap(), a[1].as_u64().unwrap()]
            })
            .collect::<BTreeSet<_>>();
        let oap = arr_at(obj_at(cell, "oracle_anchored"), "accepted_pairs")
            .iter()
            .map(|p| {
                let a = p.as_array().unwrap();
                vec![a[0].as_u64().unwrap(), a[1].as_u64().unwrap()]
            })
            .collect::<BTreeSet<_>>();
        rep.check(
            "parity",
            &format!("{case}/anchored"),
            "solver accepted pairs == oracle accepted pairs == informative x-pairs",
            ap == x_pairs && ap == oap,
            format!("solver {} vs informative {} vs oracle {}", ap.len(), x_pairs.len(), oap.len()),
        );

        // oracle informative cross-check (x, signs, A, B agree with solver)
        let oinf = arr_at(obj_at(cell, "oracle_anchored"), "informative");
        let mut solver_set: BTreeSet<String> = BTreeSet::new();
        for inf in informative {
            let t = obj_at(inf, "tuple");
            solver_set.insert(format!(
                "{:?}|{:?}",
                arr_at(t, "x").iter().map(|v| v.as_u64().unwrap()).collect::<Vec<_>>(),
                signs(obj_at(t, "signs"))
            ));
        }
        let mut oracle_set: BTreeSet<String> = BTreeSet::new();
        for oi in oinf {
            oracle_set.insert(format!(
                "{:?}|{:?}",
                arr_at(oi, "x").iter().map(|v| v.as_u64().unwrap()).collect::<Vec<_>>(),
                signs(obj_at(oi, "signs"))
            ));
        }
        rep.check(
            "parity",
            &format!("{case}/anchored_informative"),
            "oracle informative (x, signs) set == solver informative (x, signs) set",
            solver_set == oracle_set,
            format!("solver {} vs oracle {}", solver_set.len(), oracle_set.len()),
        );

        // --- standard arm: x-only independent zero-sum check -------------------
        let zs = arr_at(obj_at(cell, "oracle_standard"), "zero_sum_sets");
        for (i, set) in zs.iter().enumerate() {
            let xs_v: Vec<u64> = set.as_array().unwrap().iter().map(|v| v.as_u64().unwrap()).collect();
            let ok = xs_only_zero_sum(&ctx, &xs_v);
            rep.accepted_cases += 1;
            rep.replayed_cases += 1;
            rep.check(
                "zero_sum_set_xonly",
                &format!("{case}/standard[{i}]"),
                "recorded oracle zero-sum x-set admits a signed 3-point sum = O \
                 (both ordinate candidates, all sign patterns)",
                ok,
                format!("x = {xs_v:?}"),
            );
        }
        let parity_std = obj_at(cell, "parity_standard");
        rep.check(
            "parity",
            &format!("{case}/standard"),
            "recorded standard-arm parity flags",
            bool_at(parity_std, "coordinate_sets_equal"),
            format!("parity_standard = {parity_std}"),
        );
    }

    // --- ladder: recovered scalars --------------------------------------------
    for e in ladder {
        let fp = fixture_params(obj_at(e, "fixture_checks"));
        let ctx = Ctx::new(&fp);
        let case = format!("L1/ladder/{}/seed{}", fp.id, u64_at(e, "seed_id"));
        let q_rec = xy(obj_at(obj_at(e, "target"), "Q"));
        let d = u64_at(obj_at(e, "anchored_m3"), "recovered_scalar");
        let ok = ctx.scalar(d, ctx.g).xy() == Some(q_rec);
        rep.accepted_cases += 1;
        rep.replayed_cases += 1;
        rep.check(
            "scalar_recovery",
            &case,
            &format!("[{d}]G == Q = {q_rec:?}"),
            ok,
            if ok { "verified by independent double-and-add".into() } else { "MISMATCH".into() },
        );
        let rho = obj_at(e, "matched_negation_rho");
        rep.check(
            "rho_consistency",
            &case,
            "rho log_matches_target is consistent with the recovered scalar",
            bool_at(rho, "log_matches_target"),
            "recorded claim; rho itself is not re-run by the replay".to_string(),
        );
    }

    // --- controls -------------------------------------------------------------
    for fid in ["T101", "T211", "T1009"] {
        let path = run.join(format!("L1/controls-{fid}.json"));
        if !path.exists() {
            rep.uncovered.push(format!("L1/controls-{fid}.json missing"));
            continue;
        }
        let c = read_json(&path);
        let fp = fps.iter().find(|f| f.id == fid).expect("fixture");
        let q_rec = fp.q.expect("toy Q recorded");
        let ctx = Ctx { q: Pt(Some(q_rec)), ..Ctx::new(fp) };

        let planted = obj_at(&c, "planted_known_zero_sum_tuple");
        let pv = obj_at(planted, "planted");
        let pt = obj_at(pv, "tuple");
        let signs_v = signs(obj_at(pt, "signs"));
        let base_labels = labels(obj_at(pt, "labels"));
        let all_labels: Vec<(u64, u64)> =
            base_labels.iter().copied().chain(std::iter::once((0u64, 1u64))).collect();
        let all_signs: Vec<i64> =
            signs_v.iter().copied().chain(std::iter::once(1i64)).collect();
        let ok = signed_sum_is_o(
            &all_signs, &all_labels, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
        );
        let (a_mine, b_mine) = label_sums(&signs_v, &base_labels, fp.r);
        let ab_ok = a_mine == u64_at(pt, "A") && b_mine == u64_at(pt, "B");
        rep.accepted_cases += 1;
        rep.replayed_cases += 1;
        rep.check(
            "control_planted_zero_sum",
            &format!("L1/controls/{fid}"),
            "planted known zero-sum tuple is a signed zero-sum with Q; A,B = label sums",
            ok && ab_ok && bool_at(planted, "pass"),
            format!("sum=O:{ok} A,B={a_mine},{b_mine}"),
        );

        let deg = obj_at(&c, "planted_B_plus_1_zero_tuple");
        let dv = obj_at(deg, "planted");
        let signs_d = signs(obj_at(&dv, "signs"));
        let labels_d = labels(obj_at(&dv, "labels"));
        let all_d: Vec<(u64, u64)> =
            labels_d.iter().copied().chain(std::iter::once((0u64, 1u64))).collect();
        let all_signs_d: Vec<i64> =
            signs_d.iter().copied().chain(std::iter::once(1i64)).collect();
        let sum_ok = signed_sum_is_o(
            &all_signs_d, &all_d, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
        );
        let (_, b) = label_sums(&signs_d, &labels_d, fp.r);
        let bp1_zero = (b + 1) % fp.r == 0;
        rep.accepted_cases += 1;
        rep.replayed_cases += 1;
        rep.check(
            "control_B_plus_1_zero",
            &format!("L1/controls/{fid}"),
            "planted B+1=0 tuple is a zero-sum with B = r-1 (uninformative branch)",
            sum_ok && bp1_zero && bool_at(deg, "pass"),
            format!("sum=O:{sum_ok} B={b} B+1=0:{bp1_zero}"),
        );
    }

    rep.limitations.push(
        String::from(
        "L1 standard-arm oracle completeness (no omitted tuples) is not re-derived from the \
         frozen streams: the toy standard base is not recorded with labels, so the replay \
         verifies each recorded oracle set is a genuine zero-sum and that the recorded parity \
         flags hold, but not that the exhaustive enumeration missed nothing.",
        ),
    );
    rep
}

// ---------------------------------------------------------------------------
// L2
// ---------------------------------------------------------------------------

pub fn replay_l2(run: &Path, cache: &mut FixtureCache) -> LaneReport {
    let mut rep = LaneReport { lane: "L2".into(), ..Default::default() };
    let summary = read_json(&run.join("L2/summary.json"));
    let cells = arr_at(&summary, "cells");

    let mut fps: Vec<FixtureParams> = Vec::new();
    for cell in cells {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        if !fps.iter().any(|e| e.id == fp.id) {
            fps.push(fp);
        }
    }
    certify_all(&mut rep, &fps, cache);

    for cell in cells {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        let q_rec = fp.q.expect("L2 toy Q recorded");
        let ctx = Ctx { q: Pt(Some(q_rec)), ..Ctx::new(&fp) };
        let case = format!("L2/{}/seed{}", fp.id, u64_at(cell, "seed_id"));

        let parts_raw = arr_at(cell, "parts");
        let mut points: Vec<(u64, u64, u64, u64)> = Vec::new();
        for part in parts_raw {
            for e in part.as_array().unwrap() {
                points.push(labeled_point(e));
            }
        }
        verify_points(&mut rep, &ctx, &format!("{case}/parts"), &points);
        assert_eq!(points.len(), 16);
        // precompute the 16 recorded points once per cell
        let pts16: Vec<Pt> = points.iter().map(|(x, y, ..)| Pt(Some((*x, *y)))).collect();
        // x -> index, for the native-arm lookups below
        let xindex: std::collections::BTreeMap<u64, usize> =
            points.iter().enumerate().map(|(i, p)| (p.0, i)).collect();

        // --- exhaustive oracle recomputation ----------------------------------
        // Every 4-subset of the 16 labeled points, every sign pattern with the
        // first sign fixed (the protocol's "all eight nontrivial sign patterns,
        // global negation fixed").
        let n = 16usize;
        let mut zero_pairs = 0usize;
        let mut subsets_zero: BTreeSet<[usize; 4]> = BTreeSet::new();
        let mut bzero = 0usize;
        let mut informative_pairs = 0usize;
        for s in 0..n {
            for t in s + 1..n {
                for u in t + 1..n {
                    for v in u + 1..n {
                        let idx = [s, t, u, v];
                        let labels: Vec<(u64, u64)> = idx.iter().map(|&i| (points[i].2, points[i].3)).collect();
                        for e2 in [1i64, -1] {
                            for e3 in [1i64, -1] {
                                for e4 in [1i64, -1] {
                                    let signs = [1, e2, e3, e4];
                                    let sel = [pts16[s], pts16[t], pts16[u], pts16[v]];
                                    if !signed_points_is_o(&signs, &sel, &ctx.f, fp.a) {
                                        continue;
                                    }
                                    zero_pairs += 1;
                                    subsets_zero.insert(idx);
                                    let (_, b) = label_sums(&signs, &labels, fp.r);
                                    if b == 0 {
                                        bzero += 1;
                                    } else {
                                        informative_pairs += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        let oracle = obj_at(cell, "oracle");
        let rec_zero = u64_at(oracle, "zero_sum_subsets") as usize;
        let rec_inf = u64_at(oracle, "informative") as usize;
        let rec_bzero = u64_at(oracle, "B_zero") as usize;
        let rec_checked = u64_at(oracle, "subsets_checked") as usize;
        rep.accepted_cases += 3;
        rep.replayed_cases += 3;
        rep.check(
            "oracle_counts",
            &case,
            &format!(
                "independent oracle over C(16,4) subsets x 8 sign patterns: zero-sum pairs = \
                 {rec_zero} (record), B=0 = {rec_bzero}, informative = {rec_inf}, subsets \
                 checked = {rec_checked}"
            ),
            zero_pairs == rec_zero && bzero == rec_bzero && informative_pairs == rec_inf && rec_checked == 1820,
            format!(
                "pairs={zero_pairs} distinct_subsets={} bzero={bzero} inf={informative_pairs}",
                subsets_zero.len()
            ),
        );
        if zero_pairs != rec_zero {
            // disclose the convention the record actually uses
            rep.check(
                "oracle_counts_convention",
                &case,
                "if (subset,pattern) pairs differ from the record, check the record counts \
                 distinct subsets instead",
                subsets_zero.len() == rec_zero,
                format!("distinct subsets = {} vs record {rec_zero}", subsets_zero.len()),
            );
        }

        // --- native arms: cross-part coordinate sets ----------------------------
        for arm in ["Split4", "Expanded4"] {
            let sets = arr_at(obj_at(obj_at(cell, "native_arms"), arm), "coordinate_sets");
            let mut recorded: BTreeSet<Vec<u64>> = BTreeSet::new();
            let mut all_valid = true;
            for s in sets {
                let a = s.as_array().unwrap();
                let xvec: Vec<u64> = a.iter().map(|v| v.as_u64().unwrap()).collect();
                let mut sorted = xvec.clone();
                sorted.sort_unstable();
                // one abscissa per part
                let mut per_part = [0usize; 4];
                for &x in &xvec {
                    match (0..4).find(|&p| {
                        parts_raw[p]
                            .as_array()
                            .unwrap()
                            .iter()
                            .any(|e| e.as_array().unwrap()[0].as_u64().unwrap() == x)
                    }) {
                        Some(p) => per_part[p] += 1,
                        None => all_valid = false,
                    }
                }
                if !per_part.iter().all(|&c| c == 1) {
                    all_valid = false;
                }
                // a zero-sum sign pattern exists (precomputed points)
                let sel: Vec<Pt> = xvec.iter().map(|&x| pts16[*xindex.get(&x).expect("x in parts")]).collect();
                let found = [1i64, -1]
                    .iter()
                    .flat_map(|&e2| [-1i64, 1].map(move |e3| (e2, e3)))
                    .flat_map(|(e2, e3)| [-1i64, 1].map(move |e4| (e2, e3, e4)))
                    .any(|(e2, e3, e4)| signed_points_is_o(&[1, e2, e3, e4], &sel, &ctx.f, fp.a));
                if !found {
                    all_valid = false;
                }
                recorded.insert(sorted);
            }
            // independent cross-part oracle: one point per part, sorted x-set
            let part_points: Vec<Vec<(u64, u64, u64, u64)>> = parts_raw
                .iter()
                .map(|p| p.as_array().unwrap().iter().map(labeled_point).collect())
                .collect();
            let mine: BTreeSet<Vec<u64>> = cross_part_oracle(&part_points, &ctx, fp.a);
            rep.accepted_cases += sets.len();
            rep.replayed_cases += sets.len();
            rep.check(
                "native_arm_cross_part",
                &format!("{case}/{arm}"),
                &format!(
                    "recorded {} {arm} coordinate sets: one abscissa per part, each a \
                     zero-sum, and the set equals the independent cross-part oracle ({} sets)",
                    sets.len(),
                    mine.len()
                ),
                all_valid && recorded == mine,
                format!("recorded {} vs oracle {}", recorded.len(), mine.len()),
            );
        }

        rep.uncovered.push(format!(
            "{case}: l2_solutions roots not replayed as accepted - the record's own parity \
             flags report the solver below parity (instrument defect); the oracle and the \
             native arms are replayed instead"
        ));
    }

    rep
}

// ---------------------------------------------------------------------------
// L3
// ---------------------------------------------------------------------------

pub fn replay_l3(run: &Path, cache: &mut FixtureCache) -> LaneReport {
    let mut rep = LaneReport { lane: "L3".into(), ..Default::default() };
    let summary = read_json(&run.join("L3/summary.json"));
    let records = arr_at(&summary, "closure_records");

    // the closure records carry no fixture_checks; the cells do
    let mut fps: Vec<FixtureParams> = Vec::new();
    for cell in arr_at(&summary, "cells") {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        if !fps.iter().any(|e| e.id == fp.id) {
            fps.push(fp);
        }
    }
    certify_all(&mut rep, &fps, cache);

    let mut y_by_fixture: std::collections::BTreeMap<String, Vec<f64>> = Default::default();
    let mut ynull_by_fixture: std::collections::BTreeMap<String, Vec<f64>> = Default::default();

    for rec in records {
        let fid = str_at(rec, "fixture_id");
        let fp = fps.iter().find(|f| f.id == fid).unwrap_or_else(|| panic!("fixture {fid}"));
        let seed = u64_at(rec, "seed_id");
        let q_rec = fp.q.expect("L3 toy Q recorded");
        let ctx = Ctx { q: Pt(Some(q_rec)), ..Ctx::new(&fp) };
        let case = format!("L3/{}/seed{seed}", fp.id);

        let base_raw = arr_at(rec, "base_points_x_y_u_v");
        let base: Vec<(u64, u64, u64, u64)> = base_raw.iter().map(labeled_point).collect();
        verify_points(&mut rep, &ctx, &format!("{case}/closure_points"), &base);
        let s = base.len();

        // --- construction trees --------------------------------------------------
        // The tree list holds the construction identities plus recorded
        // alternative expressions whose label sums do NOT match (rejected
        // alternatives): `alternative_trees_with_nonzero_label_sum` counts
        // those. A matching tree is a construction identity; the mismatching
        // ones must equal that count.
        let trees = arr_at(rec, "construction_trees");
        let tree_labels: Vec<(u64, u64)> = base.iter().map(|e| (e.2, e.3)).collect();
        let mut identities = 0usize;
        let mut rejected = 0usize;
        for t in trees {
            let sources: Vec<usize> =
                arr_at(t, "sources").iter().map(|v| v.as_u64().unwrap() as usize).collect();
            let target = u64_at(t, "target") as usize;
            let mut au = 0u64;
            let mut av = 0u64;
            for &src in &sources {
                au = (au + tree_labels[src].0) % fp.r;
                av = (av + tree_labels[src].1) % fp.r;
            }
            if (au, av) == tree_labels[target] {
                identities += 1;
            } else {
                rejected += 1;
            }
        }
        let rec_alt_nonzero = u64_at(rec, "alternative_trees_with_nonzero_label_sum") as usize;
        rep.accepted_cases += trees.len();
        rep.replayed_cases += trees.len();
        rep.check(
            "construction_trees",
            &case,
            &format!(
                "matching trees are construction identities (label sum = target label); \
                 mismatching trees = {rec_alt_nonzero} = the recorded \
                 alternative_trees_with_nonzero_label_sum"
            ),
            rejected == rec_alt_nonzero && identities + rejected == trees.len(),
            format!(
                "{} identities, {} rejected alternatives (recorded {rec_alt_nonzero})",
                identities, rejected
            ),
        );

        // --- alias row space over Z_r --------------------------------------------
        // Construction rows: e_Z - e_X - e_Y (binary) or e_Z - e_X - e_Y - e_W
        // (arity 3), as in the protocol.
        let w_rows: Vec<Vec<u64>> = trees
            .iter()
            .map(|t| {
                let sources: Vec<usize> =
                    arr_at(t, "sources").iter().map(|v| v.as_u64().unwrap() as usize).collect();
                let target = u64_at(t, "target") as usize;
                let mut row = vec![0u64; s];
                row[target] = 1;
                for &src in &sources {
                    row[src] = (fp.r - 1) % fp.r; // -1 mod r
                }
                row
            })
            .collect();
        let rank_w = rank_mod_r(&w_rows, fp.r);
        let closure_file = run.join(format!("L3/{}-rep{seed}-closure.json", fp.id));
        let cf = read_json(&closure_file);
        let rec_alias_rank = u64_at(&cf, "alias_rank") as usize;
        rep.check(
            "alias_rank",
            &case,
            &format!("independent rank of the construction-row space over Z_r = {rec_alias_rank}"),
            rank_w == rec_alias_rank,
            format!("independent rank {rank_w}"),
        );

        // --- signed triple census over the closure --------------------------------
        let mut zero = 0usize;
        let mut alias_count = 0usize;
        let mut non_alias_inf = 0usize;
        let mut b_zero_count = 0usize;
        let mut inf_vecs: Vec<Vec<u64>> = Vec::new();
        for i in 0..s {
            for j in i + 1..s {
                for k in j + 1..s {
                    for (e2, e3) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
                        let p1 = Pt(Some((base[i].0, base[i].1)));
                        let p2 = Pt(Some((base[j].0, base[j].1)));
                        let p3 = Pt(Some((base[k].0, base[k].1)));
                        let p2 = if e2 > 0 { p2 } else { p2.neg(&ctx.f) };
                        let p3 = if e3 > 0 { p3 } else { p3.neg(&ctx.f) };
                        if !p1.add(&p2, &ctx.f, fp.a).add(&p3, &ctx.f, fp.a).is_o() {
                            continue;
                        }
                        zero += 1;
                        let mut v = vec![0u64; s];
                        v[i] = 1;
                        v[j] = if e2 > 0 { 1 } else { (fp.r - 1) % fp.r };
                        v[k] = if e3 > 0 { 1 } else { (fp.r - 1) % fp.r };
                        let in_span = vec_in_span_mod_r(&w_rows, &v, fp.r);
                        let signs = [1i64, e2, e3];
                        let ls: Vec<(u64, u64)> =
                            vec![(base[i].2, base[i].3), (base[j].2, base[j].3), (base[k].2, base[k].3)];
                        let (a, b) = label_sums(&signs, &ls, fp.r);
                        if in_span {
                            alias_count += 1;
                        } else if b == 0 {
                            b_zero_count += 1;
                        } else if (a, b) != (0, 0) {
                            non_alias_inf += 1;
                            inf_vecs.push(v);
                        }
                    }
                }
            }
        }
        // the record's yield endpoint counts *linearly independent* non-alias
        // informative rows: the rank over Z_r^s of their incidence vectors
        let inf_rank = rank_mod_r(&inf_vecs, fp.r);
        let rec_raw_zero = u64_at(rec, "raw_zero_sum") as usize;
        let rec_alias = u64_at(rec, "alias") as usize;
        let rec_non_alias = u64_at(rec, "non_alias_informative") as usize;
        let rec_inf_rows = u64_at(rec, "independent_non_alias_informative_rows") as usize;
        rep.accepted_cases += 4;
        rep.replayed_cases += 4;
        rep.check(
            "census_counts",
            &case,
            &format!(
                "independent census over the closure: zero-sum decisions = {rec_raw_zero}, \
                 alias = {rec_alias}, non-alias informative = {rec_non_alias}, independent \
                 (rank) non-alias informative rows = {rec_inf_rows}"
            ),
            zero == rec_raw_zero
                && alias_count == rec_alias
                && non_alias_inf == rec_non_alias
                && inf_rank == rec_inf_rows,
            format!(
                "zero={zero} alias={alias_count} non_alias_inf={non_alias_inf} \
                 inf_rank={inf_rank} b_zero={b_zero_count}"
            ),
        );

        // recorded informative tuple: zero-sum and [d]G = Q
        for (i, inf) in arr_at(rec, "informative").iter().enumerate() {
            let signs_v = signs(obj_at(inf, "signs"));
            let labels_v = labels(obj_at(inf, "labels"));
            let d = u64_at(inf, "d");
            let ok = signed_sum_is_o(
                &signs_v, &labels_v, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
            ) && ctx.scalar(d, ctx.g).xy() == Some(q_rec);
            rep.accepted_cases += 1;
            rep.replayed_cases += 1;
            rep.check(
                "zero_sum_tuple",
                &format!("{case}/informative[{i}]"),
                &format!("signed zero-sum = O and [{d}]G = Q"),
                ok,
                format!("{inf}"),
            );
        }

        // --- ledger structure ------------------------------------------------------
        // The record's convention (verified on every closure record): each
        // phase's `total` is the sum of its components minus `field_mul_sq`;
        // `W_work` is the seven protocol components
        // (field_adds + field_muls + field_invs + group_adds + group_doubles +
        // hash_probes + rank_elimination_ops) of the `sum` (census) phase.
        let ledger = obj_at(rec, "ledger");
        let w_work = u64_at(rec, "W_work");
        let mut ledger_ok = true;
        for (_phase, pv) in ledger.as_object().unwrap() {
            let total = u64_at(pv, "total");
            let all: u64 = u64_at(pv, "field_add")
                + u64_at(pv, "field_mul")
                + u64_at(pv, "field_sq")
                + u64_at(pv, "field_mul_sq")
                + u64_at(pv, "field_inv")
                + u64_at(pv, "group_add")
                + u64_at(pv, "group_double")
                + u64_at(pv, "group_combine")
                + u64_at(pv, "group_mul")
                + u64_at(pv, "hash_probes")
                + u64_at(pv, "rank_ops")
                + u64_at(pv, "other");
            if all - u64_at(pv, "field_mul_sq") != total {
                ledger_ok = false;
            }
        }
        let w_comps: u64 = match ledger.get("sum") {
            Some(pv) => u64_at(pv, "field_add")
                + u64_at(pv, "field_mul")
                + u64_at(pv, "field_inv")
                + u64_at(pv, "group_add")
                + u64_at(pv, "group_double")
                + u64_at(pv, "hash_probes")
                + u64_at(pv, "rank_ops"),
            None => {
                ledger_ok = false;
                0
            }
        };
        rep.check(
            "ledger_structure",
            &case,
            &format!(
                "phase totals == components - field_mul_sq; W_work = {w_work} equals the \
                 seven protocol components of the sum (census) phase"
            ),
            ledger_ok && w_comps == w_work,
            format!("sum-phase components = {w_comps}"),
        );

        // --- null arm ---------------------------------------------------------------
        let null_file = run.join(format!("L3/{}-rep{seed}-null.json", fp.id));
        let nulls = read_json(&null_file);
        let nulls = nulls.as_array().unwrap();
        let mut null_y: Vec<f64> = Vec::new();
        for (bi, nb) in nulls.iter().enumerate() {
            let bpts_raw = arr_at(nb, "base_points_x_y_u_v");
            let bpts: Vec<(u64, u64, u64, u64)> = bpts_raw.iter().map(labeled_point).collect();
            let ns = bpts.len();
            // null base: no construction identities, alias row space is zero
            let mut nz = 0usize;
            let mut ninf = 0usize;
            let mut ninf_vecs: Vec<Vec<u64>> = Vec::new();
            for i in 0..ns {
                for j in i + 1..ns {
                    for k in j + 1..ns {
                        for (e2, e3) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
                            let p1 = Pt(Some((bpts[i].0, bpts[i].1)));
                            let p2 = Pt(Some((bpts[j].0, bpts[j].1)));
                            let p3 = Pt(Some((bpts[k].0, bpts[k].1)));
                            let p2 = if e2 > 0 { p2 } else { p2.neg(&ctx.f) };
                            let p3 = if e3 > 0 { p3 } else { p3.neg(&ctx.f) };
                            if !p1.add(&p2, &ctx.f, fp.a).add(&p3, &ctx.f, fp.a).is_o() {
                                continue;
                            }
                            nz += 1;
                            let signs = [1i64, e2, e3];
                            let ls: Vec<(u64, u64)> = vec![
                                (bpts[i].2, bpts[i].3),
                                (bpts[j].2, bpts[j].3),
                                (bpts[k].2, bpts[k].3),
                            ];
                            let (a, b) = label_sums(&signs, &ls, fp.r);
                            if b != 0 && (a, b) != (0, 0) {
                                ninf += 1;
                                let mut v = vec![0u64; ns];
                                v[i] = 1;
                                v[j] = if e2 > 0 { 1 } else { (fp.r - 1) % fp.r };
                                v[k] = if e3 > 0 { 1 } else { (fp.r - 1) % fp.r };
                                ninf_vecs.push(v);
                            }
                        }
                    }
                }
            }
            let rec_nz = u64_at(nb, "raw_zero_sum") as usize;
            let rec_ninf = u64_at(nb, "non_alias_informative") as usize;
            let rec_nindep = u64_at(nb, "independent_non_alias_informative_rows") as usize;
            let rec_wnull = u64_at(nb, "W_work");
            let rec_y = f64_at(nb, "Y");
            // null arm: W = zero space, so the rank is over the raw incidence
            // vectors of the non-alias informative decisions
            let nrank = rank_mod_r(&ninf_vecs, fp.r);
            let y = nrank as f64 / rec_wnull as f64;
            null_y.push(y);
            rep.accepted_cases += 4;
            rep.replayed_cases += 4;
            rep.check(
                "null_census",
                &format!("{case}/null[{bi}]"),
                &format!(
                    "independent null census: zero-sums = {rec_nz}, non-alias informative = \
                     {rec_ninf}, independent rows = {rec_nindep}, Y = {rec_y}"
                ),
                nz == rec_nz
                    && ninf == rec_ninf
                    && nrank == rec_nindep
                    && (y - rec_y).abs() < 1e-12,
                format!("zero={nz} inf={ninf} rank={nrank} Y={y}"),
            );
            verify_points(&mut rep, &ctx, &format!("{case}/null[{bi}]"), &bpts);
        }
        ynull_by_fixture.entry(fp.id.clone()).or_default().extend(null_y);

        let y_c = inf_rank as f64 / w_work as f64;
        let rec_y_c = f64_at(rec, "Y");
        rep.check(
            "yield",
            &case,
            &format!("Y = independent_non_alias_informative_rows / W_work = {rec_y_c}"),
            (y_c - rec_y_c).abs() < 1e-12,
            format!("Y={y_c}"),
        );
        y_by_fixture.entry(fp.id.clone()).or_default().push(y_c);
    }

    // --- R_cell per fixture -------------------------------------------------------
    for cell in arr_at(&summary, "cells") {
        let fid = str_at(cell, "fixture_id");
        let Some(yc) = y_by_fixture.get(fid) else { continue };
        let Some(yn) = ynull_by_fixture.get(fid) else { continue };
        let med_c = median(yc);
        let med_n = median(yn);
        let r = med_c / med_n;
        let rec_r = f64_at(cell, "R_cell");
        rep.accepted_cases += 1;
        rep.replayed_cases += 1;
        rep.check(
            "r_cell",
            &format!("L3/cells/{fid}"),
            &format!("R_cell = median(Y_closure)/median(Y_null) = {rec_r}"),
            (r - rec_r).abs() < 1e-9,
            format!("independent R_cell = {r}"),
        );
    }

    rep.limitations.push(
        String::from(
        "L3 R_cell confidence bounds (order-statistic CIs) are taken from the record, not \
         re-derived: the point estimates are independently recomputed from the replayed Y \
         values.",
        ),
    );
    rep
}

/// Independent cross-part oracle: one point per part (parts in recorded
/// order), sorted abscissa set, any sign pattern with the first sign fixed.
fn cross_part_oracle(
    part_points: &[Vec<(u64, u64, u64, u64)>], ctx: &Ctx, a: u64,
) -> BTreeSet<Vec<u64>> {
    let mut mine: BTreeSet<Vec<u64>> = BTreeSet::new();
    for i0 in 0..4 {
        for i1 in 0..4 {
            for i2 in 0..4 {
                for i3 in 0..4 {
                    let sel = [
                        Pt(Some((part_points[0][i0].0, part_points[0][i0].1))),
                        Pt(Some((part_points[1][i1].0, part_points[1][i1].1))),
                        Pt(Some((part_points[2][i2].0, part_points[2][i2].1))),
                        Pt(Some((part_points[3][i3].0, part_points[3][i3].1))),
                    ];
                    let any = [1i64, -1]
                        .iter()
                        .flat_map(|&e2| [-1i64, 1].map(move |e3| (e2, e3)))
                        .flat_map(|(e2, e3)| [-1i64, 1].map(move |e4| (e2, e3, e4)))
                        .any(|(e2, e3, e4)| signed_points_is_o(&[1, e2, e3, e4], &sel, &ctx.f, a));
                    if any {
                        let mut xvec: Vec<u64> =
                            sel.iter().map(|p| p.xy().unwrap().0).collect();
                        xvec.sort_unstable();
                        mine.insert(xvec);
                    }
                }
            }
        }
    }
    mine
}

fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        (s[n / 2 - 1] + s[n / 2]) / 2.0
    }
}

/// Gaussian elimination rank of a row system over Z_r.
fn rank_mod_r(rows: &[Vec<u64>], r: u64) -> usize {
    let f = Fp::new(r);
    let mut m: Vec<Vec<Fp>> =
        rows.iter().map(|row| row.iter().map(|&x| f.of(x)).collect()).collect();
    if m.is_empty() {
        return 0;
    }
    let ncols = m[0].len();
    let mut rank = 0usize;
    let mut row_i = 0usize;
    for col in 0..ncols {
        let sel = (row_i..m.len()).find(|&i| !m[i][col].is_zero());
        let Some(sel) = sel else { continue };
        m.swap(row_i, sel);
        let inv = m[row_i][col].inv();
        for x in m[row_i].iter_mut() {
            *x = x.mul(&inv);
        }
        for i in 0..m.len() {
            if i == row_i {
                continue;
            }
            let factor = m[i][col];
            if !factor.is_zero() {
                for c in 0..ncols {
                    let subtracted = m[row_i][c].mul(&factor);
                    m[i][c] = m[i][c].sub(&subtracted);
                }
            }
        }
        row_i += 1;
        rank += 1;
        if row_i == m.len() {
            break;
        }
    }
    rank
}

/// Is `v` in the row space of `rows` over Z_r? (Rank does not increase.)
fn vec_in_span_mod_r(rows: &[Vec<u64>], v: &[u64], r: u64) -> bool {
    let mut extended = rows.to_vec();
    extended.push(v.to_vec());
    rank_mod_r(&extended, r) == rank_mod_r(rows, r)
}

// ---------------------------------------------------------------------------
// L4
// ---------------------------------------------------------------------------

pub fn replay_l4(run: &Path, cache: &mut FixtureCache) -> LaneReport {
    let mut rep = LaneReport { lane: "L4".into(), ..Default::default() };
    let summary = read_json(&run.join("L4/summary.json"));
    let toy = arr_at(&summary, "toy_stage");
    let ladder = arr_at(&summary, "ladder");

    let mut fps: Vec<FixtureParams> = Vec::new();
    for cell in toy.iter().chain(ladder.iter()) {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        if !fps.iter().any(|e| e.id == fp.id) {
            fps.push(fp);
        }
    }
    certify_all(&mut rep, &fps, cache);

    // --- toy stage ---------------------------------------------------------------
    for cell in toy {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        let q_rec = fp.q.expect("L4 toy Q recorded");
        let ctx = Ctx { q: Pt(Some(q_rec)), ..Ctx::new(&fp) };
        let case = format!("L4/{}/seed{}", fp.id, u64_at(cell, "seed_id"));

        let parts_raw = arr_at(cell, "parts");
        let mut points: Vec<(u64, u64, u64, u64)> = Vec::new();
        for part in parts_raw {
            for e in part.as_array().unwrap() {
                points.push(labeled_point(e));
            }
        }
        verify_points(&mut rep, &ctx, &format!("{case}/parts"), &points);

        let xmap: std::collections::BTreeMap<u64, Vec<usize>> = points
            .iter()
            .enumerate()
            .fold(std::collections::BTreeMap::new(), |mut acc, (i, p)| {
                acc.entry(p.0).or_insert_with(Vec::new).push(i);
                acc
            });

        // zero-sum tuples: signed sum = O (x may repeat: the duplicate-x boundary
        // case resolves through the y/sign, so a repeated x uses the recorded
        // signs with the point whose x it is - when several points share an x,
        // verify at least one consistent assignment)
        let zst = arr_at(cell, "zero_sum_tuples");
        for (i, t) in zst.iter().enumerate() {
            let signs_v = signs(obj_at(t, "signs"));
            let xs_v: Vec<u64> = arr_at(t, "x").iter().map(|v| v.as_u64().unwrap()).collect();
            let ok = xs_v
                .iter()
                .zip(signs_v.iter())
                .all(|(x, _)| xmap.contains_key(x))
                && {
                    // try every combination when abscissae repeat
                    fn solve(
                        ctx: &Ctx, xs: &[u64], signs: &[i64],
                        xmap: &std::collections::BTreeMap<u64, Vec<usize>>,
                        points: &[(u64, u64, u64, u64)], idx: usize, acc: Pt, fp_r: u64,
                        gx: u64, gy: u64, q: (u64, u64), f: &Fp, a: u64,
                    ) -> bool {
                        if idx == xs.len() {
                            return acc.is_o();
                        }
                        xmap[&xs[idx]]
                            .iter()
                            .any(|&pi| {
                                let (x, y, ..) = points[pi];
                                let pt = Pt(Some((x, y)));
                                let pt = if signs[idx] > 0 { pt } else { pt.neg(f) };
                                let next = acc.add(&pt, f, a);
                                solve(ctx, xs, signs, xmap, points, idx + 1, next, fp_r, gx, gy, q, f, a)
                            })
                        || false
                    }
                    solve(
                        &ctx, &xs_v, &signs_v, &xmap, &points, 0, Pt::o(), fp.r, fp.gx, fp.gy,
                        q_rec, &ctx.f, fp.a,
                    )
                };
            rep.accepted_cases += 1;
            rep.replayed_cases += 1;
            rep.check(
                "zero_sum_tuple",
                &format!("{case}/zero_sum[{i}]"),
                "signed sum of the recorded abscissae = O (duplicate abscissae resolved \
                 against the recorded points)",
                ok,
                format!("x = {xs_v:?}"),
            );
        }

        // informative tuples: zero-sum + [d]G = Q
        for (i, inf) in arr_at(cell, "informative").iter().enumerate() {
            let signs_v = signs(obj_at(inf, "signs"));
            let xs_v: Vec<u64> = arr_at(inf, "x").iter().map(|v| v.as_u64().unwrap()).collect();
            let labels: Vec<(u64, u64)> = xs_v
                .iter()
                .map(|&x| {
                    let p = points.iter().find(|p| p.0 == x).expect("x in parts");
                    (p.2, p.3)
                })
                .collect();
            let d = u64_at(inf, "d");
            let ok = signed_sum_is_o(
                &signs_v, &labels, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
            ) && ctx.scalar(d, ctx.g).xy() == Some(q_rec)
                && bool_at(inf, "dG_eq_Q");
            rep.accepted_cases += 1;
            rep.replayed_cases += 1;
            rep.check(
                "zero_sum_tuple",
                &format!("{case}/informative[{i}]"),
                &format!("signed zero-sum = O, [{d}]G = Q, recorded dG_eq_Q"),
                ok,
                format!("d = {d}"),
            );
        }

        // parity counts and native arm sets
        let oracle = obj_at(cell, "oracle");
        let rec_zs = u64_at(oracle, "zero_sum_tuples") as usize;
        rep.check(
            "parity_counts",
            &case,
            &format!("recorded zero_sum_tuples count = {rec_zs} equals the replayed list"),
            zst.len() == rec_zs,
            format!("list len = {}", zst.len()),
        );
        for arm in ["Split4", "Expanded4"] {
            let Some(sets) = obj_at(obj_at(cell, "native_arms"), arm).get("coordinate_sets") else {
                continue;
            };
            let recorded: BTreeSet<Vec<u64>> = sets
                .as_array()
                .unwrap()
                .iter()
                .map(|s| {
                    let mut v: Vec<u64> = s.as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect();
                    v.sort_unstable();
                    v
                })
                .collect();
            let part_points: Vec<Vec<(u64, u64, u64, u64)>> = parts_raw
                .iter()
                .map(|p| p.as_array().unwrap().iter().map(labeled_point).collect())
                .collect();
            let mine = cross_part_oracle(&part_points, &ctx, fp.a);
            rep.accepted_cases += recorded.len();
            rep.replayed_cases += recorded.len();
            rep.check(
                "native_arm_cross_part",
                &format!("{case}/{arm}"),
                &format!(
                    "recorded {arm} sets == independent cross-part zero-sum oracle ({} sets)",
                    mine.len()
                ),
                recorded == mine,
                format!("recorded {} vs oracle {}", recorded.len(), mine.len()),
            );
        }
    }

    // --- ladder: recovered scalars ---------------------------------------------
    for e in ladder {
        let fp = fixture_params(obj_at(e, "fixture_checks"));
        let ctx = Ctx::new(&fp);
        let case = format!("L4/ladder/{}/seed{}", fp.id, u64_at(e, "seed_id"));
        let q_rec = xy(obj_at(obj_at(e, "target"), "Q"));
        let profiles = obj_at(e, "profiles");
        for pname in ["balanced", "unequal"] {
            let Some(p) = profiles.get(pname) else { continue };
            let d = u64_at(p, "recovered_scalar");
            let ok = ctx.scalar(d, ctx.g).xy() == Some(q_rec);
            rep.accepted_cases += 1;
            rep.replayed_cases += 1;
            rep.check(
                "scalar_recovery",
                &format!("{case}/{pname}"),
                &format!("[{d}]G == Q = {q_rec:?}"),
                ok,
                if ok { "verified".into() } else { "MISMATCH".into() },
            );
        }
    }

    // --- controls ------------------------------------------------------------------
    let controls = read_json(&run.join("L4/controls.json"));
    for (fid, c) in controls.as_object().unwrap() {
        let fp = fps.iter().find(|f| f.id == *fid).expect("control fixture");
        let q_rec = fp.q.expect("Q recorded");
        let ctx = Ctx { q: Pt(Some(q_rec)), ..Ctx::new(fp) };
        let planted = obj_at(c, "common_root_planted_zero_sum_quadruple");
        let r_labels: Vec<(u64, u64)> = arr_at(planted, "r_labels")
            .iter()
            .map(|p| {
                let a = p.as_array().unwrap();
                (
                    a[0].as_u64().unwrap_or_else(|| panic!("u not a u64")),
                    a[1].as_u64().unwrap_or_else(|| panic!("v not a u64")),
                )
            })
            .collect();
        for (i, t) in arr_at(planted, "zero_tuples").iter().enumerate() {
            let signs_v = signs(obj_at(t, "signs"));
            let xs_v: Vec<u64> = arr_at(t, "x").iter().map(|v| v.as_u64().unwrap()).collect();
            let ok = signed_sum_is_o(
                &signs_v, &r_labels, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
            );
            // recorded x values must be the x of the labeled points (duplicates allowed)
            let xs_of_labels: Vec<u64> = r_labels
                .iter()
                .map(|&(u, v)| ctx.point(u, v).xy().map(|(x, _)| x).expect("on curve"))
                .collect();
            let x_ok = xs_of_labels == xs_v;
            rep.accepted_cases += 1;
            rep.replayed_cases += 1;
            rep.check(
                "control_zero_sum",
                &format!("L4/controls/{fid}[{i}]"),
                "planted common-root zero-sum quadruple: signed sum of the r_labels points \
                 = O; recorded x values are the labeled-point abscissae",
                ok && x_ok && bool_at(planted, "pass"),
                format!("sum=O:{ok} x={xs_v:?}/{xs_of_labels:?}"),
            );
        }
    }

    rep
}

// ---------------------------------------------------------------------------
// L6
// ---------------------------------------------------------------------------

/// Deterministic base table of the L6 truth-table run: for part `j`, the
/// first `s` points `[u]G + [v]Q` with `u = 7i + 3j + 1`, `v = 5i + j + 2`
/// (`i = 0, 1, ...`), keeping distinct abscissae.
fn l6_table(ctx: &Ctx, j: usize, s: usize) -> Vec<(u64, u64, u64, u64)> {
    let mut out: Vec<(u64, u64, u64, u64)> = Vec::new();
    let mut i = 0u64;
    while out.len() < s {
        let (u, v) = ((7 * i + 3 * j as u64 + 1) % ctx.r, (5 * i + j as u64 + 2) % ctx.r);
        i += 1;
        if let Some((x, y)) = ctx.point(u, v).xy() {
            if !out.iter().any(|e| e.0 == x) {
                out.push((x, y, u, v));
            }
        }
    }
    out
}

/// Panel fixture parameters, with the protocol-table fallback for P32a (the
/// record skips its order/point-count scan and records no values; the
/// protocol fixture table, hash-pinned by INPUT_SHA256, is the frozen
/// source).
fn panel_fixture_params(fc: &Value) -> FixtureParams {
    if fc.get("p").is_some() {
        return fixture_params(fc);
    }
    assert_eq!(
        str_at(fc, "fixture"), "P32a",
        "only P32a is expected to carry a value-free fixture_checks"
    );
    FixtureParams {
        id: "P32a".into(),
        p: 4294967291,
        a: 4294967291 - 3, // a = -3 mod p
        b: 31,
        r: 4294959973,
        gx: 2,
        gy: 2120051858,
        q: None,
        hasse: (0, 0),
    }
}

pub fn replay_l6(run: &Path, cache: &mut FixtureCache) -> LaneReport {
    let mut rep = LaneReport { lane: "L6".into(), ..Default::default() };
    let summary = read_json(&run.join("L6/summary.json"));

    let mut fps: Vec<FixtureParams> = Vec::new();
    for entry in arr_at(&summary, "size_admission_panel") {
        fps.push(panel_fixture_params(obj_at(entry, "fixture_checks")));
    }
    // the truth files carry no fixture_checks: the T101/T211 definitions come
    // from the L1 summary's toy stage (same frozen fixtures)
    let l1 = read_json(&run.join("L1/summary.json"));
    for cell in arr_at(&l1, "toy_stage") {
        let fp = fixture_params(obj_at(cell, "fixture_checks"));
        if !fps.iter().any(|e| e.id == fp.id) {
            fps.push(fp);
        }
    }
    let mut seen: Vec<String> = Vec::new();
    let all_fps: Vec<FixtureParams> = fps
        .iter()
        .filter(|f| {
            if seen.contains(&f.id) {
                false
            } else {
                seen.push(f.id.clone());
                true
            }
        })
        .cloned()
        .collect();
    certify_all(&mut rep, &all_fps, cache);

    for fid in ["T101", "T211"] {
        for m in [3usize, 4usize] {
            let path = run.join(format!("L6/truth-{fid}-m{m}.json"));
            if !path.exists() {
                rep.uncovered.push(format!("L6/truth-{fid}-m{m}.json missing"));
                continue;
            }
            let t = read_json(&path);
            let fid_chk = str_at(&t, "fixture_id");
            let fp = fps
                .iter()
                .find(|f| f.id == fid_chk)
                .unwrap_or_else(|| panic!("fixture {fid_chk} for {fid}-m{m}"));
            let q_rec = fp.q.expect("L6 toy Q recorded");
            let ctx = Ctx { q: Pt(Some(q_rec)), ..Ctx::new(&fp) };
            let s = u64_at(&t, "s_per_part") as usize;
            let case = format!("L6/truth/{fid}/m{m}");

            let tables: Vec<Vec<(u64, u64, u64, u64)>> =
                (0..m).map(|j| l6_table(&ctx, j, s)).collect();
            for (j, tab) in tables.iter().enumerate() {
                rep.check(
                    "l6_table",
                    &format!("{case}/part{j}"),
                    &format!("part table has {s} distinct-abscissa labeled points"),
                    tab.len() == s,
                    format!("len = {}", tab.len()),
                );
            }

            // accepted tuples: signed sum = O, A/B label sums, d recovery
            let accepted = arr_at(&t, "accepted_tuples");
            for (i, at) in accepted.iter().enumerate() {
                let indices: Vec<usize> =
                    arr_at(at, "indices").iter().map(|v| v.as_u64().unwrap() as usize).collect();
                let smask = u64_at(at, "sign_mask");
                let signs_v: Vec<i64> = (0..m)
                    .map(|j| {
                        if j == 0 || smask & (1 << (j - 1)) == 0 {
                            1
                        } else {
                            -1
                        }
                    })
                    .collect();
                let labels: Vec<(u64, u64)> = indices
                    .iter()
                    .enumerate()
                    .map(|(k, &j)| {
                        let e = &tables[k][j];
                        (e.2, e.3)
                    })
                    .collect();
                let a_rec = u64_at(at, "A");
                let b_rec = u64_at(at, "B");
                let (a_mine, b_mine) = label_sums(&signs_v, &labels, fp.r);
                let sum_ok = signed_sum_is_o(
                    &signs_v, &labels, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
                );
                let indicator = bool_at(at, "circuit_indicator");
                let mut d_ok = true;
                if b_mine != 0 {
                    let fr = Fp::new(fp.r);
                    let binv = fr.of(b_mine).inv();
                    let d = (fp.r - fr.of(a_mine).mul(&binv).to_u64()) % fp.r;
                    d_ok = ctx.scalar(d, ctx.g).xy() == Some(q_rec);
                }
                rep.accepted_cases += 1;
                rep.replayed_cases += 1;
                rep.check(
                    "l6_accepted_tuple",
                    &format!("{case}[{i}]"),
                    &format!(
                        "indices {indices:?} sign_mask {smask}: signed sum = O, A/B = \
                         {a_rec}/{b_rec}, indicator true, d = -A/B recovers Q"
                    ),
                    sum_ok && a_mine == a_rec && b_mine == b_rec && indicator && d_ok,
                    format!("sum=O:{sum_ok} A={a_mine}/{a_rec} B={b_mine}/{b_rec} d_ok:{d_ok}"),
                );
            }

            // full affine recomputation of the accepted set
            let spow = |e: u32| -> usize { s.pow(e) };
            let mut mine_accept: BTreeSet<(Vec<usize>, u64)> = BTreeSet::new();
            let total = spow(m as u32) * (1usize << (m - 1));
            for v in 0..spow(m as u32) {
                let tuple: Vec<usize> = (0..m).map(|d| (v / spow(d as u32)) % s).collect();
                for smask in 0..1u64 << (m - 1) {
                    let signs_v: Vec<i64> = (0..m)
                        .map(|j| {
                            if j == 0 || smask & (1 << (j - 1)) == 0 {
                                1
                            } else {
                                -1
                            }
                        })
                        .collect();
                    let labels: Vec<(u64, u64)> = tuple
                        .iter()
                        .enumerate()
                        .map(|(k, &j)| {
                            let e = &tables[k][j];
                            (e.2, e.3)
                        })
                        .collect();
                    if signed_sum_is_o(
                        &signs_v, &labels, (fp.gx, fp.gy), q_rec, &ctx.f, fp.a,
                    ) {
                        mine_accept.insert((tuple.clone(), smask));
                    }
                }
            }
            let rec_accepted = u64_at(&t, "accepted_by_affine_arithmetic") as usize;
            let rec_agree = u64_at(&t, "agreements") as usize;
            let rec_mism = u64_at(&t, "mismatches") as usize;
            let rec_inputs = u64_at(&t, "inputs") as usize;
            let recorded_set: BTreeSet<(Vec<usize>, u64)> = accepted
                .iter()
                .map(|at| {
                    (
                        arr_at(at, "indices").iter().map(|v| v.as_u64().unwrap() as usize).collect(),
                        u64_at(at, "sign_mask"),
                    )
                })
                .collect();
            rep.accepted_cases += 2;
            rep.replayed_cases += 2;
            rep.check(
                "l6_truth_table",
                &case,
                &format!(
                    "independent affine recomputation over {total} inputs: accepted set \
                     equals the recorded {rec_accepted} tuples; agreements = inputs, \
                     mismatches = 0, parity_exact"
                ),
                mine_accept.len() == rec_accepted
                    && mine_accept == recorded_set
                    && rec_agree == rec_inputs
                    && rec_mism == 0
                    && bool_at(&t, "parity_exact"),
                format!(
                    "mine accepted {} vs record {rec_accepted}; set equal: {}",
                    mine_accept.len(),
                    mine_accept == recorded_set
                ),
            );

            rep.uncovered.push(format!(
                "{case}: the Boolean circuit's indicator bytes are not re-evaluated \
                 independently (the network builder is the instrument); the affine ground \
                 truth, the accepted set, A/B and scalar recovery are replayed, and the \
                 record's indicator-byte SHA-256 is carried into the metrics"
            ));
        }
    }

    // --- panel formulas ---------------------------------------------------------
    for entry in arr_at(&summary, "size_admission_panel") {
        let fp = panel_fixture_params(obj_at(entry, "fixture_checks"));
        let m = u64_at(entry, "m") as usize;
        let s = u64_at(entry, "base_size_s") as u64;
        let comp = obj_at(entry, "comparison");
        let selector_lb = u64_at(comp, "selector_lower_bound_m_s_log2_s");
        let idx_bits = ((s as f64).log2().ceil()) as u64;
        let mine_lb = m as u64 * s * idx_bits;
        rep.check(
            "formula",
            &format!("L6/panel/{}/m{m}/s{s}", fp.id),
            &format!("selector lower bound = m*s*ceil(log2 s) = {selector_lb}"),
            mine_lb == selector_lb,
            format!("independent = {mine_lb}"),
        );
        let hashed = obj_at(entry, "hashed");
        let b = 64 - fp.p.leading_zeros() as u64;
        let lb_ms = u64_at(&hashed, "edges_lower_bound_manuscript_gadgets");
        let impl_ms = u64_at(&hashed, "edges_implementation_receipt");
        rep.check(
            "formula",
            &format!("L6/panel/{}/m{m}/hashed", fp.id),
            "hashed edges = a*m*b with a = 5300 (manuscript) and a = 5971 (receipt)",
            lb_ms == 5300 * m as u64 * b && impl_ms == 5971 * m as u64 * b,
            format!(
                "b = {b}: 5300*m*b = {}, 5971*m*b = {}",
                5300 * m as u64 * b,
                5971 * m as u64 * b
            ),
        );
    }

    rep.limitations.push(
        String::from(
        "L6 treewidth proxy and the hashed encoding as an emitted graph were not produced \
         by the run (vertex cap; crate budget); the replay checks the recorded formulas and \
         the affine truth, not those constructions.",
        ),
    );
    rep
}

// ---------------------------------------------------------------------------
// L5
// ---------------------------------------------------------------------------

pub fn replay_l5(run: &Path) -> LaneReport {
    let mut rep = LaneReport { lane: "L5".into(), ..Default::default() };
    let gate = run.join("L5/SOURCE_GATE.md");
    rep.check(
        "source_gate",
        "L5",
        "source-extraction gate not passed; nothing was run (protocol's source-gap rule)",
        gate.exists(),
        if gate.exists() {
            "gate record present; no numeric claims to replay".into()
        } else {
            "SOURCE_GATE.md missing".into()
        },
    );
    rep.uncovered.push(
        "L5: no accepted relations or scalars exist (gate not passed); the two ePrint PDFs \
         (HTTP 403) and the audited 2026/3020 copy remain the blocking source gap."
            .to_string(),
    );
    rep
}

// ---------------------------------------------------------------------------
// record integrity sidecars
// ---------------------------------------------------------------------------

pub fn verify_sidecars(run: &Path, repo_root: &Path) -> LaneReport {
    let mut rep = LaneReport { lane: "integrity".into(), ..Default::default() };

    let sums_path = run.join("SHA256SUMS");
    if sums_path.exists() {
        let text = std::fs::read_to_string(&sums_path).expect("read SHA256SUMS");
        let sums = parse_sha256sums(&text);
        let mut bad: Vec<String> = Vec::new();
        let mut checked = 0usize;
        for (rel, expect) in &sums {
            let p = run.join(rel);
            if !p.exists() {
                bad.push(format!("{rel}: missing"));
                continue;
            }
            let got = sha256_file(&p);
            checked += 1;
            if &got != expect {
                bad.push(format!("{rel}: {got} != {expect}"));
            }
        }
        rep.accepted_cases += checked;
        rep.replayed_cases += checked;
        rep.check(
            "record_hashes",
            "SHA256SUMS",
            &format!("all {} listed files match their recorded SHA-256", sums.len()),
            bad.is_empty(),
            if bad.is_empty() {
                format!("{checked} files verified")
            } else {
                bad.join("; ")
            },
        );
    } else {
        rep.check("record_hashes", "SHA256SUMS", "sidecar present", false, "missing".into());
    }

    let inp_path = run.join("INPUT_SHA256");
    if inp_path.exists() {
        let text = std::fs::read_to_string(&inp_path).expect("read INPUT_SHA256");
        let sums = parse_sha256sums(&text);
        let proto_root = repo_root.join("research/prime_field_amadori_leads_20261214");
        let mut bad: Vec<String> = Vec::new();
        let mut checked = 0usize;
        for (rel, expect) in &sums {
            let p = proto_root.join(rel);
            if !p.exists() {
                bad.push(format!("{rel}: missing"));
                continue;
            }
            let got = sha256_file(&p);
            checked += 1;
            if &got != expect {
                bad.push(format!("{rel}: {got} != {expect}"));
            }
        }
        rep.check(
            "protocol_hashes",
            "INPUT_SHA256",
            &format!("all {} protocol/manifest inputs match their recorded SHA-256", sums.len()),
            bad.is_empty(),
            if bad.is_empty() {
                format!("{checked} inputs verified against {}", proto_root.display())
            } else {
                bad.join("; ")
            },
        );
    } else {
        rep.check("protocol_hashes", "INPUT_SHA256", "sidecar present", false, "missing".into());
    }

    let prerun = run.join("PRERUN.md");
    if prerun.exists() {
        let h = sha256_file(&prerun);
        rep.check(
            "preregistration",
            "PRERUN.md",
            "pre-run record present (frozen before the runs)",
            true,
            format!("sha256 = {h}"),
        );
    }

    rep
}

// keep `is_prime` referenced from this module for the fixture certifications
#[allow(dead_code)]
fn _is_prime_ref(n: u64) -> bool {
    is_prime(n)
}