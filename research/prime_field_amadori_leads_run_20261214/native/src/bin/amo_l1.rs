//! EXP-AMO-L1 — anchored-target APS (`m=3`, one summand fixed to the public
//! target). Frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L1-PROTOCOL.md`.
//!
//! Usage: `amo_l1 <out_dir>` — runs the toy parity stage, then the ladder.
#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::path::Path;
use std::time::Duration;

use amo_native::aps::{
    draw_parts, native_arm, native_base, oracle_zero, parts_json, quadratic_roots_fp, s3_quadratic, scalar_ops,
    sign_patterns, LPoint,
};
use amo_native::curve::{C, F, P};
use amo_native::fixtures;
use amo_native::json::{arr, obj};
use amo_native::ledger::{self, Phase};
use amo_native::{ledger_json, provenance, stream};
use crypto_lib::cryptanalysis::aps_single_relation::Encoding;
use crypto_lib::cryptanalysis::prime_fast::RhoConfig;
use serde_json::{json, Value};

const EXP: &str = "EXP-AMO-L1";
const PROTOCOL: &str =
    "research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L1-PROTOCOL.md";
const CAP: u32 = 64;
const TOYS: [&str; 3] = ["T101", "T211", "T1009"];
const LADDER: [&str; 3] = ["T16", "T20", "P24a"];

fn ceil_div(a: u64, b: u64) -> u64 {
    (a + b - 1) / b
}
/// `d = ceil(sqrt(r)/2)` by exact integer comparison (no floating point).
fn anchored_d(r: u64) -> usize {
    let mut d = 1u64;
    // ceil(sqrt(r)/2) is the least d with 4 d^2 >= r
    while 4 * d * d < r {
        d += 1;
    }
    d as usize
}
/// `s_std = 3*ceil((6r)^{1/3}/3)`, exact integer cube root comparisons.
fn standard_s(r: u64) -> usize {
    // least c with 27 c^3 >= 6r
    let mut c = 1u64;
    while 27 * c * c * c < 6 * r {
        c += 1;
    }
    (3 * c) as usize
}

#[derive(Default)]
struct Anchored {
    s3_evals: u64,
    roots_fp: u64,
    roots_fp2: u64,
    roots_linear: u64,
    membership_probes: u64,
    sign_checks: u64,
    accepted: Vec<Value>,
    informative: Vec<Value>,
    degenerate: Vec<Value>,
    /// (i, j) pairs for which the quadratic had a root in V2
    coordinate_pairs: Vec<(u64, u64)>,
    negated_anchor_only: usize,
}

/// Anchored `m=3` solver: for each `X1 ∈ V1` solve `S_3(X1, X2, x(Q)) = 0`
/// for `X2`, keep roots in `V2`, verify every sign pair by affine addition.
fn anchored_solve(c: &C, g: P, q: P, xq: u64, v1: &[LPoint], v2: &[LPoint]) -> Anchored {
    ledger::set_phase(Phase::Solver);
    let f = F::new(c.p);
    let r = c.r;
    let mut index: BTreeMap<u64, usize> = BTreeMap::new();
    for (j, p) in v2.iter().enumerate() {
        index.insert(p.x, j);
    }
    let mut out = Anchored::default();
    for (i, p1) in v1.iter().enumerate() {
        out.s3_evals += 1;
        let (c2, c1, c0) = s3_quadratic(&f, c.a, c.b, p1.x, xq);
        if c2 == 0 {
            out.roots_linear += 1;
        }
        let (roots, fp2) = quadratic_roots_fp(&f, c2, c1, c0);
        out.roots_fp += roots.len() as u64;
        out.roots_fp2 += fp2 as u64;
        for root in roots {
            ledger::bump(|o| o.hash_probes += 1);
            out.membership_probes += 1;
            let Some(&j) = index.get(&root) else { continue };
            let p2 = &v2[j];
            out.coordinate_pairs.push((p1.x, p2.x));
            let mut any = false;
            for (e1, e2) in [(1i8, 1i8), (1, -1), (-1, 1), (-1, -1)] {
                out.sign_checks += 1;
                let mut acc = c.add(Some(q), Some(if e1 == 1 { p1.pt } else { c.neg(p1.pt) }));
                acc = c.add(acc, Some(if e2 == 1 { p2.pt } else { c.neg(p2.pt) }));
                if acc.is_some() {
                    continue;
                }
                any = true;
                let a = ((e1 as i64 * p1.u as i64 + e2 as i64 * p2.u as i64).rem_euclid(r as i64)) as u64;
                let b = ((e1 as i64 * p1.v as i64 + e2 as i64 * p2.v as i64).rem_euclid(r as i64)) as u64;
                ledger::bump(|o| o.f_add += 4);
                let bp1 = (b + 1) % r;
                let rec = json!({
                    "i": i, "j": j, "x": [p1.x, p2.x], "signs": [e1, e2],
                    "labels": [[p1.u, p1.v], [p2.u, p2.v]], "A": a, "B": b, "B_plus_1": bp1
                });
                if bp1 == 0 {
                    out.degenerate.push(rec);
                    continue;
                }
                ledger::set_phase(Phase::Verify);
                let d = ((r - a) as u128 * c.inv_r(bp1) as u128 % r as u128) as u64;
                let ok = c.mul(Some(g), d) == Some(q);
                ledger::set_phase(Phase::Solver);
                out.informative.push(json!({"d": d, "dG_eq_Q": ok, "tuple": rec}));
            }
            if !any {
                out.negated_anchor_only += 1;
            } else {
                out.accepted.push(json!([p1.x, p2.x]));
            }
        }
    }
    out
}

/// Exhaustive affine oracle with the anchor sign fixed to `+1`.
fn anchored_oracle(c: &C, q: P, v1: &[LPoint], v2: &[LPoint]) -> (Vec<(u64, u64)>, Vec<Value>, Vec<Value>, usize) {
    let r = c.r;
    let mut acc_pairs = Vec::new();
    let mut inf = Vec::new();
    let mut deg = Vec::new();
    let mut neg_only = 0;
    for p1 in v1 {
        for p2 in v2 {
            let pts = [p1.pt, p2.pt];
            let mut any = false;
            let mut neg = false;
            // the anchor's sign is fixed, so both free signs range over {+-1}
            for s in [(1i8, 1i8), (1, -1), (-1, 1), (-1, -1)] {
                if oracle_zero(c, &[pts[0], pts[1]], &[s.0, s.1], Some(q)) {
                    any = true;
                    let a = ((s.0 as i64 * p1.u as i64 + s.1 as i64 * p2.u as i64).rem_euclid(r as i64)) as u64;
                    let b = ((s.0 as i64 * p1.v as i64 + s.1 as i64 * p2.v as i64).rem_euclid(r as i64)) as u64;
                    let rec = json!({"x": [p1.x, p2.x], "signs": [s.0, s.1], "A": a, "B": b, "B_plus_1": (b + 1) % r});
                    if (b + 1) % r == 0 {
                        deg.push(rec);
                    } else {
                        inf.push(rec);
                    }
                }
                if oracle_zero(c, &[pts[0], pts[1]], &[s.0, s.1], Some(c.neg(q))) {
                    neg = true;
                }
            }
            if any {
                acc_pairs.push((p1.x, p2.x));
            } else if neg {
                neg_only += 1;
            }
        }
    }
    (acc_pairs, inf, deg, neg_only)
}

/// Exhaustive `V1×V2×V3` oracle for the standard `m=3` arm.
fn standard_oracle(c: &C, parts: &[Vec<LPoint>]) -> (Vec<Vec<u64>>, Vec<String>) {
    let mut zero = Vec::new();
    let mut inf = Vec::new();
    for p1 in &parts[0] {
        for p2 in &parts[1] {
            for p3 in &parts[2] {
                let pts = [p1.pt, p2.pt, p3.pt];
                for s in sign_patterns(3) {
                    if !oracle_zero(c, &pts, &s, None) {
                        continue;
                    }
                    let mut xs = vec![p1.x, p2.x, p3.x];
                    xs.sort();
                    zero.push(xs);
                    let (mut a, mut b) = (0u64, 0u64);
                    for (sg, p) in s.iter().zip([&p1, &p2, &p3]) {
                        a = (a + if *sg == 1 { p.u } else { c.r - p.u }) % c.r;
                        b = (b + if *sg == 1 { p.v } else { c.r - p.v }) % c.r;
                    }
                    if b != 0 {
                        inf.push(format!("{:?}|{:?}|{a}|{b}", [p1.x, p2.x, p3.x], s));
                    }
                }
            }
        }
    }
    let mut zk: Vec<Vec<u64>> = zero;
    zk.sort();
    zk.dedup();
    inf.sort();
    (zk, inf)
}

/// Evaluator-side discrete log by exhaustive search (toy fixtures only).
fn evaluator_log(c: &C, g: P, q: P) -> u64 {
    (1..c.r).find(|&k| c.fc.mul(Some(g), k) == Some(q)).expect("Q in <G>")
}

fn xyj(p: &LPoint) -> Value {
    json!([p.x, p.y, p.u, p.v])
}

/// The five toy controls of the protocol.
fn controls(c: &C, g: P, q: P, d_log: u64, v1: &[LPoint], v2: &[LPoint]) -> Value {
    let (r, f) = (c.r, F::new(c.p));
    let xq = c.xy(q).0;
    // labeled plant point and its raw (unflipped) point
    let make = |u: u64, v: u64| {
        let raw = c.fc.combine(g, q, u, v).unwrap_or_else(|| panic!("plant point at infinity: u={u} v={v} d={d_log} r={r}"));
        let (spt, flipped) = c.fc.canonical_sign(raw);
        let (x, y) = c.xy(spt);
        (
            LPoint {
                pt: spt,
                x,
                y,
                u: if flipped { (r - u) % r } else { u },
                v: if flipped { (r - v) % r } else { v },
            },
            raw,
        )
    };
    // planted known zero-sum anchored tuple with B+1 != 0 (must recover)
    let (lu, lv) = (5u64, 3u64);
    let (r1, raw1) = make(lu, lv);
    let v_deg = (r - lv - 1) % r;
    let u_deg = (r - lu) % r;
    let (r_deg, raw_deg) = make(u_deg, v_deg);
    // The plant point -Q - R1 is the same point for both plants; only its label differs
    // (informative: second label part w with B+1 != 0; degenerate: (-u1, -v1-1) with B+1 = 0).
    // Each plant is therefore run in its own control base.
    let lv2 = 7;
    let u_inf = (r + r - lu - d_log * (lv + lv2 + 1) % r) % r;
    let (r_inf, raw_inf) = make(u_inf, lv2);
    assert_eq!(raw_inf, raw_deg);
    let px = [r1.x, r_inf.x];
    let mut a1: Vec<LPoint> = v1.iter().filter(|p| !px.contains(&p.x)).cloned().collect();
    a1.push(r1.clone());
    let run_plant = |plant: &LPoint| -> (Anchored, usize, usize) {
        let mut a2: Vec<LPoint> = v2.iter().filter(|p| !px.contains(&p.x)).cloned().collect();
        a2.push(plant.clone());
        let sol = anchored_solve(c, g, q, xq, &a1, &a2);
        (sol, a1.len() - 1, a2.len() - 1)
    };
    let (sol_inf, xi, x_inf) = run_plant(&r_inf);
    let planted = sol_inf.informative.iter().find(|t| t["tuple"]["i"] == xi && t["tuple"]["j"] == x_inf).cloned();
    let (sol_deg, _, x_deg) = run_plant(&r_deg);
    let planted_deg = sol_deg.degenerate.iter().find(|t| t["i"] == xi && t["j"] == x_deg).cloned();
    let planted_ok = planted
        .as_ref()
        .is_some_and(|t| t["dG_eq_Q"] == json!(true) && t["d"] == json!(d_log))
        && oracle_zero(c, &[raw1, raw_inf], &[1, 1], Some(q));
    let deg_ok = planted_deg.as_ref().is_some_and(|t| t["B_plus_1"] == json!(0))
        && oracle_zero(c, &[raw1, raw_deg], &[1, 1], Some(q));
    // no-relation control: a deterministic base with no anchored zero sum
    let (mut b1, mut b2, mut found) = (Vec::new(), Vec::new(), false);
    for shift in 0..400u64 {
        let try_make = |u: u64, v: u64| -> Option<LPoint> {
            let raw = c.fc.combine(g, q, u, v)?;
            let (spt, flipped) = c.fc.canonical_sign(raw);
            let (x, y) = c.xy(spt);
            Some(LPoint {
                pt: spt,
                x,
                y,
                u: if flipped { (r - u) % r } else { u },
                v: if flipped { (r - v) % r } else { v },
            })
        };
        let _ = &make;
        let (m1, m2): (Vec<_>, Vec<_>) = ((1..=6u64).map(|i| try_make((i * i + 13 * shift + 1) % r, (i * i * i + 29 * shift + 7) % r)).collect(), (1..=6u64).map(|i| try_make((i * i + 17 * shift + 3) % r, (i * i * i + 31 * shift + 11) % r)).collect());
        if m1.iter().any(|p: &Option<LPoint>| p.is_none()) || m2.iter().any(|p: &Option<LPoint>| p.is_none()) {
            continue;
        }
        b1 = m1.into_iter().map(|p| p.unwrap()).collect();
        b2 = m2.into_iter().map(|p| p.unwrap()).collect();
        let mut clash = false;
        for p in &b1 {
            clash |= b2.iter().any(|e| e.x == p.x);
        }
        if clash {
            continue;
        }
        let (pairs, _, _, neg) = anchored_oracle(c, q, &b1, &b2);
        if pairs.is_empty() && neg == 0 {
            found = true;
            break;
        }
    }
    let sol_nr = anchored_solve(c, g, q, xq, &b1, &b2);
    let no_relation = json!({
        "base_found": found, "oracle_zero_sums": 0,
        "solver_coordinate_pairs": sol_nr.coordinate_pairs.len(),
        "solver_informative": sol_nr.informative.len(), "solver_degenerate": sol_nr.degenerate.len(),
        "s3_evaluations": sol_nr.s3_evals,
        "pass": found && sol_nr.coordinate_pairs.is_empty() && sol_nr.informative.is_empty() && sol_nr.degenerate.is_empty()
    });
    // label permutation control: same point root set
    let mut pv1 = v1.to_vec();
    let mut pv2 = v2.to_vec();
    for (dst, src) in [(&mut pv1, v1), (&mut pv2, v2)] {
        let labels: Vec<(u64, u64)> = src.iter().map(|p| (p.u, p.v)).collect();
        for (i, p) in dst.iter_mut().enumerate() {
            let (u, v) = labels[(i + 1) % labels.len()];
            p.u = u;
            p.v = v;
        }
    }
    let base_sol = anchored_solve(c, g, q, xq, v1, v2);
    let perm_sol = anchored_solve(c, g, q, xq, &pv1, &pv2);
    let (mut k1, mut k2) = (base_sol.coordinate_pairs.clone(), perm_sol.coordinate_pairs.clone());
    k1.sort();
    k2.sort();
    let permutation = json!({
        "coordinate_pairs": k1.len(), "same_point_root_set": k1 == k2,
        "informative_before": base_sol.informative.len(), "informative_after": perm_sol.informative.len(),
        "pass": k1 == k2
    });
    // sign / global-negation dedup
    let (_, o_inf, o_deg, _) = anchored_oracle(c, q, v1, v2);
    let (si, oi) = (key_sig(&base_sol.informative, true), key_sig(&o_inf, false));
    let (sd, od) = (key_sig(&base_sol.degenerate, true), key_sig(&o_deg, false));
    let dedup = json!({
        "solver_informative": si.len(), "oracle_informative": o_inf.len(),
        "solver_degenerate": sd.len(), "oracle_degenerate": o_deg.len(),
        "pass": si == oi && sd == od
    });
    // independent affine replay of every accepted tuple and scalar
    let mut replayed = 0;
    let mut ok = 0;
    for t in &base_sol.informative {
        let (i, j) = (t["tuple"]["i"].as_u64().unwrap() as usize, t["tuple"]["j"].as_u64().unwrap() as usize);
        let s = [t["tuple"]["signs"][0].as_i64().unwrap() as i8, t["tuple"]["signs"][1].as_i64().unwrap() as i8];
        let d = t["d"].as_u64().unwrap();
        replayed += 1;
        if oracle_zero(c, &[v1[i].pt, v2[j].pt], &s, Some(q)) && c.fc.mul(Some(g), d) == Some(q) {
            ok += 1;
        }
    }
    let replay = json!({"tuples": replayed, "ok": ok, "pass": replayed == ok});
    let _ = f;
    json!({
        "planted_known_zero_sum_tuple": {"planted": planted, "oracle_zero_sum": oracle_zero(c, &[raw1, raw_inf], &[1, 1], Some(q)), "pass": planted_ok},
        "planted_B_plus_1_zero_tuple": {"planted": planted_deg, "oracle_zero_sum": oracle_zero(c, &[raw1, raw_deg], &[1, 1], Some(q)), "pass": deg_ok},
        "no_relation_control": no_relation,
        "label_permutation_control": permutation,
        "sign_global_negation_dedup_control": dedup,
        "independent_affine_replay": replay,
        "all_pass": planted_ok && deg_ok && no_relation["pass"] == json!(true) && permutation["pass"] == json!(true)
            && dedup["pass"] == json!(true) && replay["pass"] == json!(true)
    })
}

/// Non-native substitute for the standard APS `m=3` relation finder used only
/// where the native solver refuses the field (p > MAX_FIELD): split-`S_3`
/// join over `V1×V2 → V3`. Labelled as a substitute in every record.
fn substitute_m3(c: &C, g: P, q: P, parts: &[Vec<LPoint>]) -> (u64, Option<u64>, Value) {
    ledger::set_phase(Phase::Solver);
    let f = F::new(c.p);
    let mut index = BTreeMap::new();
    for (k, p) in parts[2].iter().enumerate() {
        index.insert(p.x, k);
    }
    let (mut evals, mut cands, mut found): (u64, u64, Option<u64>) = (0, 0, None);
    let mut acc: Option<P> = None;
    for p1 in &parts[0] {
        for p2 in &parts[1] {
            evals += 1;
            let (c2, c1, c0) = s3_quadratic(&f, c.a, c.b, p1.x, p2.x);
            let (roots, _) = quadratic_roots_fp(&f, c2, c1, c0);
            for root in roots {
                ledger::bump(|o| o.hash_probes += 1);
                if let Some(&k) = index.get(&root) {
                    cands += 1;
                    let p3 = &parts[2][k];
                    let pts = [p1.pt, p2.pt, p3.pt];
                    for s in sign_patterns(3) {
                        acc = None;
                        for (sg, p) in s.iter().zip(pts.iter()) {
                            acc = c.add(acc, Some(if *sg == 1 { *p } else { c.neg(*p) }));
                        }
                        if acc.is_some() {
                            continue;
                        }
                        let (mut a, mut b) = (0u64, 0u64);
                        for (sg, p) in s.iter().zip([&p1, &p2, &p3]) {
                            a = (a + if *sg == 1 { p.u } else { c.r - p.u }) % c.r;
                            b = (b + if *sg == 1 { p.v } else { c.r - p.v }) % c.r;
                        }
                        if b == 0 {
                            continue;
                        }
                        ledger::set_phase(Phase::Verify);
                        let d = ((c.r - a) as u128 * c.inv_r(b) as u128 % c.r as u128) as u64;
                        if c.mul(Some(g), d) == Some(q) {
                            found = Some(d);
                        }
                        ledger::set_phase(Phase::Solver);
                        if found.is_some() {
                            return (evals, found, json!({"candidate_tuples": cands}));
                        }
                    }
                }
            }
        }
    }
    (evals, found, json!({"candidate_tuples": cands}))
}

fn key_sig(v: &[Value], solver_side: bool) -> Vec<String> {
    let mut k: Vec<String> = v
        .iter()
        .map(|t| {
            let s = if solver_side { &t["tuple"] } else { t };
            format!("{}|{}|{}", s["x"], s["signs"], s["B_plus_1"])
        })
        .collect();
    k.sort();
    k
}

fn gae(led: &[amo_native::ledger::Ops]) -> u64 {
    led.iter().map(|o| o.g_add + o.g_double).sum()
}
fn field_ms(led: &[amo_native::ledger::Ops]) -> u64 {
    led.iter().map(|o| o.f_mul + o.f_sq).sum()
}

fn rho_reference(c: &C, g: P, q: P, d: u64) -> (u64, Value) {
    let cfg = RhoConfig::tuned(c.r);
    let res = crypto_lib::cryptanalysis::prime_fast::rho_parallel(&c.fc, g, q, &cfg).expect("rho solves");
    let o = res.ops;
    let bits = 64 - c.r.leading_zeros();
    let gae = res.total_steps
        + o.table_adds
        + o.table_doubles
        + o.initial_start_adds
        + o.initial_start_doubles
        + o.restart_adds
        + o.restart_doubles
        + o.escape_doubles
        + o.collision_checks * (bits as u64 - 1 + bits as u64 / 2);
    let rec = json!({
        "config": {"threads": cfg.threads, "walkers": cfg.walkers, "table_bits": cfg.table_bits, "dp_bits": cfg.dp_bits,
                   "negation": cfg.negation, "seed": cfg.seed, "look_ahead": cfg.look_ahead, "stride_starts": cfg.stride_starts},
        "total_steps": res.total_steps, "distinguished_points": res.distinguished_points,
        "native_op_counts": {"table_adds": o.table_adds, "table_doubles": o.table_doubles,
            "initial_start_adds": o.initial_start_adds, "initial_start_doubles": o.initial_start_doubles,
            "restart_adds": o.restart_adds, "restart_doubles": o.restart_doubles, "escape_doubles": o.escape_doubles,
            "collision_checks": o.collision_checks},
        "collision_check_charge": "bits-1 doublings + bits/2 additions per scalar multiplication (full-width estimate)",
        "gae": gae, "log_matches_target": res.log == d, "wall_secs_note": "not a timing claim"
    });
    (gae, rec)
}

/// OLS slope of `ln C` on `ln p` with its residual standard error (`n-2` dof).
fn slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let (mx, my) = (xs.iter().sum::<f64>() / n, ys.iter().sum::<f64>() / n);
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    let b = sxy / sxx;
    let a = my - b * mx;
    let sse: f64 = xs.iter().zip(ys).map(|(x, y)| (y - a - b * x).powi(2)).sum();
    let se = if xs.len() > 2 { (sse / ((xs.len() - 2) as f64 * sxx)).sqrt() } else { f64::NAN };
    (b, se)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = Path::new(args.get(1).expect("usage: amo_l1 <out_dir>"));
    let mut toy = Vec::new();
    let mut ctl = obj();
    for fid in TOYS {
        let f = fixtures::get(fid);
        let fix = fixtures::check(&f);
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.unwrap();
        let q = c.pt(qx, qy);
        let xq = qx;
        let d_log = evaluator_log(&c, g, q);
        let d = anchored_d(c.r);
        let s_std = standard_s(c.r);
        let mut v1_rep0 = Vec::new();
        let mut v2_rep0 = Vec::new();
        for rep in 0..3u8 {
            // anchored arm
            let mut st = stream::Stream::new(fid, rep, "anchored-base", 0);
            let seed_a = st.seed;
            ledger::reset();
            let (parts, rej_a, rej_json) = draw_parts(&c, g, q, &mut st, &[d, d]);
            let (sol, led_a) = {
                let s = anchored_solve(&c, g, q, xq, &parts[0], &parts[1]);
                (s, ledger::snapshot())
            };
            let (o_pairs, o_inf, o_deg, o_neg) = anchored_oracle(&c, q, &parts[0], &parts[1]);
            if rep == 0 {
                v1_rep0 = parts[0].clone();
                v2_rep0 = parts[1].clone();
            }
            // standard APS m=3 arm (native)
            let mut st2 = stream::Stream::new(fid, rep, "standard-aps-base", 0);
            let seed_s = st2.seed;
            ledger::reset();
            let (sparts, rej_s, _) = draw_parts(&c, g, q, &mut st2, &[s_std / 3; 3]);
            let (zk, oinf) = standard_oracle(&c, &sparts);
            let (nk, _inf_native, native_rec) = match native_arm(&c, g, q, &native_base(&sparts), Encoding::Partitioned3, Duration::from_secs(600)) {
                Ok((report, core, v)) => {
                    let mut nk = report.coordinate_sets.clone();
                    nk.sort();
                    (nk, 0, json!({"status": "ran", "report": v, "native_core_work": core}))
                }
                Err(e) => (vec![], 0, json!({"status": "error", "error": e})),
            };
            let led_s = ledger::snapshot();
            let (mut apk, mut opk) = (sol.coordinate_pairs.clone(), o_pairs.clone());
            apk.sort();
            opk.sort();
            toy.push(json!({
                "fixture_id": fid, "seed_id": rep, "fixture_checks": fix, "public_log": d_log,
                "anchored": {
                    "derived_seed_u64": seed_a, "stream": "anchored-base (derived for the toy fixture; see PRERUN.md)",
                    "d1_d2": d, "parts": parts_json(&parts), "rejected_draws": rej_a, "rejections": rej_json,
                    "s3_evaluations": sol.s3_evals, "roots_Fp": sol.roots_fp, "conjugate_pairs_Fp2": sol.roots_fp2,
                    "linear_cases": sol.roots_linear, "membership_probes": sol.membership_probes,
                    "sign_checks": sol.sign_checks, "coordinate_pairs": apk, "negated_anchor_only_pairs": sol.negated_anchor_only,
                    "accepted_pairs": sol.accepted, "informative": sol.informative, "degenerate_B_plus_1_zero": sol.degenerate,
                    "ledger": Value::Array(led_a.iter().map(amo_native::json::ops_json).collect()),
                    "gae": gae(&led_a), "field_mul_sq": field_ms(&led_a),
                },
                "oracle_anchored": {"accepted_pairs": opk, "informative": o_inf, "degenerate_B_plus_1_zero": o_deg, "negated_anchor_only_pairs": o_neg},
                "parity_anchored": {
                    "coordinate_sets_equal": apk == opk,
                    "informative_sets_equal": key_sig(&sol.informative, true) == key_sig(&o_inf, false),
                    "degenerate_sets_equal": key_sig(&sol.degenerate, true) == key_sig(&o_deg, false),
                },
                "standard_aps_m3": {
                    "derived_seed_u64": seed_s, "stream": "standard-aps-base (derived for the toy fixture; see PRERUN.md)",
                    "s_std": s_std, "parts": parts_json(&sparts), "rejected_draws": rej_s,
                    "native": native_rec, "ledger_base_phase": Value::Array(led_s.iter().map(amo_native::json::ops_json).collect()),
                    "base_gae": gae(&led_s),
                },
                "oracle_standard": {"zero_sum_sets": zk, "informative_count": oinf.len()},
                "parity_standard": {"coordinate_sets_equal": nk == zk, "oracle_informative_tuples": oinf.len(), "native_coordinate_sets": nk.len(), "oracle_zero_sum_sets": zk.len()},
            }));
        }
        ctl.insert(fid.into(), controls(&c, g, q, d_log, &v1_rep0, &v2_rep0));
        amo_native::json::write(&out.join(format!("L1/controls-{fid}.json")), ctl.get(fid).unwrap()).unwrap();
    }
    for t in &toy {
        let fid = t["fixture_id"].as_str().unwrap();
        let rep = t["seed_id"].as_u64().unwrap();
        amo_native::json::write(&out.join(format!("L1/toy-{fid}-rep{rep}.json")), t).unwrap();
    }
    // ── ladder ──
    let mut ladder = Vec::new();
    for fid in LADDER {
        let f = fixtures::get(fid);
        let fix = fixtures::check(&f);
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (d1, s_std) = (anchored_d(c.r), standard_s(c.r));
        for rep in 0..3u8 {
            let d = stream::target_scalar(fid, rep, c.r);
            let q = c.fc.mul(Some(g), d).unwrap();
            let xq = c.xy(q).0;
            // anchored m=3 with retries
            let mut attempts = Vec::new();
            let mut recovered = None;
            for a in 0..CAP {
                let mut st = stream::Stream::new(fid, rep, "anchored-base", a);
                ledger::reset();
                let (parts, rej, _) = draw_parts(&c, g, q, &mut st, &[d1, d1]);
                let sol = anchored_solve(&c, g, q, xq, &parts[0], &parts[1]);
                let led = ledger::snapshot();
                let hit = sol.informative.iter().find(|t| t["dG_eq_Q"] == json!(true)).cloned();
                attempts.push(json!({"attempt": a, "derived_seed_u64": st.seed, "rejected_draws": rej,
                    "informative": sol.informative.len(), "degenerate": sol.degenerate.len(),
                    "gae": gae(&led), "field_mul_sq": field_ms(&led)}));
                if let Some(h) = hit {
                    recovered = Some(h["d"].as_u64().unwrap());
                    break;
                }
            }
            let anchored_gae: u64 = attempts.iter().map(|a| a["gae"].as_u64().unwrap()).sum();
            let anchored_ms: u64 = attempts.iter().map(|a| a["field_mul_sq"].as_u64().unwrap()).sum();
            // standard APS m=3 comparator with retries (native; substitute only if the native solver refuses)
            let (mut std_attempts, mut std_rec, mut sub_used) = (Vec::new(), Vec::new(), false);
            let mut std_gae = 0u64;
            for a in 0..CAP {
                let mut st = stream::Stream::new(fid, rep, "standard-aps-base", a);
                ledger::reset();
                let (parts, rej, _) = draw_parts(&c, g, q, &mut st, &[s_std / 3; 3]);
                let base_led = ledger::snapshot();
                let native = native_arm(&c, g, q, &native_base(&parts), Encoding::Partitioned3, Duration::from_secs(600));
                match native {
                    Ok((report, core, v)) => {
                        let per_point: u64 = parts.iter().flatten().map(|p| { let (ad, db) = scalar_ops(p.u | p.v); ad + db }).sum();
                        let g = gae(&base_led) + core.combines * 0 // base draws already charged
                            + per_point // native validate_base recombines every point
                            + core.point_adds
                            + core.scalar_mults * { let (ad, db) = scalar_ops(c.r - 1); ad + db };
                        let rec = v["native_recovery"].is_object();
                        std_attempts.push(json!({"attempt": a, "rejected_draws": rej, "complete": report.complete, "recovered": rec, "gae": g}));
                        std_gae += g;
                        if rec {
                            std_rec.push(v);
                            break;
                        }
                        std_rec.push(v);
                    }
                    Err(e) => {
                        sub_used = true;
                        let (_, found, v) = substitute_m3(&c, g, q, &parts);
                        let led = ledger::snapshot();
                        std_attempts.push(json!({"attempt": a, "rejected_draws": rej, "native_error": e, "substitute_recovered": found.is_some(), "gae": gae(&led), "field_mul_sq": field_ms(&led)}));
                        std_gae += gae(&led);
                        if found.is_some() {
                            std_rec.push(v);
                            break;
                        }
                    }
                }
            }
            let (rho_gae, rho_rec) = rho_reference(&c, g, q, d);
            ladder.push(json!({
                "fixture_id": fid, "seed_id": rep, "fixture_checks": fix, "anchored_d1_d2": d1, "standard_s_std": s_std,
                "target": {"evaluator_scalar_released_with_record": d, "Q": c.xy(q)},
                "anchored_m3": {"attempts": attempts.len(), "cap": CAP, "capped": recovered.is_none(), "recovered_scalar": recovered,
                    "attempts_record": attempts, "gae": anchored_gae, "field_mul_sq": anchored_ms,
                    "field_inv": "in the per-attempt ledger"},
                "standard_aps_m3": {"attempts": std_attempts.len(), "capped": std_rec.is_empty() || !std_attempts.last().unwrap()["recovered"].as_bool().unwrap_or(false) && !sub_used && std_attempts.len() == CAP as usize,
                    "native_solver_used": !sub_used, "substitute_used": sub_used, "attempts_record": std_attempts, "gae": std_gae},
                "matched_negation_rho": rho_rec,
                "ratios": {"anchored_over_rho_gae": anchored_gae as f64 / rho_gae as f64,
                    "anchored_over_standard_gae": if std_gae > 0 { Some(anchored_gae as f64 / std_gae as f64) } else { None },
                    "standard_native": !sub_used},
            }));
            amo_native::json::write(&out.join(format!("L1/ladder-{fid}-rep{rep}.json")), ladder.last().unwrap()).unwrap();
        }
    }
    // slope of ln(charged anchored cost) on ln(p) over the three rungs, per seed (OLS, 1 dof)
    let mut fits = Vec::new();
    for rep in 0..3u8 {
        let rows: Vec<&Value> = ladder.iter().filter(|r| r["seed_id"] == rep).collect();
        let xs: Vec<f64> = rows.iter().map(|r| fixtures::get(r["fixture_id"].as_str().unwrap()).p as f64).collect();
        let ys: Vec<f64> = rows.iter().map(|r| r["anchored_m3"]["gae"].as_f64().unwrap()).collect();
        let n = 3.0;
        let (mx, my) = (xs.iter().sum::<f64>() / n, ys.iter().sum::<f64>() / n);
        let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
        let sxy: f64 = xs.iter().zip(&ys).map(|(x, y)| (x - mx) * (y - my)).sum();
        let b = sxy / sxx;
        let a = my - b * mx;
        let sse: f64 = xs.iter().zip(&ys).map(|(x, y)| (y - a - b * x).powi(2)).sum();
        let (lx, ly): (Vec<f64>, Vec<f64>) = (xs.iter().map(|x| x.ln()).collect(), ys.iter().map(|y| y.ln()).collect());
        let (mx, my) = (lx.iter().sum::<f64>() / n, ly.iter().sum::<f64>() / n);
        let sxx: f64 = lx.iter().map(|x| (x - mx) * (x - mx)).sum();
        let sxy: f64 = lx.iter().zip(&ly).map(|(x, y)| (x - mx) * (y - my)).sum();
        let b = sxy / sxx;
        let a = my - b * mx;
        let sse: f64 = lx.iter().zip(&ly).map(|(x, y)| (y - a - b * x).powi(2)).sum();
        let se = (sse / sxx).sqrt();
        fits.push(json!({"seed_id": rep, "slope_log_p": b, "slope_se": se, "costs_gae": ys, "p": xs}));
    }
    let mut doc = provenance(EXP, PROTOCOL);
    doc.as_object_mut().unwrap().insert("slope_fits".into(), arr(fits));
    doc.as_object_mut().unwrap().insert("toy_stage".into(), arr(toy));
    doc.as_object_mut().unwrap().insert("controls".into(), Value::Object(ctl));
    doc.as_object_mut().unwrap().insert("ladder".into(), arr(ladder));
    amo_native::json::write(&out.join("L1/summary.json"), &doc).unwrap();
    println!("wrote {}", out.join("L1/summary.json").display());
}
