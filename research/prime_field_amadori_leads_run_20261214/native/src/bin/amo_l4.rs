//! EXP-AMO-L4 — APS `m=4` split-`S_3` pair-root hash join over
//! `F_p`/`F_{p²}`. Frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L4-PROTOCOL.md`.
//!
//! Usage: `amo_l4 <out_dir>` — toy parity stage, then the charged ladder.
#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::path::Path;
use std::time::Duration;

use amo_native::aps::{draw_parts, native_base, oracle_zero, parts_json, s3_quadratic, scalar_ops, sign_patterns, LPoint};
use amo_native::curve::{C, F, P};
use amo_native::fixtures::{self};
use amo_native::json::{arr, obj};
use amo_native::ledger::{self, Phase};
use amo_native::{ledger_json, provenance, smallest_non_residue, stream};
use crypto_lib::cryptanalysis::aps_single_relation::{self as aps, Encoding};
use serde_json::{json, Value};

const EXP: &str = "EXP-AMO-L4";
const PROTOCOL: &str =
    "research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L4-PROTOCOL.md";
const CAP: u32 = 64;
const TOYS: [&str; 3] = ["T101", "T211", "T1009"];
const LADDER: [&str; 3] = ["T16", "T20", "P24a"];

/// `s = ceil((3r)^(1/4))` rounded up to a multiple of 4, by exact integer comparison.
fn balanced_s(r: u64) -> usize {
    let mut c = 1u64;
    while c.pow(4) < 3 * r {
        c += 1;
    }
    ((c + 3) / 4 * 4) as usize
}
/// weights `4:2:1:1`: `floor(s w_i/8)`, remainder one per part in order.
fn unequal_sizes(s: usize) -> Vec<usize> {
    let w = [4usize, 2, 1, 1];
    let mut v: Vec<usize> = w.iter().map(|&x| s * x / 8).collect();
    let mut rem = s - v.iter().sum::<usize>();
    let mut i = 0;
    while rem > 0 {
        v[i % 4] += 1;
        rem -= 1;
        i += 1;
    }
    v
}

/// Canonical root key: `(tag, u, v)`, `tag 0` for `F_p`, `1` for a conjugate
/// pair `{Y, Ybar}` of `F_{p²} = F_p[sqrt(nu)]` with `v <= (p-1)/2`.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
struct Key(u8, u64, u64);

struct RootFinder {
    f: F,
    nu: u64,
    evals: u64,
    roots_fp: u64,
    pairs_fp2: u64,
    repeated: u64,
}

impl RootFinder {
    fn new(p: u64) -> Self {
        let f = F::new(p);
        RootFinder {
            nu: smallest_non_residue(&f.fp),
            f,
            evals: 0,
            roots_fp: 0,
            pairs_fp2: 0,
            repeated: 0,
        }
    }
    fn roots(&mut self, a: u64, b: u64, x1: u64, x2: u64) -> Vec<Key> {
        let f = &self.f;
        let p = f.p;
        self.evals += 1;
        let (c2, c1, c0) = s3_quadratic(f, a, b, x1, x2);
        if c2 == 0 {
            // degenerate pair x1 == x2: linear equation
            if c1 == 0 {
                return vec![];
            }
            return vec![Key(0, f.mul(f.neg(c0), f.inv(c1)), 0)];
        }
        let disc = f.sub(f.sq(c1), f.mul(4 * c2 % p, c0));
        let inv2c = f.inv(f.mul(2 * c2 % p, 1));
        if disc == 0 {
            self.repeated += 1;
            return vec![Key(0, f.mul(f.neg(c1), inv2c), 0)];
        }
        match f.sqrt(disc) {
            Some(s) => {
                self.roots_fp += 2;
                vec![
                    Key(0, f.mul(f.sub(s, c1), inv2c), 0),
                    Key(0, f.mul(f.sub(f.neg(s), c1), inv2c), 0),
                ]
            }
            None => {
                // disc is a non-residue: disc/nu is a residue
                self.pairs_fp2 += 1;
                let t = f.mul(disc, f.inv(self.nu));
                let s = f.sqrt(t).expect("disc/nu is a residue");
                let h = f.mul(f.neg(c1), inv2c);
                let sv = f.mul(s, inv2c);
                let v = sv.min(p - sv);
                vec![Key(1, h, v)]
            }
        }
    }
}

#[derive(Default, Clone)]
struct Join {
    keys_a: BTreeMap<Key, Vec<(usize, usize)>>,
    keys_b: BTreeMap<Key, Vec<(usize, usize)>>,
    candidates: Vec<(usize, usize, usize, usize)>,
    table_entries: [usize; 2],
    hash_inserts: u64,
    hash_lookups: u64,
    duplicates_deduped: u64,
}

fn build_table(rf: &mut RootFinder, c: &C, pa: &[LPoint], pb: &[LPoint]) -> BTreeMap<Key, Vec<(usize, usize)>> {
    let mut t: BTreeMap<Key, Vec<(usize, usize)>> = BTreeMap::new();
    for (i, p1) in pa.iter().enumerate() {
        for (j, p2) in pb.iter().enumerate() {
            for k in rf.roots(c.a, c.b, p1.x, p2.x) {
                ledger::bump(|o| o.hash_probes += 1);
                t.entry(k).or_default().push((i, j));
            }
        }
    }
    t
}

fn join(rf: &mut RootFinder, c: &C, parts: &[Vec<LPoint>]) -> Join {
    ledger::set_phase(Phase::Solver);
    let mut j = Join::default();
    j.keys_a = build_table(rf, c, &parts[0], &parts[1]);
    j.keys_b = build_table(rf, c, &parts[2], &parts[3]);
    j.table_entries = [j.keys_a.len(), j.keys_b.len()];
    j.hash_inserts = j.keys_a.values().map(|v| v.len() as u64).sum::<u64>()
        + j.keys_b.values().map(|v| v.len() as u64).sum::<u64>();
    let mut seen = std::collections::BTreeSet::new();
    for (k, va) in &j.keys_a {
        ledger::bump(|o| o.hash_probes += 1);
        j.hash_lookups += 1;
        if let Some(vb) = j.keys_b.get(k) {
            for &(i1, i2) in va {
                for &(i3, i4) in vb {
                    let tup = (i1, i2, i3, i4);
                    if !seen.insert(tup) {
                        j.duplicates_deduped += 1;
                        continue;
                    }
                    j.candidates.push(tup);
                }
            }
        }
    }
    j
}

/// Sign patterns on every candidate tuple; returns zero-sum tuples,
/// informative ones and `B=0` ones (never dropped).
fn check_candidates(c: &C, g: P, q: P, parts: &[Vec<LPoint>], j: &Join) -> (Vec<Value>, Vec<Value>, Vec<Value>, u64) {
    let r = c.r;
    let (mut zero, mut inf, mut b0) = (Vec::new(), Vec::new(), Vec::new());
    let mut checks = 0u64;
    for &(i1, i2, i3, i4) in &j.candidates {
        let pts = [&parts[0][i1], &parts[1][i2], &parts[2][i3], &parts[3][i4]];
        for s in sign_patterns(4) {
            checks += 1;
            let mut acc: Option<P> = None;
            for (sg, p) in s.iter().zip(pts.iter()) {
                acc = c.add(acc, Some(if *sg == 1 { p.pt } else { c.neg(p.pt) }));
            }
            if acc.is_some() {
                continue;
            }
            let (mut a, mut b) = (0u64, 0u64);
            for (sg, p) in s.iter().zip(pts.iter()) {
                a = (a + if *sg == 1 { p.u } else { r - p.u }) % r;
                b = (b + if *sg == 1 { p.v } else { r - p.v }) % r;
            }
            ledger::bump(|o| o.f_add += 8);
            let xs: Vec<u64> = pts.iter().map(|p| p.x).collect();
            let rec = json!({"x": xs, "signs": s, "A": a, "B": b});
            zero.push(json!({"x": xs, "signs": s}));
            if b == 0 {
                b0.push(rec);
            } else {
                ledger::set_phase(Phase::Verify);
                let d = ((r - a) as u128 * c.inv_r(b) as u128 % r as u128) as u64;
                let ok = c.mul(Some(g), d) == Some(q);
                ledger::set_phase(Phase::Solver);
                inf.push(json!({"x": xs, "signs": s, "A": a, "B": b, "d": d, "dG_eq_Q": ok}));
            }
        }
    }
    (zero, inf, b0, checks)
}

/// Exhaustive affine oracle on `V1×V2×V3×V4` and the eight sign patterns.
fn oracle(c: &C, parts: &[Vec<LPoint>]) -> (Vec<String>, Vec<Vec<u64>>, usize, usize) {
    let mut keys = Vec::new();
    let mut sets: Vec<Vec<u64>> = Vec::new();
    let (mut inf, mut b0) = (0, 0);
    for p1 in &parts[0] {
        for p2 in &parts[1] {
            for p3 in &parts[2] {
                for p4 in &parts[3] {
                    let pts = [p1.pt, p2.pt, p3.pt, p4.pt];
                    let lp = [p1, p2, p3, p4];
                    for s in sign_patterns(4) {
                        if !oracle_zero(c, &pts, &s, None) {
                            continue;
                        }
                        keys.push(format!("{:?}|{:?}", json!(lp.iter().map(|p| p.x).collect::<Vec<_>>()), json!(s)));
                        let mut xs = lp.iter().map(|p| p.x).collect::<Vec<_>>();
                        xs.sort();
                        sets.push(xs);
                        let b: u64 = s.iter().zip(lp.iter()).map(|(&sg, p)| if sg == 1 { p.v } else { c.r - p.v }).sum::<u64>() % c.r;
                        if b == 0 {
                            b0 += 1;
                        } else {
                            inf += 1;
                        }
                    }
                }
            }
        }
    }
    keys.sort();
    sets.sort();
    sets.dedup();
    (keys, sets, inf, b0)
}

fn sort_keys(v: Vec<Value>) -> Vec<String> {
    let mut k: Vec<String> = v.iter().map(|t| format!("{:?}|{:?}", t["x"], t["signs"])).collect();
    k.sort();
    k
}

/// Exact `F_{p²}` common-root test for every cross tuple (independent of the hash join).
fn common_root_test(c: &C, parts: &[Vec<LPoint>]) -> usize {
    let f = F::new(c.p);
    let p = f.p;
    let nu = smallest_non_residue(&f.fp);
    let mul = |a: (u64, u64), b: (u64, u64)| (f.add(f.mul(a.0, b.0), f.mul(nu, f.mul(a.1, b.1))), f.add(f.mul(a.0, b.1), f.mul(a.1, b.0)));
    let mut count = 0;
    for p1 in &parts[0] {
        for p2 in &parts[1] {
            for p3 in &parts[2] {
                for p4 in &parts[3] {
                    let mut rf = RootFinder::new(p);
                    let roots = rf.roots(c.a, c.b, p1.x, p2.x);
                    let (c2, c1, c0) = s3_quadratic(&f, c.a, c.b, p3.x, p4.x);
                    let mut shares = false;
                    for k in &roots {
                        let y = if k.0 == 0 { (k.1, 0) } else { (k.1, k.2) };
                        let y2 = mul(y, y);
                        let v = f.add(f.add(f.mul(c2, y2.0), f.mul(c1, y.0)), c0);
                        let w = f.add(f.add(f.mul(c2, y2.1), f.mul(c1, y.1)), 0);
                        if v == 0 && w == 0 {
                            shares = true;
                        }
                    }
                    if shares {
                        count += 1;
                    }
                }
            }
        }
    }
    count
}

fn native_arms(c: &C, g: P, q: P, parts: &[Vec<LPoint>], budget: Duration) -> Value {
    let base = native_base(parts);
    let mut out = obj();
    for enc in [Encoding::Split4, Encoding::Expanded4] {
        aps::reset_core_work();
        let name = format!("{enc:?}");
        ledger::set_phase(Phase::Solver);
        match aps::build_system(&c.fc, &base.parts, enc)
            .and_then(|sys| aps::solve_system(&sys, c.p, 24, budget))
        {
            Ok(report) => {
                let mut sets = report.coordinate_sets.clone();
                sets.sort();
                let recovery = aps::recover(&c.fc, g, q, &base, &report.coordinate_sets);
                out.insert(
                    name,
                    json!({
                        "complete": report.complete, "timed_out": report.timed_out,
                        "coordinate_sets": sets, "solver_calls": report.solver_calls,
                        "solving_degree": report.solving_degree, "max_rows": report.max_rows, "max_columns": report.max_columns,
                        "f4_field_multiplications": report.f4_field_multiplications, "root_diagnostics": report.roots,
                        "native_core_work": aps::core_work(),
                        "recovery": recovery.ok().map(|r| r.map(|x| json!({"logarithm": x.logarithm, "coordinates": x.coordinates, "signs": x.signs, "a": x.a, "b": x.b}))),
                        "ledger_solver_phase": amo_native::json::ops_json(&ledger::snapshot()[2]),
                    }),
                );
            }
            Err(e) => {
                out.insert(name, json!({"status": "error", "error": e}));
            }
        }
    }
    Value::Object(out)
}

fn controls(c: &C, g: P, q: P) -> Value {
    let f = F::new(c.p);
    let p = f.p;
    let nu = smallest_non_residue(&f.fp);
    let mut rf = RootFinder::new(p);
    // (a) two F_p roots, from rational base points; (b) a repeated root is impossible for
    // distinct abscissae of rational points on a prime-order curve (counted over all x pairs);
    // (c) an irreducible quadratic (non-residue discriminant) from a non-rational abscissa;
    // (d) a common-root pair planted from a known zero-sum quadruple; (e) a near-miss pair.
    let gxy = c.xy(g);
    let qxy = c.xy(q);
    let (a1, a2) = (gxy.0, qxy.0);
    let roots_fp = rf.roots(c.a, c.b, a1, a2);
    let mut non_residue_x = None;
    let mut residue_x = None;
    for x in 0..p {
        let rhs = ((((x as u128 * x as u128) % p as u128) * x as u128 + c.a as u128 * x as u128 + c.b as u128) % p as u128) as u64;
        match f.legendre(rhs) {
            -1 if non_residue_x.is_none() => non_residue_x = Some(x),
            1 if residue_x.is_none() => residue_x = Some(x),
            _ => {}
        }
        if non_residue_x.is_some() && residue_x.is_some() {
            break;
        }
    }
    let mut irreducible = None;
    if let (Some(xn), Some(xr)) = (non_residue_x, residue_x) {
        for (u, v) in [(xn, xr), (xr, xn), (xn, (xn + 1) % p)] {
            let (c2, c1, c0) = s3_quadratic(&f, c.a, c.b, u, v);
            if c2 != 0 {
                let disc = f.sub(f.sq(c1), f.mul(4 * c2 % p, c0));
                if disc != 0 && f.legendre(disc) == -1 {
                    let ks = rf.roots(c.a, c.b, u, v);
                    irreducible = Some(json!({"pair": [u, v], "discriminant_non_residue": true, "keys": ks.iter().map(|k| json!([k.0, k.1, k.2])).collect::<Vec<_>>(), "tag_Fp2": ks.iter().all(|k| k.0 == 1)}));
                    break;
                }
            }
        }
    }
    let mut repeated_pairs = 0u64;
    let mut tested = 0u64;
    for p1 in [gxy.0, qxy.0, (gxy.0 + 1) % p] {
        for p2 in [gxy.0, qxy.0, (qxy.0 + 3) % p] {
            if p1 == p2 {
                continue;
            }
            tested += 1;
            let (c2, c1, c0) = s3_quadratic(&f, c.a, c.b, p1, p2);
            if c2 != 0 && f.sub(f.sq(c1), f.mul(4 * c2 % p, c0)) == 0 {
                repeated_pairs += 1;
            }
        }
    }
    // planted zero-sum quadruple: R_i = [u_i]G + [v_i]Q, R_4 labels = -sum
    let mk = |u: u64, v: u64| {
        let raw = c.fc.combine(g, q, u, v).unwrap();
        let (spt, flipped) = c.fc.canonical_sign(raw);
        let (x, y) = c.xy(spt);
        LPoint { pt: spt, x, y, u: if flipped { (c.r - u) % c.r } else { u }, v: if flipped { (c.r - v) % c.r } else { v } }
    };
    let r1 = mk(5, 2);
    let r2 = mk(11, 7);
    let r3 = mk(3, 13);
    let r4 = mk((c.r - 19) % c.r, (c.r - 22) % c.r);
    // raw (unflipped) plant points for the oracle: R1 + R2 + R3 + R4 = O by construction
    let raws: Vec<P> = [(5u64, 2u64), (11, 7), (3, 13), ((c.r - 19) % c.r, (c.r - 22) % c.r)]
        .iter()
        .map(|&(u, v)| c.fc.combine(g, q, u, v).unwrap())
        .collect();
    let planted_oracle = oracle_zero(c, &raws, &[1, 1, 1, 1], None);
    let planted = vec![vec![r1.clone()], vec![r2.clone()], vec![r3.clone()], vec![r4.clone()]];
    let jp = join(&mut rf, c, &planted);
    let (pz, pinf, pb0, _) = check_candidates(c, g, q, &planted, &jp);
    // near miss: pair (r1,r2) versus a pair with no common root
    let mut near = None;
    for x3 in 0..p {
        let mut rfn = RootFinder::new(p);
        let ks_a = rfn.roots(c.a, c.b, r1.x, r2.x);
        let ks_b = rfn.roots(c.a, c.b, x3, (x3 + 1) % p);
        if x3 != (x3 + 1) % p && ks_a.iter().all(|k| !ks_b.contains(k)) {
            near = Some(json!({"pair_a": [r1.x, r2.x], "pair_b": [x3, (x3 + 1) % p], "common_root": false}));
            break;
        }
    }
    json!({
        "two_Fp_roots": {"pair": [a1, a2], "keys": roots_fp.iter().map(|k| json!([k.0, k.1, k.2])).collect::<Vec<_>>(), "pass": roots_fp.len() == 2 && roots_fp.iter().all(|k| k.0 == 0) && roots_fp[0].1 != roots_fp[1].1},
        "repeated_root_disc_zero": {"rational_pairs_tested": tested, "repeated_observed": repeated_pairs,
            "note": "for distinct abscissae of rational points on a prime-order curve the two roots are x(P1+P2) and x(P1-P2), always distinct and in F_p; disc = 0 arises only for x1 = x2 (linear case, emitted once)",
            "pass": repeated_pairs == 0},
        "irreducible_quadratic_Fp2": {"found": irreducible.is_some(), "case": irreducible, "smallest_non_residue_nu": nu,
            "pass": irreducible.is_some_and(|v| v["tag_Fp2"] == json!(true) && v["keys"].as_array().unwrap().len() == 1)},
        "common_root_planted_zero_sum_quadruple": {"oracle_zero_sum": planted_oracle, "join_zero_tuples": pz.len(), "join_candidates": jp.candidates.len(), "tables": jp.table_entries, "zero_tuples": pz, "r_labels": [[r1.u, r1.v], [r2.u, r2.v], [r3.u, r3.v], [r4.u, r4.v]], "informative": pinf.len(), "B_zero": pb0.len(), "pass": planted_oracle && !pz.is_empty()},
        "near_miss_no_common_root": {"case": near, "pass": near.is_some()},
    })
}

fn gae(led: &[amo_native::ledger::Ops]) -> u64 {
    led.iter().map(|o| o.g_add + o.g_double).sum()
}
fn field_ms(led: &[amo_native::ledger::Ops]) -> u64 {
    led.iter().map(|o| o.f_mul + o.f_sq).sum()
}

fn rho_reference(c: &C, g: P, q: P, d: u64) -> (u64, Value) {
    let cfg = crypto_lib::cryptanalysis::prime_fast::RhoConfig::tuned(c.r);
    let res = crypto_lib::cryptanalysis::prime_fast::rho_parallel(&c.fc, g, q, &cfg).expect("rho solves");
    let o = res.ops;
    let bits = 64 - c.r.leading_zeros();
    let gae = res.total_steps + o.table_adds + o.table_doubles + o.initial_start_adds + o.initial_start_doubles
        + o.restart_adds + o.restart_doubles + o.escape_doubles + o.collision_checks * (bits as u64 - 1 + bits as u64 / 2);
    (gae, json!({"config": {"threads": cfg.threads, "walkers": cfg.walkers, "table_bits": cfg.table_bits, "dp_bits": cfg.dp_bits, "negation": cfg.negation, "seed": cfg.seed, "look_ahead": cfg.look_ahead, "stride_starts": cfg.stride_starts},
        "total_steps": res.total_steps, "distinguished_points": res.distinguished_points,
        "native_op_counts": {"table_adds": o.table_adds, "table_doubles": o.table_doubles, "initial_start_adds": o.initial_start_adds, "initial_start_doubles": o.initial_start_doubles, "restart_adds": o.restart_adds, "restart_doubles": o.restart_doubles, "escape_doubles": o.escape_doubles, "collision_checks": o.collision_checks},
        "collision_check_charge": "bits-1 doublings + bits/2 additions per scalar multiplication (full-width estimate)",
        "gae": gae, "log_matches_target": res.log == d}))
}

fn slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let (mx, my) = (xs.iter().sum::<f64>() / n, ys.iter().sum::<f64>() / n);
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    let b = sxy / sxx;
    let a = my - b * mx;
    let sse: f64 = xs.iter().zip(ys).map(|(x, y)| (y - a - b * x).powi(2)).sum();
    (b, (sse / ((xs.len() - 2) as f64 * sxx)).sqrt())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = Path::new(args.get(1).expect("usage: amo_l4 <out_dir>"));
    let mut toy = Vec::new();
    let mut ctl = obj();
    for fid in TOYS {
        let f = fixtures::get(fid);
        let fix = fixtures::check(&f);
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.unwrap();
        let q = c.pt(qx, qy);
        ctl.insert(fid.into(), controls(&c, g, q));
        for rep in 0..3u8 {
            let mut st = stream::Stream::new(fid, rep, "base-selection", 0);
            let seed = st.seed;
            ledger::reset();
            let (parts, rej, _) = draw_parts(&c, g, q, &mut st, &[4, 4, 4, 4]);
            let mut rf = RootFinder::new(c.p);
            let j = join(&mut rf, &c, &parts);
            let (zero, inf, b0, checks) = check_candidates(&c, g, q, &parts, &j);
            let led = ledger::snapshot();
            let (okeys, osets, oinf, ob0) = oracle(&c, &parts);
            let crt = common_root_test(&c, &parts);
            let native = native_arms(&c, g, q, &parts, Duration::from_secs(600));
            let native_sets_equal = |name: &str| {
                let mut s2: Vec<Vec<u64>> = native[name]["coordinate_sets"].as_array().cloned().unwrap_or_default().iter().map(|row| row.as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect::<Vec<u64>>()).collect();
                s2.sort();
                s2.dedup();
                (s2 == osets, s2.len(), osets.len())
            };
            let (sp_ok, sp_n, o_n) = native_sets_equal("Split4");
            let (ex_ok, ex_n, _) = native_sets_equal("Expanded4");
            toy.push(json!({
                "fixture_id": fid, "seed_id": rep, "fixture_checks": fix, "derived_seed_u64": seed,
                "parts": parts_json(&parts), "rejected_draws": rej,
                "join": {"s3_evaluations": rf.evals, "roots_Fp": rf.roots_fp, "conjugate_pairs_Fp2": rf.pairs_fp2, "repeated_roots": rf.repeated,
                    "table_entries_per_side": j.table_entries, "hash_inserts": j.hash_inserts, "hash_lookups": j.hash_lookups,
                    "candidates": j.candidates.len(), "duplicates_deduped": j.duplicates_deduped, "sign_checks": checks},
                "zero_sum_tuples": zero, "informative": inf, "B_zero_retained": b0,
                "oracle": {"zero_sum_tuples": okeys.len(), "informative": oinf, "B_zero": ob0},
                "parity": {"join_vs_oracle_zero_sum": sort_keys(zero.clone()) == okeys, "informative_count_equal": inf.len() == oinf, "B_zero_count_equal": b0.len() == ob0,
                    "common_root_tuples_exact_Fp2_test": crt, "join_candidate_tuples": j.candidates.len(), "common_root_test_equal": crt == j.candidates.len(),
                    "native_split4_sets_equal_oracle": sp_ok, "native_split4_sets": sp_n, "oracle_distinct_tuples": o_n,
                    "native_expanded4_sets_equal_oracle": ex_ok, "native_expanded4_sets": ex_n},
                "native_arms": native,
                "ledger": ledger_json(), "gae": gae(&led), "field_mul_sq": field_ms(&led),
            }));
            amo_native::json::write(&out.join(format!("L4/toy-{fid}-rep{rep}.json")), toy.last().unwrap()).unwrap();
        }
    }
    amo_native::json::write(&out.join("L4/controls.json"), &Value::Object(ctl.clone())).unwrap();
    // ── ladder ──
    let mut ladder = Vec::new();
    for fid in LADDER {
        let f = fixtures::get(fid);
        let fix = fixtures::check(&f);
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let s = balanced_s(c.r);
        for rep in 0..3u8 {
            let d = stream::target_scalar(fid, rep, c.r);
            let q = c.fc.mul(Some(g), d).unwrap();
            let mut prof = obj();
            for (name, sizes) in [("balanced", vec![s / 4; 4]), ("unequal_4_2_1_1", unequal_sizes(s))] {
                let mut attempts = Vec::new();
                let mut recovered = None;
                for a in 0..CAP {
                    // the two profiles share the ordered draw at each attempt index (pairing rule)
                    let mut st = stream::Stream::replay(fid, rep, "base-selection", a);
                    ledger::reset();
                    let (parts, rej, _) = draw_parts(&c, g, q, &mut st, &sizes);
                    let mut rf = RootFinder::new(c.p);
                    let j = join(&mut rf, &c, &parts);
                    let (_, inf, b0, checks) = check_candidates(&c, g, q, &parts, &j);
                    let led = ledger::snapshot();
                    let hit = inf.iter().find(|t| t["dG_eq_Q"] == json!(true)).cloned();
                    attempts.push(json!({"attempt": a, "derived_seed_u64": st.seed, "rejected_draws": rej, "candidates": j.candidates.len(), "sign_checks": checks,
                        "informative": inf.len(), "B_zero": b0.len(), "gae": gae(&led), "field_mul_sq": field_ms(&led), "ledger": ledger_json_of(&led)}));
                    if let Some(h) = hit {
                        recovered = Some(h["d"].as_u64().unwrap());
                        break;
                    }
                }
                let (gae_t, ms_t): (u64, u64) = attempts.iter().fold((0, 0), |(a, b), x| (a + x["gae"].as_u64().unwrap(), b + x["field_mul_sq"].as_u64().unwrap()));
                prof.insert(name.into(), json!({"part_sizes": sizes, "attempts": attempts.len(), "cap": CAP, "capped": recovered.is_none(), "recovered_scalar": recovered,
                    "gae": gae_t, "field_mul_sq": ms_t, "attempts_record": attempts}));
            }
            let (rho_gae, rho_rec) = rho_reference(&c, g, q, d);
            let prof = Value::Object(prof);
            let bal = &prof["balanced"];
            let un = &prof["unequal_4_2_1_1"];
            ladder.push(json!({
                "fixture_id": fid, "seed_id": rep, "fixture_checks": fix, "s": s,
                "target": {"evaluator_scalar_released_with_record": d, "Q": c.xy(q)},
                "profiles": prof,
                "matched_negation_rho": rho_rec,
                "ratios": {"balanced_gae_over_rho_gae": bal["gae"].as_f64().unwrap() / rho_gae as f64,
                    "unequal_gae_over_rho_gae": un["gae"].as_f64().unwrap() / rho_gae as f64,
                    "rho_gae": rho_gae, "balanced_capped": bal["capped"], "unequal_capped": un["capped"]},
            }));
            amo_native::json::write(&out.join(format!("L4/ladder-{fid}-rep{rep}.json")), ladder.last().unwrap()).unwrap();
        }
    }
    // slope fits per profile and seed
    let mut fits = Vec::new();
    for prof in ["balanced", "unequal_4_2_1_1"] {
        for rep in 0..3u8 {
            let rows: Vec<&Value> = ladder.iter().filter(|r| r["seed_id"] == rep).collect();
            let xs: Vec<f64> = rows.iter().map(|r| fixtures::get(r["fixture_id"].as_str().unwrap()).p as f64).collect();
            let ys: Vec<f64> = rows.iter().map(|r| r["profiles"][prof]["gae"].as_f64().unwrap()).collect();
            let (b, se) = slope(&xs.iter().map(|x| x.ln()).collect::<Vec<_>>(), &ys.iter().map(|y| y.ln()).collect::<Vec<_>>());
            fits.push(json!({"profile": prof, "seed_id": rep, "slope_log_p": b, "slope_se": se, "slope_ge_0_50_within_se": b >= 0.50 - 2.0 * se}));
        }
    }
    let mut doc = provenance(EXP, PROTOCOL);
    doc.as_object_mut().unwrap().insert("toy_stage".into(), arr(toy));
    doc.as_object_mut().unwrap().insert("controls".into(), Value::Object(ctl));
    doc.as_object_mut().unwrap().insert("ladder".into(), arr(ladder));
    doc.as_object_mut().unwrap().insert("slope_fits".into(), arr(fits));
    amo_native::json::write(&out.join("L4/summary.json"), &doc).unwrap();
    println!("wrote {}", out.join("L4/summary.json").display());
}

fn ledger_json_of(led: &[amo_native::ledger::Ops]) -> Value {
    Value::Array(led.iter().map(amo_native::json::ops_json).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planted_zero_sum_quadruple_is_found_by_join() {
        let f = fixtures::get("T101");
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.expect("T101 has a public target");
        let q = c.pt(qx, qy);

        let mk = |u: u64, v: u64| {
            let raw = c.fc.combine(g, q, u, v).unwrap();
            let (spt, flipped) = c.fc.canonical_sign(raw);
            let (x, y) = c.xy(spt);
            LPoint {
                pt: spt,
                x,
                y,
                u: if flipped { (c.r - u) % c.r } else { u },
                v: if flipped { (c.r - v) % c.r } else { v },
            }
        };
        let r1 = mk(5, 2);
        let r2 = mk(11, 7);
        let r3 = mk(3, 13);
        let r4 = mk((c.r - 19) % c.r, (c.r - 22) % c.r);

        // the raw (unflipped) plant really is a zero-sum
        let raws: Vec<P> = [(5u64, 2u64), (11, 7), (3, 13), ((c.r - 19) % c.r, (c.r - 22) % c.r)]
            .iter()
            .map(|&(u, v)| c.fc.combine(g, q, u, v).unwrap())
            .collect();
        assert!(oracle_zero(&c, &raws, &[1, 1, 1, 1], None), "plant is not a zero-sum");

        let planted = vec![vec![r1.clone()], vec![r2.clone()], vec![r3.clone()], vec![r4.clone()]];
        let mut rf = RootFinder::new(f.p);
        let jp = join(&mut rf, &c, &planted);
        let (pz, _pinf, _pb0, _checks) = check_candidates(&c, g, q, &planted, &jp);
        assert!(!pz.is_empty(), "the join must find the planted quadruple");

        // every recorded zero-sum tuple verifies: the signed sum is O and the
        // abscissae are the plant's
        for t in &pz {
            let xs = t["x"].as_array().unwrap();
            let signs = t["signs"].as_array().unwrap();
            let pts: Vec<P> = xs
                .iter()
                .map(|x| {
                    planted
                        .iter()
                        .flatten()
                        .find(|p| p.x == x.as_u64().unwrap())
                        .map(|p| p.pt)
                        .expect("abscissa not in the plant")
                })
                .collect();
            let mut acc: Option<P> = None;
            for (sg, pt) in signs.iter().zip(pts.iter()) {
                acc = c.add(acc, Some(if sg.as_i64().unwrap() == 1 { *pt } else { c.neg(*pt) }));
            }
            assert!(acc.is_none(), "recorded zero-sum tuple {t} does not verify");
        }
    }

    #[test]
    fn oracle_and_common_root_test_agree_on_planted_parts() {
        let f = fixtures::get("T101");
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.expect("T101 has a public target");
        let q = c.pt(qx, qy);
        let mk = |u: u64, v: u64| {
            let raw = c.fc.combine(g, q, u, v).unwrap();
            let (spt, flipped) = c.fc.canonical_sign(raw);
            let (x, y) = c.xy(spt);
            LPoint {
                pt: spt,
                x,
                y,
                u: if flipped { (c.r - u) % c.r } else { u },
                v: if flipped { (c.r - v) % c.r } else { v },
            }
        };
        let planted = vec![
            vec![mk(5, 2)],
            vec![mk(11, 7)],
            vec![mk(3, 13)],
            vec![mk((c.r - 19) % c.r, (c.r - 22) % c.r)],
        ];
        let (_keys, sets, inf, b0) = oracle(&c, &planted);
        assert_eq!(sets.len(), 1, "the plant is the only zero-sum x-set");
        // the fourth label is -(sum of the first three), so B = 0: uninformative
        assert_eq!((inf, b0), (0, 1), "planted quadruple classifies as B_zero");
        assert_eq!(common_root_test(&c, &planted), 1, "exact F_p2 common-root test disagrees");
    }

    #[test]
    fn fixture_public_log_roundtrip() {
        // the run's planted public log on T101: [37]G = Q = (28, 28)
        let f = fixtures::get("T101");
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.expect("T101 has a public target");
        let q = c.pt(qx, qy);
        let pt = c.fc.combine(g, q, 37, 0).expect("[37]G exists");
        assert_eq!(c.xy(pt), (qx, qy), "[37]G != Q");
    }
}
