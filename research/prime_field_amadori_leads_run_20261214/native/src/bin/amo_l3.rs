//! EXP-AMO-L3 — additive-closure labeled factor base with exact alias-rank
//! quotient. Frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L3-PROTOCOL.md`.
//!
//! Usage: `amo_l3 <out_dir>`
#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::path::Path;

use amo_native::curve::{C, P};
use amo_native::fixtures;
use amo_native::json::{arr, obj};

use amo_native::ledger::{self, Ops, Phase};
use amo_native::{ledger_json, provenance, stream};
use serde_json::{json, Value};

const EXP: &str = "EXP-AMO-L3";
const PROTOCOL: &str =
    "research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L3-PROTOCOL.md";
const NULL_BASES: u32 = 30;
const SEED_SIZES: [(&str, usize); 3] = [("T101", 3), ("T211", 4), ("T1009", 6)];
const SIGNS: [[i8; 3]; 4] = [[1, 1, 1], [1, 1, -1], [1, -1, 1], [1, -1, -1]];

/// Frozen charged-work unit of the protocol:
/// `W_work = field_adds + field_muls + field_invs + group_adds + hash_probes + rank_elimination_ops`.
/// `group_adds` is every counted affine group operation (additions and
/// doublings); base-point constructions `[u]G+[v]Q` are charged through
/// `prime_fast::combine_ops` as additions and doublings.
fn w_work(o: &Ops) -> u64 {
    o.f_add + o.f_mul + o.f_inv + o.g_add + o.g_double + o.hash_probes + o.rank_ops
}

/// A labeled base point: coordinates plus its known label `(u,v)`.
#[derive(Clone, Debug)]
struct LPoint {
    pt: P,
    x: u64,
    y: u64,
    u: u64,
    v: u64,
}

// ── independent affine oracle (native `FastCurve`, no ledger) ──────────

fn oracle_zero(c: &C, pts: &[P], signs: &[i8]) -> bool {
    let mut acc: Option<P> = None;
    for (p, &s) in pts.iter().zip(signs) {
        let p = if s == 1 { *p } else { c.neg(*p) };
        acc = c.fc.add(acc, Some(p));
    }
    acc.is_none()
}

// ── linear algebra over Z_r ────────────────────────────────────────────

/// Route 1: elimination with first-nonzero pivots; returns the basis and its op count.
fn basis_route1(rows: &[Vec<u64>], r: u64) -> (Vec<Vec<u64>>, u64) {
    let mut basis: Vec<Vec<u64>> = Vec::new();
    let mut ops = 0u64;
    for row in rows {
        let mut cur = row.clone();
        for piv in &basis {
            let lead = piv.iter().position(|&v| v != 0).unwrap();
            if cur[lead] != 0 {
                let f = cur[lead];
                for (a, &b) in cur.iter_mut().zip(piv.iter()) {
                    if b != 0 {
                        *a = (*a + r - f * b % r) % r;
                        ops += 1;
                    }
                }
            }
        }
        if let Some(lead) = cur.iter().position(|&v| v != 0) {
            let inv = amo_native::inv_mod(cur[lead], r);
            for a in cur.iter_mut() {
                if *a != 0 {
                    *a = *a * inv % r;
                    ops += 1;
                }
            }
            basis.push(cur);
        }
    }
    (basis, ops)
}

/// Route 2 (independent): elimination with last-nonzero pivots.
fn rank_route2(rows: &[Vec<u64>], r: u64) -> usize {
    let mut basis: Vec<Vec<u64>> = Vec::new();
    for row in rows {
        let mut cur = row.clone();
        for piv in &basis {
            let lead = piv.iter().rposition(|&v| v != 0).unwrap();
            if cur[lead] != 0 {
                let f = cur[lead];
                for (a, &b) in cur.iter_mut().zip(piv.iter()) {
                    if b != 0 {
                        *a = (*a + r - f * b % r) % r;
                    }
                }
            }
        }
        if cur.iter().any(|&v| v != 0) {
            let lead = cur.iter().rposition(|&v| v != 0).unwrap();
            let inv = amo_native::inv_mod(cur[lead], r);
            for a in cur.iter_mut() {
                *a = *a * inv % r;
            }
            basis.push(cur);
        }
    }
    basis.len()
}

fn in_span(v: &[u64], basis: &[Vec<u64>], r: u64) -> (bool, u64) {
    let mut cur = v.to_vec();
    let mut ops = 0u64;
    for piv in basis {
        let lead = piv.iter().position(|&x| x != 0).unwrap();
        if cur[lead] != 0 {
            let f = cur[lead];
            for (a, &b) in cur.iter_mut().zip(piv.iter()) {
                if b != 0 {
                    *a = (*a + r - f * b % r) % r;
                    ops += 1;
                }
            }
        }
    }
    (cur.iter().all(|&x| x == 0), ops)
}

// ── base construction ──────────────────────────────────────────────────

/// Draw `n` labeled points uniformly, rejecting infinity and duplicate x.
fn draw_labeled(c: &C, g: P, q: P, st: &mut stream::Stream, n: usize) -> (Vec<LPoint>, u64) {
    let mut out: Vec<LPoint> = Vec::new();
    let mut rejected = 0u64;
    while out.len() < n {
        let u = st.below(c.r);
        let v = st.below(c.r);
        // charge the base-point construction by its documented op counts
        let (adds, doubles) = crypto_lib::cryptanalysis::prime_fast::combine_ops(u, v);
        ledger::bump(|o| {
            o.g_add += adds;
            o.g_double += doubles;
        });
        let Some(pt) = c.fc.combine(g, q, u, v) else {
            rejected += 1;
            continue;
        };
        let (x, y) = c.xy(pt);
        ledger::bump(|o| o.hash_probes += 1);
        if out.iter().any(|e| e.x == x) {
            rejected += 1;
            continue;
        }
        out.push(LPoint { pt, x, y, u, v });
    }
    (out, rejected)
}

fn base_json(b: &[LPoint]) -> Value {
    arr(b.iter().map(|p| json!([p.x, p.y, p.u, p.v])))
}

struct Closure {
    points: Vec<LPoint>,
    /// sparse construction rows `e_target - Σ e_source` over `points`
    rows: Vec<Vec<(usize, u64)>>,
    trees: Vec<Value>,
    /// alternative trees whose label sum differs from the kept tree's label
    nonzero_label_rows: u64,
    alternatives: u64,
    negated_duplicates: u64,
    infinity_sums: u64,
    rejected: u64,
}

fn build_closure(c: &C, g: P, q: P, st: &mut stream::Stream, a: usize) -> Closure {
    ledger::set_phase(Phase::Base);
    let (seeds, rejected) = draw_labeled(c, g, q, st, a);
    let mut points = seeds.clone();
    let mut index: BTreeMap<u64, usize> = seeds.iter().enumerate().map(|(i, s)| (s.x, i)).collect();
    let mut rows = Vec::new();
    let mut trees = Vec::new();
    let (mut alternatives, mut negated, mut infinity, mut nonzero_label_rows) = (0, 0, 0, 0);
    let mut sums: Vec<(usize, Vec<usize>)> = Vec::new();
    for i in 0..a {
        for j in i + 1..a {
            sums.push((0, vec![i, j]));
        }
    }
    for i in 0..a {
        for j in i + 1..a {
            for k in j + 1..a {
                sums.push((0, vec![i, j, k]));
            }
        }
    }
    for (_, sources) in sums {
        let (mut u, mut v) = (0u64, 0u64);
        for &s in &sources {
            u = (u + points[s].u) % c.r;
            v = (v + points[s].v) % c.r;
        }
        ledger::bump(|o| o.f_add += 2 * sources.len() as u64);
        let mut acc = Some(points[sources[0]].pt);
        for &s in &sources[1..] {
            acc = c.add(acc, Some(points[s].pt));
        }
        let Some(pt) = acc else {
            infinity += 1;
            continue;
        };
        let (x, y) = c.xy(pt);
        ledger::bump(|o| o.hash_probes += 1);
        let mut row: Vec<(usize, u64)> = sources.iter().map(|&s| (s, c.r - 1)).collect();
        let target = if let Some(&i) = index.get(&x) {
            if points[i].y == y {
                alternatives += 1;
                // the two trees give the same point; their label sums may differ,
                // in which case the construction row itself has a nonzero label sum
                if (points[i].u, points[i].v) != (u, v) {
                    nonzero_label_rows += 1;
                }
                i
            } else {
                // exact-coordinate dedup keeps the negated point as distinct
                negated += 1;
                points.push(LPoint { pt, x, y, u, v });
                points.len() - 1
            }
        } else {
            index.insert(x, points.len());
            points.push(LPoint { pt, x, y, u, v });
            points.len() - 1
        };
        row.push((target, 1));
        rows.push(row);
        trees.push(json!({"sources": sources, "target": target, "arity": sources.len()}));
    }
    Closure {
        points,
        rows,
        trees,
        nonzero_label_rows,
        alternatives,
        negated_duplicates: negated,
        infinity_sums: infinity,
        rejected,
    }
}

fn densify(rows: &[Vec<(usize, u64)>], cols: usize) -> Vec<Vec<u64>> {
    rows.iter()
        .map(|row| {
            let mut v = vec![0u64; cols];
            for &(i, c) in row {
                v[i] = c;
            }
            v
        })
        .collect()
}

// ── signed triple census ───────────────────────────────────────────────

#[derive(Default, Clone)]
struct Census {
    triples: u64,
    decisions: u64,
    raw_zero_sum: u64,
    alias: u64,
    /// alias-span rows whose label sum has B != 0 (reported separately, never counted informative)
    alias_nonzero_label: u64,
    b_zero: u64,
    non_alias_informative: u64,
    oracle_agreement: u64,
    oracle_disagreement: u64,
    zero_rows: Vec<Vec<u64>>,
    informative_rows: Vec<Vec<u64>>,
    informative: Vec<Value>,
    zero_tuples: Vec<(usize, usize, usize, [i8; 3], u64, u64)>,
    rank_raw: usize,
    quotient_increment: usize,
    independent_informative: usize,
}

fn census(c: &C, g: P, q: P, base: &[LPoint], alias_rows: &[Vec<u64>]) -> (Census, [Ops; 4]) {
    ledger::set_phase(Phase::Solver);
    let r = c.r;
    let (alias_basis, ops1) = basis_route1(alias_rows, r);
    let alias_rank = alias_basis.len();
    assert_eq!(alias_rank, rank_route2(alias_rows, r), "alias rank: routes disagree");
    ledger::bump(|o| o.rank_ops += ops1);
    let mut cs = Census::default();
    let n = base.len();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                cs.triples += 1;
                let pts = [base[i].pt, base[j].pt, base[k].pt];
                for s in SIGNS {
                    cs.decisions += 1;
                    let mut acc = c.add(Some(pts[0]), Some(if s[1] == 1 { pts[1] } else { c.neg(pts[1]) }));
                    acc = c.add(acc, Some(if s[2] == 1 { pts[2] } else { c.neg(pts[2]) }));
                    let zero = acc.is_none();
                    if oracle_zero(c, &pts, &s) == zero {
                        cs.oracle_agreement += 1;
                    } else {
                        cs.oracle_disagreement += 1;
                    }
                    if !zero {
                        continue;
                    }
                    cs.raw_zero_sum += 1;
                    let (mut a, mut b) = (0u64, 0u64);
                    let mut v = vec![0u64; n];
                    for (idx, sg, p) in [(i, s[0], &base[i]), (j, s[1], &base[j]), (k, s[2], &base[k])] {
                        v[idx] = if sg == 1 { 1 } else { r - 1 };
                        let (u, w) = ((p.u), (p.v));
                        a = (a + if sg == 1 { u } else { r - u }) % r;
                        b = (b + if sg == 1 { w } else { r - w }) % r;
                    }
                    ledger::bump(|o| o.f_add += 6);
                    cs.zero_tuples.push((i, j, k, s, a, b));
                    cs.zero_rows.push(v.clone());
                    let (is_alias, ops) = in_span(&v, &alias_basis, r);
                    ledger::bump(|o| o.rank_ops += ops);
                    if is_alias {
                        cs.alias += 1;
                        if b != 0 {
                            cs.alias_nonzero_label += 1;
                        }
                    } else if b == 0 {
                        cs.b_zero += 1;
                    } else {
                        cs.non_alias_informative += 1;
                        cs.informative_rows.push(v);
                        // recovery and final check
                        ledger::set_phase(Phase::Verify);
                        let d = (r - a) * c.inv_r(b) % r;
                        let ok = c.mul(Some(g), d) == Some(q);
                        ledger::set_phase(Phase::Solver);
                        cs.informative.push(json!({
                            "indices": [i, j, k], "signs": s, "x": [base[i].x, base[j].x, base[k].x],
                            "labels": [[base[i].u, base[i].v], [base[j].u, base[j].v], [base[k].u, base[k].v]],
                            "A": a, "B": b, "d": d, "dG_eq_Q": ok
                        }));
                    }
                }
            }
        }
    }
    ledger::set_phase(Phase::Solver);
    let (raw_basis, ops2) = basis_route1(&cs.zero_rows, r);
    ledger::bump(|o| o.rank_ops += ops2);
    cs.rank_raw = raw_basis.len();
    assert_eq!(cs.rank_raw, rank_route2(&cs.zero_rows, r), "raw rank: routes disagree");
    let mut quot: Vec<Vec<u64>> = alias_rows.to_vec();
    quot.extend(cs.informative_rows.iter().cloned());
    let (qb, ops3) = basis_route1(&quot, r);
    ledger::bump(|o| o.rank_ops += ops3);
    cs.quotient_increment = qb.len() - alias_rank;
    let (ib, ops4) = basis_route1(&cs.informative_rows, r);
    ledger::bump(|o| o.rank_ops += ops4);
    cs.independent_informative = ib.len();
    assert_eq!(
        cs.independent_informative,
        rank_route2(&cs.informative_rows, r),
        "informative rank: routes disagree"
    );
    (cs, ledger::snapshot())
}


// ── controls (protocol §"Alias row space" 4) ───────────────────────────

fn pad(rows: &[Vec<u64>], cols: usize) -> Vec<Vec<u64>> {
    rows.iter().map(|r| { let mut v = r.clone(); v.resize(cols, 0); v }).collect()
}

fn controls(c: &C, g: P, q: P, cl: &Closure, cs0: &Census, alias_rows: &[Vec<u64>]) -> Value {
    let r = c.r;
    let s = cl.points.len();
    let (basis, _) = basis_route1(alias_rows, r);
    // 1. planted alias: a constructed pair Z = X + Y gives X + Y - Z = O, an alias row.
    let row2 = cl.rows.iter().find(|row| row.len() == 3).expect("no pair construction").clone();
    let target = row2.iter().find(|(_, k)| *k == 1).unwrap().0;
    let sources: Vec<usize> = row2.iter().filter(|(_, k)| *k != 1).map(|(i, _)| *i).collect();
    let [x, y] = [sources[0], sources[1]];
    let mut v = vec![0u64; s];
    v[x] = 1;
    v[y] = 1;
    v[target] = r - 1;
    let (alias_ok, _) = in_span(&v, &basis, r);
    let a_lab = (cl.points[x].u + cl.points[y].u + (r - cl.points[target].u % r)) % r;
    let b_lab = (cl.points[x].v + cl.points[y].v + (r - cl.points[target].v % r)) % r;
    let planted_alias = json!({
        "triple": [x, y, target], "signs": [1, 1, -1],
        "oracle_zero_sum": oracle_zero(c, &[cl.points[x].pt, cl.points[y].pt, cl.points[target].pt], &[1, 1, -1]),
        "row_in_alias_span": alias_ok, "label_A": a_lab, "label_B": b_lab,
        "pass": alias_ok
            && oracle_zero(c, &[cl.points[x].pt, cl.points[y].pt, cl.points[target].pt], &[1, 1, -1])
    });
    // 2. planted non-alias: independently labeled points R_i = [i]G + Q (labels (i,1)), no
    //    construction identity with the closure; the oracle finds a signed zero-sum triple.
    let mut ext = cl.points.clone();
    // Independently labeled points R_i = [i]G + [i^2+7]Q, i = 1.., distinct abscissae; a signed
    // zero-sum triple among them is found by the oracle (a chance collision), so its label sum
    // is not forced to zero.
    let make = |u: u64, v: u64| {
        let raw = c.fc.combine(g, q, u, v).unwrap();
        let (spt, flipped) = c.fc.canonical_sign(raw);
        let (px, py) = c.xy(spt);
        LPoint { pt: spt, x: px, y: py, u: if flipped { (r - u) % r } else { u }, v: if flipped { (r - v) % r } else { v } }
    };
    let mut plant: Vec<LPoint> = Vec::new();
    let mut i = 1u64;
    while plant.len() < 60 && i < 20 * r {
        let lp = make(i, (i * i + 7) % r);
        if !plant.iter().any(|e: &LPoint| e.x == lp.x) && !ext.iter().any(|e| e.x == lp.x) {
            plant.push(lp);
        }
        i += 1;
    }
    let plant_len = plant.len();
    ext.extend(plant.iter().cloned());
    let (cs_ext, _) = census(c, g, q, &ext, &pad(alias_rows, ext.len()));
    let planted: Vec<&Value> = cs_ext.informative.iter().filter(|t| t["indices"][0].as_u64().unwrap() >= s as u64).collect();
    let (pbasis, _) = basis_route1(&pad(alias_rows, ext.len()), r);
    let mut outside = false;
    if let Some(t) = planted.first() {
        let mut v = vec![0u64; ext.len()];
        let idx = t["indices"].as_array().unwrap();
        let sg = t["signs"].as_array().unwrap();
        for (i, k) in idx.iter().zip(sg) {
            v[i.as_u64().unwrap() as usize] = if k.as_i64() == Some(1) { 1 } else { r - 1 };
        }
        outside = !in_span(&v, &pbasis, r).0;
    }
    let planted_non_alias = json!({
        "planted_points": plant_len, "labels": "(i, i^2+7)", "plant_scan_stopped_at_i": i,
        "extended_base_size": ext.len(), "extended_zero_sum_tuples": cs_ext.zero_tuples.len(), "extended_informative": cs_ext.informative.len(), "extended_B_zero": cs_ext.b_zero, "extended_alias": cs_ext.alias,
        "first_plant_x": plant.first().map(|p| p.x),
        "zero_sum_triples_found": planted.len(),
        "first": planted.first(),
        "outside_alias_span": outside,
        "all_dG_eq_Q": planted.iter().all(|t| t["dG_eq_Q"] == json!(true)),
        "pass": !planted.is_empty() && outside && planted.iter().all(|t| t["dG_eq_Q"] == json!(true))
    });
    // 3. B=0 branch: S_i = [i]G (labels (i,0)); [1]G + [2]G - [3]G = O is uninformative.
    let mut ext2 = cl.points.clone();
    let bpts: Vec<LPoint> = (1..=6u64)
        .map(|i| {
            let pt = c.fc.mul(Some(g), i).unwrap();
            let (px, py) = c.xy(pt);
            LPoint { pt, x: px, y: py, u: i, v: 0 }
        })
        .collect();
    ext2.extend(bpts.iter().cloned());
    let (cs_b, _) = census(c, g, q, &ext2, &pad(alias_rows, ext2.len()));
    let hit = cs_b.zero_tuples.iter().find(|t| {
        let (i, j, k, sg, _, _) = t;
        [*i, *j, *k].iter().all(|&x| x >= s) && *sg == [1, 1, -1]
            && ext2[*i].u == 1 && ext2[*j].u == 2 && ext2[*k].u == 3
    });
    let informative_hits = cs_b.informative.iter().filter(|t| t["indices"].as_array().unwrap().iter().all(|i| i.as_u64().unwrap() >= s as u64) && t["indices"].as_array().unwrap().iter().map(|i| ext2[i.as_u64().unwrap() as usize].v).collect::<Vec<_>>() == vec![0, 0, 0]).count();
    let b_zero = json!({
        "planted_points": 6, "labels": "(i,0) for i=1..6",
        "tuple_S1_S2_minusS3": hit.map(|t| json!({"indices": [t.0, t.1, t.2], "signs": t.3, "A": t.4, "B": t.5})),
        "counted_informative": informative_hits,
        "pass": hit.is_some_and(|t| t.5 == 0) && informative_hits == 0
    });
    // 4. sign / global-negation control: the all-negated tuple is the same zero sum and is not double-counted.
    let mut neg_ok = 0;
    for (i, j, k, sg, _, _) in &cs0.zero_tuples {
        let pts = [cl.points[*i].pt, cl.points[*j].pt, cl.points[*k].pt];
        if oracle_zero(c, &pts, &[-sg[0], -sg[1], -sg[2]]) {
            neg_ok += 1;
        }
    }
    let sign = json!({
        "zero_sum_tuples": cs0.zero_tuples.len(), "global_negation_also_zero": neg_ok,
        "tuples_with_first_sign_minus": cs0.zero_tuples.iter().filter(|t| t.3[0] == -1).count(),
        "pass": neg_ok == cs0.zero_tuples.len() && cs0.zero_tuples.iter().all(|t| t.3[0] == 1)
    });
    // 5. label permutation: cyclic shift of labels keeps the zero-sum set, may change the classification.
    let mut perm = cl.points.clone();
    let labels: Vec<(u64, u64)> = cl.points.iter().map(|p| (p.u, p.v)).collect();
    for (i, p) in perm.iter_mut().enumerate() {
        let (u, v) = labels[(i + 1) % s];
        p.u = u;
        p.v = v;
    }
    let (cs_p, _) = census(c, g, q, &perm, alias_rows);
    let key = |cs: &Census| {
        let mut k: Vec<(usize, usize, usize, [i8; 3])> = cs.zero_tuples.iter().map(|t| (t.0, t.1, t.2, t.3)).collect();
        k.sort();
        k
    };
    let permutation = json!({
        "zero_sum_set_equal": key(&cs_p) == key(cs0),
        "original": {"alias": cs0.alias, "B_zero": cs0.b_zero, "non_alias_informative": cs0.non_alias_informative},
        "permuted": {"alias": cs_p.alias, "B_zero": cs_p.b_zero, "non_alias_informative": cs_p.non_alias_informative},
        "pass": key(&cs_p) == key(cs0)
    });
    // 6. independent affine oracle on every triple outcome.
    let oracle = json!({
        "decisions": cs0.decisions, "agreement": cs0.oracle_agreement, "disagreement": cs0.oracle_disagreement,
        "pass": cs0.oracle_disagreement == 0 && cs0.oracle_agreement == cs0.decisions
    });
    let all = [&planted_alias, &planted_non_alias, &b_zero, &sign, &permutation, &oracle]
        .iter().all(|v| v["pass"] == json!(true));
    json!({
        "planted_alias": planted_alias, "planted_non_alias": planted_non_alias, "B_zero_branch": b_zero,
        "sign_global_negation": sign, "label_permutation": permutation, "independent_affine_oracle": oracle,
        "all_pass": all
    })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = Path::new(args.get(1).expect("usage: amo_l3 <out_dir>"));
    let mut cells = Vec::new();
    let mut all_controls = obj();
    let mut all_records = Vec::new();
    for (fid, a) in SEED_SIZES {
        let f = fixtures::get(fid);
        let fix = fixtures::check(&f);
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.expect("L3 uses public toy targets");
        let q = c.pt(qx, qy);
        let mut closure_y = Vec::new();
        let mut null_y = Vec::new();
        let mut sizes = Vec::new();
        let mut rep0: Option<(Closure, Census)> = None;
        for rep in 0..3u8 {
            // closure arm
            let mut st = stream::Stream::new(fid, rep, "closure-seed", 0);
            let seed = st.seed;
            ledger::reset();
            ledger::set_phase(Phase::Setup);
            let cl = build_closure(&c, g, q, &mut st, a);
            let s = cl.points.len();
            sizes.push(s);
            let alias_rows = densify(&cl.rows, s);
            let (cs, led) = census(&c, g, q, &cl.points, &alias_rows);
            if rep == 0 {
                rep0 = Some((Closure { points: cl.points.clone(), rows: cl.rows.clone(), trees: vec![], nonzero_label_rows: cl.nonzero_label_rows, alternatives: 0, negated_duplicates: 0, infinity_sums: 0, rejected: 0 }, cs.clone()));
            }
            let work: u64 = led.iter().map(w_work).sum();
            let y = cs.independent_informative as f64 / work as f64;
            closure_y.push(y);
            // independent replay of every closure point's label
            ledger::set_phase(Phase::Verify);
            let mut label_ok = 0;
            for p in &cl.points {
                if c.fc.combine(g, q, p.u, p.v) == Some(p.pt) {
                    label_ok += 1;
                }
            }
            all_records.push(json!({
                "schema": "closure-arm", "fixture_id": fid, "seed_id": rep, "derived_seed_u64": seed,
                "seed_size_a": a, "closure_size_s": s, "rejected_draws": cl.rejected,
                "construction_rows": cl.rows.len(), "alternative_trees": cl.alternatives, "alternative_trees_with_nonzero_label_sum": cl.nonzero_label_rows,
                "negated_duplicate_x_kept": cl.negated_duplicates, "infinity_sums": cl.infinity_sums,
                "construction_trees": cl.trees,
                "base_points_x_y_u_v": base_json(&cl.points),
                "alias_rank": rank_route2(&alias_rows, c.r),
                "triples": cs.triples, "sign_decisions": cs.decisions,
                "raw_zero_sum": cs.raw_zero_sum, "alias": cs.alias, "alias_with_B_nonzero": cs.alias_nonzero_label, "B_zero": cs.b_zero,
                "non_alias_informative": cs.non_alias_informative,
                "oracle_agreement": cs.oracle_agreement, "oracle_disagreement": cs.oracle_disagreement,
                "rank_raw": cs.rank_raw, "quotient_increment": cs.quotient_increment,
                "independent_non_alias_informative_rows": cs.independent_informative,
                "closure_label_replay_ok": label_ok,
                "W_work": work, "Y": y, "ledger": ledger_json(),
                "informative": cs.informative,
            }));
            // null arm: 30 size-matched random labeled bases
            let phase = format!("null-base-size-{s}");
            let mut nulls = Vec::new();
            for idx in 0..NULL_BASES {
                let mut st = stream::Stream::new(fid, rep, &phase, idx);
                let seed = st.seed;
                ledger::reset();
                ledger::set_phase(Phase::Base);
                let (pts, rejected) = draw_labeled(&c, g, q, &mut st, s);
                let empty: Vec<Vec<u64>> = Vec::new();
                let (cs, led) = census(&c, g, q, &pts, &empty);
                let work: u64 = led.iter().map(w_work).sum();
                let y = cs.independent_informative as f64 / work as f64;
                null_y.push(y);
                nulls.push(json!({
                    "logical_index": idx, "derived_seed_u64": seed, "size": pts.len(), "rejected_draws": rejected,
                    "base_points_x_y_u_v": base_json(&pts),
                    "raw_zero_sum": cs.raw_zero_sum, "B_zero": cs.b_zero,
                    "non_alias_informative": cs.non_alias_informative,
                    "independent_non_alias_informative_rows": cs.independent_informative,
                    "oracle_disagreement": cs.oracle_disagreement,
                    "W_work": work, "Y": y, "ledger": ledger_json()
                }));
            }
            amo_native::json::write(&out.join(format!("L3/{fid}-rep{rep}-closure.json")), &all_records.last().unwrap().clone()).unwrap();
            amo_native::json::write(&out.join(format!("L3/{fid}-rep{rep}-null.json")), &arr(nulls)).unwrap();
        }
        // cell ratio: median over the 3 closure replicates over the median over all 90 null bases.
        let med = |v: &mut Vec<f64>| {
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let n = v.len();
            if n % 2 == 1 {
                v[n / 2]
            } else {
                (v[n / 2 - 1] + v[n / 2]) / 2.0
            }
        };
        let cl_med = med(&mut closure_y.clone());
        let nu_med = med(&mut null_y.clone());
        // distribution-free bounds: null median 95% interval from order statistics
        // (n = 90 per cell; k such that 2·P(Bin(n,½) ≤ k-1) ≤ 0.05), closure median range over 3 replicates.
        let mut nu_sorted = null_y.clone();
        nu_sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let n = nu_sorted.len();
        let k = 37; // P(Bin(90,½) ≤ 36) ≈ 0.0247 → coverage ≈ 0.951
        let nu_lo = nu_sorted[k - 1];
        let nu_hi = nu_sorted[n - k];
        let cl_lo = closure_y.iter().cloned().fold(f64::INFINITY, f64::min);
        let cl_hi = closure_y.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let r_cell = if nu_med > 0.0 { cl_med / nu_med } else { f64::NAN };
        let lo = if nu_hi > 0.0 { cl_lo / nu_hi } else { f64::NAN };
        let hi = if nu_lo > 0.0 { cl_hi / nu_lo } else { f64::INFINITY };
        let (cl0, cs0) = rep0.unwrap();
        all_controls.insert(fid.into(), controls(&c, g, q, &cl0, &cs0, &densify(&cl0.rows, cl0.points.len())));
        let cell = json!({
            "fixture_id": fid, "fixture_checks": fix, "seed_size_a": a, "closure_sizes": sizes,
            "Y_closure": closure_y, "median_Y_closure": cl_med,
            "null_bases": n, "median_Y_null": nu_med,
            "null_median_95pct_bounds": [nu_lo, nu_hi], "order_statistic_k": k,
            "R_cell": r_cell, "R_cell_bound_low": lo, "R_cell_bound_high": hi,
            "negative_upper_bound_le_1_05": hi <= 1.05,
            "positive_lower_bound_gt_1_0": lo > 1.0,
        });
        cells.push(cell);
    }
    let mut doc = provenance(EXP, PROTOCOL);
    doc.as_object_mut().unwrap().insert("cells".into(), arr(cells));
    doc.as_object_mut().unwrap().insert("controls".into(), Value::Object(all_controls));
    doc.as_object_mut().unwrap().insert("closure_records".into(), arr(all_records));
    amo_native::json::write(&out.join("L3/summary.json"), &doc).unwrap();
    println!("wrote {}", out.join("L3/summary.json").display());
}
