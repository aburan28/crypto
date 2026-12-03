//! bdj_harness — diagnosis of the two jumps of the binary 2LP Weil-descent
//! line (study `bdj-20261203/v1`): D2S (#5301) at n = 60 and D2 (#5291) at
//! n = 54.  Single target only: every record is one cold solve (or the
//! relation phase of one cold solve) of one public `Q`.
//!
//! Reused unchanged by `#[path]`: #5253's field, curves, factor base, A1
//! relation-target stream, group-law resolution and rho; #5261's
//! `descent.rs`; #5291's `graph.rs` (`LpGraph`, the re-rooting forest);
//! #5290's `sparse_la.rs`; #5301's `bfs.rs` (`BfsLp`, the BFS forest).
//!
//! ```text
//! bdj_harness census <out.jsonl> <threads> <family> <n>...      (D2S-family relation phase, several small bases on one stream)
//! bdj_harness d2census <runs_d2.jsonl> <out.jsonl> <threads> <n>...   (D2 relations: re-root vs BFS forest, first vs hash base)
//! bdj_harness geom <out.jsonl> <n>...                           (subspace geometry of the first-fs set)
//! bdj_harness solve <protocol.json> <out.jsonl> <threads>       (cold D2S solves with a chosen small base)
//! bdj_harness analyze <protocol.json> <solve.jsonl> <d2s_ref.jsonl> <rho.jsonl> <summary.json> <figure.svg>
//! ```
#![allow(dead_code, unused_imports, clippy::all)]
#![recursion_limit = "256"]
#[path = "../../../binary-composite-rootfind-20261126/harness/src/binary_ecc.rs"]
mod binary_ecc;
#[path = "../../../binary-composite-rootfind-20261126/harness/src/cryptanalysis.rs"]
mod cryptanalysis;
#[path = "../../../binary-composite-rootfind-20261126/harness/src/field.rs"]
mod field;
#[path = "../../../binary-composite-rootfind-20261126/harness/src/gen.rs"]
mod gen;
#[path = "../../../binary-composite-rootfind-20261126/harness/src/ic.rs"]
mod ic;
#[path = "../../../binary-composite-rootfind-20261126/harness/src/rho.rs"]
mod rho;
#[path = "../../../binary-composite-rootfind-20261126/harness/src/seeds.rs"]
mod seeds;
#[path = "../../../binary-weil-descent-20261126/harness/src/descent.rs"]
mod descent;
#[path = "../../../binary-descent-2lp-20261127/harness/src/graph.rs"]
mod graph;
#[path = "../../../binary-descent-sparse-la-20261127/harness/src/sparse_la.rs"]
mod sparse_la;
#[path = "../../../binary-descent-2lp-sparse-20261127/harness/src/bfs.rs"]
mod bfs;

mod analysis;

use bfs::BfsLp;
use descent::Descent;
use field::{meq, Curve, Ops, Pt, CF};
use graph::{Comb, LpGraph};
use ic::*;
use seeds::Sm64;
use serde_json::json;
use std::collections::HashMap;
use std::io::Write;
use std::sync::{Arc, Mutex};

// ── verbatim from the #5253 / #5261 / #5291 / #5301 main.rs (same curves and targets) ──
pub fn make_curve(domain: &str, n: u32, ci: u32) -> gen::Instance {
    let mut rng = Sm64::keyed(&[domain, &n.to_string(), &ci.to_string()]);
    gen::random_instance(n, &mut rng)
}
pub fn make_target(domain: &str, inst: &gen::Instance, n: u32, ci: u32, ti: u32) -> (Pt, u64) {
    let mut rng = Sm64::keyed(&[domain, &n.to_string(), &ci.to_string(), &ti.to_string()]);
    let c = &inst.curve;
    let d = 1 + rng.below(c.ell - 1);
    let cf = CF::new(&c.gf);
    (c.mul(&cf, d, inst.g), d)
}
fn phases_json(ph: &[(&str, Ops)]) -> serde_json::Value {
    let mut m = serde_json::Map::new();
    for (k, o) in ph {
        m.insert(k.to_string(), o.json());
    }
    serde_json::Value::Object(m)
}
fn total(ph: &[(&str, Ops)]) -> Ops {
    ph.iter().fold(Ops::default(), |a, (_, o)| a.add(o))
}
fn cost_json(o: &Ops, n: u32) -> serde_json::Value {
    json!({
        "meq_s1_u1": meq(o, n, 1.0, 1.0),
        "meq_s1_u01": meq(o, n, 1.0, 0.1),
        "meq_s1_u0": meq(o, n, 1.0, 0.0),
        "meq_s025_u1": meq(o, n, 0.25, 1.0),
        "meq_s025_u0": meq(o, n, 0.25, 0.0),
    })
}
fn curve_json(n: u32, np: u32, ci: u32, inst: &gen::Instance) -> serde_json::Value {
    let c = &inst.curve;
    json!({"n": n, "np": np, "ci": ci, "a": c.a, "b": format!("{:#x}", c.b), "irr_low_terms": c.irr_low,
           "order": c.order, "h": c.h, "ell": c.ell, "g": format!("{:?}", inst.g), "gen_attempts": inst.attempts})
}
/// #5291's small-base rule: `fs = min(F − 1, ⌈θ · F^β⌉)`; θ < 0 means every class small.
pub fn fs_rule(f: usize, beta: f64, theta: f64) -> usize {
    if theta < 0.0 {
        return f - 1;
    }
    ((theta * (f as f64).powf(beta)).ceil() as usize).clamp(1, f - 1)
}
/// #5291's group-law check of one relation over the small base (uncounted).
fn check_comb(c: &Curve, cf: &CF, fb: &Fb, hp: &mut HashMap<usize, Pt>, hg: Pt, hq: Pt, y: &Comb) -> bool {
    let mut lhs = Pt::Inf;
    for &(col, e) in &y.cols {
        let p = *hp.entry(col).or_insert_with(|| c.mul(cf, c.h, fb.pts[col]));
        lhs = c.add(cf, lhs, c.mul(cf, e, p));
    }
    let rhs = c.joint(cf, y.a, hg, y.b, hq);
    lhs == rhs
}
/// #5290's frozen stopping-rule and LA parameters, unchanged.
pub const CHECK_START_FRAC: f64 = 0.70;
pub const CHECK_STEPS_PER_FB: f64 = 256.0;
pub const SGE_KMAX: usize = 64;
pub const WIED_ATTEMPTS: u32 = 4;
pub const WIED_U_WEIGHT: usize = 16;
pub const TRACK_MAX_N: u32 = 30;
// ── end verbatim ──

/// Small-base rules of the frozen arms (#5301 protocol.json `arms_d2s`, #5291 `arms_d2`).
pub fn family(name: &str) -> (f64, f64) {
    match name {
        "D2S" => (0.5, 99.58909231956032),
        "D2S23" => (2.0 / 3.0, 17.616469727098906),
        "D2" => (2.0 / 3.0, 4.0),
        other => panic!("unknown family {other}"),
    }
}

// ───────────────────────── small-base orderings ─────────────────────────

/// Position of every factor-base column in `sub.span` (the #5253 enumeration
/// order: column `k` is the k-th liftable `x` in the order of `idx`, where
/// `x = Σ_j bit_j(idx)·basis_j`).
pub fn span_index(fb: &Fb, sub: &Sub) -> Vec<u64> {
    let mut idx = vec![u64::MAX; fb.xs.len()];
    for (k, x) in sub.span.iter().enumerate() {
        if let Some(&col) = fb.idx.get(x) {
            idx[col] = k as u64;
        }
    }
    assert!(idx.iter().all(|&i| i != u64::MAX));
    idx
}

fn parity(x: u64) -> u64 {
    (x.count_ones() & 1) as u64
}

/// Orderings of the classes `1..F` (column 0, the 2-torsion point T, stays 0).
/// Returns `perm` with `perm[orig column] = new label`; the small base is
/// labels `1..=fs` in every case.
///
/// * `first`: identity (as run in #5291 / #5301).
/// * `hash`:  ascending keyed SHA-256 of `x` (`bdj-fbsub|n|ci|0x..`); a seeded random subset.
/// * `rsub`:  ascending coordinate vector after a random invertible F₂-linear
///   map of the span coordinates (key `bdj-rsub|n|ci`): a prefix is a random
///   F₂-subspace (plus a partial staircase of cosets), the same shape as `first`.
/// * `hisub`: ascending bit-reversed span index: a prefix is the span of the
///   last basis vectors (the high-degree end), again an F₂-subspace.
pub fn base_perm(base: &str, fb: &Fb, sub: &Sub, np: u32, n: u32, ci: u32) -> Vec<usize> {
    let f = fb.xs.len();
    let idx = span_index(fb, sub);
    let (ns, cs) = (n.to_string(), ci.to_string());
    let mut keyed: Vec<(u64, usize)> = match base {
        "first" => (1..f).map(|c| (idx[c], c)).collect(),
        "hash" => (1..f)
            .map(|c| {
                let xh = format!("{:#x}", fb.xs[c]);
                (seeds::derive(&["bdj-fbsub", &ns, &cs, &xh]), c)
            })
            .collect(),
        "rsub" => {
            let mut rng = Sm64::keyed(&["bdj-rsub", &ns, &cs]);
            let rows: Vec<u64> = loop {
                let rows: Vec<u64> = (0..np).map(|_| rng.bits(np)).collect();
                // rank over F2
                let mut ech: Vec<u64> = vec![];
                for &r0 in &rows {
                    let mut r = r0;
                    for &e in &ech {
                        r = r.min(r ^ e);
                    }
                    if r != 0 {
                        ech.push(r);
                        ech.sort_unstable_by(|a, b| b.cmp(a));
                    }
                }
                if ech.len() == np as usize {
                    break rows;
                }
            };
            (1..f)
                .map(|c| {
                    let mut v = 0u64;
                    for (j, &r) in rows.iter().enumerate() {
                        v |= parity(r & idx[c]) << j;
                    }
                    (v, c)
                })
                .collect()
        }
        "hisub" => (1..f).map(|c| (idx[c].reverse_bits() >> (64 - np), c)).collect(),
        other => panic!("unknown base {other}"),
    };
    keyed.sort_unstable();
    let mut perm = vec![0usize; f];
    for (k, &(_, c)) in keyed.iter().enumerate() {
        perm[c] = k + 1;
    }
    perm
}

/// The factor base relabelled by `perm` (same points, columns renamed).
pub fn permute_fb(fb: &Fb, perm: &[usize]) -> Fb {
    let f = fb.xs.len();
    let mut xs = vec![0u64; f];
    let mut pts = vec![Pt::Inf; f];
    let mut idx = HashMap::with_capacity(f);
    for c in 0..f {
        xs[perm[c]] = fb.xs[c];
        pts[perm[c]] = fb.pts[c];
    }
    for (k, &x) in xs.iter().enumerate() {
        idx.insert(x, k);
    }
    Fb { xs, pts, idx }
}

fn relabel(row: &Row, perm: &[usize]) -> Row {
    Row { cols: row.cols.iter().map(|&(c, e)| (perm[c], e)).collect(), a: row.a, b: row.b }
}

// ───────────────────────── census of the relation phase ─────────────────────────

/// Percolation statistics of the large-prime graph (vertices: large classes
/// and SV; edges: 1LP and 2LP relations), uncounted.
fn perc_stats(f: usize, fs: usize, ends: &[(u32, u32)]) -> serde_json::Value {
    let nv = f + 1;
    let sv = f as u32;
    let mut uf: Vec<u32> = (0..nv as u32).collect();
    fn find(uf: &mut [u32], mut x: u32) -> u32 {
        while uf[x as usize] != x {
            uf[x as usize] = uf[uf[x as usize] as usize];
            x = uf[x as usize];
        }
        x
    }
    let mut touched = vec![false; nv];
    let (mut e1, mut e2) = (0u64, 0u64);
    for &(u, w) in ends {
        touched[u as usize] = true;
        touched[w as usize] = true;
        if w == sv {
            e1 += 1;
        } else {
            e2 += 1;
        }
        let (a, b) = (find(&mut uf, u), find(&mut uf, w));
        if a != b {
            uf[a as usize] = b;
        }
    }
    let mut vsz: HashMap<u32, u64> = HashMap::new();
    let mut esz: HashMap<u32, u64> = HashMap::new();
    for v in 0..nv as u32 {
        if touched[v as usize] {
            *vsz.entry(find(&mut uf, v)).or_insert(0) += 1;
        }
    }
    for &(u, _) in ends {
        *esz.entry(find(&mut uf, u)).or_insert(0) += 1;
    }
    let svr = find(&mut uf, sv);
    let (mut big, mut big_e) = (0u64, 0u64);
    for (r, &s) in &vsz {
        if s > big {
            big = s;
            big_e = esz.get(r).copied().unwrap_or(0);
        }
    }
    let nl = (f - 1 - fs) as f64;
    let touched_large = touched.iter().enumerate().filter(|(v, &t)| t && *v != f).count() as u64;
    json!({
        "large_classes": f - 1 - fs, "touched_large": touched_large, "edges_1lp": e1, "edges_2lp": e2,
        "mean_degree_2lp": 2.0 * e2 as f64 / nl,
        "components": vsz.len(), "largest_comp_vertices": big, "largest_comp_edges": big_e,
        "sv_comp_vertices": vsz.get(&svr).copied().unwrap_or(0), "sv_comp_edges": esz.get(&svr).copied().unwrap_or(0),
        "sv_comp_cyclomatic": esz.get(&svr).copied().unwrap_or(0) as i64 - vsz.get(&svr).copied().unwrap_or(0) as i64 + 1,
        "giant_fraction_of_touched": big as f64 / touched_large.max(1) as f64,
    })
}

struct Lane {
    base: String,
    perm: Vec<usize>,
    gr: BfsLp,
    lp: Option<LpGraph>,
    next_check: u64,
    step: u64,
    checks: u64,
    ends: Vec<(u32, u32)>,
    /// hist[number of columns][number of small columns], rows as they enter the graph
    hist: [[u64; 4]; 4],
    occ_small: u64,
    occ_all: u64,
    done: Option<serde_json::Value>,
}

fn build_json(gr: &BfsLp, b: &bfs::Build) -> serde_json::Value {
    let gs = gr.st;
    json!({
        "rows": gs.rows, "full": gs.full, "one_lp": gs.one_lp, "two_lp": gs.two_lp, "discarded_3lp": gs.discarded_3lp,
        "cycle_edges_uf": gs.cycle_edges_uf, "builds": gs.builds,
        "yields_full": b.yields_full, "yields_cycle": b.yields_cycle, "groundings": b.groundings, "tree_edges": b.tree_edges,
        "comps_bfs": b.comps_bfs, "max_depth": b.max_depth, "mean_depth_used": b.mean_depth_used,
        "reduce_steps": b.reduce_steps, "max_reduce_steps": b.max_reduce_steps,
        "yield_weight_mean": b.weight_sum as f64 / (b.yields_full + b.yields_cycle).max(1) as f64, "yield_weight_max": b.weight_max,
        "cycle_len_mean": b.cycle_len_sum as f64 / b.yields_cycle.max(1) as f64, "cycle_len_max": b.cycle_len_max,
        "empty_dropped": b.empty_dropped,
    })
}

fn lp_json(l: &LpGraph) -> serde_json::Value {
    let s = l.st;
    let y = s.full + s.yields_cycle + s.yields_join;
    json!({"rows": s.rows, "full": s.full, "one_lp": s.one_lp, "two_lp": s.two_lp, "discarded_3lp": s.discarded_3lp,
           "yields_cycle": s.yields_cycle, "yields_join": s.yields_join, "groundings": s.groundings, "tree_edges": s.tree_edges,
           "vertices_touched": s.vertices_touched, "reduce_steps": s.reduce_steps, "max_reduce_steps": s.max_reduce_steps,
           "reroot_steps": s.reroot_steps, "yield_weight_mean": s.yield_weight_sum as f64 / y.max(1) as f64, "yield_weight_max": s.yield_weight_max})
}

fn hist_json(l: &Lane, fs: usize, f: usize) -> serde_json::Value {
    // independence reference for 3-column rows: Binomial(3, rho) with rho = fs/(F−1) and with the empirical marginal
    let rho_fs = fs as f64 / (f - 1) as f64;
    let rho_emp = l.occ_small as f64 / l.occ_all.max(1) as f64;
    let n3: u64 = l.hist[3].iter().sum();
    let binom = |r: f64, k: usize| -> f64 {
        let c = [1.0, 3.0, 3.0, 1.0][k];
        c * r.powi(k as i32) * (1.0 - r).powi(3 - k as i32)
    };
    let obs3: Vec<u64> = (0..4).map(|k| l.hist[3][k]).collect();
    let exp_fs: Vec<f64> = (0..4).map(|k| n3 as f64 * binom(rho_fs, k)).collect();
    let exp_emp: Vec<f64> = (0..4).map(|k| n3 as f64 * binom(rho_emp, k)).collect();
    json!({"hist": l.hist, "occ_small": l.occ_small, "occ_all": l.occ_all, "rho_fs": rho_fs, "rho_emp": rho_emp,
           "rows3": n3, "rows3_by_small": obs3, "rows3_exp_rho_fs": exp_fs, "rows3_exp_rho_emp": exp_emp,
           "full3_obs_over_exp_emp": obs3[3] as f64 / exp_emp[3].max(1e-300),
           "one_lp3_obs_over_exp_emp": obs3[2] as f64 / exp_emp[2].max(1e-300)})
}

/// Relation phase of one D2S-family cold solve (A1 stream `icstream-a1|n|ci|ti`,
/// #5261 oracle, #5253 resolve), fed to one BFS forest per small-base ordering.
/// Each lane stops at the first #5290 checkpoint whose 2-core excess is ≥ 1:
/// the point where the D2S solve calls the LA (one LA call per solve at
/// n ≥ 48 in #5301).  Lane `first` must reproduce #5301's census bitwise.
pub fn census_case(n: u32, ci: u32, ti: u32, fam: &str, bases: &[&str], with_lp: bool) -> serde_json::Value {
    let np = n / 3;
    let inst = make_curve("curve", n, ci);
    let c = &inst.curve;
    let (q, _d) = make_target("target", &inst, n, ci, ti);
    let sub = Sub::new(&gen::subfield_basis(&c.gf, np));
    let (cf_sh, cf_set, cf_red, cf_rf, cf_lift, cf_gr, cf_lp) = (CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf));
    let fb = build_fb(c, &cf_sh, &sub);
    let f = fb.xs.len();
    let (beta, theta) = family(fam);
    let fs = fs_rule(f, beta, theta);
    let mut lanes: Vec<Lane> = bases
        .iter()
        .map(|&b| Lane {
            base: b.to_string(),
            perm: base_perm(b, &fb, &sub, np, n, ci),
            gr: BfsLp::new(c.ell, f, fs),
            lp: if with_lp && b == "first" { Some(LpGraph::new(c.ell, f, fs)) } else { None },
            next_check: ((CHECK_START_FRAC * fs as f64).ceil() as u64).max(1),
            step: ((fs as f64 / CHECK_STEPS_PER_FB).ceil() as u64).max(1),
            checks: 0,
            ends: vec![],
            hist: [[0; 4]; 4],
            occ_small: 0,
            occ_all: 0,
            done: None,
        })
        .collect();
    let mut dsc = Descent::new(c, &cf_set, &sub, np);
    let (ns, cs, ts) = (n.to_string(), ci.to_string(), ti.to_string());
    let mut rng = Sm64::keyed(&["icstream-a1", &ns, &cs, &ts]);
    let mut tg = Targets::new_ap(c, &cf_sh, inst.g, q, &mut rng);
    let mut set_d = vec![];
    let (mut ntargets, mut nrel, mut unresolved) = (0u64, 0u64, 0u64);
    let mut occ = vec![0u32; f];
    let cap = 400 * f as u64 + 2000;
    let mut cnt = sparse_la::Cnt::default();
    let mut rows_t: Vec<Row> = vec![];
    let t0 = std::time::Instant::now();
    while ntargets < cap && lanes.iter().any(|l| l.done.is_none()) {
        let (r, ra, rb) = tg.next(c, &cf_sh);
        ntargets += 1;
        let Pt::A(xr, _) = r else { continue };
        if xr == 0 {
            continue;
        }
        dsc.decompose(&cf_red, &cf_rf, &cf_lift, &fb, xr, &mut set_d);
        rows_t.clear();
        for t in &set_d {
            match resolve(c, &cf_sh, &fb, t, r, ra, rb) {
                Some(row) => rows_t.push(row),
                None => unresolved += 1,
            }
        }
        for row in &rows_t {
            nrel += 1;
            for e in &row.cols {
                occ[e.0] += 1;
            }
            for l in lanes.iter_mut().filter(|l| l.done.is_none()) {
                let rr = relabel(row, &l.perm);
                let k = rr.cols.len().min(3);
                let small = rr.cols.iter().filter(|e| l.gr.is_small(e.0)).count();
                l.hist[k][small] += 1;
                l.occ_all += k as u64;
                l.occ_small += small as u64;
                let large: Vec<u32> = rr.cols.iter().map(|e| e.0).filter(|&cc| !l.gr.is_small(cc)).map(|cc| cc as u32).collect();
                match large.len() {
                    1 => l.ends.push((large[0], f as u32)),
                    2 => l.ends.push((large[0].min(large[1]), large[0].max(large[1]))),
                    _ => {}
                }
                l.gr.add(&cf_gr, &rr);
                if let Some(lp) = l.lp.as_mut() {
                    lp.add(&cf_lp, &rr);
                }
            }
        }
        for l in lanes.iter_mut().filter(|l| l.done.is_none()) {
            if l.gr.y_ub() >= l.next_check {
                l.next_check = l.gr.y_ub() + l.step;
                l.checks += 1;
                let (ys, b) = l.gr.build(&cf_gr);
                let rows: Vec<Row> = ys.iter().map(|y| y.to_row()).collect();
                let (ex, cr, cc) = sparse_la::core_excess(&rows, fs + 1, &mut cnt);
                if ex >= 1 {
                    let mut v = json!({
                        "base": l.base, "targets": ntargets, "relations": nrel, "checks": l.checks,
                        "core_excess": ex, "core_rows": cr, "core_cols": cc, "yields": rows.len(),
                        "graph": build_json(&l.gr, &b),
                        "membership": hist_json(l, fs, f),
                        "perc": perc_stats(f, fs, &l.ends),
                        "wall_s": t0.elapsed().as_secs_f64(),
                    });
                    if let Some(lp) = l.lp.as_ref() {
                        v["lp_reroot"] = lp_json(lp);
                    }
                    l.done = Some(v);
                    l.ends = vec![];
                    l.lp = None;
                }
            }
        }
    }
    // occupancy of the classes over the whole stream (base-independent)
    let used: Vec<f64> = occ[1..].iter().map(|&x| x as f64).collect();
    let mean = used.iter().sum::<f64>() / used.len() as f64;
    let var = used.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / used.len() as f64;
    let zero = used.iter().filter(|&&x| x == 0.0).count();
    let mut sorted = used.clone();
    sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let top1: f64 = sorted[..(sorted.len() / 100).max(1)].iter().sum::<f64>() / used.iter().sum::<f64>().max(1.0);
    json!({
        "family": fam, "case": {"n": n, "np": np, "ci": ci, "ti": ti, "curve": curve_json(n, np, ci, &inst)},
        "fb": f, "fs": fs, "beta": beta, "theta": theta, "targets_total": ntargets, "relations_total": nrel, "rows_unresolved": unresolved,
        "capped": ntargets >= cap,
        "occupancy": {"mean": mean, "var": var, "poisson_var_ratio": var / mean.max(1e-300), "zero_classes": zero,
                      "zero_frac_poisson": (-mean).exp(), "top1pct_share": top1},
        "lanes": lanes.iter().map(|l| l.done.clone().unwrap_or(json!({"base": l.base, "stopped": false}))).collect::<Vec<_>>(),
        "wall_s": t0.elapsed().as_secs_f64(),
    })
}

// ───────────────────────── D2 relations: re-root vs BFS forest ─────────────────────────

/// The relations of one #5291 D2 solve (A1 stream, D2 small-base rule), fed for
/// exactly the record's number of targets to the re-rooting forest (`LpGraph`,
/// as run: must reproduce the record's graph census bitwise) and to the BFS
/// forest (`BfsLp`, built once at the end), for the `first` and `hash` bases.
pub fn d2census_case(n: u32, ci: u32, ti: u32, targets: u64, bases: &[&str]) -> serde_json::Value {
    let np = n / 3;
    let inst = make_curve("curve", n, ci);
    let c = &inst.curve;
    let (q, _d) = make_target("target", &inst, n, ci, ti);
    let sub = Sub::new(&gen::subfield_basis(&c.gf, np));
    let (cf_sh, cf_set, cf_red, cf_rf, cf_lift, cf_gr, cf_lp) = (CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf), CF::new(&c.gf));
    let fb = build_fb(c, &cf_sh, &sub);
    let f = fb.xs.len();
    let (beta, theta) = family("D2");
    let fs = fs_rule(f, beta, theta);
    let perms: Vec<Vec<usize>> = bases.iter().map(|b| base_perm(b, &fb, &sub, np, n, ci)).collect();
    let mut lps: Vec<LpGraph> = bases.iter().map(|_| LpGraph::new(c.ell, f, fs)).collect();
    let mut bfss: Vec<BfsLp> = bases.iter().map(|_| BfsLp::new(c.ell, f, fs)).collect();
    let mut hists = vec![[[0u64; 4]; 4]; bases.len()];
    let mut dsc = Descent::new(c, &cf_set, &sub, np);
    let (ns, cs, ts) = (n.to_string(), ci.to_string(), ti.to_string());
    let mut rng = Sm64::keyed(&["icstream-a1", &ns, &cs, &ts]);
    let mut tg = Targets::new_ap(c, &cf_sh, inst.g, q, &mut rng);
    let mut set_d = vec![];
    let (mut ntargets, mut nrel) = (0u64, 0u64);
    let t0 = std::time::Instant::now();
    while ntargets < targets {
        let (r, ra, rb) = tg.next(c, &cf_sh);
        ntargets += 1;
        let Pt::A(xr, _) = r else { continue };
        if xr == 0 {
            continue;
        }
        dsc.decompose(&cf_red, &cf_rf, &cf_lift, &fb, xr, &mut set_d);
        for t in &set_d {
            let Some(row) = resolve(c, &cf_sh, &fb, t, r, ra, rb) else { continue };
            nrel += 1;
            for k in 0..bases.len() {
                let rr = relabel(&row, &perms[k]);
                let small = rr.cols.iter().filter(|e| bfss[k].is_small(e.0)).count();
                hists[k][rr.cols.len().min(3)][small] += 1;
                lps[k].add(&cf_lp, &rr);
                bfss[k].add(&cf_gr, &rr);
            }
        }
    }
    let mut out = vec![];
    for k in 0..bases.len() {
        let (ys, b) = bfss[k].build(&cf_gr);
        let (comps, grounded, with_sv) = lps[k].census();
        let mut lj = lp_json(&lps[k]);
        lj["components"] = json!(comps);
        lj["grounded_components"] = json!(grounded);
        lj["components_with_sv"] = json!(with_sv);
        out.push(json!({"base": bases[k], "lp_reroot": lj, "bfs": build_json(&bfss[k], &b), "bfs_yields": ys.len(), "hist": hists[k]}));
    }
    json!({"family": "D2", "case": {"n": n, "np": np, "ci": ci, "ti": ti}, "fb": f, "fs": fs, "targets": ntargets, "relations": nrel,
           "lanes": out, "wall_s": t0.elapsed().as_secs_f64()})
}

// ───────────────────────── geometry of the first-fs set ─────────────────────────

/// For curve 0 of each rung and each frozen rule: where the first `fs`
/// columns end in the span enumeration, and how close that set is to an
/// F₂-subspace of V = F_{2^{n'}} (a clean subspace W_m ∩ L has density 1 in
/// its span and fill fraction 0 of the next coset).
fn geom(out: &str, ns: Vec<u32>) {
    let mut fo = std::fs::OpenOptions::new().create(true).append(true).open(out).unwrap();
    for n in ns {
        let np = n / 3;
        for ci in 0..2u32 {
            let inst = make_curve("curve", n, ci);
            let c = &inst.curve;
            let cf = CF::new(&c.gf);
            let sub = Sub::new(&gen::subfield_basis(&c.gf, np));
            let fb = build_fb(c, &cf, &sub);
            let f = fb.xs.len();
            let idx = span_index(&fb, &sub);
            let deg = |x: u64| 63 - x.leading_zeros().min(63);
            let basis_top: Vec<u32> = sub.basis.iter().map(|&b| deg(b)).collect();
            for fam in ["D2S", "D2S23", "D2"] {
                let (beta, theta) = family(fam);
                let fs = fs_rule(f, beta, theta);
                let imax = idx[fs]; // span index of the last small class
                let dim = 64 - imax.leading_zeros(); // smallest m with imax < 2^m
                let m_full = 63 - (imax + 1).leading_zeros(); // largest m with 2^m <= imax + 1
                let lift_in_span = (1..f).filter(|&cc| idx[cc] < (1u64 << dim)).count();
                let lift_in_wm = (1..f).filter(|&cc| idx[cc] < (1u64 << m_full)).count();
                let fill = (imax + 1 - (1u64 << m_full)) as f64 / (1u64 << m_full) as f64;
                let maxdeg = (1..=fs).map(|cc| deg(fb.xs[cc])).max().unwrap();
                let v = json!({"n": n, "np": np, "ci": ci, "family": fam, "F": f, "fs": fs, "fs_over_F": fs as f64 / f as f64,
                    "last_span_index": imax, "span_dim": dim, "codim_of_span": np - dim, "full_subspace_dim": m_full,
                    "classes_in_full_subspace": lift_in_wm, "share_of_small_in_full_subspace": lift_in_wm as f64 / fs as f64,
                    "next_coset_fill": fill, "density_in_span": fs as f64 / lift_in_span as f64,
                    "fs_over_2^16": fs as f64 / 65536.0, "max_poly_degree_small": maxdeg, "basis_leading_degrees": basis_top});
                writeln!(fo, "{}", v).unwrap();
                println!("{}", v);
            }
        }
    }
}

// ───────────────────────── 2-part classes of the factor base ─────────────────────────

/// Class of a ±P in E(F) ≅ Z/h × Z/ℓ (h ∈ {2, 4}; the 2-part of an ordinary
/// binary curve is cyclic): the 2-part component of P up to sign, from [ℓ]P:
/// 0 (`A`, P ∈ ⟨G⟩ = hE), h/2 (`B`, [ℓ]P = T), 1 (`C`, h = 4 only, [ℓ]P of order 4).
fn class_of(c: &Curve, cf: &CF, p: Pt) -> usize {
    match c.mul(cf, c.ell, p) {
        Pt::Inf => 0,
        Pt::A(0, _) => 2,
        _ => 1,
    }
}

/// Expected distribution of the number of small summands of a 3-class row
/// under the group-structure model: an ordered decomposition `P1 + P2 + P3 = R`
/// of `R ∈ ⟨G⟩` has `P1, P2` uniform over the points and the 2-part component
/// of `P3` determined, `c3 = −(c1 + c2) mod h`.  Point components: 0 (class
/// `A`), h/2 (class `B`), and for h = 4 the two components 1, 3 (class `C`,
/// one x-class each ±).  `nk`, `sk`: class counts of all classes and of the
/// small base, indexed A = 0, C = 1, B = 2.  Compared with Binomial(3, ρ).
fn class_model(h: u64, nk: &[f64; 3], sk: &[f64; 3]) -> serde_json::Value {
    let hu = h as usize;
    // x-class index of a point component
    let cls = |comp: usize| -> usize { if comp == 0 { 0 } else if 2 * comp == hu { 2 } else { 1 } };
    // number of point components in each x-class
    let ncomp = |k: usize| -> f64 { if k == 1 { 2.0 } else { 1.0 } };
    let tot: f64 = nk.iter().sum();
    let w = |comp: usize| nk[cls(comp)] / ncomp(cls(comp)) / tot; // probability of a point component
    let p = |comp: usize| { let k = cls(comp); if nk[k] > 0.0 { sk[k] / nk[k] } else { 0.0 } };
    let mut dist = [0.0f64; 4];
    let mut wsum = 0.0;
    for c1 in 0..hu {
        for c2 in 0..hu {
            let c3 = (2 * hu - c1 - c2) % hu;
            let wt = w(c1) * w(c2);
            if wt == 0.0 {
                continue;
            }
            wsum += wt;
            let mut q = [1.0f64, 0.0, 0.0, 0.0];
            for pi in [p(c1), p(c2), p(c3)] {
                let mut r = [0.0; 4];
                for j in 0..4 {
                    r[j] += q[j] * (1.0 - pi);
                    if j + 1 < 4 {
                        r[j + 1] += q[j] * pi;
                    }
                }
                q = r;
            }
            for j in 0..4 {
                dist[j] += wt * q[j];
            }
        }
    }
    for j in 0..4 {
        dist[j] /= wsum;
    }
    let rho = sk.iter().sum::<f64>() / tot;
    let bin = [(1.0 - rho).powi(3), 3.0 * rho * (1.0 - rho).powi(2), 3.0 * rho * rho * (1.0 - rho), rho.powi(3)];
    json!({"dist_by_small": [dist[0], dist[1], dist[2], dist[3]], "binomial": bin, "full_factor": dist[3] / bin[3], "one_lp_factor": dist[2] / bin[2], "two_lp_factor": dist[1] / bin[1], "three_lp_factor": dist[0] / bin[0]})
}

/// For every curve of the census rungs: the class of every factor-base class,
/// the class mix of the small base under each rule and ordering, and the
/// predicted full / 1LP factors of the class model.
fn classes(out: &str, ns: Vec<u32>) {
    let mut fo = std::fs::OpenOptions::new().create(true).append(true).open(out).unwrap();
    for n in ns {
        let np = n / 3;
        let ncur: u32 = if n >= 54 || n == 48 { 2 } else { 4 };
        for ci in 0..ncur {
            let t0 = std::time::Instant::now();
            let inst = make_curve("curve", n, ci);
            let c = &inst.curve;
            let cf = CF::new(&c.gf);
            let sub = Sub::new(&gen::subfield_basis(&c.gf, np));
            let fb = build_fb(c, &cf, &sub);
            let f = fb.xs.len();
            let cls: Vec<usize> = (0..f).map(|k| if k == 0 { 2 } else { class_of(c, &cf, fb.pts[k]) }).collect();
            let mut nk = [0.0f64; 3];
            for k in 1..f {
                nk[cls[k]] += 1.0;
            }
            // trace criterion for halvability, Tr(x) = Tr(a), as an independent check of 2E membership
            let mut tr_mismatch = 0u64;
            for k in 1..f {
                let x = fb.xs[k];
                let half = c.asv.trace(x) == c.asv.trace(c.a);
                let in_2e = if c.h == 4 { cls[k] != 1 } else { cls[k] == 0 };
                if half != in_2e {
                    tr_mismatch += 1;
                }
            }
            for fam in ["D2S", "D2S23", "D2"] {
                let (beta, theta) = family(fam);
                let fs = fs_rule(f, beta, theta);
                for base in ["first", "hash", "rsub", "hisub"] {
                    let perm = base_perm(base, &fb, &sub, np, n, ci);
                    let mut sk = [0.0f64; 3];
                    for k in 1..f {
                        if perm[k] <= fs {
                            sk[cls[k]] += 1.0;
                        }
                    }
                    let m = class_model(c.h, &nk, &sk);
                    let v = json!({"n": n, "ci": ci, "h": c.h, "a": c.a, "irr_low_terms": c.irr_low, "family": fam, "base": base, "F": f, "fs": fs,
                        "classes_all": nk, "classes_small": sk, "small_share_by_class": [sk[0] / nk[0], sk[1] / nk[1].max(1.0), sk[2] / nk[2]],
                        "trace_criterion_mismatches": tr_mismatch, "model": m, "wall_s": t0.elapsed().as_secs_f64()});
                    writeln!(fo, "{}", v).unwrap();
                }
            }
            eprintln!("classes n={n} ci={ci} h={} done {:.0}s", c.h, t0.elapsed().as_secs_f64());
        }
    }
}

// ───────────────────────── cold D2S solve with a chosen base ─────────────────────────

pub struct Opts {
    pub check_rows: bool,
    pub shadow_lp: bool,
    pub xcheck: bool,
}

/// #5301's `run_d2s`, verbatim except that the factor base is relabelled by
/// `base` right after it is built (`first` = unchanged).  The ordering work
/// (one keyed hash per class) is charged as one `h` per class in phase `fb`.
pub fn run_d2s_base(c: &Curve, g: Pt, q: Pt, sub: &Sub, np: u32, stream: &[&str], la_stream: &[&str], base: &str, ci: u32, beta: f64, theta: f64, o: &Opts) -> serde_json::Value {
    let gf = &c.gf;
    let ell = c.ell;
    let t0 = std::time::Instant::now();
    let (cf_sh, cf_set, cf_red, cf_rf, cf_lift, cf_gr, cf_la) = (CF::new(gf), CF::new(gf), CF::new(gf), CF::new(gf), CF::new(gf), CF::new(gf), CF::new(gf));
    let (cf_chk, cf_shadow) = (CF::new(gf), CF::new(gf)); // uncounted
    let fb0 = build_fb(c, &cf_sh, sub);
    // ── the only change: relabel the classes by the chosen ordering ──
    let fb = if base == "first" {
        fb0
    } else {
        let perm = base_perm(base, &fb0, sub, np, c.n, ci);
        for _ in 1..fb0.xs.len() {
            cf_sh.hash();
        }
        permute_fb(&fb0, &perm)
    };
    // ── from here verbatim #5301 run_d2s (fs_req = None) ──
    let o_fb = cf_sh.ops();
    let f = fb.xs.len();
    assert_eq!(fb.xs[0], 0, "T is column 0");
    let fs = fs_rule(f, beta, theta);
    let mut dsc = Descent::new(c, &cf_set, sub, np);
    let mut gr = BfsLp::new(ell, f, fs);
    let mut lp = if o.shadow_lp { Some(LpGraph::new(ell, f, fs)) } else { None };
    let mut rng = Sm64::keyed(stream);
    let mut la_rng = Sm64::keyed(la_stream);
    let mut tg = Targets::new_ap(c, &cf_sh, g, q, &mut rng);
    let (mut o_targets, mut o_resolve) = (Ops::default(), Ops::default());
    let mut set_d = vec![];
    let (mut unresolved, mut ntargets, mut nrel) = (0u64, 0u64, 0u64);
    let mut w_chk = 0u128;
    let mut d = None;
    let cap = 400 * f as u64 + 2000;
    let step = ((fs as f64 / CHECK_STEPS_PER_FB).ceil() as u64).max(1);
    let mut next_check = ((CHECK_START_FRAC * fs as f64).ceil() as u64).max(1);
    let mut cnt = sparse_la::Cnt::default();
    let prm = sparse_la::Params { kmax: SGE_KMAX, attempts: WIED_ATTEMPTS, u_weight: WIED_U_WEIGHT };
    let (mut checks, mut la_calls) = (0u64, 0u64);
    let mut check_log = vec![];
    let mut last_rep = sparse_la::LaReport::default();
    let mut last_build = bfs::Build::default();
    let track = c.n <= TRACK_MAX_N;
    let mut track_ok: Option<bool> = None;
    let mut xcheck_ok: Option<bool> = None;
    let (mut row_checks, mut row_bad) = (0u64, 0u64);
    let (mut lp_cmp, mut lp_bad) = (0u64, 0u64);
    let mut hp: HashMap<usize, Pt> = HashMap::new();
    let (hg, hq) = (c.mul(&cf_chk, c.h, g), c.mul(&cf_chk, c.h, q));
    let mut rows_t: Vec<Row> = vec![];
    let mut la_rows_last = 0usize;
    while ntargets < cap {
        let s0 = cf_sh.ops();
        let (r, ra, rb) = tg.next(c, &cf_sh);
        o_targets = o_targets.add(&cf_sh.ops().sub(&s0));
        ntargets += 1;
        let Pt::A(xr, _) = r else { continue };
        if xr == 0 {
            continue;
        }
        dsc.decompose(&cf_red, &cf_rf, &cf_lift, &fb, xr, &mut set_d);
        let s1 = cf_sh.ops();
        rows_t.clear();
        for t in &set_d {
            match resolve(c, &cf_sh, &fb, t, r, ra, rb) {
                Some(row) => rows_t.push(row),
                None => unresolved += 1,
            }
        }
        o_resolve = o_resolve.add(&cf_sh.ops().sub(&s1));
        for row in &rows_t {
            nrel += 1;
            gr.add(&cf_gr, row);
            if let Some(l) = lp.as_mut() {
                let tc = std::time::Instant::now();
                l.add(&cf_shadow, row);
                w_chk += tc.elapsed().as_nanos();
            }
        }
        if gr.y_ub() >= next_check {
            next_check = gr.y_ub() + step;
            checks += 1;
            let (ys, bstat) = gr.build(&cf_gr);
            if let Some(l) = lp.as_ref() {
                let tc = std::time::Instant::now();
                lp_cmp += 1;
                let s = l.st;
                if s.full + s.yields_cycle + s.yields_join != bstat.yields_full + bstat.yields_cycle + bstat.empty_dropped {
                    lp_bad += 1;
                }
                w_chk += tc.elapsed().as_nanos();
            }
            let rows: Vec<Row> = ys.iter().map(|y| y.to_row()).collect();
            let (ex, cr, cc) = sparse_la::core_excess(&rows, fs + 1, &mut cnt);
            last_build = bstat;
            if ex >= 1 {
                la_calls += 1;
                if o.check_rows {
                    let tc = std::time::Instant::now();
                    for y in &ys {
                        row_checks += 1;
                        assert!(y.cols.iter().all(|e| gr.is_small(e.0)), "row free of large primes");
                        if !check_comb(c, &cf_chk, &fb, &mut hp, hg, hq, y) {
                            row_bad += 1;
                        }
                    }
                    w_chk += tc.elapsed().as_nanos();
                }
                let mut rep = sparse_la::LaReport::default();
                let dd = sparse_la::solve(&cf_la, &mut cnt, &rows, fs + 1, ell, &mut la_rng, &prm, track, &mut rep);
                check_log.push(json!({"yields": rows.len(), "yields_b0": ys.iter().filter(|y| y.b == 0).count(), "yields_empty": ys.iter().filter(|y| y.cols.is_empty()).count(), "y_ub": gr.y_ub(), "targets": ntargets, "core_excess": ex, "core_rows": cr, "core_cols": cc, "la": dd.is_some(),
                    "rows_out": rep.rows_out, "cols_out": rep.cols_out, "att": rep.wiedemann_attempts, "den0": rep.wiedemann_den_zero, "fail": rep.wiedemann_fail, "useless": rep.sge_empty_useless}));
                if let (Some(dv), true) = (dd, track) {
                    let tc = std::time::Instant::now();
                    track_ok = Some(rep.orig_combination.as_ref().map(|cb| sparse_la::check_combination(&rows, cb, ell, dv)).unwrap_or(false));
                    if o.xcheck {
                        let mut ech = Echelon::new(ell);
                        let mut de = None;
                        for rr in &rows {
                            de = ech.add(&cf_shadow, rr);
                            if de.is_some() {
                                break;
                            }
                        }
                        xcheck_ok = Some(de == Some(dv));
                    }
                    w_chk += tc.elapsed().as_nanos();
                }
                la_rows_last = rows.len();
                last_rep = rep;
                if let Some(dv) = dd {
                    d = Some(dv);
                    break;
                }
            }
        }
    }
    let s3 = cf_sh.ops();
    let verified = d.map(|dd| c.mul(&cf_sh, dd, g) == q).unwrap_or(false);
    let o_ver = cf_sh.ops().sub(&s3);
    let ph: Vec<(&str, Ops)> = vec![
        ("fb", o_fb),
        ("setup", cf_set.ops()),
        ("targets", o_targets),
        ("descent", cf_red.ops()),
        ("rootfind", cf_rf.ops()),
        ("lift", cf_lift.ops()),
        ("resolve", o_resolve),
        ("graph", cf_gr.ops()),
        ("la", cf_la.ops()),
        ("verify", o_ver),
    ];
    let tot = total(&ph);
    let st = dsc.st;
    let gs = gr.st;
    let wall = t0.elapsed().as_nanos() - w_chk;
    let mut cost = cost_json(&tot, c.n);
    let mut t_pm1 = tot;
    t_pm1.z += cnt.pm1_skipped + gs.pm1_skipped;
    cost["meq_s1_u1_pm1_charged"] = json!(meq(&t_pm1, c.n, 1.0, 1.0));
    cost["meq_s1_u1_pm1_and_structural_charged"] = json!(meq(&t_pm1, c.n, 1.0, 1.0) + cnt.structural as f64);
    let b = &last_build;
    let rep = &last_rep;
    json!({
        "d": d, "verified": verified, "targets": ntargets, "relations": nrel, "fb": f, "fs": fs, "beta": beta, "theta": theta,
        "small_base": base,
        "rows_unresolved": unresolved, "capped": d.is_none() && ntargets >= cap, "target_cap": cap,
        "la": "sge+wiedemann (#5290 sparse_la.rs)", "forest": "bfs",
        "stop_rule": {"start_frac": CHECK_START_FRAC, "step": step, "checks": checks, "la_calls": la_calls, "log": check_log},
        "la_rows": la_rows_last,
        "la_report": {
            "rows_in": rep.rows_in, "cols_in": rep.cols_in, "core_rows": rep.core_rows, "core_cols": rep.core_cols,
            "sge_pivots": rep.sge_pivots, "sge_singletons": rep.sge_singletons, "sge_empty_useless": rep.sge_empty_useless,
            "sge_empty_useful": rep.sge_empty_useful, "excess_pruned": rep.excess_pruned, "rows_out": rep.rows_out, "cols_out": rep.cols_out, "nnz_out": rep.nnz_out,
            "wiedemann_attempts": rep.wiedemann_attempts, "wiedemann_den_zero": rep.wiedemann_den_zero, "wiedemann_fail": rep.wiedemann_fail,
            "minpoly_deg": rep.minpoly_deg, "z_sge": rep.z_sge, "za_sge": rep.za_sge, "z_wied": rep.z_wied, "za_wied": rep.za_wied,
        },
        "la_structural_ops_uncharged": cnt.structural, "la_pm1_products_uncharged": cnt.pm1_skipped, "graph_pm1_products_uncharged": gs.pm1_skipped,
        "track_check": track_ok, "echelon_xcheck": xcheck_ok,
        "row_checks": row_checks, "row_check_failures": row_bad,
        "lp_shadow_compares": lp_cmp, "lp_shadow_mismatches": lp_bad,
        "graph": {
            "rows": gs.rows, "full": gs.full, "one_lp": gs.one_lp, "two_lp": gs.two_lp, "discarded_3lp": gs.discarded_3lp,
            "cycle_edges_uf": gs.cycle_edges_uf, "builds": gs.builds,
            "yields_full": b.yields_full, "yields_cycle": b.yields_cycle, "groundings": b.groundings, "tree_edges": b.tree_edges,
            "comps_bfs": b.comps_bfs, "max_depth": b.max_depth, "mean_depth_used": b.mean_depth_used,
            "reduce_steps": b.reduce_steps, "max_reduce_steps": b.max_reduce_steps,
            "yield_weight_mean": b.weight_sum as f64 / (b.yields_full + b.yields_cycle).max(1) as f64, "yield_weight_max": b.weight_max,
            "cycle_len_mean": b.cycle_len_sum as f64 / b.yields_cycle.max(1) as f64, "cycle_len_max": b.cycle_len_max,
            "empty_dropped": b.empty_dropped,
        },
        "phases": phases_json(&ph), "total": tot.json(), "cost": cost,
        "wall_ns": wall as u64, "check_wall_ns": w_chk as u64,
        "dstats": {
            "targets": st.targets, "deg_u_mean": st.deg_u_sum as f64 / st.targets.max(1) as f64, "deg_u_max": st.deg_u_max,
            "decompositions": st.decompositions,
            "fallback_rank": st.fallback_rank, "fallback_uzero": st.fallback_uzero,
            "fallback_quartic_zero": st.fallback_quartic_zero,
        },
        "note": "#5301 run_d2s with the factor base relabelled by the small-base ordering; everything else unchanged",
    })
}

// ───────────────────────── drivers ─────────────────────────

fn par_jobs<J: Send + 'static>(out: &str, threads: usize, jobs: Vec<J>, f: impl Fn(J) -> serde_json::Value + Send + Sync + 'static) {
    let file = Arc::new(Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(out).unwrap()));
    let jobs = Arc::new(Mutex::new(jobs));
    let f = Arc::new(f);
    let mut hs = vec![];
    for _ in 0..threads {
        let (jobs, file, f) = (jobs.clone(), file.clone(), f.clone());
        hs.push(std::thread::spawn(move || loop {
            let job = jobs.lock().unwrap().pop();
            let Some(job) = job else { break };
            let v = f(job);
            let mut fl = file.lock().unwrap();
            writeln!(fl, "{}", v).unwrap();
            fl.flush().unwrap();
        }));
    }
    for h in hs {
        h.join().unwrap();
    }
}

/// #5301's cases: 2 curves × 2 targets at n = 54, 57, 60; 4 × 3 at n ≤ 51.
fn d2s_cases(n: u32) -> Vec<(u32, u32)> {
    let (nc, nt) = if n >= 54 { (2, 2) } else if n == 48 { (2, 2) } else { (4, 3) };
    (0..nc).flat_map(|c| (0..nt).map(move |t| (c, t))).collect()
}

fn census(out: &str, threads: usize, fam: String, ns: Vec<u32>, bases: Vec<String>) {
    let mut jobs = vec![];
    for &n in &ns {
        for (ci, ti) in d2s_cases(n) {
            jobs.push((n, ci, ti));
        }
    }
    jobs.reverse();
    par_jobs(out, threads, jobs, move |(n, ci, ti)| {
        let b: Vec<&str> = bases.iter().map(|s| s.as_str()).collect();
        let v = census_case(n, ci, ti, &fam, &b, n <= 57);
        eprintln!("census {fam} n={n} ci={ci} ti={ti} wall={:.0}s", v["wall_s"].as_f64().unwrap());
        v
    });
}

fn d2census(refs: &str, out: &str, threads: usize, ns: Vec<u32>) {
    let mut jobs = vec![];
    for line in std::fs::read_to_string(refs).unwrap().lines() {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        if v["arm"] != "D2" {
            continue;
        }
        let n = v["case"]["n"].as_u64().unwrap() as u32;
        if !ns.contains(&n) {
            continue;
        }
        jobs.push((n, v["case"]["ci"].as_u64().unwrap() as u32, v["case"]["ti"].as_u64().unwrap() as u32, v["targets"].as_u64().unwrap()));
    }
    jobs.sort();
    jobs.reverse();
    par_jobs(out, threads, jobs, move |(n, ci, ti, t)| {
        let v = d2census_case(n, ci, ti, t, &["first", "hash"]);
        eprintln!("d2census n={n} ci={ci} ti={ti} wall={:.0}s", v["wall_s"].as_f64().unwrap());
        v
    });
}

/// Frozen solve run: protocol rungs × arms; arm `D2SH` = D2S rule with the `hash` base.
fn solve(protocol: &str, out: &str, threads: usize) {
    let p: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(protocol).unwrap()).unwrap();
    let mut jobs: Vec<(u32, u32, u32, String)> = vec![];
    for r in p["rungs"].as_array().unwrap() {
        let n = r["n"].as_u64().unwrap() as u32;
        let cases: Vec<(u32, u32)> = match r["cases"].as_array() {
            Some(cs) => cs.iter().map(|x| (x[0].as_u64().unwrap() as u32, x[1].as_u64().unwrap() as u32)).collect(),
            None => d2s_cases(n),
        };
        for a in r["run_arms"].as_array().unwrap() {
            for &(ci, ti) in &cases {
                jobs.push((n, ci, ti, a.as_str().unwrap().to_string()));
            }
        }
    }
    let armdef = p["arms"].clone();
    jobs.reverse();
    par_jobs(out, threads, jobs, move |(n, ci, ti, arm)| {
        let np = n / 3;
        let inst = make_curve("curve", n, ci);
        let c = &inst.curve;
        let (q, d_true) = make_target("target", &inst, n, ci, ti);
        let (ns, cs, ts) = (n.to_string(), ci.to_string(), ti.to_string());
        let a = &armdef[&arm];
        let (beta, theta) = family(a["family"].as_str().unwrap());
        let base = a["small_base"].as_str().unwrap();
        // LA stream: #5301's for the unchanged base (bitwise control), a new one otherwise
        let la: Vec<String> = if base == "first" { vec!["la-d2s".into(), ns.clone(), cs.clone(), ts.clone(), a["family"].as_str().unwrap().into()] } else { vec!["la-bdj".into(), ns.clone(), cs.clone(), ts.clone(), arm.clone()] };
        let la_ref: Vec<&str> = la.iter().map(|s| s.as_str()).collect();
        let sub = Sub::new(&gen::subfield_basis(&c.gf, np));
        let o = Opts { check_rows: true, shadow_lp: n <= 57, xcheck: true };
        let mut v = run_d2s_base(c, inst.g, q, &sub, np, &["icstream-a1", &ns, &cs, &ts], &la_ref, base, ci, beta, theta, &o);
        v["arm"] = json!(arm);
        v["case"] = json!({"n": n, "np": np, "ci": ci, "ti": ti, "curve": curve_json(n, np, ci, &inst)});
        v["correct"] = json!(v["d"].as_u64() == Some(d_true));
        eprintln!("solve n={n} ci={ci} ti={ti} {arm} correct={} meq={:.3e}", v["correct"], v["cost"]["meq_s1_u1"].as_f64().unwrap());
        v
    });
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("census") => {
            // census <out> <threads> <family> <bases,comma> <n>...
            let bases: Vec<String> = args[5].split(',').map(|s| s.to_string()).collect();
            census(&args[2], args[3].parse().unwrap(), args[4].clone(), args[6..].iter().map(|s| s.parse().unwrap()).collect(), bases)
        }
        Some("census-one") => {
            // census-one <family> <bases,comma> <n> <ci> <ti>  (engineering)
            let bases: Vec<&str> = args[3].split(',').collect();
            let v = census_case(args[4].parse().unwrap(), args[5].parse().unwrap(), args[6].parse().unwrap(), &args[2], &bases, true);
            println!("{}", v);
        }
        Some("d2census") => d2census(&args[2], &args[3], args[4].parse().unwrap(), args[5..].iter().map(|s| s.parse().unwrap()).collect()),
        Some("classes") => classes(&args[2], args[3..].iter().map(|s| s.parse().unwrap()).collect()),
        Some("geom") => geom(&args[2], args[3..].iter().map(|s| s.parse().unwrap()).collect()),
        Some("solve") => solve(&args[2], &args[3], args.get(4).map(|s| s.parse().unwrap()).unwrap_or(1)),
        Some("census-summary") => analysis::census_summary(&args[2], &args[3], &args[4], &args[5], &args[6], &args[7], &args[8], &args[9], &args[10]),
        Some("analyze") => analysis::analyze(&args[2], &args[3], &args[4], &args[5], &args[6], &args[7]),
        _ => eprintln!("usage: see source header"),
    }
}
