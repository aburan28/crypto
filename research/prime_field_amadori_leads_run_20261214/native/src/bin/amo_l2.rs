//! EXP-AMO-L2 — Riemann–Roch `L(4O)` divisor APS (`m=4`). Frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L2-PROTOCOL.md`.
//!
//! Divisor/remainder system in the chart `q(X) = alpha(X^2 + sX + t)`,
//! `g = 1/alpha` (so `alpha != 0` is `g != 0`):
//! `M(X) = (X^2+sX+t)^2 - g^2 (X^3 + aX + b)` is monic of degree 4 with
//! polynomial coefficients in `(g,s,t)`; the membership condition is
//! `F_V mod M = 0`, four polynomial equations solved with the native `f4_fp`.
//!
//! Usage: `amo_l2 <out_dir>`
#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::time::Duration;

use amo_native::aps::{draw_parts, native_base, oracle_zero, parts_json, sign_patterns, LPoint};
use amo_native::curve::{C, F, P};
use amo_native::fixtures;
use amo_native::json::{arr, obj};
use amo_native::ledger::{self, Phase};
use amo_native::{ledger_json, provenance, stream};
use crypto_lib::cryptanalysis::aps_single_relation::{self as aps, Encoding};
use crypto_lib::cryptanalysis::f4_fp::{self, Poly};
use serde_json::{json, Value};

const EXP: &str = "EXP-AMO-L2";
const PROTOCOL: &str =
    "research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L2-PROTOCOL.md";
const TOYS: [&str; 3] = ["T101", "T211", "T1009"];

type Mono = Vec<u32>;

// ── counted multivariate polynomial arithmetic on the native `Poly` type ──

fn collect(mut terms: Vec<(Mono, u64)>, p: u64) -> Poly {
    let mut m: BTreeMap<Mono, u64> = BTreeMap::new();
    for (e, c) in terms.drain(..) {
        let v = m.entry(e).or_insert(0);
        *v = (*v + c) % p;
    }
    m.into_iter().filter(|(_, c)| *c != 0).collect()
}

fn padd(a: &Poly, b: &Poly, p: u64) -> Poly {
    ledger::bump(|o| o.f_add += (a.len() + b.len()) as u64);
    let mut t = a.to_vec();
    t.extend(b.iter().cloned());
    collect(t, p)
}
fn pneg(a: &Poly, p: u64) -> Poly {
    a.iter().map(|(e, c)| (e.clone(), (p - c) % p)).collect()
}
fn pmul(a: &Poly, b: &Poly, p: u64) -> Poly {
    ledger::bump(|o| o.f_mul += (a.len() * b.len()) as u64);
    let mut t = Vec::with_capacity(a.len() * b.len());
    for (ea, ca) in a {
        for (eb, cb) in b {
            let e: Mono = ea.iter().zip(eb).map(|(x, y)| x + y).collect();
            t.push((e, *ca * *cb % p));
        }
    }
    collect(t, p)
}
fn pscale(a: u64, b: &Poly, p: u64) -> Poly {
    b.iter().map(|(e, c)| (e.clone(), a * c % p)).collect()
}
fn var(i: usize, n: usize) -> Poly {
    let mut e = vec![0u32; n];
    e[i] = 1;
    vec![(e, 1)]
}
fn cst(c: u64, n: usize) -> Poly {
    vec![(vec![0u32; n], c)]
}

/// `F_V(X) mod M(X)` as `[c3, c2, c1, c0]` polynomials in `(g,s,t)`.
fn remainder(fv: &[u64], p: u64, a: u64, b: u64) -> [Poly; 4] {
    let n = 3;
    let (g, s, t) = (var(0, n), var(1, n), var(2, n));
    let g2 = pmul(&g, &g, p);
    let m3 = pscale(2, &s, p);
    let m2 = padd(&padd(&pmul(&s, &s, p), &pscale(2, &t, p), p), &pneg(&g2, p), p);
    let m1 = padd(&pscale(2, &pmul(&s, &t, p), p), &pneg(&pscale(a, &g2, p), p), p);
    let m0 = padd(&pmul(&t, &t, p), &pneg(&pscale(b, &g2, p), p), p);
    let m = [m0, m1, m2, m3];
    let mut cur: [Poly; 4] = [cst(0, n), cst(0, n), cst(0, n), cst(1, n)]; // [c0, c1, c2, c3]
    let mut powers: Vec<[Poly; 4]> = vec![
        [cst(1, n), cst(0, n), cst(0, n), cst(0, n)],
        [cst(0, n), cst(1, n), cst(0, n), cst(0, n)],
        [cst(0, n), cst(0, n), cst(1, n), cst(0, n)],
    ];
    for _ in 4..=fv.len() {
        // multiply by X, then remove the X^4 term with X^4 = -(m3 X^3 + m2 X^2 + m1 X + m0)
        let lead = cur[3].clone();
        let mut nxt: [Poly; 4] = [cur[2].clone(), cur[1].clone(), cur[0].clone(), cst(0, n)];
        for j in 0..4 {
            nxt[j] = padd(&nxt[j], &pneg(&pmul(&lead, &m[j], p), p), p);
        }
        cur = nxt;
        powers.push(cur.clone());
    }
    let mut rem = [cst(0, n), cst(0, n), cst(0, n), cst(0, n)];
    for (k, &fk) in fv.iter().enumerate() {
        if fk == 0 {
            continue;
        }
        for j in 0..4 {
            rem[j] = padd(&rem[j], &pscale(fk, &powers[k][j], p), p);
        }
    }
    [rem[3].clone(), rem[2].clone(), rem[1].clone(), rem[0].clone()]
}

/// Elementary symmetric values `e1..e4` of four abscissae (counted).
fn elem(xs: &[u64], p: u64) -> [u64; 4] {
    let f = F::new(p);
    let e1 = xs.iter().fold(0, |a, &x| f.add(a, x));
    let mut e2 = 0;
    let mut e3 = 0;
    let e4 = xs.iter().fold(1, |a, &x| f.mul(a, x));
    for i in 0..4 {
        for j in i + 1..4 {
            e2 = f.add(e2, f.mul(xs[i], xs[j]));
            for k in j + 1..4 {
                e3 = f.add(e3, f.mul(f.mul(xs[i], xs[j]), xs[k]));
            }
        }
    }
    [e1, e2, e3, e4]
}

fn subsets4(v: &[u64]) -> Vec<Vec<u64>> {
    let mut out = Vec::new();
    for i in 0..v.len() {
        for j in i + 1..v.len() {
            for k in j + 1..v.len() {
                for l in k + 1..v.len() {
                    out.push(vec![v[i], v[j], v[k], v[l]]);
                }
            }
        }
    }
    out
}

fn classify(c: &C, by_x: &BTreeMap<u64, LPoint>, xs: &[u64]) -> Value {
    let r = c.r;
    let mut zero = 0;
    let mut inf = 0;
    let mut b0 = 0;
    let y_zero = xs.iter().filter(|x| by_x[x].y == 0).count();
    let pts: Vec<P> = xs.iter().map(|&x| by_x[&x].pt).collect();
    let lp: Vec<&LPoint> = xs.iter().map(|x| &by_x[x]).collect();
    for s in sign_patterns(4) {
        if !oracle_zero(c, &pts, &s, None) {
            continue;
        }
        zero += 1;
        let b: u64 = s.iter().zip(lp.iter()).map(|(&sg, p)| if sg == 1 { p.v } else { r - p.v }).sum::<u64>() % r;
        if b == 0 {
            b0 += 1;
        } else {
            inf += 1;
        }
    }
    json!({"x": xs, "sign_patterns_zero_sum": zero, "informative": inf, "B_zero": b0, "ordinate_zero_points": y_zero})
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = Path::new(args.get(1).expect("usage: amo_l2 <out_dir>"));
    let mut cells = Vec::new();
    for fid in TOYS {
        let f = fixtures::get(fid);
        let fix = fixtures::check(&f);
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        let (qx, qy) = f.q.unwrap();
        let q = c.pt(qx, qy);
        for rep in 0..3u8 {
            let mut st = stream::Stream::new(fid, rep, "base-selection", 0);
            let seed = st.seed;
            ledger::reset();
            let (parts, rej, _) = draw_parts(&c, g, q, &mut st, &[4, 4, 4, 4]);
            let base = native_base(&parts);
            let by_x: BTreeMap<u64, LPoint> = parts.iter().flatten().map(|p| (p.x, p.clone())).collect();
            let xs: Vec<u64> = parts.iter().flatten().map(|p| p.x).collect();
            let p = c.p;
            ledger::set_phase(Phase::Solver);
            let ff = F::new(p);
            // F_V, ascending coefficients
            let mut fv = vec![1u64];
            for &x in &xs {
                let mut nxt = vec![0u64; fv.len() + 1];
                for (i, &cf) in fv.iter().enumerate() {
                    nxt[i + 1] = ff.add(nxt[i + 1], cf);
                    nxt[i] = ff.add(nxt[i], ff.mul(cf, p - x));
                }
                fv = nxt;
            }
            let eqs: Vec<Poly> = remainder(&fv, p, c.a, c.b)
                .iter()
                .map(|r| f4_fp::normalise(r, p, f4_fp::Ordering::Grevlex))
                .collect();
            let eq_terms: Vec<usize> = eqs.iter().map(|e| e.len()).collect();
            let opts = f4_fp::F4Options::new(f4_fp::Ordering::Grevlex, 64).with_budget(Duration::from_secs(600));
            let rep_f4 = f4_fp::solve(&eqs, 3, p, &opts);
            let solutions: Vec<[u64; 3]> = match &rep_f4.verdict {
                f4_fp::Verdict::Solutions(roots) => roots.iter().map(|r| [r[0], r[1], r[2]]).collect(),
                _ => vec![],
            };
            let mut decoded = Vec::new();
            let mut l2_sets: BTreeSet<Vec<u64>> = BTreeSet::new();
            let mut g_zero = 0;
            for [gg, ss, tt] in &solutions {
                if *gg == 0 {
                    g_zero += 1;
                    continue;
                }
                let mut roots: Vec<u64> = Vec::new();
                for &x in &xs {
                    let q2 = ff.add(ff.mul(x, x), ff.add(ff.mul(*ss, x), *tt));
                    let rhs = ff.add(ff.add(ff.mul(ff.mul(x, x), x), ff.mul(c.a, x)), c.b);
                    let m = ff.sub(ff.mul(q2, q2), ff.mul(ff.mul(*gg, *gg), rhs));
                    if m == 0 {
                        roots.push(x);
                    }
                }
                roots.sort();
                decoded.push(json!({"g_s_t": [gg, ss, tt], "alpha": ff.inv(*gg), "roots_in_V": roots, "root_count": roots.len()}));
                if roots.len() == 4 {
                    l2_sets.insert(roots.clone());
                }
            }
            let l2_class: Vec<Value> = l2_sets.iter().map(|s| classify(&c, &by_x, s)).collect();
            // exhaustive affine oracle over the C(16,4) subsets and eight sign patterns
            let mut oracle_sets: BTreeSet<Vec<u64>> = BTreeSet::new();
            let (mut oracle_inf, mut oracle_b0) = (0, 0);
            for sub in subsets4(&xs) {
                let cl = classify(&c, &by_x, &sub);
                if cl["sign_patterns_zero_sum"].as_u64().unwrap() > 0 {
                    oracle_sets.insert(sub.clone());
                }
                oracle_inf += cl["informative"].as_u64().unwrap();
                oracle_b0 += cl["B_zero"].as_u64().unwrap();
            }
            // closed-form characterisation (derived): e1 != 0, e3 = 0, e2^2 = 4 e4
            let mut cf_sets: BTreeSet<Vec<u64>> = BTreeSet::new();
            for sub in subsets4(&xs) {
                let [e1, e2, e3, e4] = elem(&sub, p);
                if e1 != 0 && e3 == 0 && ff.mul(e2, e2) == ff.mul(4, e4) {
                    cf_sets.insert(sub);
                }
            }
            let part_of: BTreeMap<u64, usize> =
                parts.iter().enumerate().flat_map(|(i, part)| part.iter().map(move |p| (p.x, i))).collect();
            let cross: BTreeSet<Vec<u64>> = l2_sets
                .iter()
                .filter(|s| {
                    let mut v: Vec<usize> = s.iter().map(|x| part_of[x]).collect();
                    v.sort();
                    v == vec![0, 1, 2, 3]
                })
                .cloned()
                .collect();
            // native arms
            let mut native = obj();
            for enc in [Encoding::Split4, Encoding::Expanded4] {
                aps::reset_core_work();
                let r = aps::build_system(&c.fc, &base.parts, enc).and_then(|sys| aps::solve_system(&sys, p, 24, Duration::from_secs(600)));
                native.insert(format!("{enc:?}"), match r {
                    Ok(report) => {
                        let core = aps::core_work();
                        let mut sets = report.coordinate_sets.clone();
                        sets.sort();
                        json!({"complete": report.complete, "coordinate_sets": sets, "f4_field_multiplications": report.f4_field_multiplications,
                            "root_field_multiplications": report.roots.as_ref().map(|d| d.root_field_multiplications),
                            "domain_evaluations": report.roots.as_ref().map(|d| d.domain_evaluations),
                            "expression_multiplications": core.expression_multiplications, "core_work": core,
                            "solving_degree": report.solving_degree, "max_rows": report.max_rows, "max_columns": report.max_columns})
                    }
                    Err(e) => json!({"status": "error", "error": e}),
                });
            }
            let native_cost = |name: &str| -> Option<u64> {
                let v = &native[name];
                v["f4_field_multiplications"].as_u64().map(|f| {
                    f + v["root_field_multiplications"].as_u64().unwrap_or(0) + v["expression_multiplications"].as_u64().unwrap_or(0)
                })
            };
            let native_sets = |name: &str| -> BTreeSet<Vec<u64>> {
                native[name]["coordinate_sets"].as_array().cloned().unwrap_or_default().iter().map(|row| row.as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect::<Vec<u64>>()).collect::<BTreeSet<_>>()
            };
            let led = ledger::snapshot();
            let l2_mults: u64 = led.iter().map(|o| o.f_mul + o.f_sq).sum::<u64>() + rep_f4.field_ops;
            let (sp, ex) = (native_cost("Split4"), native_cost("Expanded4"));
            let best = sp.zip(ex).map(|(a, b)| a.min(b));
            cells.push(json!({
                "fixture_id": fid, "seed_id": rep, "fixture_checks": fix, "derived_seed_u64": seed, "rejected_draws": rej,
                "parts": parts_json(&parts),
                "system": {"variables": ["g", "s", "t"], "equation_terms": eq_terms, "chart": "q = alpha(X^2+sX+t), g = 1/alpha, alpha != 0 <=> g != 0"},
                "f4": {"timed_out": rep_f4.timed_out, "solving_degree": rep_f4.solving_degree,
                    "degree_reached": rep_f4.degree_reached, "max_rows": rep_f4.max_rows, "max_columns": rep_f4.max_cols,
                    "field_ops": rep_f4.field_ops, "solution_count": solutions.len(), "g_zero_solutions": g_zero},
                "l2_solutions": decoded,
                "l2_tuples": l2_class,
                "oracle": {"zero_sum_subsets": oracle_sets.len(), "informative": oracle_inf, "B_zero": oracle_b0, "subsets_checked": subsets4(&xs).len()},
                "closed_form_check": {"subsets": cf_sets.len(), "equals_l2": cf_sets == l2_sets, "equals_oracle": cf_sets == oracle_sets},
                "parity": {"l2_equals_oracle": l2_sets == oracle_sets, "l2_tuples": l2_sets.len(), "oracle_tuples": oracle_sets.len(),
                    "l2_minus_oracle": l2_sets.difference(&oracle_sets).count(), "oracle_minus_l2": oracle_sets.difference(&l2_sets).count(),
                    "cross_part_l2": cross.len(), "native_split4_sets": native_sets("Split4").len(), "native_expanded4_sets": native_sets("Expanded4").len(),
                    "cross_part_equals_split4": cross == native_sets("Split4"), "cross_part_equals_expanded4": cross == native_sets("Expanded4")},
                "boundary": {"alpha_zero_g_zero": g_zero, "B_zero_tuples": l2_class.iter().filter(|t| t["B_zero"].as_u64().unwrap() > 0).count(),
                    "ordinate_zero_points": l2_class.iter().map(|t| t["ordinate_zero_points"].as_u64().unwrap()).sum::<u64>(),
                    "repeated_roots": "impossible: F_V is squarefree, so M | F_V has four distinct roots"},
                "native_arms": native,
                "cost": {"l2_field_multiplications": l2_mults, "split4_field_multiplications": sp, "expanded4_field_multiplications": ex,
                    "l2_over_best_native": best.map(|b| l2_mults as f64 / b as f64), "ledger": ledger_json()},
            }));
            amo_native::json::write(&out.join(format!("L2/{fid}-rep{rep}.json")), cells.last().unwrap()).unwrap();
        }
    }
    let mut doc = provenance(EXP, PROTOCOL);
    doc.as_object_mut().unwrap().insert("cells".into(), arr(cells));
    amo_native::json::write(&out.join("L2/summary.json"), &doc).unwrap();
    println!("wrote {}", out.join("L2/summary.json").display());
}
