//! Special-j solving degree at matched group order (tier 0).
//!
//! Card `backlog/XP-20261130-special-j-solving-degree`; question from the
//! workspace IC thesaurus, entry "Special-j curves (j = 0, 1728) and S3
//! support": at fixed group order, does the prime-field Semaev system for a
//! j = 0 or j = 1728 curve have a lower F4 solving degree (and counted cost)
//! than a generic-j curve of the same order?
//!
//! Systems: `S_{m+1}(x_1..x_m, z) = 0` together with the small-x membership
//! `prod_{j<B}(x_i - j) = 0` for every summand, over `F_p`.  `z` is the
//! target x-coordinate; the targets here are small integers and mostly
//! unsatisfiable, which is the index-calculus-relevant regime.  For every
//! cell the solution count is enumerated over the factor base independently
//! of F4, so `inconsistent` is checked, not assumed.
//!
//! Curves: `j = 0` is `y^2 = x^3 + 1` (a = 0), `j = 1728` is
//! `y^2 = x^3 + x` (b = 0).  The generic reference is the first curve
//! `y^2 = x^3 + a x + b` with `1 <= a, b <= 80` whose group order equals the
//! special curve's (naive point count; both are counted the same way).
//!
//! ```text
//! cargo run --release --example special_j_degree -- --json out.json
//! cargo run --release --example special_j_degree -- --p 1009 --m 2 --b 6
//! ```
//!
//! Outputs are correctness observations at toy size; no timing or rho claim.

use crypto_lib::cryptanalysis::f4_fp::{self, f4, normalise, F4Options, Ordering, Poly};
use crypto_lib::cryptanalysis::semaev_prime_poly::Curve;
use serde_json::json;
use std::collections::BTreeMap;
use std::time::{Duration, Instant};

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            acc = mulmod(acc, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    acc
}

fn legendre(rhs: u64, p: u64) -> u64 {
    if rhs == 0 {
        return 0;
    }
    if powmod(rhs, (p - 1) / 2, p) == 1 {
        1
    } else {
        p - 1
    }
}

/// #E(F_p) = 1 + sum_x (1 + chi(f(x))), in signed space so chi = -1 is exact.
fn group_order(p: u64, a: u64, b: u64) -> u64 {
    let mut count: i128 = 1;
    for x in 0..p {
        let x2 = mulmod(x, x, p);
        let rhs = (mulmod(x2, x, p) + mulmod(a % p, x, p) + b % p) % p;
        let chi = legendre(rhs, p);
        // chi == 0 means f(x) == 0: exactly ONE point (x, 0), not two. Adding 2
        // here overcounted #E by the number of roots of the cubic (1 or 3). That
        // is how p=1009 recorded 1043 both for (a=1,b=0), truly 1040, and for
        // (a=3,b=45), truly 1042 -- defeating the matched-group-order control
        // that `matched_generic` below exists to enforce.
        count += match chi {
            c if c == p - 1 => 0,
            0 => 1,
            _ => 2,
        };
    }
    count as u64
}

fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
    let a3 = mulmod(mulmod(a % p, a % p, p), a % p, p);
    let b2 = mulmod(b % p, b % p, p);
    !((mulmod(4, a3, p) + mulmod(27, b2, p)) % p).is_multiple_of(p)
}

fn matched_generic(p: u64, target: u64) -> Option<(u64, u64)> {
    for a in 1..=80u64 {
        for b in 1..=80u64 {
            if !is_nonsingular(p, a, b) {
                continue;
            }
            if group_order(p, a, b) == target {
                return Some((a, b));
            }
        }
    }
    None
}

fn semaev_terms(curve: &Curve, m: usize, z: u64) -> Vec<(Vec<u32>, u64)> {
    let mp = curve.summation_poly(m, z);
    mp.support()
        .into_iter()
        .filter_map(|e| {
            let c = mp.coeff(&e);
            (c != 0).then(|| (e.iter().map(|&k| k as u32).collect::<Vec<u32>>(), c))
        })
        .collect()
}

fn add_term(map: &mut BTreeMap<Vec<u32>, u64>, exps: Vec<u32>, c: u64, p: u64) {
    let e = map.entry(exps).or_insert(0);
    *e = (*e + c) % p;
}

/// prod_{j=0}^{b-1} (x_var - j).
fn membership_terms(var: usize, b: u64, p: u64, nvars: usize) -> Vec<(Vec<u32>, u64)> {
    let mut poly: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
    poly.insert(vec![0u32; nvars], 1);
    for j in 0..b {
        let mut next: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
        for (e, c) in &poly {
            let mut ex = e.clone();
            ex[var] += 1;
            add_term(&mut next, ex, *c, p);
            add_term(&mut next, e.clone(), mulmod(*c, p - j, p), p);
        }
        poly = next.into_iter().filter(|(_, c)| *c != 0).collect();
    }
    poly.into_iter().collect()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut ps: Vec<u64> = vec![1009, 10007];
    let mut ms: Vec<usize> = vec![2, 3];
    let mut bs: Vec<u64> = vec![6, 8];
    let mut json_out: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--p" => {
                i += 1;
                ps = args[i].split(',').filter_map(|s| s.parse().ok()).collect();
            }
            "--m" => {
                i += 1;
                ms = args[i].split(',').filter_map(|s| s.parse().ok()).collect();
            }
            "--b" => {
                i += 1;
                bs = args[i].split(',').filter_map(|s| s.parse().ok()).collect();
            }
            "--json" => {
                i += 1;
                json_out = Some(args[i].clone());
            }
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }

    let mut records: Vec<serde_json::Value> = Vec::new();
    for &p in &ps {
        let special = [("j=0", 0u64, 1u64), ("j=1728", 1u64, 0u64)];
        for &(label, a, b) in &special {
            let n = group_order(p, a, b);
            let generic = matched_generic(p, n);
            println!(
                "p={p} {label}: y^2 = x^3 + {a}x + {b}, #E = {n}, matched generic = {:?}",
                generic
            );
            let arms: Vec<(&str, u64, u64, Option<(u64, u64)>)> = vec![
                (label, a, b, None),
                match generic {
                    Some((ga, gb)) => ("generic(matched N)", ga, gb, Some((ga, gb))),
                    None => ("generic(matched N)", 0, 0, None),
                },
            ];
            for (arm, ca, cb, matched) in arms {
                if matched.is_none() && arm != label {
                    println!("  no matched generic curve up to a,b <= 80; arm skipped");
                    continue;
                }
                let curve = Curve::new(p, ca, cb);
                for &m in &ms {
                    for &bdeg in &bs {
                        for z in [1u64, 2, 3] {
                            let mut terms = semaev_terms(&curve, m, z);
                            for v in 0..m {
                                terms.extend(membership_terms(v, bdeg, p, m));
                            }
                            let mut generators: Vec<Poly> = Vec::new();
                            let sem = semaev_terms(&curve, m, z);
                            generators.push(normalise(&sem, p, Ordering::Grevlex));
                            for v in 0..m {
                                let mem = membership_terms(v, bdeg, p, m);
                                generators.push(normalise(&mem, p, Ordering::Grevlex));
                            }
                            let max_degree = bdeg as u32 + 12;
                            let opts = F4Options::new(Ordering::Grevlex, max_degree)
                                .with_budget(Duration::from_secs(120));
                            let ops_before = f4_fp::field_ops_total();
                            let t0 = Instant::now();
                            let rep = f4(&generators, m, p, &opts);
                            let ms = t0.elapsed().as_secs_f64() * 1e3;
                            let ops = f4_fp::field_ops_total().saturating_sub(ops_before);
                            let log = f4_fp::take_run_log();
                            let max_step_degree =
                                log.steps.iter().map(|s| s.degree).max().unwrap_or(0);
                            // Independent solution count over the factor base.
                            let mut solutions = 0u64;
                            let mut xs = vec![0u64; m];
                            fn rec(
                                k: usize,
                                m: usize,
                                bdeg: u64,
                                xs: &mut Vec<u64>,
                                curve: &Curve,
                                z: u64,
                                solutions: &mut u64,
                            ) {
                                if k == m {
                                    if curve.summation(xs, z) == 0 {
                                        *solutions += 1;
                                    }
                                    return;
                                }
                                for v in 0..bdeg {
                                    xs[k] = v;
                                    rec(k + 1, m, bdeg, xs, curve, z, solutions);
                                }
                            }
                            rec(0, m, bdeg, &mut xs, &curve, z, &mut solutions);
                            let consistent_with_enum =
                                rep.timed_out || (rep.inconsistent == (solutions == 0));
                            println!(
                                "  {arm:18} m={m} B={bdeg:2} z={z}: N={} sol={solutions} inconsistent={} deg_reached={} D={} Dmax={} steps={} maxcols={} ops={ops} {ms:.1}ms timed_out={} enum_ok={}",
                                n,
                                rep.inconsistent,
                                rep.degree_reached,
                                rep.solving_degree,
                                rep.solving_degree_max,
                                rep.steps,
                                rep.max_cols,
                                rep.timed_out,
                                consistent_with_enum
                            );
                            records.push(json!({
                                "p": p, "arm": arm, "a": ca, "b": cb, "group_order": n,
                                "matched_generic": matched.map(|(x, y)| json!([x, y])),
                                "m": m, "B": bdeg, "z": z,
                                "solutions_enumerated": solutions,
                                "inconsistent": rep.inconsistent,
                                "enumeration_agrees": consistent_with_enum,
                                "degree_reached": rep.degree_reached,
                                "solving_degree": rep.solving_degree,
                                "solving_degree_max": rep.solving_degree_max,
                                "max_step_degree": max_step_degree,
                                "steps": rep.steps,
                                "max_rows": rep.max_rows,
                                "max_cols": rep.max_cols,
                                "field_ops": ops,
                                "ms": ms,
                                "timed_out": rep.timed_out,
                            }));
                        }
                    }
                }
            }
        }
    }
    if let Some(path) = json_out {
        let doc = json!({
            "schema": "special-j-degree/v1",
            "date": "2026-12-01",
            "note": "tier-0 correctness observations; no timing or rho claim",
            "records": records,
        });
        std::fs::write(&path, serde_json::to_string_pretty(&doc).unwrap()).expect("write json");
        println!("wrote {path}");
    }
}
