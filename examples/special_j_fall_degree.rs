//! Deficit-profile first-fall degree for prime-field Semaev systems (tier 0).
//!
//! Card `backlog/XP-20261130-special-j-solving-degree`, protocol
//! `PROTOCOL.md` §2: for the generators `G` of the decomposition system and a
//! reduced basis of the ideal, compute for each degree `d`
//!
//! ```text
//!   delta_d = dim(I ∩ F_{<=d}) - dim(< t·f : f in G, deg(t f) <= d >)
//! ```
//!
//! by Gaussian ranks over `F_p`, and report the first-fall (last-deficit)
//! degree `ell_fd`, the largest `d` with `delta_d > 0`.
//!
//! ```text
//! cargo run --release --example special_j_fall_degree -- --p 1009 --m 2 --b 6
//! ```

use crypto_lib::cryptanalysis::f4_fp::{f4, normalise, F4Options, Ordering, Poly};
use crypto_lib::cryptanalysis::semaev_prime_poly::Curve;
use serde_json::json;
use std::collections::BTreeMap;
use std::time::Duration;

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
fn invmod(a: u64, p: u64) -> u64 {
    powmod(a, p - 2, p)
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
fn group_order(p: u64, a: u64, b: u64) -> u64 {
    let mut count: i128 = 1;
    for x in 0..p {
        let x2 = mulmod(x, x, p);
        let rhs = (mulmod(x2, x, p) + mulmod(a % p, x, p) + b % p) % p;
        count += if legendre(rhs, p) == p - 1 { 0 } else { 2 };
    }
    count as u64
}
fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
    let a3 = mulmod(mulmod(a % p, a % p, p), a % p, p);
    let b2 = mulmod(b % p, b % p, p);
    !((mulmod(4, a3, p) + mulmod(27, b2, p)) % p).is_multiple_of(p)
}
fn matched_generics(p: u64, target: u64, k: usize) -> Vec<(u64, u64)> {
    let mut out = Vec::new();
    for a in 1..=80u64 {
        for b in 1..=80u64 {
            if is_nonsingular(p, a, b) && group_order(p, a, b) == target {
                out.push((a, b));
                if out.len() == k {
                    return out;
                }
            }
        }
    }
    out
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

/// All monomials of total degree <= d in n variables, with their index.
fn monomials_le(n: usize, d: u32) -> (Vec<Vec<u32>>, BTreeMap<Vec<u32>, usize>) {
    let mut out = Vec::new();
    let mut cur = vec![0u32; n];
    fn rec(i: usize, left: u32, cur: &mut Vec<u32>, out: &mut Vec<Vec<u32>>) {
        if i + 1 == cur.len() {
            for k in 0..=left {
                cur[i] = k;
                out.push(cur.clone());
            }
            cur[i] = 0;
            return;
        }
        for k in 0..=left {
            cur[i] = k;
            rec(i + 1, left - k, cur, out);
        }
        cur[i] = 0;
    }
    rec(0, d, &mut cur, &mut out);
    let mut map = BTreeMap::new();
    for (i, m) in out.iter().enumerate() {
        map.insert(m.clone(), i);
    }
    (out, map)
}

fn poly_degree(f: &Poly) -> u32 {
    f.iter()
        .map(|(e, _)| e.iter().sum::<u32>())
        .max()
        .unwrap_or(0)
}

/// Rows of `{ t·f : deg(t) <= d - deg(f) }` as sparse vectors over the monomial index.
fn shift_rows(
    polys: &[Poly],
    d: u32,
    n: usize,
    index: &BTreeMap<Vec<u32>, usize>,
    p: u64,
) -> Vec<Vec<(usize, u64)>> {
    let mut rows = Vec::new();
    for f in polys {
        let df = poly_degree(f);
        if df > d {
            continue;
        }
        let (ts, _) = monomials_le(n, d - df);
        for t in &ts {
            let mut row: BTreeMap<usize, u64> = BTreeMap::new();
            for (e, c) in f {
                let mut m = e.clone();
                for (k, &tk) in t.iter().enumerate() {
                    m[k] += tk;
                }
                let idx = index[&m];
                let slot = row.entry(idx).or_insert(0);
                *slot = (*slot + *c) % p;
            }
            rows.push(row.into_iter().filter(|(_, c)| *c != 0).collect());
        }
    }
    rows
}

fn rank_mod(rows: &[Vec<(usize, u64)>], ncols: usize, p: u64) -> usize {
    let mut pivots: Vec<Option<Vec<(usize, u64)>>> = vec![None; ncols];
    let mut rank = 0usize;
    for row in rows {
        let mut map: BTreeMap<usize, u64> = row.iter().cloned().collect();
        loop {
            let lead = map.iter().rev().find(|(_, c)| **c != 0).map(|(i, _)| *i);
            let Some(l) = lead else { break };
            if let Some(pr) = &pivots[l] {
                let pmap: BTreeMap<usize, u64> = pr.iter().cloned().collect();
                let f = map[&l];
                let scale = mulmod(f, invmod(pmap[&l], p), p);
                for (i, c) in &pmap {
                    let e = map.entry(*i).or_insert(0);
                    *e = (*e + p - mulmod(scale, *c, p)) % p;
                }
            } else {
                let inv = invmod(map[&l], p);
                let norm: Vec<(usize, u64)> = map
                    .iter()
                    .filter(|(_, c)| **c != 0)
                    .map(|(i, c)| (*i, mulmod(*c, inv, p)))
                    .collect();
                pivots[l] = Some(norm);
                rank += 1;
                break;
            }
        }
    }
    rank
}

fn deficit_profile(
    generators: &[Poly],
    gb: &[Poly],
    n: usize,
    max_d: u32,
    p: u64,
) -> Vec<(u32, usize, usize, i64)> {
    let mut out = Vec::new();
    for d in 1..=max_d {
        let (_, index) = monomials_le(n, d);
        let ncols = index.len();
        let rows_i = shift_rows(gb, d, n, &index, p);
        let rows_g = shift_rows(generators, d, n, &index, p);
        let ri = rank_mod(&rows_i, ncols, p);
        let rg = rank_mod(&rows_g, ncols, p);
        out.push((d, ri, rg, ri as i64 - rg as i64));
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let get = |name: &str| -> Option<String> {
        args.iter()
            .position(|a| a == name)
            .map(|i| args[i + 1].clone())
    };
    let p: u64 = get("--p").map(|v| v.parse().unwrap()).unwrap_or(1009);
    let m: usize = get("--m").map(|v| v.parse().unwrap()).unwrap_or(2);
    let bdeg: u64 = get("--b").map(|v| v.parse().unwrap()).unwrap_or(6);
    let zs: Vec<u64> = get("--z")
        .map(|v| v.split(',').filter_map(|s| s.parse().ok()).collect())
        .unwrap_or_else(|| vec![1]);
    let mut records = Vec::new();
    let k: usize = get("--matches").map(|v| v.parse().unwrap()).unwrap_or(1);
    let special = [("j=0", 0u64, 1u64), ("j=1728", 1u64, 0u64)];
    for &(label, a, b) in &special {
        let n_order = group_order(p, a, b);
        let generics = matched_generics(p, n_order, k);
        let mut arms: Vec<(String, u64, u64)> = vec![(label.to_string(), a, b)];
        for (i, (ga, gb)) in generics.iter().enumerate() {
            arms.push((format!("generic{i}(matched N)"), *ga, *gb));
        }
        for (arm, ca, cb) in arms {
            let arm = arm.as_str();
            let curve = Curve::new(p, ca, cb);
            for &z in &zs {
                let mut gens: Vec<Poly> = Vec::new();
                gens.push(normalise(&semaev_terms(&curve, m, z), p, Ordering::Grevlex));
                for v in 0..m {
                    let mem = membership_terms(v, bdeg, p, m);
                    gens.push(normalise(&mem, p, Ordering::Grevlex));
                }
                let max_degree = bdeg as u32 + 12;
                let opts = F4Options::new(Ordering::Grevlex, max_degree)
                    .with_budget(Duration::from_secs(120));
                let rep = f4(&gens, m, p, &opts);
                if rep.timed_out {
                    println!("p={p} {arm} m={m} B={bdeg} z={z}: F4 timed out; skipped");
                    continue;
                }
                let profile = deficit_profile(&gens, &rep.basis, m, max_degree, p);
                let ell_fd = profile
                    .iter()
                    .rev()
                    .find(|(_, _, _, d)| *d > 0)
                    .map(|(d, _, _, _)| *d)
                    .unwrap_or(0);
                let peak = profile.iter().map(|(_, _, _, d)| *d).max().unwrap_or(0);
                println!(
                    "p={p} {arm:18} m={m} B={bdeg:2} z={z}: N={n_order} D={} ell_fd={ell_fd} peak_deficit={peak}",
                    rep.solving_degree_max
                );
                records.push(json!({
                    "p": p, "arm": arm, "a": ca, "b": cb, "group_order": n_order,
                    "m": m, "B": bdeg, "z": z,
                    "solving_degree": rep.solving_degree, "solving_degree_max": rep.solving_degree_max,
                    "ell_fd": ell_fd, "peak_deficit": peak,
                    "profile": profile.iter().map(|(d, ri, rg, delta)| json!({"d": d, "rank_ideal": ri, "rank_gen": rg, "delta": delta})).collect::<Vec<_>>(),
                }));
            }
        }
    }
    if let Some(path) = get("--json") {
        let doc =
            json!({"schema": "special-j-fall-degree/v1", "date": "2026-12-01", "records": records});
        std::fs::write(&path, serde_json::to_string_pretty(&doc).unwrap()).unwrap();
        println!("wrote {path}");
    }
}
