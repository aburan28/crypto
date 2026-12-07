//! smith-control: native port of the Smith pair-type positive control
//! (research/g3_affine_twist_20261121/smith.py + run.py control mode), with a kappa_p test at p > 47.
//!   smith-control verify --control <control.jsonl> [--formula <f_000000.json>] [--vals] [--perturb none|u0|c] [--out <res.json>]
//!   smith-control large --formula <f_000000.json> [--primes 53,59,...] [--curves 6] [--seed 20261204] [--rows <rows.jsonl>] [--out <res.json>]
mod chi;
mod field;
mod json;
mod smith;

use chi::*;
use field::*;
use json::J;
use std::collections::BTreeMap;
use std::fs;

fn arg(args: &[String], name: &str) -> Option<String> {
    args.iter().position(|a| a == name).map(|i| args[i + 1].clone())
}
fn req(args: &[String], name: &str) -> String {
    arg(args, name).unwrap_or_else(|| panic!("missing {name}"))
}
fn flag(args: &[String], name: &str) -> bool {
    args.iter().any(|a| a == name)
}
fn leg(x: i64, p: u64) -> i32 {
    legendre(x, p)
}
fn fnv(h: &mut u64, s: &str) {
    for b in s.bytes() {
        *h ^= b as u64;
        *h = h.wrapping_mul(0x100000001b3);
    }
}

/// 105 pair-type kernels in the python order: key -> (pairs, sigmas)
struct Kernels {
    fm: Formula,
    list: Vec<([(usize, usize); 4], Vec<[usize; 8]>)>,
}
fn kernels(formula: &str) -> Kernels {
    let fm = load_formula(formula);
    let perms = permutations8();
    let tab = sigma_table(&fm.l_subsets, &perms);
    assert_eq!(tab.len(), 105, "expected 105 pair-type kernels");
    let mut list = Vec::new();
    for (key, sigs) in tab {
        let mut pr: Vec<(usize, usize)> = key.iter().filter(|s| s.len() == 2).map(|s| (s[0].min(s[1]), s[0].max(s[1]))).collect();
        pr.sort();
        assert_eq!(pr.len(), 4);
        list.push(([pr[0], pr[1], pr[2], pr[3]], sigs));
    }
    list.sort_by(|a, b| a.0.cmp(&b.0));
    Kernels { fm, list }
}

fn tower_for(p: u64, seed: u64) -> Tower {
    let mut r = Rng(seed);
    let f = random_irreducible_septic(&mut r, p);
    Tower::new(p, &f, &mut r)
}

fn native_val(tw: &Tower, fm: &Formula, u: &[i64], sig: &[usize; 8], rng: &mut Rng) -> Option<i64> {
    let kb = tw.kb();
    let es: Vec<K> = (0..8).map(|i| kb.c(u[sig[i]])).collect();
    let v = eval_formula(tw, fm, &es, Some(rng), 1);
    in_fp(tw, &v)
}

fn syms_json(s: &[Vec<i64>]) -> String {
    format!("[{}]", s.iter().map(|v| format!("[{}]", v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(", "))).collect::<Vec<_>>().join(", "))
}

fn verify(args: &[String]) {
    let data = fs::read_to_string(req(args, "--control")).expect("read control");
    let perturb = arg(args, "--perturb").unwrap_or_else(|| "none".into());
    let do_vals = flag(args, "--vals");
    let ks = if do_vals { Some(kernels(&req(args, "--formula"))) } else { None };
    let started = std::time::Instant::now();
    let (mut rows, mut ok, mut bad) = (0u64, 0u64, 0u64);
    let (mut deg, mut nomap, mut one, mut two) = (0u64, 0u64, 0u64, 0u64);
    let (mut vals_ok, mut vals_bad, mut vals_checked) = (0u64, 0u64, 0u64);
    let mut first_bad: Vec<String> = Vec::new();
    let mut towers: BTreeMap<u64, Tower> = BTreeMap::new();
    let mut vrng = Rng(77);
    for (ln, line) in data.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        rows += 1;
        let r = json::parse(line);
        let p = r.get("p").unwrap().i64();
        let mut u: Vec<i64> = r.get("u").unwrap().arr().iter().map(|x| x.i64()).collect();
        let mut c = r.get("c").unwrap().i64();
        let pr: Vec<(usize, usize)> = r.get("pairs").unwrap().arr().iter().map(|x| (x.arr()[0].i64() as usize, x.arr()[1].i64() as usize)).collect();
        let pairs = [pr[0], pr[1], pr[2], pr[3]];
        let (u_rec, c_rec) = (u.clone(), c);
        match perturb.as_str() {
            "u0" => u[0] = (u[0] + 1) % p,
            "c" => {
                // multiply c by a non-square: scales F by a non-square
                let ns = (2..p).find(|&x| leg(x, p as u64) == -1).unwrap();
                c = c * ns % p;
            }
            _ => {}
        }
        let got = smith::smith_row(&u, c, &pairs, p);
        // recorded
        let rec_deg = r.get("smith").is_some();
        let (match_row, desc) = match (&got, rec_deg) {
            (None, true) => (true, String::from("degenerate_system")),
            (None, false) | (Some(_), true) => (false, format!("native {:?} recorded degenerate={rec_deg}", got.as_ref().map(|g| syms_json(g)))),
            (Some(g), false) => {
                let nm = r.get("n_maps").unwrap().i64() as usize;
                let rs: Vec<Vec<i64>> = r.get("smith_symbols").unwrap().arr().iter().map(|s| s.arr().iter().map(|x| x.i64()).collect()).collect();
                (g.len() == nm && *g == rs, format!("native n_maps {} {} recorded n_maps {nm} {}", g.len(), syms_json(g), syms_json(&rs)))
            }
        };
        match &got {
            None => deg += 1,
            Some(g) if g.is_empty() => nomap += 1,
            Some(g) if g.len() == 1 => one += 1,
            Some(_) => two += 1,
        }
        if match_row {
            ok += 1;
        } else {
            bad += 1;
            if first_bad.len() < 10 {
                first_bad.push(format!("line {} p={p} curve={} pairs={pairs:?}: {desc}", ln + 1, r.get("curve").unwrap().i64()));
            }
        }
        if let (Some(ks), false) = (&ks, rec_deg) {
            let pu = p as u64;
            let tw = towers.entry(pu).or_insert_with(|| tower_for(pu, 0xC0FFEE ^ pu));
            let (_, sigs) = ks.list.iter().find(|(pp, _)| *pp == pairs).expect("pairs not a pair-type kernel");
            let rv = r.get("vals").unwrap().arr()[0].opt_i64();
            let nv = native_val(tw, &ks.fm, &u, &sigs[0], &mut vrng);
            vals_checked += 1;
            if nv == rv {
                vals_ok += 1;
            } else {
                vals_bad += 1;
                if first_bad.len() < 10 {
                    first_bad.push(format!("VALS line {} p={p}: native {nv:?} recorded {rv:?}", ln + 1));
                }
            }
        }
        let _ = (u_rec, c_rec);
    }
    let secs = started.elapsed().as_secs_f64();
    println!("perturb={perturb} rows {rows}  reproduced {ok}  mismatched {bad}  (native: degenerate {deg}, n_maps0 {nomap}, n_maps1 {one}, n_maps2 {two})");
    if do_vals {
        println!("chi_18 vals[0] vs native (sigma = first, base field K7): checked {vals_checked}  equal {vals_ok}  different {vals_bad}");
    }
    for m in &first_bad {
        println!("MISMATCH {m}");
    }
    println!("wall {secs:.2}s");
    if let Some(o) = arg(args, "--out") {
        let js = format!("{{\n  \"perturb\": \"{perturb}\",\n  \"rows\": {rows},\n  \"reproduced\": {ok},\n  \"mismatched\": {bad},\n  \"degenerate\": {deg},\n  \"n_maps0\": {nomap},\n  \"n_maps1\": {one},\n  \"n_maps2\": {two},\n  \"vals_checked\": {vals_checked},\n  \"vals_equal\": {vals_ok},\n  \"vals_different\": {vals_bad},\n  \"wall_seconds\": {secs:.2}\n}}\n");
        fs::write(o, js).unwrap();
    }
    if perturb == "none" {
        let pass = bad == 0 && vals_bad == 0 && rows > 0;
        println!("VERDICT G1 {}", if pass { "PASS" } else { "FAIL" });
        if !pass {
            std::process::exit(1);
        }
    }
}

#[derive(Default, Clone)]
struct Tally {
    kernels: u64,
    degenerate: u64,
    no_map: u64,
    inconsistent: u64,
    g1_fail: u64,
    s_zero: u64,
    agree: u64,
    disagree: u64,
    holds: u64,
    fails: u64,
    first_fail: Option<String>,
    rows: Vec<String>,
}

fn large_prime(p: u64, curves: usize, seed: u64, ks: &Kernels, want_rows: bool) -> Tally {
    let pi = p as i64;
    let mut t = Tally::default();
    let mut crng = Rng(seed.wrapping_add(1_000_003u64.wrapping_mul(p)));
    let mut trng = Rng(seed.wrapping_add(7u64.wrapping_mul(p)));
    let tw = {
        let f = random_irreducible_septic(&mut trng, p);
        Tower::new(p, &f, &mut trng)
    };
    let kappa = leg(-1, p);
    for cur in 0..curves {
        let mut pool: Vec<i64> = (0..pi).collect();
        for i in 0..8 {
            let j = i + crng.below(p - i as u64) as usize;
            pool.swap(i, j);
        }
        let u: Vec<i64> = pool[..8].to_vec();
        let c = 1 + crng.below(p - 1) as i64;
        for (pairs, sigs) in &ks.list {
            t.kernels += 1;
            let sm = match smith::smith_row(&u, c, pairs, pi) {
                None => {
                    t.degenerate += 1;
                    continue;
                }
                Some(g) => g,
            };
            if sm.is_empty() {
                t.no_map += 1;
                continue;
            }
            let set: std::collections::BTreeSet<i64> = sm.iter().flatten().copied().collect();
            let val = native_val(&tw, &ks.fm, &u, &sigs[0], &mut trng);
            if want_rows {
                t.rows.push(format!("{{\"p\": {p}, \"curve\": {cur}, \"u\": {u:?}, \"c\": {c}, \"pairs\": {pairs:?}, \"n_maps\": {}, \"smith_symbols\": {}, \"val\": {}}}", sm.len(), syms_json(&sm), val.map(|v| v.to_string()).unwrap_or("null".into())));
            }
            let val = match val {
                None => {
                    t.g1_fail += 1;
                    continue;
                }
                Some(v) => v,
            };
            if set.len() != 1 {
                t.inconsistent += 1;
                continue;
            }
            if val == 0 {
                t.s_zero += 1;
                continue;
            }
            let s = *set.iter().next().unwrap() as i32;
            let mine = leg(c, p) * leg(val, p);
            if mine == s {
                t.agree += 1;
            } else {
                t.disagree += 1;
            }
            let row_kappa = s * mine;
            if row_kappa == kappa {
                t.holds += 1;
            } else {
                t.fails += 1;
                if t.first_fail.is_none() {
                    t.first_fail = Some(format!("p={p} curve={cur} u={u:?} c={c} pairs={pairs:?} smith={s} leg(c)*leg(val)={mine} val={val} row_kappa={row_kappa} chi_p(-1)={kappa}"));
                }
            }
        }
    }
    t
}

fn large(args: &[String]) {
    let primes: Vec<u64> = arg(args, "--primes").unwrap_or_else(|| "53,59,61,67,71,73,79,83,89,97".into()).split(',').map(|x| x.parse().unwrap()).collect();
    let curves: usize = arg(args, "--curves").map(|x| x.parse().unwrap()).unwrap_or(6);
    let seed: u64 = arg(args, "--seed").map(|x| x.parse().unwrap()).unwrap_or(20261204);
    let ks = kernels(&req(args, "--formula"));
    let want_rows = arg(args, "--rows").is_some();
    let started = std::time::Instant::now();
    let res: std::sync::Mutex<BTreeMap<u64, (Tally, f64)>> = std::sync::Mutex::new(BTreeMap::new());
    std::thread::scope(|sc| {
        for &p in &primes {
            let (ks, res) = (&ks, &res);
            sc.spawn(move || {
                let t0 = std::time::Instant::now();
                let t = large_prime(p, curves, seed, ks, want_rows);
                res.lock().unwrap().insert(p, (t, t0.elapsed().as_secs_f64()));
            });
        }
    });
    let secs = started.elapsed().as_secs_f64();
    let res = res.into_inner().unwrap();
    let mut h = 0xcbf29ce484222325u64;
    let mut all_rows = Vec::new();
    println!("seed {seed}  curves/prime {curves}  kernels/curve 105");
    println!("{:>4} {:>3} {:>7} {:>7} {:>7} {:>5} {:>6} {:>8} {:>5} {:>5} {:>6} {:>6}  kappa_obs  chi_p(-1)  holds/fails", "p", "p%4", "kernels", "degen", "no_map", "incon", "S=0", "compared", "agree", "dis", "g1fail", "secs");
    let (mut th, mut tf) = (0u64, 0u64);
    let mut first: Option<String> = None;
    let mut js = String::from("{\n  \"seed\": ");
    js.push_str(&format!("{seed},\n  \"curves_per_prime\": {curves},\n  \"per_prime\": [\n"));
    let mut jl = Vec::new();
    for (p, (t, s)) in &res {
        let kobs = if t.agree + t.disagree == 0 { "n/a".to_string() } else if t.disagree == 0 { "+1".into() } else if t.agree == 0 { "-1".into() } else { "mixed".into() };
        let kp = leg(-1, *p);
        println!("{:>4} {:>3} {:>7} {:>7} {:>7} {:>5} {:>6} {:>8} {:>5} {:>5} {:>6} {:>6.2}  {:>8}  {:>9}  {}/{}", p, p % 4, t.kernels, t.degenerate, t.no_map, t.inconsistent, t.s_zero, t.agree + t.disagree, t.agree, t.disagree, t.g1_fail, s, kobs, kp, t.holds, t.fails);
        th += t.holds;
        tf += t.fails;
        if first.is_none() {
            first = t.first_fail.clone();
        }
        for r in &t.rows {
            fnv(&mut h, r);
            all_rows.push(r.clone());
        }
        jl.push(format!("    {{\"p\": {p}, \"kernels\": {}, \"degenerate\": {}, \"no_rational_map\": {}, \"smith_inconsistent\": {}, \"g1_fail\": {}, \"s_zero\": {}, \"agree\": {}, \"disagree\": {}, \"kappa_observed\": \"{kobs}\", \"chi_p_minus1\": {kp}, \"holds\": {}, \"fails\": {}, \"seconds\": {s:.2}}}", t.kernels, t.degenerate, t.no_map, t.inconsistent, t.g1_fail, t.s_zero, t.agree, t.disagree, t.holds, t.fails));
    }
    js.push_str(&jl.join(",\n"));
    js.push_str(&format!("\n  ],\n  \"total_holds\": {th},\n  \"total_fails\": {tf},\n  \"wall_seconds\": {secs:.2}\n}}\n"));
    println!("TOTAL kappa_p = chi_p(-1) holds on {th} compared kernels, fails on {tf}");
    match &first {
        Some(m) => println!("FIRST MISMATCH {m}"),
        None => println!("no mismatch"),
    }
    if want_rows {
        println!("rows digest (FNV-1a over {} row lines, prime-ascending): {h:016x}", all_rows.len());
        fs::write(req(args, "--rows"), all_rows.join("\n") + "\n").unwrap();
    }
    println!("wall {secs:.2}s");
    if let Some(o) = arg(args, "--out") {
        fs::write(o, js).unwrap();
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("verify") => verify(&args),
        Some("large") => large(&args),
        _ => {
            eprintln!("usage: smith-control verify --control <control.jsonl> [--formula f] [--vals] [--perturb none|u0|c] | large --formula f [--primes ..] [--curves 6] [--seed 20261204] [--rows file] [--out file]");
            std::process::exit(2);
        }
    }
}

#[allow(dead_code)]
fn _unused(_: &J) {}
