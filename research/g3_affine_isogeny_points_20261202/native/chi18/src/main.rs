//! chi18: native evaluator of the chi_18 twist label of affine-type (2,2,2) codomains.
//!
//! Port of research/g3_affine_twist_20261121/fpeval.py and the main arm of run.py. Group-level,
//! toy size, no dependencies. Subcommands:
//!   chi18 g1 --data <main.jsonl> --formula <f_001000.json> --out <result.json>
//!       G1: every recorded `val` equals the native value; G2: value lies in F_p; G4: the value is
//!       invariant under new fourth-root choices, zeta8 power 3 and another sigma; plus the native
//!       label counts against the recorded ones.
mod census;
mod field;
mod json;

use field::*;
use json::J;
use std::collections::BTreeMap;
use std::fs;

pub struct Formula {
    pub pairs: Vec<(usize, usize)>,
    pub factors: Vec<Vec<(usize, Vec<u8>)>>, // factor -> terms (zeta8 power, exponent vector)
    pub l_subsets: Vec<Vec<usize>>,
}

pub fn load_formula(path: &str) -> Formula {
    let j = json::parse(&fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}")));
    let pairs = j
        .get("pairs")
        .unwrap()
        .arr()
        .iter()
        .map(|x| (x.arr()[0].i64() as usize, x.arr()[1].i64() as usize))
        .collect();
    let factors = j
        .get("formula")
        .unwrap()
        .arr()
        .iter()
        .map(|fp| {
            fp.get("terms")
                .unwrap()
                .arr()
                .iter()
                .map(|t| {
                    let k = t.arr()[0].i64() as usize;
                    let v = t.arr()[1].arr().iter().map(|e| e.i64() as u8).collect();
                    (k, v)
                })
                .collect()
        })
        .collect();
    let l_subsets = j
        .get("report")
        .unwrap()
        .get("L_subsets")
        .unwrap()
        .arr()
        .iter()
        .map(|s| s.arr().iter().map(|x| x.i64() as usize).collect())
        .collect();
    Formula { pairs, factors, l_subsets }
}

/// S(rho) with rho_ij a fourth root of e_j - e_i (optionally multiplied by a random power of i).
pub fn eval_formula(t: &Tower, fm: &Formula, es: &[K], rng: Option<&mut Rng>, z8pow: u32) -> K4E {
    let k4 = &t.k4;
    let mut ipows = vec![k4.one()];
    for _ in 0..3 {
        let l = ipows.last().unwrap().clone();
        ipows.push(k4.mul(&l, &t.i4));
    }
    let mut rng = rng;
    let mut rho: Vec<K4E> = Vec::new();
    for &(i, j) in &fm.pairs {
        let d = t.kb().sub(&es[j], &es[i]);
        let mut r = t.fourth_root(&d);
        if let Some(g) = rng.as_deref_mut() {
            r = k4.mul(&r, &ipows[g.below(4) as usize]);
        }
        rho.push(r);
    }
    let z = k4.pow(&t.z8, z8pow as u128);
    let mut zp = vec![k4.one()];
    for _ in 0..7 {
        let l = zp.last().unwrap().clone();
        zp.push(k4.mul(&l, &z));
    }
    let sq: Vec<K4E> = rho.iter().map(|r| k4.mul(r, r)).collect();
    let mut tot = k4.one();
    for factor in &fm.factors {
        let mut acc = k4.zero();
        for (k, v) in factor {
            let mut term = zp[*k].clone();
            for (idx, e) in v.iter().enumerate() {
                if *e == 1 {
                    term = k4.mul(&term, &rho[idx]);
                } else if *e == 2 {
                    term = k4.mul(&term, &sq[idx]);
                }
            }
            acc = k4.add(&acc, &term);
        }
        tot = k4.mul(&tot, &acc);
    }
    tot
}

/// If v (in K4) lies in F_p, its integer value.
pub fn in_fp(t: &Tower, v: &K4E) -> Option<i64> {
    let kb = t.kb();
    let ((a0, a1), (b0, b1)) = v;
    if kb.is_zero(a1) && kb.is_zero(b0) && kb.is_zero(b1) && a0[1..].iter().all(|x| *x == 0) {
        Some(a0[0] as i64)
    } else {
        None
    }
}

// ---------------------------------------------------------------- relabelling

fn normset(s: &[usize]) -> Vec<usize> {
    let mut a: Vec<usize> = s.to_vec();
    a.sort();
    let mut c: Vec<usize> = (0..8).filter(|x| !a.contains(x)).collect();
    c.sort();
    if (a.len(), &a) <= (c.len(), &c) {
        a
    } else {
        c
    }
}

fn lag_key(subsets: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut v: Vec<Vec<usize>> = subsets.iter().map(|s| normset(s)).collect();
    v.sort();
    v.dedup();
    v
}

/// All permutations of 0..8 in lexicographic order (as itertools.permutations).
fn permutations8() -> Vec<[usize; 8]> {
    let mut out = Vec::with_capacity(40320);
    let mut a = [0usize, 1, 2, 3, 4, 5, 6, 7];
    loop {
        out.push(a);
        // next lexicographic permutation
        let mut i = 6isize;
        while i >= 0 && a[i as usize] >= a[i as usize + 1] {
            i -= 1;
        }
        if i < 0 {
            break;
        }
        let mut j = 7usize;
        while a[j] <= a[i as usize] {
            j -= 1;
        }
        a.swap(i as usize, j);
        a[(i as usize + 1)..].reverse();
    }
    out
}

/// sigma table: lag_key(sigma(L*)) -> sigmas in lexicographic order.
fn sigma_table(l: &[Vec<usize>], perms: &[[usize; 8]]) -> BTreeMap<Vec<Vec<usize>>, Vec<[usize; 8]>> {
    let mut tab: BTreeMap<Vec<Vec<usize>>, Vec<[usize; 8]>> = BTreeMap::new();
    for sig in perms {
        let img: Vec<Vec<usize>> = l.iter().map(|s| s.iter().map(|&i| sig[i]).collect()).collect();
        tab.entry(lag_key(&img)).or_default().push(*sig);
    }
    tab
}

// ---------------------------------------------------------------- driver

fn arg(args: &[String], name: &str) -> String {
    let i = args.iter().position(|a| a == name).unwrap_or_else(|| panic!("missing {name}"));
    args[i + 1].clone()
}

fn wilson(k: u64, n: u64) -> (f64, f64) {
    if n == 0 {
        return (f64::NAN, f64::NAN);
    }
    let z = 1.959963984540054f64;
    let nf = n as f64;
    let ph = k as f64 / nf;
    let den = 1.0 + z * z / nf;
    let c = (ph + z * z / (2.0 * nf)) / den;
    let h = z * ((ph * (1.0 - ph) / nf + z * z / (4.0 * nf * nf)).sqrt()) / den;
    (c - h, c + h)
}

fn g1(args: &[String]) {
    let data = fs::read_to_string(arg(args, "--data")).expect("read data");
    let fm = load_formula(&arg(args, "--formula"));
    let out_path = arg(args, "--out");
    let perms = permutations8();
    let tab = sigma_table(&fm.l_subsets, &perms);
    assert!(tab.len() == 30, "expected 30 Lagrangians of this type, got {}", tab.len());

    let mut evals = 0u64;
    let mut match_val = 0u64;
    let mut mismatch: Vec<String> = Vec::new();
    let mut not_fp = 0u64;
    let mut inv_roots = 0u64;
    let mut inv_zeta = 0u64;
    let mut inv_sigma = 0u64;
    let mut inv_total = 0u64;
    // labels from the first eval of each row, native and recorded
    let mut per_p: BTreeMap<u64, [u64; 3]> = BTreeMap::new(); // jac, twist, degenerate
    let mut label_mismatch = 0u64;
    let mut rows = 0u64;
    let started = std::time::Instant::now();

    for (ln, line) in data.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let row = json::parse(line);
        if let Some(J::Str(a)) = row.get("arm") {
            if a != "main" {
                continue;
            }
        }
        rows += 1;
        let p = row.get("p").unwrap().i64() as u64;
        let f: Vec<i64> = row.get("f").unwrap().arr().iter().map(|x| x.i64()).collect();
        let key: Vec<Vec<usize>> = {
            let mut v: Vec<Vec<usize>> = row
                .get("L_subsets")
                .unwrap()
                .arr()
                .iter()
                .map(|s| s.arr().iter().map(|x| x.i64() as usize).collect())
                .collect();
            v.sort();
            v
        };
        let sigs = tab.get(&key).unwrap_or_else(|| panic!("row {ln}: key not in sigma table"));
        let mut rng = Rng(104729u64.wrapping_mul(p).wrapping_add(3).wrapping_add(7919 * ln as u64));
        let tw = Tower::new(p, &f, &mut rng);
        let kb = tw.kb();
        let mut z = kb.zero();
        z[1] = 1;
        let mut roots = vec![z];
        for _ in 0..6 {
            let l = *roots.last().unwrap();
            roots.push(kb.pow(&l, p as u128));
        }
        let first_eval_done = &mut false;
        let mut row_label_native = None;
        for ev in row.get("evals").unwrap().arr() {
            let t = ev.get("t").unwrap().i64();
            let c = ev.get("c").unwrap().i64();
            let rec = ev.get("val").unwrap().opt_i64();
            let mut us: Vec<K> = roots.iter().map(|r| kb.inv(&kb.sub(r, &kb.c(t)))).collect();
            us.push(kb.zero());
            let sig = sigs[0];
            let es: Vec<K> = (0..8).map(|i| us[sig[i]]).collect();
            let v = eval_formula(&tw, &fm, &es, Some(&mut rng), 1);
            let x = in_fp(&tw, &v);
            evals += 1;
            if x.is_none() {
                not_fp += 1;
            }
            if x == rec {
                match_val += 1;
            } else if mismatch.len() < 20 {
                mismatch.push(format!("row {ln} t={t}: native {x:?} recorded {rec:?}"));
            }
            // G4: new root choices, zeta8^3, another sigma
            let v2 = eval_formula(&tw, &fm, &es, Some(&mut rng), 1);
            let v3 = eval_formula(&tw, &fm, &es, Some(&mut rng), 3);
            let sig2 = sigs[rng.below(sigs.len() as u64) as usize];
            let es2: Vec<K> = (0..8).map(|i| us[sig2[i]]).collect();
            let v4 = eval_formula(&tw, &fm, &es2, Some(&mut rng), 1);
            inv_total += 1;
            inv_roots += (v2 == v) as u64;
            inv_zeta += (v3 == v) as u64;
            inv_sigma += (v4 == v) as u64;
            if !*first_eval_done {
                *first_eval_done = true;
                if let Some(xv) = x {
                    let e = per_p.entry(p).or_insert([0, 0, 0]);
                    if xv == 0 {
                        e[2] += 1;
                        row_label_native = Some(0i32);
                    } else {
                        let s = legendre(-1, p) * legendre(c, p) * legendre(xv, p);
                        if s == 1 {
                            e[0] += 1;
                        } else {
                            e[1] += 1;
                        }
                        row_label_native = Some(s);
                    }
                }
            }
        }
        // recorded label for the first eval, with kappa_p = chi_p(-1) (the earlier study's calibration)
        let e0 = &row.get("evals").unwrap().arr()[0];
        let rv = e0.get("val").unwrap().opt_i64();
        let rc = e0.get("c").unwrap().i64();
        let rec_label = match rv {
            None => None,
            Some(0) => Some(0i32),
            Some(v) => Some(legendre(-1, p) * legendre(rc, p) * legendre(v, p)),
        };
        if rec_label != row_label_native {
            label_mismatch += 1;
        }
    }
    let secs = started.elapsed().as_secs_f64();
    let pass_g1 = match_val == evals && evals > 0;
    let pass_g4 = inv_roots == inv_total && inv_zeta == inv_total && inv_sigma == inv_total;
    println!("rows {rows}  evals {evals}  G1 matches {match_val}/{evals}  not_in_Fp {not_fp}");
    println!("G4 invariance: roots {inv_roots}/{inv_total}  zeta8^3 {inv_zeta}/{inv_total}  sigma {inv_sigma}/{inv_total}");
    println!("label mismatches vs recorded-value labels: {label_mismatch}");
    let (mut jt, mut tt, mut dt) = (0u64, 0u64, 0u64);
    for (p, c) in &per_p {
        let n = c[0] + c[1];
        let (lo, hi) = wilson(c[0], n);
        println!("p={p:<4} jac {:<4} twist {:<4} degenerate {:<3} r {:.4} wilson95 [{:.3}, {:.3}]", c[0], c[1], c[2], c[0] as f64 / n.max(1) as f64, lo, hi);
        jt += c[0];
        tt += c[1];
        dt += c[2];
    }
    let (lo, hi) = wilson(jt, jt + tt);
    println!("total jac {jt} twist {tt} degenerate {dt} r {:.4} wilson95 [{lo:.3}, {hi:.3}]  ({secs:.1}s)", jt as f64 / (jt + tt).max(1) as f64);
    for m in &mismatch {
        println!("MISMATCH {m}");
    }
    let mut js = String::new();
    js.push_str("{\n");
    js.push_str(&format!("  \"rows\": {rows},\n  \"evals\": {evals},\n  \"g1_match\": {match_val},\n  \"g1_pass\": {pass_g1},\n"));
    js.push_str(&format!("  \"not_in_fp\": {not_fp},\n  \"g4_total\": {inv_total},\n  \"g4_roots\": {inv_roots},\n  \"g4_zeta8_pow3\": {inv_zeta},\n  \"g4_sigma\": {inv_sigma},\n  \"g4_pass\": {pass_g4},\n"));
    js.push_str(&format!("  \"label_mismatch\": {label_mismatch},\n  \"jac\": {jt},\n  \"twist\": {tt},\n  \"degenerate\": {dt},\n  \"wall_seconds\": {secs:.2},\n  \"mismatches\": ["));
    js.push_str(&mismatch.iter().map(|m| format!("\"{m}\"")).collect::<Vec<_>>().join(", "));
    js.push_str("]\n}\n");
    fs::write(&out_path, js).expect("write out");
    println!("VERDICT G1 {}  G4 {}", if pass_g1 { "PASS" } else { "FAIL" }, if pass_g4 { "PASS" } else { "FAIL" });
    if !(pass_g1 && pass_g4) {
        std::process::exit(1);
    }
}


// ---------------------------------------------------------------- counting gate and census

/// G5: the native counter reproduces the recorded nJ and charpoly entries of every recorded curve.
fn count_check(args: &[String]) {
    let data = fs::read_to_string(arg(args, "--data")).expect("read data");
    let mut seen: BTreeMap<(u64, Vec<i64>), (i64, Vec<i64>)> = BTreeMap::new();
    for line in data.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let row = json::parse(line);
        if let Some(J::Str(a)) = row.get("arm") {
            if a != "main" {
                continue;
            }
        }
        let p = row.get("p").unwrap().i64() as u64;
        let f: Vec<i64> = row.get("f").unwrap().arr().iter().map(|x| x.i64()).collect();
        let nj = row.get("nJ").unwrap().i64();
        let pp: Vec<i64> = row.get("P").unwrap().arr().iter().map(|x| x.i64()).collect();
        seen.insert((p, f), (nj, pp));
    }
    let (mut ok, mut bad, mut irreducible_ok) = (0, 0, 0);
    for ((p, f), (nj, pp)) in &seen {
        let n = [census::count_k1(f, *p) as i128, census::count_k2(f, *p) as i128, census::count_k3(f, *p) as i128];
        let cp = census::charpoly(*p as i128, n);
        let good = cp.integral && cp.weil_ok && cp.order == *nj as i128 && cp.e1 == -(pp[5] as i128) && cp.e2 == pp[4] as i128 && cp.e3 == -(pp[3] as i128);
        if census::is_irreducible_septic(f, *p) {
            irreducible_ok += 1;
        }
        if good {
            ok += 1;
        } else {
            bad += 1;
            println!("COUNT MISMATCH p={p} f={f:?}: native order {} recorded {nj}", cp.order);
        }
    }
    println!("G5 count-check: {} distinct curves, native counts reproduce recorded nJ and charpoly on {ok}, mismatches {bad}; recorded septics passing the native irreducibility test {irreducible_ok}", seen.len());
    if bad > 0 || irreducible_ok != seen.len() {
        std::process::exit(1);
    }
}

fn census_cmd(args: &[String]) {
    let fm = load_formula(&arg(args, "--formula"));
    let primes: Vec<u64> = arg(args, "--primes").split(',').map(|x| x.parse().unwrap()).collect();
    let curves: usize = arg(args, "--curves").parse().unwrap();
    let seed: u64 = arg(args, "--seed").parse().unwrap();
    let out = arg(args, "--out");
    let perms = permutations8();
    let tab = sigma_table(&fm.l_subsets, &perms);
    let perm = [1usize, 2, 3, 4, 5, 6, 0, 7];
    let mut stab: Vec<Vec<Vec<usize>>> = tab
        .keys()
        .filter(|k| {
            let img: Vec<Vec<usize>> = k.iter().map(|s| s.iter().map(|&i| perm[i]).collect()).collect();
            lag_key(&img) == **k
        })
        .cloned()
        .collect();
    stab.sort();
    assert!(stab.len() == 2, "expected 2 Frobenius-stable affine Lagrangians, got {}", stab.len());
    let started = std::time::Instant::now();
    let lines: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|sc| {
        for &p in &primes {
            let fm = &fm;
            let tab = &tab;
            let stab = &stab;
            let lines = &lines;
            sc.spawn(move || {
                let mut grng = Rng(seed.wrapping_add(1_000_003u64.wrapping_mul(p)));
                let mut got = 0usize;
                let mut draws = 0usize;
                while got < curves {
                    let f = census::random_irreducible_septic(&mut grng, p);
                    draws += 1;
                    let n = [census::count_k1(&f, p) as i128, census::count_k2(&f, p) as i128, census::count_k3(&f, p) as i128];
                    let cp = census::charpoly(p as i128, n);
                    assert!(cp.integral && cp.weil_ok, "charpoly gate failed p={p} f={f:?}");
                    if !census::is_prime(cp.order) {
                        continue;
                    }
                    got += 1;
                    let mut trng = Rng(seed.wrapping_add(7u64.wrapping_mul(p)).wrapping_add(got as u64 * 1_000_000_007));
                    let tw = Tower::new(p, &f, &mut trng);
                    let kb = tw.kb();
                    let mut z = kb.zero();
                    z[1] = 1;
                    let mut roots = vec![z];
                    for _ in 0..6 {
                        let l = *roots.last().unwrap();
                        roots.push(kb.pow(&l, p as u128));
                    }
                    let t = trng.below(p) as i64;
                    let c = (f.iter().rev().fold(0i128, |a, co| (a * t as i128 + *co as i128) % p as i128)) as i64;
                    let mut us: Vec<K> = roots.iter().map(|r| kb.inv(&kb.sub(r, &kb.c(t)))).collect();
                    us.push(kb.zero());
                    let mut ks = Vec::new();
                    for (li, key) in stab.iter().enumerate() {
                        let sig = tab[key][0];
                        let es: Vec<K> = (0..8).map(|i| us[sig[i]]).collect();
                        let v = eval_formula(&tw, fm, &es, Some(&mut trng), 1);
                        let x = in_fp(&tw, &v);
                        // A/A on every curve: a second evaluation with new root choices
                        let v2 = eval_formula(&tw, fm, &es, Some(&mut trng), 1);
                        let aa = v2 == v;
                        let label = match x {
                            None => "none".to_string(),
                            Some(0) => "degenerate".to_string(),
                            Some(xv) => if legendre(-1, p) * legendre(c, p) * legendre(xv, p) == 1 { "jac".into() } else { "twist".into() },
                        };
                        ks.push(format!("{{\"L\": {li}, \"val\": {}, \"aa\": {aa}, \"label\": \"{label}\"}}", x.map(|v| v.to_string()).unwrap_or("null".into())));
                    }
                    let fs = f.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(", ");
                    let line = format!(
                        "{{\"p\": {p}, \"curve\": {got}, \"draw\": {draws}, \"f\": [{fs}], \"N\": [{}, {}, {}], \"nJ\": {}, \"t\": {t}, \"c\": {c}, \"kernels\": [{}]}}",
                        n[0], n[1], n[2], cp.order, ks.join(", ")
                    );
                    lines.lock().unwrap().push(line);
                    eprintln!("p={p} curve {got}/{curves} (draws {draws})");
                }
            });
        }
    });
    let mut v = lines.into_inner().unwrap();
    v.sort();
    fs::write(&out, v.join("\n") + "\n").expect("write census");
    println!("census wrote {} rows to {out} in {:.1}s", v.len(), started.elapsed().as_secs_f64());
}


// ---------------------------------------------------------------- analysis of census files

#[derive(Default, Clone)]
struct Tally {
    curves: u64,
    jac: u64,
    twist: u64,
    degenerate: u64,
    none: u64,
    aa_fail: u64,
    at_least_one: u64,
    both_nondeg: u64,
    agree: u64, // both kernels non-degenerate and equal labels (kappa-independent)
    flip_jac: u64, // codomain jac count under kappa = +1
    flip_twist: u64,
    flip_at_least_one: u64,
}

fn read_census(path: &str) -> BTreeMap<u64, Tally> {
    let data = fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    let mut by_p: BTreeMap<u64, Tally> = BTreeMap::new();
    for line in data.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let row = json::parse(line);
        let p = row.get("p").unwrap().i64() as u64;
        let tl = by_p.entry(p).or_default();
        tl.curves += 1;
        let flip = legendre(-1, p) == -1; // kappa = +1 flips every non-degenerate label when chi_p(-1) = -1
        let mut labs: Vec<&str> = Vec::new();
        let mut flabs: Vec<&str> = Vec::new();
        for k in row.get("kernels").unwrap().arr() {
            let l = match k.get("label").unwrap() {
                J::Str(s) => s.as_str(),
                _ => "none",
            };
            if let Some(J::Bool(false)) = k.get("aa") {
                tl.aa_fail += 1;
            }
            let fl = if flip && l == "jac" { "twist" } else if flip && l == "twist" { "jac" } else { l };
            labs.push(l);
            flabs.push(fl);
            match l {
                "jac" => tl.jac += 1,
                "twist" => tl.twist += 1,
                "degenerate" => tl.degenerate += 1,
                _ => tl.none += 1,
            }
            match fl {
                "jac" => tl.flip_jac += 1,
                "twist" => tl.flip_twist += 1,
                _ => {}
            }
        }
        if labs.iter().any(|l| *l == "jac") {
            tl.at_least_one += 1;
        }
        if flabs.iter().any(|l| *l == "jac") {
            tl.flip_at_least_one += 1;
        }
        let nd: Vec<&&str> = labs.iter().filter(|l| **l == "jac" || **l == "twist").collect();
        if nd.len() == 2 {
            tl.both_nondeg += 1;
            if nd[0] == nd[1] {
                tl.agree += 1;
            }
        }
    }
    by_p
}

fn pooled(m: &BTreeMap<u64, Tally>) -> Tally {
    let mut t = Tally::default();
    for v in m.values() {
        t.curves += v.curves;
        t.jac += v.jac;
        t.twist += v.twist;
        t.degenerate += v.degenerate;
        t.none += v.none;
        t.aa_fail += v.aa_fail;
        t.at_least_one += v.at_least_one;
        t.both_nondeg += v.both_nondeg;
        t.agree += v.agree;
        t.flip_jac += v.flip_jac;
        t.flip_twist += v.flip_twist;
        t.flip_at_least_one += v.flip_at_least_one;
    }
    t
}

fn analyze(args: &[String]) {
    let main = read_census(&arg(args, "--main"));
    let out_path = arg(args, "--out");
    let aa = args.iter().position(|a| a == "--aa").map(|i| read_census(&args[i + 1]));
    let mut js = String::from("{\n");
    println!("{:<5} {:>6} | kappa=chi_p(-1): {:>4} {:>5} {:>4} r [wilson95]        | kappa=+1 r        | at-least-one both {:>4} | agree/both", "p", "curves", "jac", "twist", "deg", "");
    let mut per = Vec::new();
    for (p, t) in &main {
        let n = t.jac + t.twist;
        let (lo, hi) = wilson(t.jac, n);
        let nf = t.flip_jac + t.flip_twist;
        println!("{p:<5} {:>6} | {:>20} {:>5} {:>4} {:.3} [{lo:.3}, {hi:.3}] | {:.3}            | {:>3}/{:<3} {:.3}      | {}/{}", t.curves, t.jac, t.twist, t.degenerate, t.jac as f64 / n.max(1) as f64, t.flip_jac as f64 / nf.max(1) as f64, t.at_least_one, t.curves, t.at_least_one as f64 / t.curves as f64, t.agree, t.both_nondeg);
        per.push(format!("{{\"p\": {p}, \"curves\": {}, \"jac\": {}, \"twist\": {}, \"degenerate\": {}, \"at_least_one\": {}, \"agree\": {}, \"both_nondegenerate\": {}, \"flip_jac\": {}, \"flip_twist\": {}, \"flip_at_least_one\": {}}}", t.curves, t.jac, t.twist, t.degenerate, t.at_least_one, t.agree, t.both_nondeg, t.flip_jac, t.flip_twist, t.flip_at_least_one));
    }
    let t = pooled(&main);
    let n = t.jac + t.twist;
    let (lo, hi) = wilson(t.jac, n);
    let (alo, ahi) = wilson(t.at_least_one, t.curves);
    let (flo, fhi) = wilson(t.flip_at_least_one, t.curves);
    let (glo, ghi) = wilson(t.agree, t.both_nondeg);
    let r = t.jac as f64 / n.max(1) as f64;
    let expected_agree = r * r + (1.0 - r) * (1.0 - r);
    println!("POOLED curves {} jac {} twist {} degenerate {} none {} aa_fail {}", t.curves, t.jac, t.twist, t.degenerate, t.none, t.aa_fail);
    println!("POOLED r (kappa=chi_p(-1)) {:.4} [{lo:.3}, {hi:.3}]", r);
    println!("POOLED at-least-one-usable (kappa=chi_p(-1)) {}/{} = {:.4} [{alo:.3}, {ahi:.3}]; (kappa=+1) {}/{} = {:.4} [{flo:.3}, {fhi:.3}]", t.at_least_one, t.curves, t.at_least_one as f64 / t.curves as f64, t.flip_at_least_one, t.curves, t.flip_at_least_one as f64 / t.curves as f64);
    println!("POOLED agreement (kappa-independent) {}/{} = {:.4} [{glo:.3}, {ghi:.3}]; independence predicts {:.4}", t.agree, t.both_nondeg, t.agree as f64 / t.both_nondeg.max(1) as f64, expected_agree);
    // verdicts per the frozen protocol
    let valid = t.none == 0 && t.aa_fail == 0;
    let overlaps = |a: (f64, f64), b: (f64, f64)| a.0 <= b.1 && b.0 <= a.1;
    let persists = overlaps((alo, ahi), (0.727, 0.786)) && glo <= expected_agree && expected_agree <= ghi;
    println!("VALID (no none label, every A/A true): {valid}");
    println!("COVERAGE PERSISTS (at-least-one interval overlaps [0.727, 0.786] under kappa=chi_p(-1) and agreement consistent with independence): {persists}");
    let mut aa_ok = None;
    if let Some(a) = &aa {
        let shared: Vec<u64> = a.keys().filter(|p| main.contains_key(p)).cloned().collect();
        let mut tm = Tally::default();
        let mut ta = Tally::default();
        for p in &shared {
            tm.jac += main[p].jac;
            tm.twist += main[p].twist;
            ta.jac += a[p].jac;
            ta.twist += a[p].twist;
        }
        let wm = wilson(tm.jac, tm.jac + tm.twist);
        let wa = wilson(ta.jac, ta.jac + ta.twist);
        let ok = overlaps(wm, wa);
        println!("A/A at p in {shared:?}: main r {:.3} [{:.3}, {:.3}] vs aa r {:.3} [{:.3}, {:.3}] overlap {ok}", tm.jac as f64 / (tm.jac + tm.twist).max(1) as f64, wm.0, wm.1, ta.jac as f64 / (ta.jac + ta.twist).max(1) as f64, wa.0, wa.1);
        aa_ok = Some(ok);
    }
    js.push_str(&format!("  \"per_prime\": [{}],\n", per.join(", ")));
    js.push_str(&format!("  \"pooled\": {{\"curves\": {}, \"jac\": {}, \"twist\": {}, \"degenerate\": {}, \"r\": {:.4}, \"r_wilson95\": [{lo:.4}, {hi:.4}], \"at_least_one\": {}, \"at_least_one_wilson95\": [{alo:.4}, {ahi:.4}], \"flip_at_least_one\": {}, \"flip_at_least_one_wilson95\": [{flo:.4}, {fhi:.4}], \"agree\": {}, \"both_nondegenerate\": {}, \"agree_wilson95\": [{glo:.4}, {ghi:.4}], \"independence_predicts_agree\": {:.4}}},\n", t.curves, t.jac, t.twist, t.degenerate, r, t.at_least_one, t.flip_at_least_one, t.agree, t.both_nondeg, expected_agree));
    js.push_str(&format!("  \"valid\": {valid},\n  \"aa_overlap\": {},\n  \"coverage_persists\": {persists}\n}}\n", aa_ok.map(|b| b.to_string()).unwrap_or("null".into())));
    fs::write(&out_path, js).expect("write analysis");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tower_fourth_roots_and_sqrt() {
        let p = 17u64;
        let f = [6i64, 12, 4, 13, 12, 16, 10, 1];
        let mut rng = Rng(1);
        let t = Tower::new(p, &f, &mut rng);
        for _ in 0..20 {
            let mut d = [0u64; D];
            for x in d.iter_mut() {
                *x = rng.below(p);
            }
            if t.kb().is_zero(&d) {
                continue;
            }
            let r = t.fourth_root(&d);
            let r2 = t.k4.mul(&r, &r);
            assert!(t.k4.mul(&r2, &r2) == t.emb_k4(&d));
        }
        // z8 is a primitive 8th root of unity: z8^4 = -1
        let z4 = t.k4.pow(&t.z8, 4);
        assert!(z4 == t.emb_k4(&t.kb().c(-1)));
    }

    #[test]
    fn permutations_count_and_order() {
        let p = permutations8();
        assert_eq!(p.len(), 40320);
        assert_eq!(p[0], [0, 1, 2, 3, 4, 5, 6, 7]);
        assert_eq!(p[1], [0, 1, 2, 3, 4, 5, 7, 6]);
        assert_eq!(p[40319], [7, 6, 5, 4, 3, 2, 1, 0]);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("g1") => g1(&args),
        Some("count-check") => count_check(&args),
        Some("census") => census_cmd(&args),
        Some("analyze") => analyze(&args),
        _ => {
            eprintln!("usage: chi18 g1 --data <main.jsonl> --formula <f_001000.json> --out <result.json>");
            std::process::exit(2);
        }
    }
}
