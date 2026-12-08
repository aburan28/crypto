//! sl-replay-ncu: analysis of the NC-U coincidence excess (NC_U_PREREG.md is the frozen plan).
//! Reuses the unmodified sl-replay modules (field, json, rng, sha256, spec) through #[path].
//!
//!   sl-replay-ncu scan    <repo_root> <out_dir> <seed>
//!   sl-replay-ncu analyze <repo_root> <sl_out_dir> <out_dir> [<scanA.jsonl> <scanB.jsonl>]
//!   sl-replay-ncu null    <repo_root> <sl_out_dir> <out_dir> <reps>

#[path = "../../sl-replay/src/field.rs"]
#[allow(dead_code)]
mod field;
#[path = "../../sl-replay/src/json.rs"]
#[allow(dead_code)]
mod json;
#[path = "../../sl-replay/src/rng.rs"]
#[allow(dead_code)]
mod rng;
#[path = "../../sl-replay/src/sha256.rs"]
#[allow(dead_code)]
mod sha256;
#[path = "../../sl-replay/src/spec.rs"]
#[allow(dead_code)]
mod spec;

use field::*;
use rng::*;
use sha256::sha256_hex;
use spec::*;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

const STUDY: &str = "research/g3_affine_isogeny_points_20261202";
const OLD: &str = "research/g3_affine_twist_20261121";
const OBSERVED_X: usize = 75;

const PINS: [(&str, &str); 5] = [
    ("data/census_main.jsonl", "6724d34b6104fb0abe2ea362cdd6c7d05c4a0f8b5c586213584cf47c7e689584"),
    ("data/census_aa.jsonl", "020fe39f8374b1b657bb124fbaf2641edee59f97de2e5913805165517dffc343"),
    ("@sl/R1_P_MAIN.jsonl", "7586cd08ff27dbd7f7cd5f9a29c4bece7b58e309440975a43d81d93e71ff357e"),
    ("@sl/R1_P_AA.jsonl", "a4db71ce6a1be725c5b933e2c6d4f02664d95371be406419112c608c4f925d92"),
    ("@sl/NC-U_CENSUS.jsonl", "c777cd79c21f03f07e1ce4329191c6f474ef7367ed58ee42a2b19f7dceb69fc8"),
];
const FORMULA_PIN: &str = "548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62";

fn read(path: &str) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("cannot read {}: {}", path, e))
}

fn check_pins(root: &str, sl: &str, say: &mut dyn FnMut(String)) {
    for (rel, want) in PINS.iter() {
        let path = if let Some(r) = rel.strip_prefix("@sl/") { format!("{sl}/{r}") } else { format!("{root}/{STUDY}/{rel}") };
        let got = sha256_hex(&std::fs::read(&path).unwrap_or_else(|e| panic!("cannot read {}: {}", path, e)));
        say(format!("pin {} {} {}", if got == *want { "OK  " } else { "DIFF" }, got, rel));
        if got != *want {
            eprintln!("pinned input differs; refusing to run (regenerate with sl-replay run.sh and report)");
            std::process::exit(1);
        }
    }
    let fp = format!("{root}/{OLD}/formulas/f_001000.json");
    let got = sha256_hex(&std::fs::read(&fp).unwrap());
    say(format!("pin {} {} formulas/f_001000.json", if got == FORMULA_PIN { "OK  " } else { "DIFF" }, got));
    if got != FORMULA_PIN {
        std::process::exit(1);
    }
}

// ---------------------------------------------------------------- arithmetic mod p
fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}
fn invmod(a: u64, p: u64) -> u64 {
    assert!(a % p != 0);
    powmod(a, p - 2, p)
}
fn chi(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        0
    } else if powmod(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}
fn horner(f: &[u64; 8], t: u64, p: u64) -> u64 {
    let mut v = 0u128;
    for i in (0..8).rev() {
        v = (v * t as u128 + f[i] as u128) % p as u128;
    }
    v as u64
}
fn gcd(a: u64, b: u64) -> u64 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}
fn divisors(n: u64) -> Vec<u64> {
    (1..=n).filter(|d| n % d == 0).collect()
}
fn order_of(x: u64, p: u64) -> u64 {
    for d in divisors(p - 1) {
        if powmod(x, d, p) == 1 {
            return d;
        }
    }
    unreachable!()
}
fn phi(n: u64) -> u64 {
    (1..=n).filter(|k| gcd(*k, n) == 1).count() as u64
}
fn emod(e: i64, m: u64) -> u64 {
    (((e % m as i64) + m as i64) % m as i64) as u64
}

// ---------------------------------------------------------------- census loading
struct CRow {
    panel: &'static str,
    idx: usize,
    p: u64,
    f: [u64; 8],
    t: u64,
    kernels: Vec<(usize, u64)>, // (L, val)
}

fn parse_f(j: &json::J) -> [u64; 8] {
    let a = j.arr();
    assert!(a.len() == 8);
    let mut f = [0u64; 8];
    for i in 0..8 {
        f[i] = a[i].u64();
    }
    f
}

fn load_census(path: &str, panel: &'static str) -> Vec<CRow> {
    let mut rows = Vec::new();
    for (idx, line) in read(path).lines().enumerate() {
        let j = json::parse(line).unwrap();
        let mut kernels = Vec::new();
        for k in j.get("kernels").arr() {
            kernels.push((k.get("L").u64() as usize, k.get("val").u64()));
        }
        rows.push(CRow { panel, idx, p: j.get("p").u64(), f: parse_f(j.get("f")), t: j.get("t").u64(), kernels });
    }
    rows
}

fn census(root: &str) -> Vec<CRow> {
    let mut v = load_census(&format!("{root}/{STUDY}/data/census_main.jsonl"), "P_MAIN");
    v.extend(load_census(&format!("{root}/{STUDY}/data/census_aa.jsonl"), "P_AA"));
    v
}

// ---------------------------------------------------------------- scan
struct ScanOut {
    panel: &'static str,
    row: usize,
    l: usize,
    p: u64,
    t: u64,
    vals: Vec<Option<u64>>,
}

fn scan_row(seed: u64, row: &CRow, tab: &KernelTable, fm: &Formula) -> Vec<ScanOut> {
    let p = row.p;
    let mut rng = row_stream(seed, row.idx);
    let tw = Tower::new(p, &row.f, &mut rng, &NMode::Smallest);
    let kb = tw.kb();
    let roots = frobenius_roots(kb);
    // us[t'] for every t' (no randomness consumed)
    let mut us_all: Vec<[KE; 8]> = Vec::with_capacity(p as usize);
    for tp in 0..p {
        let tk = kb.from_u64(tp);
        let mut us = [kb.zero(); 8];
        for i in 0..7 {
            us[i] = inv(kb, &kb.sub(&roots[i], &tk));
        }
        us_all.push(us);
    }
    let mut outs = Vec::new();
    for &(l, _) in &row.kernels {
        let sigma = tab.classes[&tab.stable[l]][0];
        let mut vals = Vec::with_capacity(p as usize);
        for tp in 0..p as usize {
            let us = &us_all[tp];
            let mut es = [kb.zero(); 8];
            for i in 0..8 {
                es[i] = us[sigma[i] as usize];
            }
            let (v, _chk) = eval_formula(&tw, fm, &es, 1, &mut rng);
            vals.push(tw.in_fp(&v));
        }
        outs.push(ScanOut { panel: row.panel, row: row.idx, l, p, t: row.t, vals });
    }
    outs
}

fn cmd_scan(root: &str, out_dir: &str, seed: u64) {
    let t0 = std::time::Instant::now();
    std::fs::create_dir_all(out_dir).unwrap();
    let mut log = String::new();
    {
        let mut say = |s: String| {
            println!("{}", s);
            writeln!(log, "{}", s).unwrap();
        };
        let fp = format!("{root}/{OLD}/formulas/f_001000.json");
        let got = sha256_hex(&std::fs::read(&fp).unwrap());
        say(format!("formula pin {} {}", if got == FORMULA_PIN { "OK" } else { "DIFF" }, got));
        assert!(got == FORMULA_PIN);
        for (rel, want) in PINS.iter().take(2) {
            let got = sha256_hex(&std::fs::read(format!("{root}/{STUDY}/{rel}")).unwrap());
            say(format!("pin {} {} {}", if got == *want { "OK" } else { "DIFF" }, got, rel));
            assert!(got == *want);
        }
    }
    let fm = load_formula(&json::parse(&read(&format!("{root}/{OLD}/formulas/f_001000.json"))).unwrap());
    let tab = build_table(&fm.l_subsets);
    let rows = census(root);
    let nthreads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(4);
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<Vec<ScanOut>>>> = Mutex::new((0..rows.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..nthreads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= rows.len() {
                    break;
                }
                let o = scan_row(seed, &rows[i], &tab, &fm);
                results.lock().unwrap()[i] = Some(o);
            });
        }
    });
    let results: Vec<Vec<ScanOut>> = results.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect();
    let mut b = String::new();
    let mut nk = 0usize;
    let mut nv = 0usize;
    let mut nnull = 0usize;
    for r in &results {
        for o in r {
            nk += 1;
            nv += o.vals.len();
            write!(b, "{{\"panel\":\"{}\",\"row\":{},\"L\":{},\"p\":{},\"t\":{},\"vals\":[", o.panel, o.row, o.l, o.p, o.t).unwrap();
            for (i, v) in o.vals.iter().enumerate() {
                if i > 0 {
                    b.push(',');
                }
                match v {
                    Some(x) => write!(b, "{}", x).unwrap(),
                    None => {
                        nnull += 1;
                        b.push_str("null")
                    }
                }
            }
            b.push_str("]}\n");
        }
    }
    let bytes = b.into_bytes();
    let name = format!("scan_seed{}.jsonl", seed);
    std::fs::write(format!("{out_dir}/{name}"), &bytes).unwrap();
    let h = sha256_hex(&bytes);
    let line = format!("scan seed {seed}: {nk} kernels, {nv} evaluations, {nnull} not in F_p; {name} sha256 {h}");
    println!("{}", line);
    writeln!(log, "{}", line).unwrap();
    std::fs::write(format!("{out_dir}/scan_seed{}.log", seed), log).unwrap();
    eprintln!("scan seed {} took {:.1}s with {} threads", seed, t0.elapsed().as_secs_f64(), nthreads);
}

// ---------------------------------------------------------------- joined kernel table
#[derive(Clone)]
struct K {
    panel: &'static str,
    row: usize,
    l: usize,
    p: u64,
    t: u64,
    a: u64, // f(t)
    b: u64, // f(t+1)
    v: u64, // recorded (= R1)
    w: u64, // NC-U value
}

fn panel_name(s: &str) -> &'static str {
    match s {
        "P_MAIN" => "P_MAIN",
        "P_AA" => "P_AA",
        _ => panic!("unknown panel {}", s),
    }
}

fn load_joined(root: &str, sl: &str, say: &mut dyn FnMut(String)) -> (Vec<K>, Vec<CRow>) {
    check_pins(root, sl, say);
    let rows = census(root);
    let mut r1: BTreeMap<(String, usize, usize), (u64, u64)> = BTreeMap::new(); // (panel,row,L) -> (val, val_rec)
    for f in ["R1_P_MAIN.jsonl", "R1_P_AA.jsonl"] {
        for line in read(&format!("{sl}/{f}")).lines() {
            let o = json::parse(line).unwrap();
            let key = (o.get("panel").str().to_string(), o.get("row").u64() as usize, o.get("L").u64() as usize);
            assert!(o.get("fp").bool());
            r1.insert(key, (o.get("val").u64(), o.get("val_rec").u64()));
        }
    }
    let mut ks = Vec::new();
    for line in read(&format!("{sl}/NC-U_CENSUS.jsonl")).lines() {
        let o = json::parse(line).unwrap();
        let panel = panel_name(o.get("panel").str());
        let row = o.get("row").u64() as usize;
        let l = o.get("L").u64() as usize;
        let key = (panel.to_string(), row, l);
        let cr = rows.iter().find(|r| r.panel == panel && r.idx == row).unwrap();
        let p = o.get("p").u64();
        assert!(p == cr.p && o.get("t").u64() == cr.t);
        let rec = cr.kernels.iter().find(|(kl, _)| *kl == l).unwrap().1;
        let (r1v, r1rec) = r1[&key];
        assert!(r1v == rec && r1rec == rec && o.get("val_rec").u64() == rec, "recorded value mismatch at {:?}", key);
        assert!(!o.get("val").is_null(), "NC-U value not in F_p at {:?}", key);
        let w = o.get("val").u64();
        let a = horner(&cr.f, cr.t, p);
        let b = horner(&cr.f, (cr.t + 1) % p, p);
        assert!(a == o.get("c_rec").u64());
        assert!(a != 0 && b != 0);
        ks.push(K { panel, row, l, p, t: cr.t, a, b, v: rec, w });
    }
    say(format!("joined kernels {} (census main {} + aa {} rows)", ks.len(), rows.iter().filter(|r| r.panel == "P_MAIN").count(), rows.iter().filter(|r| r.panel == "P_AA").count()));
    (ks, rows)
}

// ---------------------------------------------------------------- Poisson-binomial
fn pb_pmf(probs: &[f64]) -> Vec<f64> {
    let mut dp = vec![0.0f64; probs.len() + 1];
    dp[0] = 1.0;
    let mut n = 0;
    for &q in probs {
        n += 1;
        for j in (1..=n).rev() {
            dp[j] = dp[j] * (1.0 - q) + dp[j - 1] * q;
        }
        dp[0] *= 1.0 - q;
    }
    dp
}
fn tail(dp: &[f64], x: usize) -> f64 {
    dp.iter().enumerate().filter(|(j, _)| *j >= x).map(|(_, v)| *v).sum()
}

fn cmd_analyze(root: &str, sl: &str, out_dir: &str, scans: Option<(&str, &str)>) {
    std::fs::create_dir_all(out_dir).unwrap();
    let mut sum = String::new();
    macro_rules! say {
        ($($a:tt)*) => {{ let l = format!($($a)*); println!("{}", l); writeln!(sum, "{}", l).unwrap(); }};
    }
    let (ks, rows) = {
        let mut lines: Vec<String> = Vec::new();
        let r = load_joined(root, sl, &mut |s| lines.push(s));
        for l in lines {
            say!("{}", l);
        }
        r
    };
    let primes: Vec<u64> = {
        let mut v: Vec<u64> = ks.iter().map(|k| k.p).collect();
        v.sort();
        v.dedup();
        v
    };

    // --- A1: counts
    let n = ks.len();
    let vz = ks.iter().filter(|k| k.v == 0).count();
    let wz = ks.iter().filter(|k| k.w == 0).count();
    let both0 = ks.iter().filter(|k| k.v == 0 && k.w == 0).count();
    let v0w1 = ks.iter().filter(|k| k.v == 0 && k.w != 0).count();
    let v1w0 = ks.iter().filter(|k| k.v != 0 && k.w == 0).count();
    let elig: Vec<&K> = ks.iter().filter(|k| k.v != 0 && k.w != 0).collect();
    let x = elig.iter().filter(|k| k.w == k.v).count();
    let xp = ks.iter().filter(|k| k.w == k.v).count();
    say!("== A1 counts ==");
    say!("kernels {n}; recorded zero {vz}; NC-U zero {wz}; both zero {both0}; v=0,w!=0 {v0w1}; v!=0,w=0 {v1w0}; eligible (both non-zero) {}", elig.len());
    say!("X (eligible, w = v) = {x}; X' (all kernels, w = v, zero-zero included) = {xp}");
    let probs: Vec<f64> = elig.iter().map(|k| 1.0 / (k.p as f64 - 1.0)).collect();
    let mean_a: f64 = probs.iter().sum();
    let var_a: f64 = probs.iter().map(|q| q * (1.0 - q)).sum();
    let mean_p: f64 = elig.iter().map(|k| 1.0 / k.p as f64).sum();
    let mean_all_p: f64 = ks.iter().map(|k| 1.0 / k.p as f64).sum();
    let mean_all_pm1: f64 = ks.iter().map(|k| 1.0 / (k.p as f64 - 1.0)).sum();
    say!("expected X under H0 (uniform on F_p^*, sum 1/(p-1) over eligible) = {:.4}, sd {:.4}", mean_a, var_a.sqrt());
    say!("  same with rate 1/p over eligible = {:.4}; sum 1/p over all {} kernels = {:.4}; sum 1/(p-1) over all = {:.4}; 2200/75.5 style estimate n/mean(p) = {:.4}", mean_p, n, mean_all_p, mean_all_pm1, n as f64 / (ks.iter().map(|k| k.p as f64).sum::<f64>() / n as f64));
    let dp = pb_pmf(&probs);
    let t_obs = tail(&dp, x);
    say!("exact Poisson-binomial P(X >= {x}) = {:.6e}; z = {:.2}; P(X >= {OBSERVED_X}) = {:.6e}", t_obs, (x as f64 - mean_a) / var_a.sqrt(), tail(&dp, OBSERVED_X));
    say!("check: observed X equals the reported {OBSERVED_X}: {}", x == OBSERVED_X);

    say!("== A1 per prime (exact binomial upper tail, rate 1/(p-1)) ==");
    say!("  p    kernels eligible  X   expected   P(X_p >= obs)   Holm-adjusted   X'_p  zero_rec  zero_NCU");
    let mut per: Vec<(u64, usize, usize, f64, f64)> = Vec::new();
    for &p in &primes {
        let e: Vec<&&K> = elig.iter().filter(|k| k.p == p).collect();
        let xp_ = e.iter().filter(|k| k.w == k.v).count();
        let q = 1.0 / (p as f64 - 1.0);
        let d = pb_pmf(&vec![q; e.len()]);
        per.push((p, e.len(), xp_, e.len() as f64 * q, tail(&d, xp_)));
    }
    let mut order: Vec<usize> = (0..per.len()).collect();
    order.sort_by(|&i, &j| per[i].4.partial_cmp(&per[j].4).unwrap());
    let m = per.len();
    let mut holm = vec![0.0f64; m];
    let mut run = 0.0f64;
    for (rank, &i) in order.iter().enumerate() {
        let adj = (per[i].4 * (m - rank) as f64).min(1.0);
        run = run.max(adj);
        holm[i] = run;
    }
    for (i, (p, ne, xp_, ex, tl)) in per.iter().enumerate() {
        let kn = ks.iter().filter(|k| k.p == *p).count();
        let xpp = ks.iter().filter(|k| k.p == *p && k.w == k.v).count();
        let zr = ks.iter().filter(|k| k.p == *p && k.v == 0).count();
        let zn = ks.iter().filter(|k| k.p == *p && k.w == 0).count();
        say!("  {:<4} {:<7} {:<8} {:<3} {:<10.3} {:<15.3e} {:<15.3e} {:<5} {:<9} {}", p, kn, ne, xp_, ex, tl, holm[i], xpp, zr, zn);
    }

    // --- H6 zero pattern
    say!("== H6 zero pattern ==");
    say!("recorded-zero kernels {vz}: NC-U zero on {both0}/{vz}; eligible-side: NC-U zero among recorded non-zero {v1w0}/{}", n - vz);

    // --- H2, H3: q, s
    say!("== H2 / H3 on eligible kernels ==");
    let mut n_pm1 = 0usize;
    let mut chi_ok = 0usize;
    let mut chi_s_sq = 0usize;
    let mut exp_h3 = 0.0f64;
    let mut var_h3 = 0.0f64;
    let mut exp_h2_chance = 0.0f64;
    let mut qs: Vec<(usize, u64, u64)> = Vec::new(); // index into elig, q, s
    for (i, k) in elig.iter().enumerate() {
        let q = mulmod(k.w, invmod(k.v, k.p), k.p);
        let s = mulmod(k.b, invmod(k.a, k.p), k.p);
        if q == 1 || q == k.p - 1 {
            n_pm1 += 1;
        }
        exp_h2_chance += 2.0 / (k.p as f64 - 1.0);
        if chi(q, k.p) == chi(s, k.p) {
            chi_ok += 1;
        }
        if chi(s, k.p) == 1 {
            chi_s_sq += 1;
            let pr = 2.0 / (k.p as f64 - 1.0);
            exp_h3 += pr;
            var_h3 += pr * (1.0 - pr);
        }
        qs.push((i, q, s));
    }
    say!("H2: q in {{1, -1}} on {n_pm1}/{} eligible kernels (chance expectation {:.1})", elig.len(), exp_h2_chance);
    say!("H3: chi_p(q) = chi_p(s) on {chi_ok}/{} eligible kernels; kernels with chi_p(s) = +1: {chi_s_sq}", elig.len());
    say!("H3 expected X if q uniform in the class of s: {:.3} (sd {:.3}); observed {x}; expected + 3 sd = {:.3}", exp_h3, var_h3.sqrt(), exp_h3 + 3.0 * var_h3.sqrt());

    // --- H1 one-shift search
    say!("== H1 one-shift: q = eps * s^e, e in -60..60, eps = +-1, per prime ==");
    let mut fit_sets: BTreeMap<u64, Vec<i64>> = BTreeMap::new();
    for &p in &primes {
        let idx: Vec<&(usize, u64, u64)> = qs.iter().filter(|(i, _, _)| elig[*i].p == p).collect();
        let mut best = 0usize;
        let mut best_list: Vec<(i64, i64)> = Vec::new();
        for e in -60i64..=60 {
            for eps in [1i64, -1] {
                let mut c = 0usize;
                for (_, q, s) in idx.iter() {
                    let t = powmod(*s, emod(e, p - 1), p);
                    let tt = if eps == 1 { t } else { (p - t) % p };
                    if tt == *q {
                        c += 1;
                    }
                }
                if c > best {
                    best = c;
                    best_list.clear();
                }
                if c == best {
                    best_list.push((e, eps));
                }
            }
        }
        say!("  p={p}: eligible {}, best match {}/{} for {} (e, eps) pairs; e values with eps=+1 and full match: {:?}; eps=-1 and full match: {:?}", idx.len(), best, idx.len(), best_list.len(),
            best_list.iter().filter(|(_, s)| *s == 1).map(|(e, _)| *e).collect::<Vec<_>>(),
            best_list.iter().filter(|(_, s)| *s == -1).map(|(e, _)| *e).collect::<Vec<_>>());
        if best == idx.len() {
            fit_sets.insert(p, best_list.iter().filter(|(_, s)| *s == 1).map(|(e, _)| *e).collect());
        }
    }
    let common: Vec<i64> = (-60i64..=60).filter(|e| primes.iter().all(|p| fit_sets.get(p).map_or(false, |v| v.contains(e)))).collect();
    say!("e in -60..60 fitting q = s^e (eps=+1) on 100% of eligible kernels at every prime: {:?}", common);
    for &e in &common {
        let pred = elig.iter().zip(qs.iter()).filter(|(k, (_, _, s))| powmod(*s, emod(e, k.p - 1), k.p) == 1).count();
        let mean_e: f64 = elig.iter().map(|k| gcd(e.unsigned_abs(), k.p - 1) as f64 / (k.p as f64 - 1.0)).sum();
        say!("  e = {e}: predicted X = #{{s^e = 1}} = {pred} (observed {x}); expected under uniform s: sum gcd(e,p-1)/(p-1) = {:.3}", mean_e);
    }
    // per-prime expectation table for the first fitting positive odd e (informational)
    if let Some(&e) = common.iter().find(|e| **e > 0) {
        say!("  per-prime breakdown for e = {e}: p, eligible, X_p, expected n*gcd(e,p-1)/(p-1), expected under H0");
        for &p in &primes {
            let ne = elig.iter().filter(|k| k.p == p).count();
            let xpp = elig.iter().filter(|k| k.p == p && k.w == k.v).count();
            say!("    {p}: {ne}, {xpp}, {:.3}, {:.3}", ne as f64 * gcd(e as u64, p - 1) as f64 / (p as f64 - 1.0), ne as f64 / (p as f64 - 1.0));
        }
    }

    // --- H1 (b): L independence (q equal for L = 0, 1)
    say!("== H1(b)/H5 per kernel index and concordance ==");
    for l in 0..2usize {
        let ne = elig.iter().filter(|k| k.l == l).count();
        let xl = elig.iter().filter(|k| k.l == l && k.w == k.v).count();
        let ex: f64 = elig.iter().filter(|k| k.l == l).map(|k| 1.0 / (k.p as f64 - 1.0)).sum();
        say!("  L={l}: eligible {ne}, X {xl}, expected under H0 {:.3}", ex);
    }
    let mut both_el = 0usize;
    let mut q_same = 0usize;
    let mut both_coin = 0usize;
    let mut one_coin = 0usize;
    let mut exp_both = 0.0f64;
    for r in &rows {
        let k0 = elig.iter().find(|k| k.panel == r.panel && k.row == r.idx && k.l == 0);
        let k1 = elig.iter().find(|k| k.panel == r.panel && k.row == r.idx && k.l == 1);
        if let (Some(a), Some(b)) = (k0, k1) {
            both_el += 1;
            let q0 = mulmod(a.w, invmod(a.v, a.p), a.p);
            let q1 = mulmod(b.w, invmod(b.v, b.p), b.p);
            if q0 == q1 {
                q_same += 1;
            }
            let c0 = a.w == a.v;
            let c1 = b.w == b.v;
            if c0 && c1 {
                both_coin += 1;
            }
            if c0 != c1 {
                one_coin += 1;
            }
            exp_both += 1.0 / ((a.p as f64 - 1.0).powi(2));
        }
    }
    say!("  rows with both kernels eligible {both_el}: q(L=0) = q(L=1) on {q_same}; both coincide {both_coin} (independence expectation {:.4}); exactly one coincides {one_coin}", exp_both);

    // --- H4
    say!("== H4 small subgroup: per-prime rate gcd(m,p-1)/(p-1), m = 1..60, binomial log-likelihood ==");
    let nx: Vec<(u64, usize, usize)> = primes.iter().map(|&p| (p, elig.iter().filter(|k| k.p == p).count(), elig.iter().filter(|k| k.p == p && k.w == k.v).count())).collect();
    let mut ll: Vec<(u64, f64)> = Vec::new();
    for mm in 1u64..=60 {
        let mut l = 0.0;
        for &(p, ne, xpp) in &nx {
            let r = gcd(mm, p - 1) as f64 / (p as f64 - 1.0);
            l += xpp as f64 * r.ln() + (ne - xpp) as f64 * (1.0 - r).ln();
        }
        ll.push((mm, l));
    }
    let l1 = ll[0].1;
    let mut sorted = ll.clone();
    sorted.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    say!("  log-likelihood of m = 1 (H0): {:.3}", l1);
    for (mm, l) in sorted.iter().take(8) {
        say!("  m = {mm}: logL {:.3}, 2*(logL - logL(m=1)) = {:.3}", l, 2.0 * (l - l1));
    }
    let (bm, _) = sorted[0];
    say!("  best m = {bm}; per prime: p, X_p, expected under m, expected under H0");
    for &(p, ne, xpp) in &nx {
        say!("    {p}: {xpp}, {:.3}, {:.3}", ne as f64 * gcd(bm, p - 1) as f64 / (p as f64 - 1.0), ne as f64 / (p as f64 - 1.0));
    }
    // order distribution of q
    say!("== order of q = w/v in F_p^* per prime: observed vs expected n*phi(d)/(p-1) ==");
    for &p in &primes {
        let ne = elig.iter().filter(|k| k.p == p).count();
        let mut obs: BTreeMap<u64, usize> = BTreeMap::new();
        for (i, q, _) in qs.iter() {
            if elig[*i].p == p {
                *obs.entry(order_of(*q, p)).or_insert(0) += 1;
            }
        }
        let mut s = String::new();
        for d in divisors(p - 1) {
            write!(s, " d={}:{}/{:.1}", d, obs.get(&d).copied().unwrap_or(0), ne as f64 * phi(d) as f64 / (p as f64 - 1.0)).unwrap();
        }
        say!("  p={p} (n={ne}):{s}");
    }
    // order of s as well
    say!("== order of s = f(t+1)/f(t) per prime (same format) ==");
    for &p in &primes {
        let ne = elig.iter().filter(|k| k.p == p).count();
        let mut obs: BTreeMap<u64, usize> = BTreeMap::new();
        for (i, _, s) in qs.iter() {
            if elig[*i].p == p {
                *obs.entry(order_of(*s, p)).or_insert(0) += 1;
            }
        }
        let mut st = String::new();
        for d in divisors(p - 1) {
            write!(st, " d={}:{}/{:.1}", d, obs.get(&d).copied().unwrap_or(0), ne as f64 * phi(d) as f64 / (p as f64 - 1.0)).unwrap();
        }
        say!("  p={p} (n={ne}):{st}");
    }

    // --- pairs table (small, committed)
    {
        let mut pt = String::from("panel\trow\tL\tp\tt\tf_t\tf_t1\tv\tw\n");
        for k in &ks {
            writeln!(pt, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", k.panel, k.row, k.l, k.p, k.t, k.a, k.b, k.v, k.w).unwrap();
        }
        std::fs::write(format!("{out_dir}/ncu_pairs.tsv"), pt).unwrap();
    }

    // --- scan (H7, H1(f))
    if let Some((sa, sb)) = scans {
        say!("== scan checks (H7) and H1(f) ==");
        let load_scan = |path: &str| -> BTreeMap<(String, usize, usize), Vec<Option<u64>>> {
            let mut m = BTreeMap::new();
            for line in read(path).lines() {
                let o = json::parse(line).unwrap();
                let key = (o.get("panel").str().to_string(), o.get("row").u64() as usize, o.get("L").u64() as usize);
                let vals: Vec<Option<u64>> = o.get("vals").arr().iter().map(|j| if j.is_null() { None } else { Some(j.u64()) }).collect();
                m.insert(key, vals);
            }
            m
        };
        say!("scan A {} sha256 {}", sa, sha256_hex(&std::fs::read(sa).unwrap()));
        say!("scan B {} sha256 {}", sb, sha256_hex(&std::fs::read(sb).unwrap()));
        let a = load_scan(sa);
        let b = load_scan(sb);
        say!("scan kernels A {} B {}; identical value vectors A = B on {} kernels", a.len(), b.len(), a.iter().filter(|(k, v)| b.get(*k) == Some(v)).count());
        let mut d0 = 0usize;
        let mut d1 = 0usize;
        let mut notfp = 0usize;
        for k in &ks {
            let key = (k.panel.to_string(), k.row, k.l);
            let v = &a[&key];
            assert!(v.len() as u64 == k.p);
            notfp += v.iter().filter(|x| x.is_none()).count();
            if v[k.t as usize] == Some(k.v) {
                d0 += 1;
            }
            if v[((k.t + 1) % k.p) as usize] == Some(k.w) {
                d1 += 1;
            }
        }
        say!("scan delta = 0 equals recorded v on {d0}/{n}; scan delta = 1 equals NC-U w on {d1}/{n}; evaluations not in F_p: {notfp}");
        // zero locus over all t'
        let mut zero_all = 0usize;
        let mut zero_k = 0usize;
        let mut nz_hit = 0usize;
        for k in &ks {
            let v = &a[&(k.panel.to_string(), k.row, k.l)];
            if k.v == 0 {
                zero_k += 1;
                if v.iter().all(|x| *x == Some(0)) {
                    zero_all += 1;
                }
            } else if v.iter().any(|x| *x == Some(0)) {
                nz_hit += 1;
            }
        }
        say!("zero locus: recorded-zero kernels {zero_k}, of which zero at every t' in F_p: {zero_all}; recorded non-zero kernels with some zero t': {nz_hit}");
        // per prime exponent search over all pairs (kernel, t' != t)
        let mut fit_e: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for &p in &primes {
            // discrete log table with a generator
            let mut g = 2u64;
            let fac = {
                let mut f = Vec::new();
                let mut mm = p - 1;
                let mut d = 2;
                while d * d <= mm {
                    if mm % d == 0 {
                        f.push(d);
                        while mm % d == 0 {
                            mm /= d;
                        }
                    }
                    d += 1;
                }
                if mm > 1 {
                    f.push(mm);
                }
                f
            };
            loop {
                if fac.iter().all(|q| powmod(g, (p - 1) / q, p) != 1) {
                    break;
                }
                g += 1;
            }
            let mut lg = vec![0u64; p as usize];
            let mut x_ = 1u64;
            for i in 0..p - 1 {
                lg[x_ as usize] = i;
                x_ = mulmod(x_, g, p);
            }
            let mut pairs: Vec<(u64, u64)> = Vec::new(); // (log ratio, log s)
            let mut bad_zero = 0usize;
            for k in ks.iter().filter(|k| k.p == p && k.v != 0) {
                let v = &a[&(k.panel.to_string(), k.row, k.l)];
                let row = rows.iter().find(|r| r.panel == k.panel && r.idx == k.row).unwrap();
                let ft = horner(&row.f, k.t, p);
                for tp in 0..p {
                    if tp == k.t {
                        continue;
                    }
                    let val = v[tp as usize].unwrap();
                    if val == 0 {
                        bad_zero += 1;
                        continue;
                    }
                    let r = mulmod(val, invmod(k.v, p), p);
                    let s = mulmod(horner(&row.f, tp, p), invmod(ft, p), p);
                    pairs.push((lg[r as usize], lg[s as usize]));
                }
            }
            let mut best = 0usize;
            let mut best_e: Vec<u64> = Vec::new();
            for e in 0..p - 1 {
                let c = pairs.iter().filter(|(lr, ls)| (e * ls) % (p - 1) == *lr).count();
                if c > best {
                    best = c;
                    best_e.clear();
                }
                if c == best {
                    best_e.push(e);
                }
            }
            say!("  p={p}: pairs {}, zero hits among non-zero kernels {bad_zero}, best exponent(s) e mod {}: {:?} match {}/{}", pairs.len(), p - 1, best_e, best, pairs.len());
            if best == pairs.len() {
                fit_e.insert(p, best_e);
            }
        }
        let integers: Vec<i64> = (-2000i64..=2000).filter(|e| primes.iter().all(|p| fit_e.get(p).map_or(false, |v| v.contains(&emod(*e, p - 1))))).collect();
        say!("integers e in -2000..2000 consistent with the scan at every prime (val(t') = val(t) (f(t')/f(t))^e on every pair): {:?}", integers);
        say!("primes with a full-match exponent: {}/{}", fit_e.len(), primes.len());
    }
    std::fs::write(format!("{out_dir}/ANALYZE.txt"), &sum).unwrap();
}

// ---------------------------------------------------------------- null simulation
fn cmd_null(root: &str, sl: &str, out_dir: &str, reps: u64) {
    std::fs::create_dir_all(out_dir).unwrap();
    let mut sum = String::new();
    macro_rules! say {
        ($($a:tt)*) => {{ let l = format!($($a)*); println!("{}", l); writeln!(sum, "{}", l).unwrap(); }};
    }
    let (ks, _rows) = {
        let mut lines: Vec<String> = Vec::new();
        let r = load_joined(root, sl, &mut |s| lines.push(s));
        for l in lines {
            say!("{}", l);
        }
        r
    };
    let seed: u64 = 20261271;
    let elig: Vec<(u64, u64)> = ks.iter().filter(|k| k.v != 0 && k.w != 0).map(|k| (k.p, k.v)).collect();
    say!("null simulation: SplitMix64 seed {seed}; replicate r stream state0 = seed ^ ((r+1) * 0x9E3779B97F4A7C15); {} eligible kernels in file order; {reps} replicates", elig.len());
    let nthreads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(4);
    for variant in ["A: uniform on F_p^* (draw below(p-1)+1)", "B: uniform on F_p (draw below(p))"] {
        let on_fp = variant.starts_with('B');
        let hist: Mutex<Vec<u64>> = Mutex::new(vec![0u64; elig.len() + 1]);
        let next = AtomicUsize::new(0);
        let chunk = 1000u64;
        let nchunks = (reps + chunk - 1) / chunk;
        std::thread::scope(|s| {
            for _ in 0..nthreads {
                s.spawn(|| {
                    let mut local = vec![0u64; elig.len() + 1];
                    loop {
                        let c = next.fetch_add(1, Ordering::SeqCst) as u64;
                        if c >= nchunks {
                            break;
                        }
                        for r in c * chunk..((c + 1) * chunk).min(reps) {
                            let mut g = SplitMix64(seed ^ ((r + 1).wrapping_mul(0x9E3779B97F4A7C15)));
                            let mut cnt = 0usize;
                            for &(p, v) in &elig {
                                let u = if on_fp { g.below(p) } else { g.below(p - 1) + 1 };
                                if u == v {
                                    cnt += 1;
                                }
                            }
                            local[cnt] += 1;
                        }
                    }
                    let mut h = hist.lock().unwrap();
                    for (i, x) in local.iter().enumerate() {
                        h[i] += x;
                    }
                });
            }
        });
        let h = hist.into_inner().unwrap();
        let total: u64 = h.iter().sum();
        assert!(total == reps);
        let mean = h.iter().enumerate().map(|(i, c)| i as f64 * *c as f64).sum::<f64>() / reps as f64;
        let var = h.iter().enumerate().map(|(i, c)| (i as f64 - mean).powi(2) * *c as f64).sum::<f64>() / reps as f64;
        let maxx = h.iter().rposition(|c| *c > 0).unwrap();
        let ge: u64 = h.iter().enumerate().filter(|(i, _)| *i >= OBSERVED_X).map(|(_, c)| *c).sum();
        say!("null {variant}: mean {:.4} sd {:.4} max {} ; replicates with X_r >= {OBSERVED_X}: {ge}/{reps}{}", mean, var.sqrt(), maxx, if ge == 0 { format!(" (rule of three upper bound {:.2e})", 3.0 / reps as f64) } else { String::new() });
        let mut s = String::new();
        for (i, c) in h.iter().enumerate() {
            if *c > 0 {
                write!(s, " {}:{}", i, c).unwrap();
            }
        }
        say!("  histogram X_r:count{}", s);
        let hh = {
            let mut b = String::new();
            for c in &h {
                write!(b, "{},", c).unwrap();
            }
            sha256_hex(b.as_bytes())
        };
        say!("  histogram sha256 {}", hh);
    }
    std::fs::write(format!("{out_dir}/NULL.txt"), &sum).unwrap();
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() >= 5 && a[1] == "scan" {
        cmd_scan(&a[2], &a[3], a[4].parse().unwrap());
    } else if a.len() >= 5 && a[1] == "analyze" {
        let scans = if a.len() >= 7 { Some((a[5].as_str(), a[6].as_str())) } else { None };
        cmd_analyze(&a[2], &a[3], &a[4], scans);
    } else if a.len() >= 6 && a[1] == "null" {
        cmd_null(&a[2], &a[3], &a[4], a[5].parse().unwrap());
    } else {
        eprintln!("usage: scan <root> <out> <seed> | analyze <root> <sl_out> <out> [scanA scanB] | null <root> <sl_out> <out> <reps>");
        std::process::exit(2);
    }
}
