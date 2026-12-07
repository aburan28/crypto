//! quartic-codomain: codomain-order check for the affine (2,2,2) census labels.
//! Builds the plane quartic X over F_p for sampled census kernels (twist model for label -1),
//! counts N1, N2, N3, derives P_X and #Jac(X)(F_p), and compares with the label.
//! Scope: point counts only. No isogeny is evaluated on points or divisors.

mod count;
mod field;
mod polyk;
mod selftest;
mod theta;
mod util;

use count::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;
use util::*;

pub const SEED: u64 = 20261272;
pub const DEFAULT_REPO: &str = "/home/user/crypto";
pub const CENSUS_PRIMES: [u64; 10] = [53, 59, 61, 67, 71, 73, 79, 83, 89, 97];
pub const PER_STRATUM: usize = 30;

pub struct Env {
    pub repo: String,
    pub tb: theta::Tables,
    pub sg: theta::Sig,
    pub mo: theta::Monos,
}

pub struct PrimeCtx {
    pub k: theta::K,
    pub c1: field::Ctx<1>,
    pub c2: field::Ctx<2>,
    pub c3: field::Ctx<3>,
}

pub fn prime_ctx(p: u64) -> PrimeCtx {
    PrimeCtx {
        k: count::deterministic_field::<56>(p, 0x51ED),
        c1: count::deterministic_field::<1>(p, 0x51ED),
        c2: count::deterministic_field::<2>(p, 0x51ED),
        c3: count::deterministic_field::<3>(p, 0x51ED),
    }
}

pub fn load_env(repo: &str) -> Env {
    Env {
        repo: repo.to_string(),
        tb: theta::load_tables(&format!("{repo}/research/g3_affine_isogeny_20261123/formulas")),
        sg: theta::load_sigma(&format!("{repo}/research/g3_affine_twist_20261121/formulas/f_001000.json")),
        mo: theta::Monos::new(),
    }
}

pub fn arg(args: &[String], name: &str, default: &str) -> String {
    match args.iter().position(|a| a == name) {
        Some(i) => args[i + 1].clone(),
        None => default.to_string(),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("");
    match cmd {
        "selftest" => selftest::run(&args),
        "ka47" => ka47(&args),
        "kacount" => kacount(&args),
        "sample" => sample(&args),
        "run" => run_sample(&args),
        "analyze" => analyze(&args),
        "inputs" => print_inputs(&args),
        "devsynth" => devsynth(&args),
        _ => {
            eprintln!("usage: quartic-codomain selftest|ka47|kacount|sample|run|analyze|inputs [--repo DIR] ...");
            std::process::exit(2);
        }
    }
}

// ---------------------------------------------------------------- JSON helpers

pub fn jarr<T: std::fmt::Display>(v: &[T]) -> String {
    format!("[{}]", v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","))
}
fn jbool(b: bool) -> &'static str {
    if b {
        "true"
    } else {
        "false"
    }
}

fn run_parallel<T: Send, F: Fn(usize) -> T + Sync>(n: usize, threads: usize, f: F) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<T>>> = Mutex::new((0..n).map(|_| None).collect());
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= n {
                    break;
                }
                let r = f(i);
                out.lock().unwrap()[i] = Some(r);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect()
}

// ---------------------------------------------------------------- the per-kernel measurement

pub struct Counted {
    pub n: [u64; 3],
    pub pp: [i128; 7],
    pub integral: bool,
    pub weil: bool,
}

pub fn count_x(pc: &PrimeCtx, g: &[u64; 15]) -> Counted {
    let n = [count_quartic(&pc.c1, g, true), count_quartic(&pc.c2, g, true), count_quartic(&pc.c3, g, true)];
    let p = pc.k.p as i128;
    let (pp, integral) = charpoly_from_counts(p, [n[0] as i128, n[1] as i128, n[2] as i128]);
    let weil = integral && weil_ok(p, &pp);
    Counted { n, pp, integral, weil }
}

pub fn count_c(pc: &PrimeCtx, f: &[u64]) -> Counted {
    let n = [count_hyper(&pc.c1, f), count_hyper(&pc.c2, f), count_hyper(&pc.c3, f)];
    let p = pc.k.p as i128;
    let (pp, integral) = charpoly_from_counts(p, [n[0] as i128, n[1] as i128, n[2] as i128]);
    let weil = integral && weil_ok(p, &pp);
    Counted { n, pp, integral, weil }
}

pub fn label_from_val(p: u64, c: i64, val: i64) -> &'static str {
    // kappa_p = chi_p(-1); s = chi(-1) chi(c) chi(val)
    if val == 0 {
        return "degenerate";
    }
    if legendre(-1, p) * legendre(c, p) * legendre(val, p) == 1 {
        "jac"
    } else {
        "twist"
    }
}

pub fn classify(label: &str, px: &[i128; 7], pj: &[i128; 7]) -> (&'static str, bool, bool) {
    let tw = twist_poly(pj);
    let informative = *pj != tw;
    let m = if px == pj && px == &tw {
        "both"
    } else if px == pj {
        "J"
    } else if px == &tw {
        "twist"
    } else {
        "neither"
    };
    let pass = match label {
        "jac" => px == pj,
        "twist" => px == &tw,
        _ => false,
    };
    (m, informative, pass)
}

// ---------------------------------------------------------------- census access

pub struct Census {
    pub rows: Vec<J>,
}
pub fn census_path(repo: &str, args: &[String]) -> String {
    arg(args, "--census", &format!("{repo}/research/g3_affine_isogeny_points_20261202/data/census_main.jsonl"))
}
pub fn load_census(path: &str) -> Census {
    Census { rows: read_lines_json(path) }
}
pub fn poly_u64(j: &J) -> Vec<u64> {
    j.arr().iter().map(|x| x.u64()).collect()
}

fn print_inputs(args: &[String]) {
    let repo = arg(args, "--repo", DEFAULT_REPO);
    for (n, path) in input_files(&repo) {
        println!("{}  {}", file_sha256(&path), n);
    }
}

pub fn input_files(repo: &str) -> Vec<(String, String)> {
    let mut v = vec![];
    for (n, rel) in [
        ("census_main.jsonl", "research/g3_affine_isogeny_points_20261202/data/census_main.jsonl"),
        ("prod_001000.json", "research/g3_affine_isogeny_20261123/formulas/prod_001000.json"),
        ("jacobi.json", "research/g3_affine_isogeny_20261123/formulas/jacobi.json"),
        ("riemann_rel.json", "research/g3_affine_isogeny_20261123/formulas/riemann_rel.json"),
        ("f_001000.json", "research/g3_affine_twist_20261121/formulas/f_001000.json"),
        ("validation.jsonl", "research/g3_affine_isogeny_20261123/data/validation.jsonl"),
        ("twist_main.jsonl", "research/g3_affine_twist_20261121/data/main.jsonl"),
    ] {
        v.push((n.to_string(), format!("{repo}/{rel}")));
    }
    v
}

// ---------------------------------------------------------------- sample (frozen, seeded)

fn sample(args: &[String]) {
    let repo = arg(args, "--repo", DEFAULT_REPO);
    let out = arg(args, "--out", "sample_manifest.json");
    let cen = load_census(&census_path(&repo, args));
    let per_stratum: usize = arg(args, "--per", &PER_STRATUM.to_string()).parse().unwrap();
    let primes: Vec<u64> = arg(args, "--primes", &CENSUS_PRIMES.map(|x| x.to_string()).join(",")).split(',').map(|x| x.parse().unwrap()).collect();
    let seed: u64 = arg(args, "--seed", &SEED.to_string()).parse().unwrap();
    let mut lines = vec![];
    let mut total = 0usize;
    for &p in &primes {
        for (li, lab) in ["jac", "twist"].iter().enumerate() {
            let mut elig: Vec<(usize, u64, usize)> = vec![]; // (census row index, curve, L)
            for (ri, r) in cen.rows.iter().enumerate() {
                if r.at("p").u64() != p {
                    continue;
                }
                for kn in r.at("kernels").arr() {
                    if kn.at("label").str() == *lab {
                        elig.push((ri, r.at("curve").u64(), kn.at("L").u64() as usize));
                    }
                }
            }
            let mut rng = stream(seed, &[p, li as u64 + 1]);
            let n = elig.len();
            assert!(n >= per_stratum, "p={p} {lab}: only {n} eligible");
            // partial Fisher-Yates: first per_stratum positions
            let mut a = elig.clone();
            for i in 0..per_stratum {
                let j = i + rng.below((n - i) as u64) as usize;
                a.swap(i, j);
            }
            let mut pick: Vec<(usize, u64, usize)> = a[..per_stratum].to_vec();
            pick.sort();
            for (ri, curve, l) in pick {
                lines.push(format!("{{\"p\":{p},\"label\":\"{lab}\",\"census_row\":{ri},\"curve\":{curve},\"L\":{l}}}"));
                total += 1;
            }
            println!("p={p} label={lab} eligible={n} sampled={per_stratum}");
        }
    }
    let body = format!("{{\"seed\":{seed},\"prng\":\"SplitMix64\",\"per_stratum\":{per_stratum},\"stratum_stream\":\"stream(seed,[p, 1 for jac | 2 for twist]); partial Fisher-Yates over census file order\",\"n\":{total},\"kernels\":[\n{}\n]}}\n", lines.join(",\n"));
    std::fs::write(&out, &body).unwrap();
    println!("wrote {out}: {total} kernels, sha256 {}", sha256_hex(body.as_bytes()));
}

// ---------------------------------------------------------------- run on the frozen sample

pub struct KernelOut {
    pub line: String,
    pub secs: f64,
}

fn run_kernel(env: &Env, pc: &PrimeCtx, cen: &Census, s: &J, do_controls: bool) -> KernelOut {
    let t0 = Instant::now();
    let p = s.at("p").u64();
    let ri = s.at("census_row").u64() as usize;
    let curve = s.at("curve").u64();
    let l = s.at("L").u64() as usize;
    let want_label = s.at("label").str().to_string();
    let r = &cen.rows[ri];
    // identity check reads real keys (lesson L-99ee952350b2)
    assert!(r.at("p").u64() == p && r.at("curve").u64() == curve, "sample/census row mismatch");
    let f = poly_u64(r.at("f"));
    let t = r.at("t").u64();
    let c = r.at("c").i64();
    let nrec: Vec<u64> = poly_u64(r.at("N"));
    let nj_rec = r.at("nJ").i64() as i128;
    let kn = r.at("kernels").arr().iter().find(|k| k.at("L").u64() as usize == l).expect("kernel L");
    assert!(kn.at("label").str() == want_label, "sample label differs from census");
    let val = kn.at("val").i64();
    let aa = matches!(kn.at("aa"), J::Bool(true));
    let label_recomputed = label_from_val(p, c, val);
    // P_J recomputed from f
    let cj = count_c(pc, &f);
    let pj = cj.pp;
    let nj = order_of(&pj);
    let nj_prime = is_prime(nj as u64);
    let census_n_equal = cj.n.to_vec() == nrec;
    // c = f(t) recomputed
    let ft = {
        let mut acc = 0u64;
        for &cf in f.iter().rev() {
            acc = (acc * t + cf) % p;
        }
        acc as i64
    };
    let key = env.sg.stable[l].clone();
    let mut rng = stream(SEED, &[p, curve, l as u64, 1]);
    let b = theta::build(&pc.k, &env.tb, &env.sg, &env.mo, &f, t, &key, 0, &mut rng);
    let mut o = String::new();
    o.push_str(&format!("{{\"p\":{p},\"curve\":{curve},\"L\":{l},\"label\":\"{want_label}\",\"val\":{val},\"c\":{c},\"t\":{t}"));
    o.push_str(&format!(",\"label_recomputed\":\"{label_recomputed}\",\"c_ok\":{},\"aa\":{}", jbool(ft == c), jbool(aa)));
    o.push_str(&format!(",\"NC\":{},\"NC_equals_census\":{},\"PJ\":{},\"nJ\":{},\"nJ_equals_census\":{},\"nJ_prime\":{},\"J_integral\":{},\"J_weil\":{}", jarr(&cj.n), jbool(census_n_equal), jarr(&pj), nj, jbool(nj == nj_rec), jbool(nj_prime), jbool(cj.integral), jbool(cj.weil)));
    o.push_str(&format!(",\"status\":\"{}\",\"nsign\":{},\"nstab\":{}", b.status, b.nsigns, b.nstable));
    let mut ok_build = false;
    if let Some(g) = b.g {
        ok_build = true;
        let cx = count_x(pc, &g);
        let nx = order_of(&cx.pp);
        let (m, inf, pass) = classify(&want_label, &cx.pp, &pj);
        o.push_str(&format!(",\"G\":{},\"NX\":{},\"PX\":{},\"nJX\":{},\"X_integral\":{},\"X_weil\":{},\"match\":\"{m}\",\"informative\":{},\"pass\":{}", jarr(&g), jarr(&cx.n), jarr(&cx.pp), nx, jbool(cx.integral), jbool(cx.weil), jbool(inf), jbool(pass)));
        if do_controls {
            // replay: fresh randomness, second sigma, model parameter t' != t (the lab's G1 recipe)
            let ev = |tt: u64| -> u64 {
                let mut acc = 0u64;
                for &cf in f.iter().rev() {
                    acc = (acc * tt + cf) % p;
                }
                acc
            };
            let t2 = if ev((t + 1) % p) != 0 { (t + 1) % p } else { (t + 2) % p };
            let mut rng2 = stream(SEED, &[p, curve, l as u64, 2]);
            let b2 = theta::build(&pc.k, &env.tb, &env.sg, &env.mo, &f, t2, &key, 1, &mut rng2);
            match b2.g {
                Some(g2) => {
                    let c2 = count_x(pc, &g2);
                    o.push_str(&format!(",\"replay\":{{\"t\":{t2},\"status\":\"ok\",\"NX\":{},\"same_N\":{}}}", jarr(&c2.n), jbool(c2.n == cx.n)));
                }
                None => o.push_str(&format!(",\"replay\":{{\"t\":{t2},\"status\":\"{}\",\"same_N\":false}}", b2.status)),
            }
            // negative control: perturb one coefficient of the quartic, recount
            let mut rp = stream(SEED, &[p, curve, l as u64, 3]);
            let idx = rp.below(15) as usize;
            let delta = 1 + rp.below(p - 1);
            let mut gp = g;
            gp[idx] = (gp[idx] + delta) % p;
            let cp = count_x(pc, &gp);
            let hit_j = cp.pp == pj;
            let hit_t = cp.pp == twist_poly(&pj);
            let (_, _, pass_p) = classify(&want_label, &cp.pp, &pj);
            o.push_str(&format!(",\"perturb\":{{\"idx\":{idx},\"delta\":{delta},\"NX\":{},\"integral\":{},\"weil\":{},\"hits_PJ\":{},\"hits_twist\":{},\"label_test_passes\":{}}}", jarr(&cp.n), jbool(cp.integral), jbool(cp.weil), jbool(hit_j), jbool(hit_t), jbool(pass_p)));
        }
    }
    let _ = ok_build;
    o.push('}');
    KernelOut { line: o, secs: t0.elapsed().as_secs_f64() }
}

fn run_sample(args: &[String]) {
    let repo = arg(args, "--repo", DEFAULT_REPO);
    let sample_path = arg(args, "--sample", "sample_manifest.json");
    let outdir = arg(args, "--outdir", "results");
    let threads: usize = arg(args, "--threads", "4").parse().unwrap();
    let only_p: Option<u64> = args.iter().position(|a| a == "--only-p").map(|i| args[i + 1].parse().unwrap());
    let env = load_env(&repo);
    let cen = load_census(&census_path(&repo, args));
    let sm = parse_json(&std::fs::read_to_string(&sample_path).unwrap());
    let ks: Vec<&J> = sm.at("kernels").arr().iter().filter(|s| only_p.map_or(true, |p| s.at("p").u64() == p)).collect();
    let mut primes: Vec<u64> = ks.iter().map(|s| s.at("p").u64()).collect();
    primes.sort();
    primes.dedup();
    let mut pcs: HashMap<u64, Arc<PrimeCtx>> = HashMap::new();
    for &p in &primes {
        pcs.insert(p, Arc::new(prime_ctx(p)));
    }
    std::fs::create_dir_all(&outdir).unwrap();
    let t0 = Instant::now();
    let outs = run_parallel(ks.len(), threads, |i| {
        let s = ks[i];
        let pc = pcs[&s.at("p").u64()].clone();
        let o = run_kernel(&env, &pc, &cen, s, true);
        eprintln!("[{:7.1}s] p={} curve={} L={} {:.1}s", t0.elapsed().as_secs_f64(), s.at("p").u64(), s.at("curve").u64(), s.at("L").u64(), o.secs);
        o
    });
    for &p in &primes {
        let mut body = String::new();
        for (i, o) in outs.iter().enumerate() {
            if ks[i].at("p").u64() == p {
                body.push_str(&o.line);
                body.push('\n');
            }
        }
        let path = format!("{outdir}/run_p{p}.jsonl");
        std::fs::write(&path, &body).unwrap();
        println!("wrote {path} ({} bytes) sha256 {}", body.len(), sha256_hex(body.as_bytes()));
    }
    // timings go to a separate file (not byte-compared)
    let tl: Vec<String> = outs.iter().enumerate().map(|(i, o)| format!("{} {} {} {:.2}", ks[i].at("p").u64(), ks[i].at("curve").u64(), ks[i].at("L").u64(), o.secs)).collect();
    std::fs::write(format!("{outdir}/timings.txt"), tl.join("\n") + "\n").unwrap();
    println!("total wall {:.1}s", t0.elapsed().as_secs_f64());
}

// ---------------------------------------------------------------- known-answer arms at p <= 47

struct TwistRow {
    f: Vec<u64>,
    l: usize,
    t: u64,
    c: i64,
    val: i64,
    l_subsets: Vec<Vec<usize>>,
    p_j: Vec<i64>,
}

fn twist_curves(repo: &str, p: u64) -> Vec<Vec<TwistRow>> {
    let rows = read_lines_json(&format!("{repo}/research/g3_affine_twist_20261121/data/main.jsonl"));
    let mut curves: Vec<Vec<TwistRow>> = vec![];
    for r in rows.iter().filter(|r| r.at("p").u64() == p) {
        let f = poly_u64(r.at("f"));
        let e0 = &r.at("evals").arr()[0];
        let tr = TwistRow {
            f: f.clone(),
            l: r.at("L").u64() as usize,
            t: e0.at("t").u64(),
            c: e0.at("c").i64(),
            val: if e0.at("val").is_null() { -1 } else { e0.at("val").i64() },
            l_subsets: r.at("L_subsets").arr().iter().map(|s| s.arr().iter().map(|x| x.u64() as usize).collect()).collect(),
            p_j: r.at("P").arr().iter().map(|x| x.i64()).collect(),
        };
        match curves.last_mut() {
            Some(cur) if cur[0].f == f => cur.push(tr),
            _ => curves.push(vec![tr]),
        }
    }
    curves
}

fn ka47(args: &[String]) {
    let repo = arg(args, "--repo", DEFAULT_REPO);
    let p: u64 = arg(args, "--p", "47").parse().unwrap();
    let outdir = arg(args, "--outdir", "results");
    let threads: usize = arg(args, "--threads", "4").parse().unwrap();
    let env = load_env(&repo);
    let val_rows = read_lines_json(&format!("{repo}/research/g3_affine_isogeny_20261123/data/validation.jsonl"));
    let curves = twist_curves(&repo, p);
    let pc = prime_ctx(p);
    // kernel ordering check: my stable keys equal the recorded L_subsets of the earlier study
    let mut key_ok = 0;
    let mut key_n = 0;
    for ci in 1..=20usize {
        for tr in &curves[ci] {
            key_n += 1;
            let mine = &env.sg.stable[tr.l];
            let rec = theta::lag_key(&tr.l_subsets);
            if *mine == rec {
                key_ok += 1;
            }
        }
    }
    println!("KA kernel-index check: my stable[L] == recorded L_subsets key on {key_ok}/{key_n} rows");
    let work: Vec<(usize, usize)> = (1..=20).flat_map(|ci| (0..curves[ci].len()).map(move |li| (ci, li))).collect();
    let t0 = Instant::now();
    let outs: Vec<String> = run_parallel(work.len(), threads, |i| {
        let (ci, li) = work[i];
        let tr = &curves[ci][li];
        let rec = val_rows.iter().find(|r| r.at("p").u64() == p && r.at("curve").u64() as usize == ci && r.at("L").u64() as usize == tr.l).expect("recorded row");
        assert!(poly_u64(rec.at("f")) == tr.f);
        let mut rng = stream(SEED, &[p, ci as u64, tr.l as u64, 1001]);
        let b = theta::build(&pc.k, &env.tb, &env.sg, &env.mo, &tr.f, tr.t, &env.sg.stable[tr.l], 0, &mut rng);
        let rec_status = rec.at("status").str().to_string();
        let rec_label = rec.at("label").str().to_string();
        let lab_mine = label_from_val(p, tr.c, tr.val);
        let rec_lab_short = match rec_label.as_str() {
            "jacobian" => "jac",
            "twist" => "twist",
            _ => "degenerate",
        };
        let mut o = format!("{{\"p\":{p},\"curve\":{ci},\"L\":{},\"recorded_label\":\"{rec_label}\",\"label_recomputed_ok\":{},\"recorded_status\":\"{}\",\"status\":\"{}\"", tr.l, jbool(lab_mine == rec_lab_short), rec_status.replace('"', "'"), b.status);
        let rec_ok = rec_status == "ok";
        if let Some(g) = b.g {
            let cx = count_x(&pc, &g);
            let rn: Vec<u64> = poly_u64(rec.at("diag").at("N"));
            let rpx: Vec<i128> = rec.at("P_X").arr().iter().map(|x| x.i64() as i128).collect();
            let pj: Vec<i128> = tr.p_j.iter().map(|&x| x as i128).collect();
            let mut pja = [0i128; 7];
            pja.copy_from_slice(&pj);
            let (m, _, pass) = classify(lab_mine, &cx.pp, &pja);
            o.push_str(&format!(",\"NX\":{},\"recorded_N\":{},\"N_equal\":{},\"PX_equal_recorded\":{},\"match\":\"{m}\",\"pass\":{},\"recorded_ok\":{}", jarr(&cx.n), jarr(&rn), jbool(cx.n.to_vec() == rn), jbool(cx.pp.to_vec() == rpx), jbool(pass), jbool(rec_ok)));
        } else {
            o.push_str(&format!(",\"recorded_ok\":{}", jbool(rec_ok)));
        }
        o.push('}');
        o
    });
    std::fs::create_dir_all(&outdir).unwrap();
    let body = outs.join("\n") + "\n";
    std::fs::write(format!("{outdir}/ka{p}_builder.jsonl"), &body).unwrap();
    let parsed: Vec<J> = outs.iter().map(|l| parse_json(l)).collect();
    let n = parsed.len();
    let ok_rec = parsed.iter().filter(|r| matches!(r.at("recorded_ok"), J::Bool(true))).count();
    let ok_mine = parsed.iter().filter(|r| r.at("status").str() == "ok").count();
    let status_agree = parsed.iter().filter(|r| (r.at("status").str() == "ok") == matches!(r.at("recorded_ok"), J::Bool(true))).count();
    let n_eq = parsed.iter().filter(|r| r.has("N_equal") && matches!(r.at("N_equal"), J::Bool(true))).count();
    let px_eq = parsed.iter().filter(|r| r.has("PX_equal_recorded") && matches!(r.at("PX_equal_recorded"), J::Bool(true))).count();
    let pass = parsed.iter().filter(|r| r.has("pass") && matches!(r.at("pass"), J::Bool(true))).count();
    let lab_ok = parsed.iter().filter(|r| matches!(r.at("label_recomputed_ok"), J::Bool(true))).count();
    println!("KA p={p}: kernels {n}; recorded ok {ok_rec}; mine ok {ok_mine}; status agrees {status_agree}/{n}; recomputed label equals recorded {lab_ok}/{n}");
    println!("KA p={p}: N1,N2,N3 equal recorded on {n_eq}/{ok_rec}; P_X equal recorded on {px_eq}/{ok_rec}; label-test pass {pass}/{ok_rec}; wall {:.1}s", t0.elapsed().as_secs_f64());
    println!("KA output sha256 {}", sha256_hex(body.as_bytes()));
}

/// Counter-only known answer: recount the 311 recorded quartics (flint-era) with this crate's counter.
fn kacount(args: &[String]) {
    let repo = arg(args, "--repo", DEFAULT_REPO);
    let threads: usize = arg(args, "--threads", "4").parse().unwrap();
    let outdir = arg(args, "--outdir", "results");
    let rows = read_lines_json(&format!("{repo}/research/g3_affine_isogeny_20261123/data/validation.jsonl"));
    let okrows: Vec<&J> = rows.iter().filter(|r| r.at("status").str() == "ok").collect();
    let mut primes: Vec<u64> = okrows.iter().map(|r| r.at("p").u64()).collect();
    primes.sort();
    primes.dedup();
    let mut pcs: HashMap<u64, Arc<PrimeCtx>> = HashMap::new();
    for &p in &primes {
        // counter fields only are needed; K is still built (cheap) for the shared struct
        pcs.insert(p, Arc::new(prime_ctx(p)));
    }
    let t0 = Instant::now();
    let res: Vec<(u64, bool, bool)> = run_parallel(okrows.len(), threads, |i| {
        let r = okrows[i];
        let p = r.at("p").u64();
        let pc = &pcs[&p];
        let mut g = [0u64; 15];
        for ent in r.at("G").arr() {
            let e = ent.arr()[0].arr();
            let ix = idx4([e[0].u64() as usize, e[1].u64() as usize, e[2].u64() as usize]);
            g[ix] = ent.arr()[1].u64();
        }
        let cx = count_x(pc, &g);
        let rn = poly_u64(r.at("diag").at("N"));
        let rp: Vec<i128> = r.at("P_X").arr().iter().map(|x| x.i64() as i128).collect();
        (p, cx.n.to_vec() == rn, cx.pp.to_vec() == rp)
    });
    let mut per: std::collections::BTreeMap<u64, (u32, u32, u32)> = Default::default();
    for (p, a, b) in &res {
        let e = per.entry(*p).or_default();
        e.0 += 1;
        e.1 += *a as u32;
        e.2 += *b as u32;
    }
    let mut body = String::new();
    let (mut tn, mut ta, mut tb_) = (0, 0, 0);
    for (p, (n, a, b)) in &per {
        body.push_str(&format!("p={p} quartics={n} N_equal_recorded={a} P_X_equal_recorded={b}\n"));
        tn += n;
        ta += a;
        tb_ += b;
    }
    body.push_str(&format!("TOTAL quartics={tn} N_equal_recorded={ta} P_X_equal_recorded={tb_}\n"));
    std::fs::create_dir_all(&outdir).unwrap();
    std::fs::write(format!("{outdir}/kacount.txt"), &body).unwrap();
    print!("{body}");
    println!("kacount wall {:.1}s sha256 {}", t0.elapsed().as_secs_f64(), sha256_hex(body.as_bytes()));
}

// ---------------------------------------------------------------- analysis of the run files

fn analyze(args: &[String]) {
    let outdir = arg(args, "--outdir", "results");
    let mut files: Vec<String> = std::fs::read_dir(&outdir).unwrap().filter_map(|e| e.ok()).map(|e| e.path().to_string_lossy().to_string()).filter(|n| n.contains("run_p") && n.ends_with(".jsonl")).collect();
    files.sort_by_key(|n| n.rsplit("run_p").next().unwrap().trim_end_matches(".jsonl").parse::<u64>().unwrap());
    let mut summary = String::new();
    summary.push_str("per prime and label stratum (counts are verbatim; informative = P_J != P_J(-T))\n");
    summary.push_str("p     label  n   build_ok  informative  pass  mismatch  uninformative  gates_ok  replay_same  perturb_hits  swap_hits\n");
    let mut tot: std::collections::BTreeMap<String, [u64; 9]> = Default::default();
    let mut mismatches: Vec<String> = vec![];
    let mut non_ok: Vec<String> = vec![];
    for fpath in &files {
        let rows = read_lines_json(fpath);
        let mut per: std::collections::BTreeMap<(u64, String), [u64; 9]> = Default::default();
        for r in &rows {
            let p = r.at("p").u64();
            let label = r.at("label").str().to_string();
            let e = per.entry((p, label.clone())).or_default();
            let tt = tot.entry(label.clone()).or_default();
            let key = format!("p={} curve={} L={} label={}", p, r.at("curve").u64(), r.at("L").u64(), label);
            for x in [&mut e[0], &mut tt[0]] {
                *x += 1;
            }
            let pj: Vec<i128> = r.at("PJ").arr().iter().map(|x| x.i64() as i128).collect();
            let mut pja = [0i128; 7];
            pja.copy_from_slice(&pj);
            let gates = matches!(r.at("NC_equals_census"), J::Bool(true)) && matches!(r.at("nJ_equals_census"), J::Bool(true)) && matches!(r.at("nJ_prime"), J::Bool(true)) && matches!(r.at("J_weil"), J::Bool(true)) && matches!(r.at("c_ok"), J::Bool(true)) && r.at("label_recomputed").str() == label && matches!(r.at("aa"), J::Bool(true));
            if gates {
                e[6] += 1;
                tot.get_mut(&label).unwrap()[6] += 1;
            }
            if r.at("status").str() != "ok" {
                non_ok.push(format!("{key}: status {}", r.at("status").str()));
                continue;
            }
            e[1] += 1;
            tot.get_mut(&label).unwrap()[1] += 1;
            // recompute classification from raw counts (not from the in-run flags)
            let nx: Vec<i128> = r.at("NX").arr().iter().map(|x| x.i64() as i128).collect();
            let (px, integral) = charpoly_from_counts(p as i128, [nx[0], nx[1], nx[2]]);
            assert!(px.to_vec() == r.at("PX").arr().iter().map(|x| x.i64() as i128).collect::<Vec<_>>(), "PX in file differs from recomputation: {key}");
            assert!(integral);
            let (m, inf, pass) = classify(&label, &px, &pja);
            assert!(m == r.at("match").str() && pass == matches!(r.at("pass"), J::Bool(true)), "in-run flags differ from recomputation: {key}");
            let tw = twist_poly(&pja);
            // swap-label control: expected polynomial of the opposite label
            let swapped_label = if label == "jac" { "twist" } else { "jac" };
            let (_, _, swap_pass) = classify(swapped_label, &px, &pja);
            if inf {
                e[2] += 1;
                tot.get_mut(&label).unwrap()[2] += 1;
                if pass {
                    e[3] += 1;
                    tot.get_mut(&label).unwrap()[3] += 1;
                } else {
                    e[4] += 1;
                    tot.get_mut(&label).unwrap()[4] += 1;
                    mismatches.push(format!("{key}: P_X = {} ; P_J = {} ; P_J(-T) = {} ; match={m}", jarr(&px), jarr(&pja), jarr(&tw)));
                }
                if swap_pass {
                    e[8] += 1;
                    tot.get_mut(&label).unwrap()[8] += 1;
                }
            } else {
                e[5] += 1;
                tot.get_mut(&label).unwrap()[5] += 1;
            }
            if r.has("replay") {
                if matches!(r.at("replay").at("same_N"), J::Bool(true)) {
                    e[7] += 1;
                    tot.get_mut(&label).unwrap()[7] += 1;
                }
            }
        }
        for ((p, label), e) in &per {
            // perturb hits recomputed here
            let mut ph = 0u64;
            for r in rows.iter().filter(|r| r.at("p").u64() == *p && r.at("label").str() == label) {
                if r.has("perturb") {
                    let pt = r.at("perturb");
                    if matches!(pt.at("hits_PJ"), J::Bool(true)) || matches!(pt.at("hits_twist"), J::Bool(true)) {
                        ph += 1;
                    }
                }
            }
            summary.push_str(&format!("{:<5} {:<6} {:<3} {:<9} {:<12} {:<5} {:<9} {:<14} {:<9} {:<12} {:<13} {}\n", p, label, e[0], e[1], e[2], e[3], e[4], e[5], e[6], e[7], ph, e[8]));
        }
    }
    summary.push_str("\nTOTAL by label stratum\n");
    for (label, e) in &tot {
        summary.push_str(&format!("{:<6} kernels {} build_ok {} informative {} pass {} mismatch {} uninformative {} gates_ok {} replay_same_N {} swap_label_hits {}\n", label, e[0], e[1], e[2], e[3], e[4], e[5], e[6], e[7], e[8]));
    }
    summary.push_str(&format!("\nbuild failures (status != ok): {}\n", non_ok.len()));
    for n in &non_ok {
        summary.push_str(&format!("  {n}\n"));
    }
    summary.push_str(&format!("mismatches (informative, build ok, label test failed): {}\n", mismatches.len()));
    for m in &mismatches {
        summary.push_str(&format!("  {m}\n"));
    }
    print!("{summary}");
    std::fs::write(format!("{outdir}/summary.txt"), &summary).unwrap();
    println!("summary sha256 {}", sha256_hex(summary.as_bytes()));
}

// ---------------------------------------------------------------- development only: synthetic curves (not census data)

/// Development smoke test on random irreducible septics (not census rows, no label): the quartic built for
/// each stable kernel must have P_X in {P_J, P_J(-T)}. Used to test the builder at p > 47 before the
/// census sample was touched.
fn devsynth(args: &[String]) {
    let repo = arg(args, "--repo", DEFAULT_REPO);
    let p: u64 = arg(args, "--p", "53").parse().unwrap();
    let n: usize = arg(args, "--n", "2").parse().unwrap();
    let seed: u64 = arg(args, "--seed", "7").parse().unwrap();
    let env = load_env(&repo);
    let pc = prime_ctx(p);
    let mut rng = stream(seed, &[p]);
    let mut done = 0;
    while done < n {
        let mut f: Vec<u64> = (0..8).map(|i| if i == 7 { 1 } else { rng.below(p) }).collect();
        if f[0] == 0 {
            f[0] = 1;
        }
        let c7 = field::Ctx::<7>::with_modulus(p, &f[..7]);
        if !c7.is_irreducible_modulus() {
            continue;
        }
        let t = rng.below(p);
        let mut acc = 0u64;
        for &cf in f.iter().rev() {
            acc = (acc * t + cf) % p;
        }
        if acc == 0 {
            continue;
        }
        done += 1;
        let t0 = Instant::now();
        let cj = count_c(&pc, &f);
        let tw = twist_poly(&cj.pp);
        println!("p={p} f={f:?} t={t} NC={:?} integral={} weil={} P_J(1)={} count_c {:.1}s", cj.n, cj.integral, cj.weil, order_of(&cj.pp), t0.elapsed().as_secs_f64());
        for l in 0..2 {
            let t1 = Instant::now();
            let mut r = stream(seed, &[p, done as u64, l as u64]);
            let b = theta::build(&pc.k, &env.tb, &env.sg, &env.mo, &f, t, &env.sg.stable[l], 0, &mut r);
            let tb = t1.elapsed().as_secs_f64();
            match b.g {
                Some(g) => {
                    let t2 = Instant::now();
                    let cx = count_x(&pc, &g);
                    let m = if cx.pp == cj.pp && cx.pp == tw { "both" } else if cx.pp == cj.pp { "J" } else if cx.pp == tw { "twist" } else { "neither" };
                    println!("  L={l} status=ok nsign={} nstab={} build {:.1}s count {:.1}s NX={:?} X_integral={} X_weil={} P_X vs: {m}", b.nsigns, b.nstable, tb, t2.elapsed().as_secs_f64(), cx.n, cx.integral, cx.weil);
                }
                None => println!("  L={l} status={} build {:.1}s", b.status, tb),
            }
        }
    }
}
