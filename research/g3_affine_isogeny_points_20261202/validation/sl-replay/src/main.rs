//! sl-replay: an independent evaluator of S_L (and of the label s = kappa_p chi_p(f(t)) chi_p(S_L)) written
//! from the specification of research/g3_affine_twist_20261121 (fpeval.py, derive.py, run.py, formulas/)
//! and validation/CHI18_REPLAY.md. No dependencies. DESIGN.md is the frozen design.
//!
//!   sl-replay selftest
//!   sl-replay run <repo_root> <out_dir>

mod field;
mod json;
mod rng;
mod selftest;
mod sha256;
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

fn pins() -> Vec<(String, &'static str)> {
    vec![
        (format!("{OLD}/fpeval.py"), "3d250f60b7dae88fb957f5152f912cc04fe759cc63c020a8275479b02c4ac3b2"),
        (format!("{OLD}/derive.py"), "2de49d8827c85dadff3793a5888efa188449a3347148945dfe7d88ebaf445011"),
        (format!("{OLD}/run.py"), "d4e855eb988e984b4f572b5cd7941a62072707fd6551765d06095cff36867db5"),
        (format!("{OLD}/formulas/f_001000.json"), "548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62"),
        (format!("{OLD}/formulas/f_110111.json"), "e9d19b0a4489e2ff5fb11fed4c060f340304ebf526a43360963f5b5f81364e1a"),
        (format!("{OLD}/data/main.jsonl"), "3df1c091266d81721caf3cfb2107408c45c4bc7aa4074a1711775c2183556721"),
        (format!("{STUDY}/validation/CHI18_REPLAY.md"), "f729649f1e634a7b250b669d32e78f9144b54aacdd8588fd43f9f42ddd537860"),
        (format!("{STUDY}/data/census_main.jsonl"), "6724d34b6104fb0abe2ea362cdd6c7d05c4a0f8b5c586213584cf47c7e689584"),
        (format!("{STUDY}/data/census_aa.jsonl"), "020fe39f8374b1b657bb124fbaf2641edee59f97de2e5913805165517dffc343"),
        (format!("{STUDY}/native/PROTOCOL_CHI18_CENSUS.md"), "70934c8a9df4bf4f94a3e18c184ef72303a232e389fb5a42f3c9faa8e92b1ff9"),
        (format!("{STUDY}/PLAN_NATIVE_CHI18.md"), "79ea7f94fd9e28185d0362e3d8903c06ade8550c7a433afa9a7e0e40f419bdad"),
    ]
}

#[derive(Clone)]
struct Job {
    l: usize,
    t: u64,
    c_rec: u64,
    val_rec: u64,
    label_rec: Option<String>,
    ls_rec: Option<Vec<Vec<u8>>>,
}

#[derive(Clone)]
struct Row {
    panel: &'static str,
    idx: usize,
    curve: i64,
    p: u64,
    f: [u64; 8],
    jobs: Vec<Job>,
}

fn read(path: &str) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("cannot read {}: {}", path, e))
}

fn parse_f(j: &json::J) -> [u64; 8] {
    let a = j.arr();
    assert!(a.len() == 8, "f must have 8 coefficients");
    let mut f = [0u64; 8];
    for i in 0..8 {
        f[i] = a[i].u64();
    }
    f
}

fn load_census(path: &str, panel: &'static str) -> Vec<Row> {
    let mut rows = Vec::new();
    for (idx, line) in read(path).lines().enumerate() {
        let j = json::parse(line).unwrap();
        let mut jobs = Vec::new();
        for k in j.get("kernels").arr() {
            assert!(k.get("aa").bool(), "recorded aa flag is not true");
            jobs.push(Job {
                l: k.get("L").u64() as usize,
                t: j.get("t").u64(),
                c_rec: j.get("c").u64(),
                val_rec: k.get("val").u64(),
                label_rec: Some(k.get("label").str().to_string()),
                ls_rec: None,
            });
        }
        rows.push(Row { panel, idx, curve: j.get("curve").i64(), p: j.get("p").u64(), f: parse_f(j.get("f")), jobs });
    }
    rows
}

fn load_old(path: &str, panel: &'static str) -> Vec<Row> {
    let mut rows = Vec::new();
    for (idx, line) in read(path).lines().enumerate() {
        let j = json::parse(line).unwrap();
        assert!(j.get("arm").str() == "main");
        let mut ls: Vec<Vec<u8>> = Vec::new();
        for s in j.get("L_subsets").arr() {
            ls.push(s.arr().iter().map(|e| e.u64() as u8).collect());
        }
        let mut jobs = Vec::new();
        for e in j.get("evals").arr() {
            jobs.push(Job {
                l: j.get("L").u64() as usize,
                t: e.get("t").u64(),
                c_rec: e.get("c").u64(),
                val_rec: e.get("val").u64(),
                label_rec: None,
                ls_rec: Some(ls.clone()),
            });
        }
        rows.push(Row { panel, idx, curve: idx as i64, p: j.get("p").u64(), f: parse_f(j.get("f")), jobs });
    }
    rows
}

fn horner(f: &[u64; 8], t: u64, p: u64) -> u64 {
    let mut v = 0u128;
    for i in (0..8).rev() {
        v = (v * t as u128 + f[i] as u128) % p as u128;
    }
    v as u64
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Pert {
    None,
    F1,
    F2,
    F3,
    F4,
    S1,
    S2,
    S3,
    U,
    FPlus,
}

#[derive(Clone)]
struct Cfg {
    name: &'static str,
    seed: u64,
    z8pow: u32,
    sigma: SigmaMode,
    n_random: bool,
    pert: Pert,
}

struct KOut {
    panel: &'static str,
    row: usize,
    curve: i64,
    p: u64,
    l: usize,
    t: u64,
    c_rec: u64,
    c_calc: u64,
    val_rec: u64,
    val: Option<u64>,
    label_rec: Option<String>,
    label: &'static str,
    roots: u64,
}

fn label_of(p: u64, c: u64, val: Option<u64>, kappa_plus: bool) -> &'static str {
    match val {
        None => "notfp",
        Some(0) => "degenerate",
        Some(v) => {
            let kappa = if kappa_plus { 1 } else { legendre(p - 1, p) };
            let s = kappa * legendre(c, p) * legendre(v, p);
            if s == 1 {
                "jac"
            } else {
                "twist"
            }
        }
    }
}

fn perturb_formula(fm: &Formula, pert: Pert) -> Formula {
    let mut g = fm.clone();
    match pert {
        Pert::F1 => g.factors[0][0].0 = (g.factors[0][0].0 + 1) % 8,
        Pert::F2 => g.factors[0][0].0 = (g.factors[0][0].0 + 4) % 8,
        Pert::F3 => {
            g.factors[0].pop();
        }
        Pert::F4 => {
            let v = &mut g.factors[0][0].1;
            let i = v.iter().position(|&e| e != 0).expect("term has a non-zero exponent");
            v[i] = 0;
        }
        _ => {}
    }
    g
}

fn process_row(cfg: &Cfg, row: &Row, tab: &KernelTable, fm: &Formula) -> Vec<KOut> {
    let p = row.p;
    let mut rng = row_stream(cfg.seed, row.idx);
    let mut f_use = row.f;
    if cfg.pert == Pert::FPlus {
        loop {
            f_use[0] = (f_use[0] + 1) % p;
            if is_irreducible_septic(p, &f_use) {
                break;
            }
        }
    }
    let tw = Tower::new(p, &f_use, &mut rng, if cfg.n_random { &NMode::Random } else { &NMode::Smallest });
    let kb = tw.kb();
    let roots = frobenius_roots(kb);
    let mut outs = Vec::new();
    for job in &row.jobs {
        let tm = if cfg.pert == Pert::U { (job.t + 1) % p } else { job.t };
        let tk = kb.from_u64(tm);
        let mut us = [kb.zero(); 8];
        for i in 0..7 {
            us[i] = inv(kb, &kb.sub(&roots[i], &tk));
        }
        // sigma
        let sigma: [u8; 8] = if cfg.pert == Pert::S3 {
            let mut s = [0u8, 1, 2, 3, 4, 5, 6, 7];
            for i in (1..8usize).rev() {
                let j = rng.below(i as u64 + 1) as usize;
                s.swap(i, j);
            }
            s
        } else {
            let key = match cfg.pert {
                Pert::S1 => &tab.stable[1 - job.l],
                Pert::S2 => &tab.nonstable_first,
                _ => &tab.stable[job.l],
            };
            let cl = &tab.classes[key];
            match cfg.sigma {
                SigmaMode::First => cl[0],
                SigmaMode::Last => cl[cl.len() - 1],
                SigmaMode::Random => cl[rng.below(cl.len() as u64) as usize],
            }
        };
        let mut es = [kb.zero(); 8];
        for i in 0..8 {
            es[i] = us[sigma[i] as usize];
        }
        let (v, chk) = eval_formula(&tw, fm, &es, cfg.z8pow, &mut rng);
        let val = tw.in_fp(&v);
        let c_calc = horner(&row.f, job.t, p);
        outs.push(KOut {
            panel: row.panel,
            row: row.idx,
            curve: row.curve,
            p,
            l: job.l,
            t: job.t,
            c_rec: job.c_rec,
            c_calc,
            val_rec: job.val_rec,
            val,
            label_rec: job.label_rec.clone(),
            label: label_of(p, c_calc, val, false),
            roots: chk,
        });
    }
    outs
}

fn run_panel(cfg: &Cfg, rows: &[Row], tab: &KernelTable, fm: &Formula, nthreads: usize) -> Vec<Vec<KOut>> {
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<Vec<KOut>>>> = Mutex::new((0..rows.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..nthreads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= rows.len() {
                    break;
                }
                let o = process_row(cfg, &rows[i], tab, fm);
                results.lock().unwrap()[i] = Some(o);
            });
        }
    });
    results.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect()
}

fn kout_json(o: &KOut) -> String {
    let mut s = String::new();
    write!(
        s,
        "{{\"panel\":\"{}\",\"row\":{},\"curve\":{},\"p\":{},\"L\":{},\"t\":{},\"c_rec\":{},\"c\":{},\"val_rec\":{},\"val\":{},\"fp\":{},",
        o.panel,
        o.row,
        o.curve,
        o.p,
        o.l,
        o.t,
        o.c_rec,
        o.c_calc,
        o.val_rec,
        match o.val {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        },
        o.val.is_some()
    )
    .unwrap();
    match &o.label_rec {
        Some(l) => write!(s, "\"label_rec\":\"{}\",", l).unwrap(),
        None => {}
    }
    write!(s, "\"label\":\"{}\",\"roots\":{}}}", o.label, o.roots).unwrap();
    s
}

fn serialise(outs: &[Vec<KOut>]) -> Vec<u8> {
    let mut b = String::new();
    for r in outs {
        for o in r {
            b.push_str(&kout_json(o));
            b.push('\n');
        }
    }
    b.into_bytes()
}

struct Tally {
    kernels: usize,
    fp: usize,
    val_eq: usize,
    c_eq: usize,
    lab_n: usize,
    lab_eq: usize,
    deg: usize,
}

fn tally(outs: &[Vec<KOut>]) -> BTreeMap<u64, Tally> {
    let mut m: BTreeMap<u64, Tally> = BTreeMap::new();
    for r in outs {
        for o in r {
            let e = m.entry(o.p).or_insert(Tally { kernels: 0, fp: 0, val_eq: 0, c_eq: 0, lab_n: 0, lab_eq: 0, deg: 0 });
            e.kernels += 1;
            if o.val.is_some() {
                e.fp += 1;
            }
            if o.val == Some(o.val_rec) {
                e.val_eq += 1;
            }
            if o.c_calc == o.c_rec {
                e.c_eq += 1;
            }
            if let Some(l) = &o.label_rec {
                e.lab_n += 1;
                if l == o.label {
                    e.lab_eq += 1;
                }
            }
            if o.val == Some(0) {
                e.deg += 1;
            }
        }
    }
    m
}

fn table_text(title: &str, outs: &[Vec<KOut>]) -> (String, usize, usize, usize, usize, usize) {
    let t = tally(outs);
    let mut s = String::new();
    writeln!(s, "{}", title).unwrap();
    writeln!(s, "  p    kernels  in_Fp  val_equal  c_equal  labels_cmp  label_equal  degenerate").unwrap();
    let (mut k, mut f, mut v, mut c, mut ln, mut le) = (0, 0, 0, 0, 0, 0);
    for (p, e) in &t {
        writeln!(s, "  {:<4} {:<8} {:<6} {:<10} {:<8} {:<11} {:<12} {}", p, e.kernels, e.fp, e.val_eq, e.c_eq, e.lab_n, e.lab_eq, e.deg).unwrap();
        k += e.kernels;
        f += e.fp;
        v += e.val_eq;
        c += e.c_eq;
        ln += e.lab_n;
        le += e.lab_eq;
    }
    writeln!(s, "  all  {:<8} {:<6} {:<10} {:<8} {:<11} {:<12}", k, f, v, c, ln, le).unwrap();
    (s, k, f, v, ln, le)
}

fn mismatch_lines(outs: &[Vec<KOut>], limit: usize) -> String {
    let mut s = String::new();
    let mut n = 0;
    for r in outs {
        for o in r {
            let lab_bad = o.label_rec.as_ref().map_or(false, |l| l != o.label);
            if o.val != Some(o.val_rec) || lab_bad || o.c_calc != o.c_rec {
                n += 1;
                if n <= limit {
                    writeln!(s, "    MISMATCH {}", kout_json(o)).unwrap();
                }
            }
        }
    }
    if n > limit {
        writeln!(s, "    ... {} more mismatches not listed", n - limit).unwrap();
    }
    writeln!(s, "    mismatching kernels listed: {} of which {} shown", n, n.min(limit)).unwrap();
    s
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() >= 2 && args[1] == "selftest" {
        let ts = selftest::run_all();
        let mut bad = 0;
        for t in &ts {
            println!("selftest {:<70} {} {}", t.name, if t.ok { "PASS" } else { "FAIL" }, t.detail);
            if !t.ok {
                bad += 1;
            }
        }
        println!("selftest total {} passed {} failed {}", ts.len(), ts.len() - bad, bad);
        std::process::exit(if bad == 0 { 0 } else { 1 });
    } else if args.len() >= 4 && args[1] == "run" {
        cmd_run(&args[2], &args[3]);
    } else if args.len() >= 3 && args[1] == "smoke" {
        cmd_smoke(&args[2]);
    } else {
        eprintln!("usage: sl-replay selftest | run <repo_root> <out_dir>");
        std::process::exit(2);
    }
}

/// Timing and wiring check on the first 3 rows of P_MAIN under R1 (not a validation run).
fn cmd_smoke(root: &str) {
    let fm = load_formula(&json::parse(&read(&format!("{root}/{OLD}/formulas/f_001000.json"))).unwrap());
    let tab = build_table(&fm.l_subsets);
    let main = load_census(&format!("{root}/{STUDY}/data/census_main.jsonl"), "P_MAIN");
    let cfg = Cfg { name: "SMOKE", seed: 20261205, z8pow: 1, sigma: SigmaMode::First, n_random: false, pert: Pert::None };
    let t0 = std::time::Instant::now();
    let outs = run_panel(&cfg, &main[0..3], &tab, &fm, 1);
    for r in &outs {
        for o in r {
            println!("{}", kout_json(o));
        }
    }
    eprintln!("smoke: 3 rows in {:.2}s", t0.elapsed().as_secs_f64());
}

fn cmd_run(root: &str, out_dir: &str) {
    let t_start = std::time::Instant::now();
    let mut sum = String::new();
    macro_rules! say {
        ($($a:tt)*) => {{ let l = format!($($a)*); println!("{}", l); writeln!(sum, "{}", l).unwrap(); }};
    }
    std::fs::create_dir_all(out_dir).unwrap();
    let nthreads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(4);

    say!("sl-replay run; DESIGN.md frozen design; no timings are written to stdout");
    // 1. self-tests
    let ts = selftest::run_all();
    let mut bad = 0;
    for t in &ts {
        say!("selftest {:<70} {} {}", t.name, if t.ok { "PASS" } else { "FAIL" }, t.detail);
        if !t.ok {
            bad += 1;
        }
    }
    say!("C8 selftests: {} total, {} passed, {} failed", ts.len(), ts.len() - bad, bad);
    if bad > 0 {
        eprintln!("self-tests failed; refusing to run");
        std::process::exit(1);
    }

    // 2. pinned inputs
    for (rel, want) in pins() {
        let got = sha256_hex(&std::fs::read(format!("{root}/{rel}")).unwrap());
        say!("pin {} {} {}", if got == want { "OK  " } else { "DIFF" }, got, rel);
        if got != want {
            eprintln!("pinned input differs; refusing to run");
            std::process::exit(1);
        }
    }

    // 3. formula and kernel table
    let fm = load_formula(&json::parse(&read(&format!("{root}/{OLD}/formulas/f_001000.json"))).unwrap());
    let mut hist_e = [0usize; 3];
    let mut hist_k = [0usize; 8];
    let mut nterms = 0;
    for fp in &fm.factors {
        for (k, v) in fp {
            hist_k[*k as usize] += 1;
            nterms += 1;
            for e in v.iter() {
                hist_e[*e as usize] += 1;
            }
        }
    }
    say!("formula f_001000: {} factors, {} terms, exponent histogram (0,1,2) = {:?}, zeta8 exponent histogram k=0..7 = {:?}", fm.factors.len(), nterms, hist_e, hist_k);
    let tab = build_table(&fm.l_subsets);
    let mut sizes: Vec<usize> = tab.classes.values().map(|v| v.len()).collect();
    sizes.sort();
    sizes.dedup();
    say!("kernel table: {} permutations, {} classes, class sizes {:?}, {} stable classes", tab.nperm, tab.classes.len(), sizes, tab.stable.len());
    for (i, k) in tab.stable.iter().enumerate() {
        say!("  stable kernel L={}: {:?}  first sigma {:?}  last sigma {:?}  class size {}", i, order_key(k), tab.classes[k][0], tab.classes[k][tab.classes[k].len() - 1], tab.classes[k].len());
    }
    say!("  first non-stable key (NC-S2): {:?}", order_key(&tab.nonstable_first));
    assert!(tab.nperm == 40320 && tab.classes.len() == 30 && sizes == vec![1344] && tab.stable.len() == 2);

    // 4. panels and input checks (C1, C7 ordering)
    let main = load_census(&format!("{root}/{STUDY}/data/census_main.jsonl"), "P_MAIN");
    let aa = load_census(&format!("{root}/{STUDY}/data/census_aa.jsonl"), "P_AA");
    let old = load_old(&format!("{root}/{OLD}/data/main.jsonl"), "P_OLD");
    let census: Vec<Row> = main.iter().chain(aa.iter()).cloned().collect();
    for (name, rows) in [("P_MAIN", &main), ("P_AA", &aa), ("P_OLD", &old)] {
        let nk: usize = rows.iter().map(|r| r.jobs.len()).sum();
        let mut irr = 0;
        let mut ceq = 0;
        let mut lbad = 0;
        let mut ls_eq = 0;
        let mut ls_n = 0;
        for r in rows.iter() {
            if is_irreducible_septic(r.p, &r.f) {
                irr += 1;
            }
            for j in &r.jobs {
                if horner(&r.f, j.t, r.p) == j.c_rec {
                    ceq += 1;
                }
                if j.l > 1 {
                    lbad += 1;
                }
                if let Some(ls) = &j.ls_rec {
                    ls_n += 1;
                    if j.l <= 1 && order_key(&tab.stable[j.l]) == *ls {
                        ls_eq += 1;
                    }
                }
            }
        }
        say!("C1 {}: rows {}, kernels {}, f irreducible {}/{}, recorded c = f(t) on {}/{}, L outside {{0,1}}: {}", name, rows.len(), nk, irr, rows.len(), ceq, nk, lbad);
        if ls_n > 0 {
            say!("C7a {}: my stable-key ordering equals the recorded L_subsets on {}/{} evaluations", name, ls_eq, ls_n);
        }
    }

    // 5. runs
    let cfgs = [
        Cfg { name: "R1", seed: 20261205, z8pow: 1, sigma: SigmaMode::First, n_random: false, pert: Pert::None },
        Cfg { name: "R1b", seed: 20261205, z8pow: 1, sigma: SigmaMode::First, n_random: false, pert: Pert::None },
        Cfg { name: "AA1", seed: 20261251, z8pow: 3, sigma: SigmaMode::Last, n_random: true, pert: Pert::None },
        Cfg { name: "AA2", seed: 20261252, z8pow: 5, sigma: SigmaMode::Random, n_random: true, pert: Pert::None },
        Cfg { name: "AA3", seed: 20261253, z8pow: 7, sigma: SigmaMode::Random, n_random: true, pert: Pert::None },
    ];
    let mut hashes: Vec<(String, String)> = Vec::new();
    let mut r1_bytes: Vec<(String, Vec<u8>)> = Vec::new();
    let mut r1_outs: Vec<(&'static str, Vec<Vec<KOut>>)> = Vec::new();
    let mut allok = true;
    let panels: [(&'static str, &Vec<Row>); 3] = [("P_MAIN", &main), ("P_AA", &aa), ("P_OLD", &old)];
    let mut roots_total = 0u64;
    for cfg in cfgs.iter() {
        let t0 = std::time::Instant::now();
        say!("== run {} seed {} z8pow {} sigma {} n {} ==", cfg.name, cfg.seed, cfg.z8pow,
            match cfg.sigma { SigmaMode::First => "first", SigmaMode::Last => "last", SigmaMode::Random => "random-in-class" },
            if cfg.n_random { "random non-residue" } else { "smallest non-residue" });
        for (pname, rows) in panels.iter() {
            let outs = run_panel(cfg, rows, &tab, &fm, nthreads);
            let bytes = serialise(&outs);
            let file = format!("{}/{}_{}.jsonl", out_dir, cfg.name, pname);
            std::fs::write(&file, &bytes).unwrap();
            hashes.push((format!("{}_{}.jsonl", cfg.name, pname), sha256_hex(&bytes)));
            let (txt, k, f, v, ln, le) = table_text(&format!("  {} {}", cfg.name, pname), &outs);
            say!("{}", txt.trim_end());
            roots_total += outs.iter().flat_map(|r| r.iter()).map(|o| o.roots).sum::<u64>();
            let ok_here = f == k && v == k && (ln == 0 || le == ln);
            if !ok_here {
                allok = false;
                say!("{}", mismatch_lines(&outs, 40).trim_end());
            }
            say!("  {} {}: in_Fp {}/{}, val equal {}/{}, label equal {}/{} -> {}", cfg.name, pname, f, k, v, k, le, ln, if ok_here { "ALL MATCH" } else { "MISMATCHES PRESENT" });
            if cfg.name == "R1" {
                r1_bytes.push((pname.to_string(), bytes));
                r1_outs.push((pname, outs));
            } else if cfg.name == "R1b" {
                let (_, b0) = r1_bytes.iter().find(|(n, _)| n == pname).unwrap();
                let same = *b0 == bytes;
                say!("C6 {}: R1b output byte-identical to R1: {} (sha256 {})", pname, same, sha256_hex(&bytes));
                if !same {
                    allok = false;
                }
            }
        }
        eprintln!("run {} took {:.1}s", cfg.name, t0.elapsed().as_secs_f64());
    }
    say!("fourth roots verified r^4=d across the five runs: {}", roots_total);

    // 6. negative controls on the census panels (P_MAIN + P_AA)
    say!("== negative controls (seed 20261261, R1 settings otherwise; census panels P_MAIN + P_AA, 2200 kernels) ==");
    let controls: [(&'static str, Pert); 9] = [
        ("NC-F1", Pert::F1),
        ("NC-F2", Pert::F2),
        ("NC-F3", Pert::F3),
        ("NC-F4", Pert::F4),
        ("NC-S1", Pert::S1),
        ("NC-S2", Pert::S2),
        ("NC-S3", Pert::S3),
        ("NC-U", Pert::U),
        ("NC-f", Pert::FPlus),
    ];
    let mut ctrl_ok = true;
    for (name, pert) in controls.iter() {
        let cfg = Cfg { name, seed: 20261261, z8pow: 1, sigma: SigmaMode::First, n_random: false, pert: *pert };
        let fmp = perturb_formula(&fm, *pert);
        let outs = run_panel(&cfg, &census, &tab, &fmp, nthreads);
        let bytes = serialise(&outs);
        std::fs::write(format!("{}/{}_CENSUS.jsonl", out_dir, name), &bytes).unwrap();
        hashes.push((format!("{}_CENSUS.jsonl", name), sha256_hex(&bytes)));
        let mut k = 0;
        let mut mis = 0;
        let mut notfp = 0;
        let mut equal = 0;
        let mut perprime: BTreeMap<u64, (usize, usize)> = BTreeMap::new();
        for r in &outs {
            for o in r {
                k += 1;
                let e = perprime.entry(o.p).or_insert((0, 0));
                e.0 += 1;
                if o.val.is_none() {
                    notfp += 1;
                }
                if o.val == Some(o.val_rec) {
                    equal += 1;
                } else {
                    mis += 1;
                    e.1 += 1;
                }
            }
        }
        let pass = mis >= 1 && (mis as f64) >= 0.9 * k as f64;
        if !pass {
            ctrl_ok = false;
        }
        say!("  {:<6} kernels {} mismatches {} (not in F_p {}) equal {} -> {}   per prime mismatches {:?}", name, k, mis, notfp, equal, if pass { "mismatches appear (control behaves)" } else { "CONTROL FAILED" }, perprime.iter().map(|(p, (n, m))| format!("{}:{}/{}", p, m, n)).collect::<Vec<_>>());
    }
    // NC-K: kappa = +1 on the R1 values
    {
        let mut bad3 = 0usize;
        let mut ok3 = 0usize;
        let mut bad1 = 0usize;
        let mut ok1 = 0usize;
        for (pname, outs) in &r1_outs {
            if *pname == "P_OLD" {
                continue;
            }
            for r in outs {
                for o in r {
                    let lk = label_of(o.p, o.c_calc, o.val, true);
                    let rec = o.label_rec.as_ref().unwrap();
                    if o.val == Some(0) {
                        continue;
                    }
                    let differ = lk != rec;
                    if o.p % 4 == 3 {
                        if differ { bad3 += 1 } else { ok3 += 1 }
                    } else if differ {
                        bad1 += 1
                    } else {
                        ok1 += 1
                    }
                }
            }
        }
        let pass = bad3 > 0 && ok3 == 0 && bad1 == 0;
        if !pass {
            ctrl_ok = false;
        }
        say!("  NC-K   label with kappa=+1: non-degenerate kernels p=3 mod 4: {} differ, {} agree; p=1 mod 4: {} differ, {} agree -> {}", bad3, ok3, bad1, ok1, if pass { "differs exactly where predicted" } else { "CONTROL FAILED" });
    }
    say!("C9 negative controls: {}", if ctrl_ok { "all behave (mismatches appear)" } else { "AT LEAST ONE CONTROL FAILED" });

    // 7. hashes
    let mut hs = String::new();
    for (n, h) in &hashes {
        writeln!(hs, "{}  {}", h, n).unwrap();
    }
    std::fs::write(format!("{}/HASHES.txt", out_dir), &hs).unwrap();
    say!("output hashes (sha256, per-kernel files are not committed):");
    for (n, h) in &hashes {
        say!("  {}  {}", h, n);
    }
    say!("verdict inputs: runs-all-match {}, controls-ok {}", allok, ctrl_ok);
    std::fs::write(format!("{}/SUMMARY.txt", out_dir), &sum).unwrap();
    eprintln!("total {:.1}s with {} threads", t_start.elapsed().as_secs_f64(), nthreads);
}
