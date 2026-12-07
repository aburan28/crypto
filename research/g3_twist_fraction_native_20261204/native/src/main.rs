//! g3chi18: native chi_18 twist label for affine-type (2,2,2) codomains of
//! prime-order genus-3 Jacobians y^2 = f(x), f monic irreducible septic over F_p.
//! Port of `research/g3_affine_twist_20261121` (Python). Commands:
//!
//!   g3chi18 g1-main    FORMULA_DIR MAIN.jsonl      # G1: replay every recorded main row
//!   g3chi18 g1-control FORMULA_DIR CONTROL.jsonl   # G1: replay every recorded control row
//!   g3chi18 main       FORMULA_DIR P NCURVES SEED NCHECK OUT.jsonl
//!   g3chi18 control    FORMULA_DIR P NCURVES SEED OUT.jsonl
//!
//! Label of a codomain: s = kappa_p * chi(f(t)) * chi(S_L), kappa_p = chi_p(-1)
//! (calibrated by the Smith pair-type control at the same prime); S_L = 0: degenerate.

mod census;
mod ff;
mod json;
mod lag;
mod smith;
mod summary;
mod tower;

use ff::*;
use json::{ints, W};
use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use tower::*;

const PAIR_F: &str = "f_000000.json";
const AFF_F: &str = "f_001000.json";
const AFF_F2: &str = "f_110111.json";
const FROB: [usize; 8] = [1, 2, 3, 4, 5, 6, 0, 7];

type Tab = BTreeMap<lag::Key, Vec<[usize; 8]>>;

fn template_masks(fm: &Formula) -> Vec<u8> {
    fm.l_subsets.iter().map(|s| lag::mask(s)).collect()
}

struct Affine {
    fa: Formula,
    fb: Formula,
    tab_a: Tab,
    tab_b: Tab,
    stable: Vec<lag::Key>,
}

fn affine(dir: &str) -> Affine {
    let fa = Formula::load(&format!("{}/{}", dir, AFF_F));
    let fb = Formula::load(&format!("{}/{}", dir, AFF_F2));
    let tab_a = lag::sigma_table(&template_masks(&fa));
    let tab_b = lag::sigma_table(&template_masks(&fb));
    assert_eq!(tab_a.len(), 30);
    assert!(tab_a.keys().eq(tab_b.keys()));
    let stable = lag::stable_keys(&tab_a, &FROB);
    assert_eq!(stable.len(), 2, "exactly two Frobenius-stable affine Lagrangians");
    Affine { fa, fb, tab_a, tab_b, stable }
}

/// u-coordinates of the 8 Weierstrass points after u = 1/(x - t): roots z^{p^k} of f in
/// Kb = F_p[z]/(f), and u_8 = 0 for the point at infinity.
fn u_coords(t: &Tower, tt: u64) -> [E; 8] {
    let k = &t.k;
    let z = k.var();
    let mut roots = vec![z];
    for _ in 0..6 {
        let l = *roots.last().unwrap();
        roots.push(pow(k, &l, t.p as u128));
    }
    assert!(pow(k, roots.last().unwrap(), t.p as u128) == z, "Frobenius orbit of z has length 7");
    let mut us = [k.zero(); 8];
    for i in 0..7 {
        us[i] = inv(k, &k.sub(&roots[i], &k.c(tt as i64)));
    }
    us
}

fn es_of(us: &[E; 8], sig: &[usize; 8]) -> [E; 8] {
    let mut es = [[0u64; DMAX]; 8];
    for i in 0..8 {
        es[i] = us[sig[i]];
    }
    es
}

fn feval(f: &[u64], x: u64, p: u64) -> u64 {
    f.iter().rev().fold(0u64, |v, &c| (v * x + c) % p)
}

fn opt(v: Option<u64>) -> Option<i64> {
    v.map(|x| x as i64)
}

fn read_jsonl(path: &str) -> Vec<json::J> {
    let fh = std::fs::File::open(path).expect("jsonl");
    std::io::BufReader::new(fh).lines().filter_map(|l| l.ok()).filter(|l| !l.trim().is_empty()).map(|l| json::parse(&l)).collect()
}

// ------------------------------------------------------------------ G1: main rows

fn g1_main(dir: &str, path: &str) {
    let af = affine(dir);
    let rows = read_jsonl(path);
    let mut census: BTreeMap<u64, census::Census> = BTreeMap::new();
    let (mut n_rows, mut n_evals, mut bad) = (0usize, 0usize, 0usize);
    let (mut n_census, mut bad_census) = (0usize, 0usize);
    let (mut n_f2, mut bad_f2) = (0usize, 0usize);
    let mut seen_curve: Option<(u64, Vec<u64>)> = None;
    let mut rng = Rng(0x6731);
    // label tallies from the native values (first t per row), to compare with the reference RESULTS.md
    let (mut jac, mut tw, mut dg) = (0usize, 0usize, 0usize);
    let mut cur_labels: BTreeMap<(u64, Vec<u64>), Vec<i64>> = BTreeMap::new();
    for row in &rows {
        let p = row.get("p").unwrap().int() as u64;
        let f: Vec<u64> = row.get("f").unwrap().arr().iter().map(|x| x.int() as u64).collect();
        // census: N1, #J, P once per curve
        if seen_curve.as_ref() != Some(&(p, f.clone())) {
            seen_curve = Some((p, f.clone()));
            let c = census.entry(p).or_insert_with(|| census::Census::new(p));
            let n = c.count_points(&f);
            let (pp, integral) = census::charpoly_from_counts(p as i128, &n);
            let nj: i128 = pp.iter().sum();
            let rec_p: Vec<i128> = row.get("P").unwrap().arr().iter().map(|x| x.int() as i128).collect();
            let ok = integral
                && census::weil_ok(p as i128, &pp)
                && n[0] == row.get("N1").unwrap().int() as i128
                && nj == row.get("nJ").unwrap().int() as i128
                && rec_p == pp.to_vec()
                && census::is_prime(nj as u64)
                && census::is_irreducible(&f, p);
            n_census += 1;
            if !ok {
                bad_census += 1;
                eprintln!("CENSUS MISMATCH p={} f={:?} N={:?} P={:?}", p, f, n, pp);
            }
        }
        // find the stable key with the recorded L_subsets
        let rec_l: Vec<Vec<u8>> = row.get("L_subsets").unwrap().arr().iter().map(|s| s.arr().iter().map(|x| x.int() as u8).collect()).collect();
        let li = row.get("L").unwrap().int() as usize;
        let key = af.stable.iter().find(|k| lag::key_lists(k) == rec_l).expect("recorded L is one of the two stable keys");
        if lag::key_lists(&af.stable[li]) != rec_l {
            eprintln!("L index order differs at p={} f={:?}", p, f);
            bad += 1;
        }
        let mut trng = Rng(p * 1_000_003 + n_rows as u64);
        let t = Tower::new(p, &f, &mut trng);
        for ev in row.get("evals").unwrap().arr() {
            let tt = ev.get("t").unwrap().int() as u64;
            let c_rec = ev.get("c").unwrap().int() as u64;
            let us = u_coords(&t, tt);
            let sig = af.tab_a[key][0];
            let v = eval_formula(&t, &af.fa, &es_of(&us, &sig), None, 1);
            let val = opt(t.in_fp(&v));
            let rec = ev.get("val").unwrap().opt_int();
            if std::ptr::eq(ev, &row.get("evals").unwrap().arr()[0]) {
                let lab = match val {
                    Some(0) | None => 0,
                    Some(x) => legendre(-1, p) * legendre(feval(&f, tt, p) as i64, p) * legendre(x, p),
                };
                match lab {
                    1 => jac += 1,
                    -1 => tw += 1,
                    _ => dg += 1,
                }
                cur_labels.entry((p, f.clone())).or_default().push(lab);
            }
            n_evals += 1;
            let mut ok = val == rec && feval(&f, tt, p) == c_rec;
            // invariances recorded true in the reference; recheck natively
            if ev.get("inv_roots").is_some() {
                let v2 = eval_formula(&t, &af.fa, &es_of(&us, &sig), Some(&mut rng), 1);
                let v3 = eval_formula(&t, &af.fa, &es_of(&us, &sig), None, 3);
                let sigs = &af.tab_a[key];
                let sig2 = sigs[rng.below(sigs.len() as u64) as usize];
                let v4 = eval_formula(&t, &af.fa, &es_of(&us, &sig2), None, 1);
                let sig_b = af.tab_b[key][0];
                let v5 = eval_formula(&t, &af.fb, &es_of(&us, &sig_b), None, 1);
                let f2 = opt(t.in_fp(&v5));
                n_f2 += 1;
                if f2 != ev.get("formula2_val").unwrap().opt_int() {
                    bad_f2 += 1;
                }
                ok &= v2 == v && v3 == v && v4 == v && f2 == val;
            }
            if !ok {
                bad += 1;
                eprintln!("MAIN MISMATCH p={} f={:?} L={} t={} native={:?} recorded={:?}", p, f, li, tt, val, rec);
            }
        }
        n_rows += 1;
    }
    println!(
        "{}",
        W::new()
            .s("check", "g1-main")
            .i("rows", n_rows as i64)
            .i("evals", n_evals as i64)
            .i("mismatches", bad as i64)
            .i("curves_census", n_census as i64)
            .i("census_mismatches", bad_census as i64)
            .i("formula2_checked", n_f2 as i64)
            .i("formula2_mismatches", bad_f2 as i64)
            .i("label_jacobian", jac as i64)
            .i("label_twist", tw as i64)
            .i("label_degenerate", dg as i64)
            .i("curves", cur_labels.len() as i64)
            .i("curves_covered", cur_labels.values().filter(|v| v.iter().any(|&l| l == 1)).count() as i64)
            .b("pass", bad == 0 && bad_census == 0 && bad_f2 == 0)
            .done()
    );
}

// ------------------------------------------------------------------ control helpers

fn pair_setup(dir: &str) -> (Formula, Tab) {
    let fm = Formula::load(&format!("{}/{}", dir, PAIR_F));
    let tab = lag::sigma_table(&template_masks(&fm));
    assert_eq!(tab.len(), 105);
    (fm, tab)
}

fn smith_for(u: &[u64], pairs: &[(u8, u8)], p: u64, fpoly: &[u64]) -> (String, usize, Vec<Vec<i64>>) {
    let pr: Vec<(u64, u64)> = pairs.iter().map(|&(a, b)| (u[a as usize], u[b as usize])).collect();
    let pr4 = [pr[0], pr[1], pr[2], pr[3]];
    match smith::maps_for_pairing(&pr4, p) {
        smith::Maps::Degenerate | smith::Maps::NoSystem => ("degenerate_system".into(), 0, vec![]),
        smith::Maps::List(maps) => {
            let syms: Vec<Vec<i64>> = maps
                .iter()
                .map(|(n, d)| {
                    let mut s = smith::prop4_symbols(n, d, fpoly, p);
                    s.sort();
                    s.dedup();
                    s
                })
                .collect();
            ("ok".into(), maps.len(), syms)
        }
    }
}

fn split_poly(u: &[u64], c: u64, p: u64) -> Vec<u64> {
    let mut f = vec![c % p];
    for &x in u {
        f = census::pmul(&f, &[(p - x % p) % p, 1], p);
    }
    f
}

fn g1_control(dir: &str, path: &str) {
    let (fm, tab) = pair_setup(dir);
    let rows = read_jsonl(path);
    let mut by_pairs: BTreeMap<Vec<(u8, u8)>, lag::Key> = BTreeMap::new();
    for k in tab.keys() {
        by_pairs.insert(lag::pairs_of(k), k.clone());
    }
    let (mut n, mut bad, mut n_smith, mut bad_smith) = (0usize, 0usize, 0usize, 0usize);
    let mut towers: BTreeMap<u64, Tower> = BTreeMap::new();
    for row in &rows {
        let p = row.get("p").unwrap().int() as u64;
        let u: Vec<u64> = row.get("u").unwrap().arr().iter().map(|x| x.int() as u64).collect();
        let c = row.get("c").unwrap().int() as u64;
        let pairs: Vec<(u8, u8)> = row.get("pairs").unwrap().arr().iter().map(|x| (x.arr()[0].int() as u8, x.arr()[1].int() as u8)).collect();
        let key = by_pairs.get(&pairs).expect("pairs determine a pair-type key").clone();
        let fpoly = split_poly(&u, c, p);
        let (status, nmaps, syms) = smith_for(&u, &pairs, p, &fpoly);
        n_smith += 1;
        let rec_deg = row.get("smith").map(|s| s.str() == "degenerate_system").unwrap_or(false);
        let mut ok_s = (status == "degenerate_system") == rec_deg;
        if !rec_deg {
            let rec_n = row.get("n_maps").unwrap().int() as usize;
            let rec_s: Vec<Vec<i64>> = row.get("smith_symbols").unwrap().arr().iter().map(|s| s.arr().iter().map(|x| x.int()).collect()).collect();
            ok_s &= rec_n == nmaps && rec_s == syms;
        }
        if !ok_s {
            bad_smith += 1;
            eprintln!("SMITH MISMATCH p={} u={:?} pairs={:?} native=({},{},{:?})", p, u, pairs, status, nmaps, syms);
        }
        if rec_deg {
            continue;
        }
        let t = towers.entry(p).or_insert_with(|| Tower::new(p, &[0, 1], &mut Rng(p)));
        let es_all: Vec<E> = u.iter().map(|&x| t.k.c(x as i64)).collect();
        let sig = tab[&key][0];
        let mut es = [[0u64; DMAX]; 8];
        for i in 0..8 {
            es[i] = es_all[sig[i]];
        }
        let v = opt(t.in_fp(&eval_formula(t, &fm, &es, None, 1)));
        let rec: Vec<Option<i64>> = row.get("vals").unwrap().arr().iter().map(|x| x.opt_int()).collect();
        n += 1;
        if rec.iter().any(|&r| r != v) {
            bad += 1;
            eprintln!("CONTROL VALUE MISMATCH p={} u={:?} pairs={:?} native={:?} recorded={:?}", p, u, pairs, v, rec);
        }
    }
    println!(
        "{}",
        W::new()
            .s("check", "g1-control")
            .i("rows_with_values", n as i64)
            .i("value_mismatches", bad as i64)
            .i("smith_rows", n_smith as i64)
            .i("smith_mismatches", bad_smith as i64)
            .b("pass", bad == 0 && bad_smith == 0)
            .done()
    );
}

// ------------------------------------------------------------------ new data

/// Stable logical streams: one splitmix64 per (seed, p, stream id).
fn stream(seed: u64, p: u64, id: u64) -> Rng {
    let mut r = Rng(seed ^ (p.wrapping_mul(0x9E37_79B9_7F4A_7C15)) ^ (id.wrapping_mul(0xD1B5_4A32_D192_ED03)));
    r.next();
    r
}

fn run_main(dir: &str, p: u64, ncurves: usize, seed: u64, ncheck: usize, out: &str) {
    let af = affine(dir);
    let cen = census::Census::new(p);
    let mut curves = stream(seed, p, 1);
    let mut tw = stream(seed, p, 2);
    let mut ts = stream(seed, p, 3);
    let mut chk = stream(seed, p, 4);
    let mut fo = std::fs::OpenOptions::new().create(true).append(true).open(out).expect("out");
    let kappa = legendre(-1, p);
    let (mut got, mut draws) = (0usize, 0usize);
    while got < ncurves {
        draws += 1;
        let f = census::random_irreducible_septic(&mut curves, p);
        let n = cen.count_points(&f);
        let (pp, integral) = census::charpoly_from_counts(p as i128, &n);
        assert!(integral && census::weil_ok(p as i128, &pp), "charpoly gate failed p={} f={:?}", p, f);
        let nj: i128 = pp.iter().sum();
        if !census::is_prime(nj as u64) {
            continue;
        }
        got += 1;
        let t0 = std::time::Instant::now();
        let t = Tower::new(p, &f, &mut tw);
        let check = got <= ncheck;
        let t1 = ts.below(p);
        let t2 = loop {
            let x = ts.below(p);
            if x != t1 {
                break x;
            }
        };
        for (li, key) in af.stable.iter().enumerate() {
            let mut evs = Vec::new();
            let tl: Vec<u64> = if check { vec![t1, t2] } else { vec![t1] };
            for &tt in &tl {
                let us = u_coords(&t, tt);
                let sig = af.tab_a[key][0];
                let v = eval_formula(&t, &af.fa, &es_of(&us, &sig), None, 1);
                let val = t.in_fp(&v);
                let ft = feval(&f, tt, p);
                let label = match val {
                    None => None,
                    Some(0) => Some(0),
                    Some(x) => Some(kappa * legendre(ft as i64, p) * legendre(x as i64, p)),
                };
                let mut w = W::new().i("t", tt as i64).i("c", ft as i64).oi("val", opt(val)).oi("label", label);
                if check {
                    let v2 = eval_formula(&t, &af.fa, &es_of(&us, &sig), Some(&mut chk), 1);
                    let v3 = eval_formula(&t, &af.fa, &es_of(&us, &sig), None, 3);
                    let sigs = &af.tab_a[key];
                    let sig2 = sigs[chk.below(sigs.len() as u64) as usize];
                    let v4 = eval_formula(&t, &af.fa, &es_of(&us, &sig2), None, 1);
                    let sig_b = af.tab_b[key][0];
                    let v5 = eval_formula(&t, &af.fb, &es_of(&us, &sig_b), None, 1);
                    w = w.b("inv_roots", v2 == v).b("inv_zeta8", v3 == v).b("inv_sigma", v4 == v).oi("formula2_val", opt(t.in_fp(&v5)));
                }
                evs.push(w.done());
            }
            let row = W::new()
                .s("arm", "main")
                .i("p", p as i64)
                .i("seed", seed as i64)
                .i("curve", got as i64 - 1)
                .i("draw", draws as i64)
                .raw("f", ints(&f))
                .i("N1", n[0] as i64)
                .i("nJ", nj as i64)
                .raw("P", ints(&pp))
                .i("L", li as i64)
                .raw("L_subsets", format!("[{}]", lag::key_lists(key).iter().map(|s| ints(s)).collect::<Vec<_>>().join(",")))
                .i("kappa", kappa)
                .raw("evals", format!("[{}]", evs.join(",")))
                .raw("label_sec", format!("{:.3}", t0.elapsed().as_secs_f64()))
                .done();
            writeln!(fo, "{}", row).unwrap();
        }
        fo.flush().unwrap();
    }
}

fn run_control(dir: &str, p: u64, ncurves: usize, seed: u64, out: &str) {
    let (fm, tab) = pair_setup(dir);
    let mut cur = stream(seed, p, 11);
    let mut sg = stream(seed, p, 12);
    let mut tw = stream(seed, p, 13);
    let t = Tower::new(p, &[0, 1], &mut tw);
    let mut fo = std::fs::OpenOptions::new().create(true).append(true).open(out).expect("out");
    for ci in 0..ncurves {
        // 8 distinct u in F_p and c != 0
        let mut u: Vec<u64> = Vec::new();
        while u.len() < 8 {
            let x = cur.below(p);
            if !u.contains(&x) {
                u.push(x);
            }
        }
        let c = 1 + cur.below(p - 1);
        let fpoly = split_poly(&u, c, p);
        for (key, sigs) in &tab {
            let pairs = lag::pairs_of(key);
            let (status, nmaps, syms) = smith_for(&u, &pairs, p, &fpoly);
            let mut w = W::new()
                .s("arm", "control")
                .i("p", p as i64)
                .i("seed", seed as i64)
                .i("curve", ci as i64)
                .raw("u", ints(&u))
                .i("c", c as i64)
                .raw("pairs", format!("[{}]", pairs.iter().map(|(a, b)| format!("[{},{}]", a, b)).collect::<Vec<_>>().join(",")));
            if status != "ok" {
                w = w.s("smith", &status);
                writeln!(fo, "{}", w.done()).unwrap();
                continue;
            }
            w = w.i("n_maps", nmaps as i64).raw("smith_symbols", format!("[{}]", syms.iter().map(|s| ints(s)).collect::<Vec<_>>().join(",")));
            let mut vals = Vec::new();
            for sig in [sigs[0], sigs[sg.below(sigs.len() as u64) as usize]] {
                let mut es = [[0u64; DMAX]; 8];
                for i in 0..8 {
                    es[i] = t.k.c(u[sig[i]] as i64);
                }
                vals.push(opt(t.in_fp(&eval_formula(&t, &fm, &es, None, 1))));
            }
            w = w.raw("vals", format!("[{}]", vals.iter().map(|v| v.map(|x| x.to_string()).unwrap_or("null".into())).collect::<Vec<_>>().join(",")));
            writeln!(fo, "{}", w.done()).unwrap();
        }
        fo.flush().unwrap();
    }
}

/// Self-test: the Frobenius-orbit sum equals the full sum over F_{p^3} on random septics.
fn selftest_count(p: u64, n: usize, seed: u64) {
    let cen = census::Census::new(p);
    let mut r = stream(seed, p, 99);
    let mut bad = 0usize;
    for _ in 0..n {
        let mut f: Vec<u64> = (0..7).map(|_| r.below(p)).collect();
        f.push(1);
        let a = cen.ext[2].char_sum(&f);
        let b = cen.ext[2].char_sum_full(&f);
        if a != b {
            bad += 1;
            eprintln!("COUNT MISMATCH p={} f={:?} orbit={} full={}", p, f, a, b);
        }
    }
    println!("{}", W::new().s("check", "selftest-count").i("p", p as i64).i("polys", n as i64).i("mismatches", bad as i64).b("pass", bad == 0).done());
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("g1-main") => g1_main(&a[2], &a[3]),
        Some("g1-control") => g1_control(&a[2], &a[3]),
        Some("main") => run_main(&a[2], a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap(), a[6].parse().unwrap(), &a[7]),
        Some("summarize") => summary::summarize(&a[2]),
        Some("selftest-count") => selftest_count(a[2].parse().unwrap(), a[3].parse().unwrap(), a[4].parse().unwrap()),
        Some("control") => run_control(&a[2], a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap(), &a[6]),
        _ => {
            eprintln!("usage: see the module comment in src/main.rs");
            std::process::exit(2);
        }
    }
}
