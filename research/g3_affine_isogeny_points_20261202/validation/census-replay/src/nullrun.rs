//! `null`: fair-coin null and power control for the label rule (red-team R4).
//!
//! FROZEN DESIGN (written and hashed before the first run; see PROTOCOL_NULL.md):
//!   instances      the 1000 main-panel curves (observed r, usable-kernel, agreement come from them) and the
//!                  100 A/A-panel curves (needed for the A/A clause of the frozen rule).
//!   null A         every kernel with recorded S_L != 0 gets a fair coin (+1 jac / -1 twist); recorded S_L = 0
//!                  kernels stay degenerate (the degenerate rate is data, not a label decision).
//!   null B         literal reading: all 2000 (resp. 200) kernels get a fair coin, no degenerate kernel.
//!   RNG            SplitMix64, master seed 20261205. Stream seed for (panel, prime p, replicate rep) is
//!                  seed + panel*2^40 + 1000003*p + 1000000007*rep  (wrapping u64), one stream per prime per
//!                  replicate, one output drawn per kernel in order (curve number ascending, L = 0 then 1)
//!                  whether or not the kernel is degenerate, so null A and null B share the draws.
//!                  coin = +1 iff (output >> 11) < q * 2^53 ; q = 1/2 means output bit 63 is 0.
//!   panels         0 main coin null, 1 A/A coin null, 3 label-shuffle (p = 0), 4+i main alternative q_i,
//!                  20+i A/A alternative q_i.
//!   replicates     100000 (coin null), 100000 (shuffle), 20000 per alternative.
use crate::data::{self, Row};
use crate::gates::label;
use crate::stats::*;

const SEED: u64 = 20261205;
const B_NULL: usize = 100_000;
const B_SHUF: usize = 100_000;
const B_POWER: usize = 20_000;
const ALTS: [f64; 5] = [0.50, 0.516, 0.55, 0.60, 0.70];
const TWO53: f64 = 9007199254740992.0;

struct Curve {
    p: u64,
    nd: [bool; 2],
    obs: [i32; 2], // observed labels under kappa = chi_p(-1)
}

struct Panel {
    curves: Vec<Curve>,
    groups: Vec<(u64, usize, usize)>, // (p, start, end) into curves
}

fn build(rows: &[Row]) -> Panel {
    let mut idx: Vec<usize> = (0..rows.len()).collect();
    idx.sort_by_key(|&i| (rows[i].p, rows[i].curve));
    let mut curves = Vec::new();
    for &i in &idx {
        let r = &rows[i];
        let obs = [label(r.p, r.c, r.k[0].val, true), label(r.p, r.c, r.k[1].val, true)];
        curves.push(Curve { p: r.p, nd: [r.k[0].val != 0, r.k[1].val != 0], obs });
    }
    let mut groups = Vec::new();
    let mut s = 0;
    while s < curves.len() {
        let mut e = s;
        while e < curves.len() && curves[e].p == curves[s].p {
            e += 1;
        }
        groups.push((curves[s].p, s, e));
        s = e;
    }
    Panel { curves, groups }
}

fn stream_seed(panel: u64, p: u64, rep: u64) -> u64 {
    SEED.wrapping_add(panel << 40)
        .wrapping_add(1_000_003u64.wrapping_mul(p))
        .wrapping_add(1_000_000_007u64.wrapping_mul(rep))
}

#[derive(Default, Clone, Copy, Debug)]
struct Cnt {
    jac: u32,
    nd: u32,
    usable: u32,
    both: u32,
    agree: u32,
    sh_jac: u32, // primes 53 and 59 only
    sh_nd: u32,
}

fn add(c: &mut Cnt, l: [i32; 2], p: u64) {
    let shared = p == 53 || p == 59;
    for &x in &l {
        if x != 0 {
            c.nd += 1;
            if shared {
                c.sh_nd += 1;
            }
        }
        if x == 1 {
            c.jac += 1;
            if shared {
                c.sh_jac += 1;
            }
        }
    }
    if l[0] == 1 || l[1] == 1 {
        c.usable += 1;
    }
    if l[0] != 0 && l[1] != 0 {
        c.both += 1;
        if l[0] == l[1] {
            c.agree += 1;
        }
    }
}

fn observed(panel: &Panel) -> Cnt {
    let mut c = Cnt::default();
    for cv in &panel.curves {
        add(&mut c, cv.obs, cv.p);
    }
    c
}

/// One replicate: counts under null A (degenerate kept) and null B (all kernels coins), same draws.
fn replicate(panel: &Panel, panel_id: u64, rep: u64, q: f64) -> (Cnt, Cnt) {
    let thr = q * TWO53;
    let (mut a, mut b) = (Cnt::default(), Cnt::default());
    for &(p, s, e) in &panel.groups {
        let mut g = Sm64(stream_seed(panel_id, p, rep));
        for cv in &panel.curves[s..e] {
            let mut lb = [0i32; 2];
            let mut la = [0i32; 2];
            for k in 0..2 {
                let u = g.next();
                let coin = if ((u >> 11) as f64) < thr { 1 } else { -1 };
                lb[k] = coin;
                la[k] = if cv.nd[k] { coin } else { 0 };
            }
            add(&mut a, la, p);
            add(&mut b, lb, p);
        }
    }
    (a, b)
}

fn overlaps(lo1: f64, hi1: f64, lo2: f64, hi2: f64) -> bool {
    lo1 <= hi2 && lo2 <= hi1
}

/// The frozen decision rule of native/PROTOCOL_CHI18_CENSUS.md (clauses that a label noise could pass):
/// (a) A/A: Wilson intervals of r at the shared primes, main vs A/A panel, overlap;
/// (b) the at-least-one-usable Wilson interval overlaps [0.727, 0.786];
/// (c) the agreement fraction is consistent with independent kernels: its Wilson interval contains 0.5.
fn rule(main: &Cnt, aa: &Cnt, ncurves: usize) -> (bool, bool, bool) {
    let (_, l1, h1) = wilson(main.sh_jac as f64, main.sh_nd as f64);
    let (_, l2, h2) = wilson(aa.jac as f64, aa.nd as f64);
    let a = overlaps(l1, h1, l2, h2);
    let (_, lu, hu) = wilson(main.usable as f64, ncurves as f64);
    let b = overlaps(lu, hu, 0.727, 0.786);
    let (_, lg, hg) = wilson(main.agree as f64, main.both as f64);
    let c = lg <= 0.5 && hg >= 0.5;
    (a, b, c)
}

fn pctl(sorted: &[u32], q: f64) -> u32 {
    let i = ((sorted.len() as f64) * q).floor() as usize;
    sorted[i.min(sorted.len() - 1)]
}

fn fnv(h: &mut u64, x: u64) {
    *h ^= x;
    *h = h.wrapping_mul(0x100000001b3);
}

struct Stat<'a> {
    name: &'a str,
    denom_null: usize,     // number of trials per replicate in the null
    obs: usize,            // observed count
    obs_denom: usize,      // observed denominator
    pmf: Option<Vec<f64>>, // exact null pmf at denom_null, when one is available
    v: Vec<u32>,           // per-replicate counts
}

fn report(s: &Stat) {
    let n = s.v.len() as f64;
    let d = s.denom_null as f64;
    let mc_mean = s.v.iter().map(|&x| x as f64).sum::<f64>() / n;
    let mc_sd = (s.v.iter().map(|&x| (x as f64 - mc_mean).powi(2)).sum::<f64>() / n).sqrt();
    let mut sorted = s.v.clone();
    sorted.sort();
    let (lo, hi) = (pctl(&sorted, 0.025), pctl(&sorted, 0.975));
    let (mu, sd, exact_known) = match &s.pmf {
        Some(p) => {
            let (m, sdv) = pmf_mean_sd(p);
            (m, sdv, true)
        }
        None => (mc_mean, mc_sd, false),
    };
    let of = s.obs as f64 / s.obs_denom as f64;
    let dev = (of - mu / d).abs();
    let cnt = s.v.iter().filter(|&&x| (x as f64 / d - mu / d).abs() >= dev - 1e-12).count();
    let mcp = (1.0 + cnt as f64) / (n + 1.0);
    let (_, wl, wh) = wilson(s.obs as f64, s.obs_denom as f64);
    println!("  {}", s.name);
    println!("    observed            {}/{} = {:.4}  Wilson95 [{:.4}, {:.4}]", s.obs, s.obs_denom, of, wl, wh);
    println!("    null centre ({})    {:.2}/{} = {:.4}   SD {:.3} counts = {:.4}   z of observed = {:+.2}", if exact_known { "exact" } else { "MC   " }, mu, s.denom_null, mu / d, sd, sd / d, (of - mu / d) / (sd / d));
    println!("    null MC             mean {:.2} = {:.4}   SD {:.3} = {:.4}   central 95% [{}, {}] = [{:.4}, {:.4}]", mc_mean, mc_mean / d, mc_sd, mc_sd / d, lo, hi, lo as f64 / d, hi as f64 / d);
    println!("    observed fraction inside null MC central 95%: {}   observed Wilson interval contains null centre: {}", of >= lo as f64 / d && of <= hi as f64 / d, wl <= mu / d && mu / d <= wh);
    match (&s.pmf, s.obs_denom == s.denom_null) {
        (Some(p), true) => println!("    two-sided p: exact {:.4}   MC (B={}) {:.4}", exact_two_sided(p, s.obs), s.v.len(), mcp),
        _ => println!("    two-sided p: MC (B={}) {:.4}   (no exact value: denominators differ or no closed form)", s.v.len(), mcp),
    }
}

pub fn run(study: &str, _out: &str) {
    let main_rows = data::load(&format!("{}/data/census_main.jsonl", study));
    let aa_rows = data::load(&format!("{}/data/census_aa.jsonl", study));
    let main = build(&main_rows);
    let aa = build(&aa_rows);
    let nc = main.curves.len();
    let ob = observed(&main);
    let oa = observed(&aa);
    println!("seed {}  SplitMix64  B_null {}  B_shuffle {}  B_power {} per alternative", SEED, B_NULL, B_SHUF, B_POWER);
    println!("observed main: jac {} of nd {}  usable {} of {}  agree {} of both {}  (shared primes 53,59: jac {} of {})", ob.jac, ob.nd, ob.usable, nc, ob.agree, ob.both, ob.sh_jac, ob.sh_nd);
    println!("observed A/A : jac {} of nd {}", oa.jac, oa.nd);
    let (ra, rb, rc) = rule(&ob, &oa, nc);
    println!("frozen rule on the observed data: A/A overlap {}  at-least-one overlaps [0.727,0.786] {}  agreement interval contains 0.5 {}", ra, rb, rc);

    // exact null distributions
    let lf = ln_fact_table(3000);
    let ks: Vec<usize> = main.curves.iter().map(|c| c.nd[0] as usize + c.nd[1] as usize).collect();
    let n_nd: usize = ks.iter().sum();
    let n_both = ks.iter().filter(|&&k| k == 2).count();
    assert_eq!(n_nd as u32, ob.nd);
    assert_eq!(n_both as u32, ob.both);
    let ps_a: Vec<f64> = ks.iter().map(|&k| 1.0 - 0.5f64.powi(k as i32)).collect();

    // ---- coin null ----
    let mut va = (Vec::new(), Vec::new(), Vec::new()); // A: jac, usable, agree
    let mut vb = (Vec::new(), Vec::new(), Vec::new());
    let (mut passa, mut passb) = ([0usize; 4], [0usize; 4]); // a, b, c, all
    let mut h = 0xcbf29ce484222325u64;
    for rep in 0..B_NULL as u64 {
        let (ma, mb) = replicate(&main, 0, rep, 0.5);
        let (aa_a, aa_b) = replicate(&aa, 1, rep, 0.5);
        va.0.push(ma.jac);
        va.1.push(ma.usable);
        va.2.push(ma.agree);
        vb.0.push(mb.jac);
        vb.1.push(mb.usable);
        vb.2.push(mb.agree);
        for x in [ma.jac, ma.usable, ma.agree, mb.jac, mb.usable, mb.agree] {
            fnv(&mut h, x as u64);
        }
        let (a1, b1, c1) = rule(&ma, &aa_a, nc);
        let (a2, b2, c2) = rule(&mb, &aa_b, nc);
        for (arr, (x, y, z)) in [(&mut passa, (a1, b1, c1)), (&mut passb, (a2, b2, c2))] {
            arr[0] += x as usize;
            arr[1] += y as usize;
            arr[2] += z as usize;
            arr[3] += (x && y && z) as usize;
        }
    }
    println!("\nreplicate-stat FNV-1a hash (replay check): {:016x}", h);

    println!("\n=== COIN NULL A: S_L = 0 kernels stay degenerate, other kernels are fair coins (B = {}) ===", B_NULL);
    report(&Stat { name: "r: Jacobian kernels among non-degenerate kernels", denom_null: n_nd, obs: ob.jac as usize, obs_denom: n_nd, pmf: Some(binom_pmf(n_nd, 0.5, &lf)), v: va.0.clone() });
    report(&Stat { name: "usable: curves with at least one Jacobian kernel", denom_null: nc, obs: ob.usable as usize, obs_denom: nc, pmf: Some(pois_binom_pmf(&ps_a)), v: va.1.clone() });
    report(&Stat { name: "agreement: curves whose two kernels carry equal labels (both non-degenerate)", denom_null: n_both, obs: ob.agree as usize, obs_denom: n_both, pmf: Some(binom_pmf(n_both, 0.5, &lf)), v: va.2.clone() });
    println!("  frozen rule passes under null A: A/A clause {:.4}  at-least-one clause {:.4}  agreement clause {:.4}  ALL THREE {:.4}", passa[0] as f64 / B_NULL as f64, passa[1] as f64 / B_NULL as f64, passa[2] as f64 / B_NULL as f64, passa[3] as f64 / B_NULL as f64);

    println!("\n=== COIN NULL B (literal): all kernels are fair coins, no degenerate kernel (B = {}) ===", B_NULL);
    println!("  (the observed r is over 1973 non-degenerate kernels; here r is over 2000 coins, so compare fractions)");
    report(&Stat { name: "r: Jacobian kernels among 2000 coin kernels (observed r is 977 of 1973)", denom_null: 2000, obs: ob.jac as usize, obs_denom: n_nd, pmf: Some(binom_pmf(2000, 0.5, &lf)), v: vb.0.clone() });
    report(&Stat { name: "usable: curves with at least one Jacobian kernel", denom_null: nc, obs: ob.usable as usize, obs_denom: nc, pmf: Some(binom_pmf(nc, 0.75, &lf)), v: vb.1.clone() });
    report(&Stat { name: "agreement fraction: equal labels among 1000 curves (observed is 493 of 973 both-non-degenerate)", denom_null: nc, obs: ob.agree as usize, obs_denom: n_both, pmf: Some(binom_pmf(nc, 0.5, &lf)), v: vb.2.clone() });
    println!("  frozen rule passes under null B: A/A clause {:.4}  at-least-one clause {:.4}  agreement clause {:.4}  ALL THREE {:.4}", passb[0] as f64 / B_NULL as f64, passb[1] as f64 / B_NULL as f64, passb[2] as f64 / B_NULL as f64, passb[3] as f64 / B_NULL as f64);

    // ---- label-shuffle (permutation) null: observed labels permuted over the non-degenerate kernel positions ----
    let mut pos: Vec<usize> = Vec::new();
    let mut labs: Vec<i32> = Vec::new();
    for (i, c) in main.curves.iter().enumerate() {
        for k in 0..2 {
            if c.nd[k] {
                pos.push(2 * i + k);
                labs.push(c.obs[k]);
            }
        }
    }
    let mut su = Vec::new();
    let mut sg = Vec::new();
    let mut flat = vec![0i32; 2 * nc];
    for rep in 0..B_SHUF as u64 {
        let mut g = Sm64(stream_seed(3, 0, rep));
        let mut l = labs.clone();
        for i in (1..l.len()).rev() {
            let j = (g.next() % (i as u64 + 1)) as usize;
            l.swap(i, j);
        }
        for x in flat.iter_mut() {
            *x = 0;
        }
        for (k, &ps) in pos.iter().enumerate() {
            flat[ps] = l[k];
        }
        let mut c = Cnt::default();
        for i in 0..nc {
            add(&mut c, [flat[2 * i], flat[2 * i + 1]], 0);
        }
        su.push(c.usable);
        sg.push(c.agree);
    }
    println!("\n=== LABEL-SHUFFLE (permutation) NULL: the 1973 observed non-degenerate labels (977 jac, 996 twist) permuted over the same kernel positions (B = {}) ===", B_SHUF);
    println!("  (r is fixed at 977/1973 by construction; this null tests the pairing of the two kernels of a curve)");
    report(&Stat { name: "usable: curves with at least one Jacobian kernel", denom_null: nc, obs: ob.usable as usize, obs_denom: nc, pmf: None, v: su });
    report(&Stat { name: "agreement (both non-degenerate)", denom_null: n_both, obs: ob.agree as usize, obs_denom: n_both, pmf: None, v: sg });

    // ---- power against alternatives (degenerate kept), main + A/A panels, B_POWER each ----
    let (mu_us, _) = pmf_mean_sd(&pois_binom_pmf(&ps_a));
    println!("\n=== POWER of the coin-null test and of the frozen rule against labels that are NOT fair coins (degenerate kept, independent kernels, P(jac) = q) ===");
    println!("  detect-r: Wilson95 of r excludes 0.5 ;  detect-usable: Wilson95 of usable/1000 excludes the null-A expectation {:.4} ;  rule-fails: not all three frozen clauses hold", mu_us / nc as f64);
    println!("  {:>7} {:>10} {:>14} {:>11}", "q", "detect-r", "detect-usable", "rule-fails");
    for (qi, &q) in ALTS.iter().enumerate() {
        let (mut d1, mut d2, mut d3) = (0usize, 0usize, 0usize);
        for rep in 0..B_POWER as u64 {
            let (ma, _) = replicate(&main, 4 + qi as u64, rep, q);
            let (aa_a, _) = replicate(&aa, 20 + qi as u64, rep, q);
            let (_, l, hh) = wilson(ma.jac as f64, ma.nd as f64);
            if l > 0.5 || hh < 0.5 {
                d1 += 1;
            }
            let (_, lu, hu) = wilson(ma.usable as f64, nc as f64);
            if lu > mu_us / nc as f64 || hu < mu_us / nc as f64 {
                d2 += 1;
            }
            let (a, b, c) = rule(&ma, &aa_a, nc);
            if !(a && b && c) {
                d3 += 1;
            }
        }
        println!("  {:>7.3} {:>10.4} {:>14.4} {:>11.4}", q, d1 as f64 / B_POWER as f64, d2 as f64 / B_POWER as f64, d3 as f64 / B_POWER as f64);
    }
    // observed decisions
    let (_, l, hh) = wilson(ob.jac as f64, ob.nd as f64);
    let (_, lu, hu) = wilson(ob.usable as f64, nc as f64);
    println!("  observed data: detect-r {}  detect-usable {}  rule-fails {}", l > 0.5 || hh < 0.5, lu > mu_us / nc as f64 || hu < mu_us / nc as f64, !(ra && rb && rc));
}
