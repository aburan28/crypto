//! L3: Joux-Vitse (n-1) index calculus on E(F_{q^5}), a ladder of q, against
//! matched negation-map Pollard rho on the same group.  Counts in F_p
//! multiplications (the lab's Fp5 counter).  All numbers [pcc:unverified].
//!
//! cell --q Q --seed S [--f4 N] [--rho K] [--rho-max-ops M] [--dlp 0|1]
//!      [--max-attempts M] [--rate-secs T] [--out FILE]
mod cryptanalysis;
mod gcd { pub mod int { pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> { if m == 0 { return None; } if m == 1 { return Some(0); } let a = a % m; if a == 0 { return None; } let (mut t, mut nt, mut r, mut nr) = (0i128, 1i128, m as i128, a as i128); while nr != 0 { let q = r / nr; (t, nt) = (nt, t - q * nt); (r, nr) = (nr, r - q * nr); } if r != 1 { return None; } Some((if t < 0 { t + m as i128 } else { t }) as u128) } } }
use cryptanalysis::f4_fp;
use cryptanalysis::joux_vitse::{
    factor_base, mitm_decompositions, solve_logs, trial, trial_options, verify_relation, Curve5,
    PairTable, Pt5, SymmetrisedS5x5, E5,
};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde_json::json;
use std::collections::HashMap;
use std::env;
use std::fs::OpenOptions;
use std::io::Write;
use std::time::Instant;

fn arg<T: std::str::FromStr>(a: &[String], k: &str, d: T) -> T {
    a.iter().position(|x| x == k).map_or(d, |i| a[i + 1].parse().ok().expect(k))
}
fn emit(path: &Option<String>, v: &serde_json::Value) {
    println!("{v}");
    if let Some(p) = path {
        let mut f = OpenOptions::new().create(true).append(true).open(p).unwrap();
        writeln!(f, "{v}").unwrap();
    }
}
fn rss_mb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM")).map(|l| l.to_string()))
        .and_then(|l| l.split_whitespace().nth(1).and_then(|v| v.parse::<f64>().ok()))
        .map_or(0.0, |kb| kb / 1024.0)
}

fn random_point(c: &Curve5, rng: &mut StdRng) -> Pt5 {
    loop {
        if let Some(pt) = c.lift_x(&c.f.random(rng)) {
            return pt;
        }
    }
}

/// #E(F_{q^5}) by baby-step giant-step in the Hasse interval, with several
/// random points; returns None if the candidate set stays ambiguous.
fn order_bsgs(c: &Curve5, rng: &mut StdRng) -> Option<u128> {
    let p = c.f.p as u128;
    let n0 = p.pow(5) + 1;
    let w = (2.0 * (p as f64).powf(2.5)) as u128 + 2;
    let lo = n0 - w;
    let width = 2 * w + 1;
    let m = ((width as f64).sqrt() as u128) + 1;
    let mut cands: Option<Vec<u128>> = None;
    for _ in 0..12 {
        let pt = random_point(c, rng);
        // baby: a*P for a in [0,m), keyed by (x,y) (inf as special key)
        let mut baby: HashMap<(E5, E5), Vec<u128>> = HashMap::new();
        let mut acc = Pt5::INF;
        for a in 0..m {
            let key = if acc.inf { (E5::ZERO, E5::ZERO) } else { (acc.x, acc.y) };
            baby.entry(key).or_default().push(a);
            acc = c.add(&acc, &pt);
        }
        let mp = c.mul(&pt, m);
        let mut g = c.mul(&pt, lo);
        let mut found = Vec::new();
        let mut b = 0u128;
        while b * m < width {
            // (lo + b m) P = -aP  <=>  M P = O with M = lo + b m + a
            let neg = c.neg(&g);
            let key = if neg.inf { (E5::ZERO, E5::ZERO) } else { (neg.x, neg.y) };
            if let Some(v) = baby.get(&key) {
                for &a in v {
                    let mm = lo + b * m + a;
                    if mm < lo + width {
                        found.push(mm);
                    }
                }
            }
            g = c.add(&g, &mp);
            b += 1;
        }
        found.sort();
        found.dedup();
        cands = Some(match cands {
            None => found,
            Some(prev) => prev.into_iter().filter(|x| found.contains(x)).collect(),
        });
        if cands.as_ref().unwrap().len() == 1 {
            let n = cands.unwrap()[0];
            // sanity: kills fresh random points
            for _ in 0..3 {
                if !c.mul(&random_point(c, rng), n).inf {
                    return None;
                }
            }
            return Some(n);
        }
        if cands.as_ref().unwrap().is_empty() {
            return None;
        }
    }
    None
}

fn is_prime_u128(n: u128) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u128;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}
fn factor(mut n: u128) -> Vec<u128> {
    let mut out = Vec::new();
    let mut d = 2u128;
    while d * d <= n && d < 1 << 22 {
        while n % d == 0 {
            out.push(d);
            n /= d;
        }
        d += 1;
    }
    if n > 1 {
        out.push(n);
    }
    out
}
fn mulm(a: u128, b: u128, m: u128) -> u128 {
    a % m * (b % m) % m
}
fn inv_mod(a: u128, m: u128) -> u128 {
    // extended Euclid, m prime < 2^64
    let (mut t, mut nt, mut r, mut nr) = (0i128, 1i128, m as i128, (a % m) as i128);
    while nr != 0 {
        let qq = r / nr;
        (t, nt) = (nt, t - qq * nt);
        (r, nr) = (nr, r - qq * nr);
    }
    (if t < 0 { t + m as i128 } else { t }) as u128
}

/// canonical sign: y compared with -y lexicographically; returns (point, flipped)
fn canon(c: &Curve5, pt: Pt5) -> (Pt5, bool) {
    if pt.inf {
        return (pt, false);
    }
    let ny = c.f.neg(&pt.y);
    if ny.0 < pt.y.0 {
        (Pt5 { x: pt.x, y: ny, inf: false }, true)
    } else {
        (pt, false)
    }
}

/// Negation-map rho, r-adding walk (R = 32), Brent cycle detection, ring of
/// recent x for fruitless 2-cycles (escape by doubling).  Returns
/// (k, walk ops, walk F_p muls, setup ops, restarts).
fn rho_neg(
    c: &Curve5,
    pp: &Pt5,
    qq: &Pt5,
    ell: u128,
    rng: &mut StdRng,
) -> (Option<u128>, u64, u64, u64, u32, u32) {
    const R: usize = 32;
    let mut restarts = 0;
    let mut escapes = 0u32;
    let (mut ops_total, mut mul_total, mut setup_ops) = (0u64, 0u64, 0u64);
    loop {
        let o0 = c.ops();
        let mults: Vec<(u128, u128, Pt5)> = (0..R)
            .map(|_| {
                let a = rng.gen_range(0..ell);
                let b = rng.gen_range(0..ell);
                (a, b, c.add(&c.mul(pp, a), &c.mul(qq, b)))
            })
            .collect();
        setup_ops += c.ops() - o0;
        let idx = |pt: &Pt5| -> usize {
            if pt.inf { 0 } else { ((pt.x.0[0].wrapping_mul(7) + pt.x.0[1] * 3 + pt.x.0[2]) % R as u64) as usize }
        };
        let (mut a, mut b) = (rng.gen_range(0..ell), rng.gen_range(0..ell));
        let (mut x, fl) = canon(c, c.add(&c.mul(pp, a), &c.mul(qq, b)));
        if fl {
            a = (ell - a) % ell;
            b = (ell - b) % ell;
        }
        let (mut sa, mut sb, mut sx) = (a, b, x);
        let mut power = 1u64;
        let mut lam = 0u64;
        let mut ring: [E5; 8] = [E5::ZERO; 8];
        let mut rpos = 0usize;
        let o1 = c.ops();
        let m1 = c.f.muls();
        let mut steps = 0u64;
        loop {
            let j = idx(&x);
            let mut nx = c.add(&x, &mults[j].2);
            let (mut na, mut nb) = ((a + mults[j].0) % ell, (b + mults[j].1) % ell);
            let (cn, fl) = canon(c, nx);
            nx = cn;
            if fl {
                na = (ell - na) % ell;
                nb = (ell - nb) % ell;
            }
            if !nx.inf && ring.contains(&nx.x) {
                // fruitless short cycle: escape by doubling the current point
                escapes += 1;
                let d = c.add(&x, &x);
                let (cd, fl2) = canon(c, d);
                let (mut da, mut db) = ((2 * a) % ell, (2 * b) % ell);
                if fl2 {
                    da = (ell - da) % ell;
                    db = (ell - db) % ell;
                }
                nx = cd;
                na = da;
                nb = db;
            }
            ring[rpos] = x.x;
            rpos = (rpos + 1) % 8;
            x = nx;
            a = na;
            b = nb;
            lam += 1;
            steps += 1;
            if x == sx && x.x == sx.x {
                let db = (sb + ell - b) % ell;
                let da = (a + ell - sa) % ell;
                if db == 0 {
                    break;
                }
                let k = mulm(da, inv_mod(db, ell), ell);
                ops_total += c.ops() - o1;
                mul_total += c.f.muls() - m1;
                let _ = steps;
                return (Some(k), ops_total, mul_total, setup_ops, restarts, escapes);
            }
            if lam == power {
                (sa, sb, sx) = (a, b, x);
                power *= 2;
                lam = 0;
            }
        }
        ops_total += c.ops() - o1;
        mul_total += c.f.muls() - m1;
        restarts += 1;
        if restarts > 50 {
            return (None, ops_total, mul_total, setup_ops, restarts, escapes);
        }
    }
}


/// Negation-map rho with distinguished points (single thread): r-adding walk
/// (R = 32) on canonical representatives, ring of recent x for fruitless short
/// cycles (escape by doubling), walks abandoned after `cap` steps without a
/// distinguished point.  Returns (k, walk ops, walk F_p muls, setup ops,
/// abandoned walks, escapes, dp_bits).
fn rho_dp(
    c: &Curve5,
    pp: &Pt5,
    qq: &Pt5,
    ell: u128,
    rng: &mut StdRng,
) -> (Option<u128>, u64, u64, u64, u32, u32, u32) {
    const R: usize = 32;
    let o0 = c.ops();
    let mults: Vec<(u128, u128, Pt5)> = (0..R)
        .map(|_| {
            let a = rng.gen_range(0..ell);
            let b = rng.gen_range(0..ell);
            (a, b, c.add(&c.mul(pp, a), &c.mul(qq, b)))
        })
        .collect();
    let setup_ops = c.ops() - o0;
    let idx = |pt: &Pt5| -> usize {
        if pt.inf { 0 } else { ((pt.x.0[0].wrapping_mul(7) + pt.x.0[1] * 3 + pt.x.0[2]) % R as u64) as usize }
    };
    let dbits = ((ell as f64).sqrt() / 32.0).log2().floor().max(1.0) as u32;
    let mask = (1u64 << dbits) - 1;
    let is_dp = |pt: &Pt5| -> bool {
        let x = &pt.x.0;
        let h = x[0].wrapping_mul(0x9E3779B97F4A7C15)
            ^ x[1].wrapping_mul(0xC2B2AE3D27D4EB4F)
            ^ x[2].wrapping_mul(0x165667B19E3779F9)
            ^ x[3].wrapping_mul(0x27D4EB2F165667C5)
            ^ x[4].wrapping_mul(0x94D049BB133111EB);
        (h >> 29) & mask == 0
    };
    let cap = 40 * (1u64 << dbits) + 200;
    let mut table: HashMap<E5, (u128, u128)> = HashMap::new();
    let (mut abandoned, mut escapes) = (0u32, 0u32);
    let o1 = c.ops();
    let m1 = c.f.muls();
    let (mut a, mut b) = (rng.gen_range(0..ell), rng.gen_range(0..ell));
    let (mut x, fl) = canon(c, c.add(&c.mul(pp, a), &c.mul(qq, b)));
    if fl { a = (ell - a) % ell; b = (ell - b) % ell; }
    loop {
        let mut ring: [E5; 16] = [E5::ZERO; 16];
        let mut rpos = 0usize;
        let mut steps = 0u64;
        loop {
            if steps > 0 && !x.inf && is_dp(&x) {
                if let Some(&(a0, b0)) = table.get(&x.x) {
                    if (a0, b0) != (a, b) && b0 != b {
                        let db = (b0 + ell - b) % ell;
                        let da = (a + ell - a0) % ell;
                        let k = mulm(da, inv_mod(db, ell), ell);
                        return (Some(k), c.ops() - o1, c.f.muls() - m1, setup_ops, abandoned, escapes, dbits);
                    }
                } else {
                    table.insert(x.x, (a, b));
                }
                // restart one random multiplier away from this distinguished point
                let j = rng.gen_range(0..R);
                let (cn, fl) = canon(c, c.add(&x, &mults[j].2));
                a = (a + mults[j].0) % ell; b = (b + mults[j].1) % ell;
                if fl { a = (ell - a) % ell; b = (ell - b) % ell; }
                x = cn;
                break;
            }
            if steps > cap {
                abandoned += 1;
                let j = rng.gen_range(0..R);
                let (cn, fl) = canon(c, c.add(&x, &mults[j].2));
                a = (a + mults[j].0) % ell; b = (b + mults[j].1) % ell;
                if fl { a = (ell - a) % ell; b = (ell - b) % ell; }
                x = cn;
                break;
            }
            let j = idx(&x);
            let mut nx = c.add(&x, &mults[j].2);
            let (mut na, mut nb) = ((a + mults[j].0) % ell, (b + mults[j].1) % ell);
            let (cn, fl) = canon(c, nx);
            nx = cn;
            if fl { na = (ell - na) % ell; nb = (ell - nb) % ell; }
            if !nx.inf && ring.contains(&nx.x) {
                escapes += 1;
                let (cd, fl2) = canon(c, c.add(&x, &x));
                let (mut da, mut db) = ((2 * a) % ell, (2 * b) % ell);
                if fl2 { da = (ell - da) % ell; db = (ell - db) % ell; }
                nx = cd; na = da; nb = db;
            }
            ring[rpos] = x.x;
            rpos = (rpos + 1) % 16;
            x = nx; a = na; b = nb;
            steps += 1;
        }
        if abandoned > 100_000 { return (None, c.ops() - o1, c.f.muls() - m1, setup_ops, abandoned, escapes, dbits); }
    }
}

fn main() {
    let a: Vec<String> = env::args().skip(1).collect();
    let q: u64 = arg(&a, "--q", 11);
    let seed: u64 = arg(&a, "--seed", 1);
    let n_f4: usize = arg(&a, "--f4", 6);
    let rho_only: u8 = arg(&a, "--rho-only", 0);
    let n_rho: usize = arg(&a, "--rho", 4);
    let rho_max_ops: f64 = arg(&a, "--rho-max-ops", 4.0e7);
    let dlp: u8 = arg(&a, "--dlp", 0);
    let max_attempts_arg: u64 = arg(&a, "--max-attempts", 0);
    let rate_secs: f64 = arg(&a, "--rate-secs", 0.0);
    let max_cof: u128 = arg(&a, "--max-cofactor", 64);
    let replay: u8 = arg(&a, "--replay", 1);
    let out: Option<String> = a.iter().position(|x| x == "--out").map(|i| a[i + 1].clone());
    let cell_t0 = Instant::now();
    let mut rng = StdRng::seed_from_u64(seed ^ (q << 20) ^ 0x1305_1130);

    // 1. curve with a large prime-order subgroup, point count by BSGS
    let tc = Instant::now();
    let mut tries = 0u32;
    let (curve, order, ell) = loop {
        tries += 1;
        let c = Curve5::random(q, &mut rng);
        let Some(n) = order_bsgs(&c, &mut rng) else { continue };
        let fs = factor(n);
        let l = *fs.last().unwrap();
        if !is_prime_u128(l) && l > 1u128 << 40 {
            // trial-division residue not prime: accept only if prime by check below
        }
        if n / l <= max_cof && is_prime_u128(l) {
            let nb = factor_base(&c).len();
            if nb as f64 >= 0.35 * q as f64 {
                break (c, n, l);
            }
        }
    };
    let count_ms = tc.elapsed().as_secs_f64() * 1e3;
    if q <= 41 {
        let chk = curve.order_by_count();
        assert_eq!(chk, order, "BSGS count equals brute-force count");
    }
    let h = order / ell;

    // 2. target-independent setup (charged separately)
    let t0 = Instant::now();
    let m0 = curve.f.muls();
    let sym = SymmetrisedS5x5::precompute(&curve, &mut rng);
    let sym_muls = sym.precompute_muls;
    let base = factor_base(&curve);
    let m = base.len();
    let index: HashMap<u64, usize> = base.iter().enumerate().map(|(i, pt)| (pt.x.0[0], i)).collect();
    let pairs = PairTable::new(&curve, &base);
    let opts = trial_options();
    let tr_t = Instant::now();
    let (mut trace, mut trace_muls, mut trace_tries) = (None, 0u64, 0u64);
    while replay == 1 && trace.is_none() {
        trace_tries += 1;
        let r = random_point(&curve, &mut rng);
        let sys = sym.weil_restrict(&curve.f, &r.x);
        let (rep, tr) = f4_fp::f4_record(&sys, 4, q, &opts);
        trace_muls += rep.field_ops;
        if rep.inconsistent {
            trace = Some(tr);
        }
    }
    let setup_ms = t0.elapsed().as_secs_f64() * 1e3;
    let _ = (m0, tr_t);
    let pp = loop {
        let g = random_point(&curve, &mut rng);
        let pt = curve.mul(&g, h);
        if !pt.inf {
            break pt;
        }
    };
    assert!(curve.mul(&pp, ell).inf);
    let k_secret = rng.gen_range(1..ell);
    let qq = curve.mul(&pp, k_secret);
    let p_bits = 128 - order.leading_zeros();
    emit(&out, &json!({"kind":"cell","q":q,"seed":seed,"Q_bits":5.0*(q as f64).log2(),
        "curve_a":curve.a.0,"curve_b":curve.b.0,"fp5_c":curve.f.c,
        "order":order.to_string(),"order_bits":p_bits,"ell":ell.to_string(),
        "ell_bits":128-ell.leading_zeros(),"cofactor":h.to_string(),"base_m":m,
        "curve_tries":tries,"order_count_ms":count_ms,
        "setup_sym_precompute_muls":sym_muls,"setup_trace_muls":trace_muls,
        "setup_trace_tries":trace_tries,"setup_ms":setup_ms,"P":pp,"Q":qq,
        "k_secret":k_secret.to_string(),"rng_seed_xor":"seed^(q<<20)^0x13051130",
        "rss_mb":rss_mb()}));

    // 3. F4 trials: the per-attempt cost, each cross-checked by MITM
    let (ca, cb) = (curve.a, curve.b);
    let mut tm = Vec::new();
    let mut agree_all = true;
    let mut cons_all = 0;
    for t in 0..(if rho_only == 1 { 0 } else { n_f4 }) {
        let c = Curve5::with_params(q, ca, cb);
        let (ta, tb) = (rng.gen_range(0..ell), rng.gen_range(0..ell));
        let g0 = c.f.muls();
        let r = c.add(&c.mul(&pp, ta), &c.mul(&qq, tb));
        let gen = c.f.muls() - g0;
        let tt = Instant::now();
        let rep = trial(&c, &sym, &base, &index, &r, &opts, if replay == 1 { trace.as_ref() } else { None });
        let ms = tt.elapsed().as_secs_f64() * 1e3;
        let mitm = mitm_decompositions(&c, &base, &pairs, &r);
        let agree = mitm == rep.decompositions;
        agree_all &= agree;
        cons_all += rep.consistent as u32;
        let verified = rep.relations.iter().all(|rel| verify_relation(&c, &base, rel, &r));
        let tot = rep.muls_system + rep.muls_f4 + rep.muls_solve + gen;
        tm.push((tot as f64, ms));
        emit(&out, &json!({"kind":"f4_trial","q":q,"seed":seed,"trial":t,
            "muls_total":tot,"muls_system":rep.muls_system,"muls_f4":rep.muls_f4,
            "muls_solve":rep.muls_solve,"muls_target_gen":gen,"ms":ms,
            "consistent":rep.consistent,"replayed":rep.replayed,"replay_mismatch":rep.replay_mismatch,
            "mitm_agree":agree,"relations_verified":verified,"mitm_decs":mitm.len(),
            "rss_mb":rss_mb()}));
    }
    let nt = tm.len().max(1) as f64;
    let c_trial = tm.iter().map(|x| x.0).sum::<f64>() / nt;
    let ms_trial = tm.iter().map(|x| x.1).sum::<f64>() / nt;
    let sd = (tm.iter().map(|x| (x.0 - c_trial).powi(2)).sum::<f64>() / (nt - 1.0).max(1.0)).sqrt();
    emit(&out, &json!({"kind":"f4_summary","q":q,"seed":seed,"n":n_f4,"C_trial_mean":c_trial,
        "C_trial_sd":sd,"ms_trial_mean":ms_trial,"mitm_agree_all":agree_all,"consistent":cons_all}));

    // 4. rho (negation map) on the same group, several targets
    let c_add = {
        let c = Curve5::with_params(q, ca, cb);
        let (o, mu) = (c.ops(), c.f.muls());
        let mut x = pp;
        for _ in 0..2000 {
            x = c.add(&x, &qq);
        }
        (c.f.muls() - mu) as f64 / (c.ops() - o) as f64
    };
    let rho_exp_ops = (std::f64::consts::PI * ell as f64 / 4.0).sqrt();
    let mut rho_rows = Vec::new();
    if rho_exp_ops <= rho_max_ops {
        for t in 0..n_rho {
            let c = Curve5::with_params(q, ca, cb);
            let kk = rng.gen_range(1..ell);
            let tq = c.mul(&pp, kk);
            let mut rr = StdRng::seed_from_u64(seed ^ (t as u64 + 1) * 0x9e37 ^ q);
            let tt = Instant::now();
            let (k, ops, muls, sops, restarts, esc, dbits) = rho_dp(&c, &pp, &tq, ell, &mut rr);
            let ms = tt.elapsed().as_secs_f64() * 1e3;
            let ok = k.map_or(false, |k| c.mul(&pp, k) == tq);
            rho_rows.push((ops as f64, muls as f64, ms));
            emit(&out, &json!({"kind":"rho","q":q,"seed":seed,"target":t,"verified":ok,
                "walk_ops":ops,"walk_muls":muls,"setup_ops":sops,"abandoned_walks":restarts,"dp_bits":dbits,"algo":"neg-map rho, distinguished points, R=32",
                "escapes":esc,"ms":ms,"expected_ops_sqrt_pi_ell_over_4":rho_exp_ops}));
        }
    }
    let rho_n = rho_rows.len().max(1) as f64;
    let rho_ops_mean = rho_rows.iter().map(|x| x.0).sum::<f64>() / rho_n;
    let rho_muls_mean = rho_rows.iter().map(|x| x.1).sum::<f64>() / rho_n;
    emit(&out, &json!({"kind":"rho_summary","q":q,"seed":seed,"n":rho_rows.len(),
        "ops_mean":rho_ops_mean,"muls_mean":rho_muls_mean,"c_add":c_add,
        "model_ops":rho_exp_ops,"model_muls":rho_exp_ops*c_add,
        "ms_mean":rho_rows.iter().map(|x| x.2).sum::<f64>()/rho_n}));

    // 5. relation collection, MITM oracle standing in for F4 (identical sets
    //    on every F4 trial above); each attempt is charged C_trial.
    if dlp == 1 || rate_secs > 0.0 {
        let census = order as f64 / (16.0 * ((m * (m - 1) * (m - 2) * (m - 3) / 24) as f64).max(1.0));
        let max_attempts: u64 = if max_attempts_arg > 0 { max_attempts_arg } else { (60.0 * (m as f64 + 1.0) * census) as u64 };
        let mut rows: Vec<(Vec<(usize, i8)>, u128, u128)> = Vec::new();
        let mut attempts = 0u64;
        let mut succ = 0u64;
        let mut k_ic = None;
        let mut la_ops = 0u64;
        let mut last_solve_rows = 0usize;
        let t_col = Instant::now();
        let mut gen_muls = 0u64;
        let c = Curve5::with_params(q, ca, cb);
        let mut series: Vec<(u64, usize)> = Vec::new();
        let mut pos_targets: Vec<Pt5> = Vec::new();
        while attempts < max_attempts && k_ic.is_none() {
            if rate_secs > 0.0 && dlp == 0 && t_col.elapsed().as_secs_f64() > rate_secs {
                break;
            }
            attempts += 1;
            let (ta, tb) = (rng.gen_range(0..ell), rng.gen_range(0..ell));
            let g0 = c.f.muls();
            let r = c.add(&c.mul(&pp, ta), &c.mul(&qq, tb));
            gen_muls += c.f.muls() - g0;
            let decs = mitm_decompositions(&c, &base, &pairs, &r);
            if decs.is_empty() {
                continue;
            }
            succ += 1;
            if pos_targets.len() < 3 {
                pos_targets.push(r);
            }
            for d in decs.iter() {
                // recover signs: x-abscissae are factor-base indices
                let idxs: Vec<usize> = d.iter().map(|x| index[x]).collect();
                let mut found = None;
                for mask in 0..16u32 {
                    let mut s = Pt5::INF;
                    for (i, &bi) in idxs.iter().enumerate() {
                        let pt = if mask >> i & 1 == 1 { c.neg(&base[bi]) } else { base[bi] };
                        s = c.add(&s, &pt);
                    }
                    if s == r {
                        found = Some(mask);
                        break;
                    }
                }
                let mask = found.expect("MITM decomposition has a sign pattern");
                let terms: Vec<(usize, i8)> = idxs
                    .iter()
                    .enumerate()
                    .map(|(i, &bi)| (bi, if mask >> i & 1 == 1 { -1 } else { 1 }))
                    .collect();
                rows.push((terms, ta, tb));
            }
            series.push((attempts, rows.len()));
            if rows.len() > m && rows.len() >= last_solve_rows + (m / 10).max(1) || (rows.len() > m && last_solve_rows == 0) {
                last_solve_rows = rows.len();
                let (k, ops) = solve_logs(&rows, m, h, ell);
                la_ops = ops;
                k_ic = k;
            }
        }
        let wall = t_col.elapsed().as_secs_f64();
        // positive-case validation: real F4 on oracle successes must give the same set
        let mut pos_rows = Vec::new();
        for r in pos_targets.iter() {
            let c2 = Curve5::with_params(q, ca, cb);
            let tt = Instant::now();
            let rep = trial(&c2, &sym, &base, &index, r, &opts, None);
            let ms = tt.elapsed().as_secs_f64() * 1e3;
            let mitm = mitm_decompositions(&c2, &base, &pairs, r);
            let ok = rep.relations.iter().all(|rel| verify_relation(&c2, &base, rel, r));
            pos_rows.push(json!({"muls_total":rep.muls_system+rep.muls_f4+rep.muls_solve,"ms":ms,
                "consistent":rep.consistent,"agree":mitm==rep.decompositions,"relations_verified":ok,
                "n_decs":mitm.len()}));
        }
        let ic_ok = k_ic.map_or(false, |k| curve.mul(&pp, k) == qq);
        let online = attempts as f64 * c_trial + gen_muls as f64 + la_ops as f64;
        emit(&out, &json!({"kind":"ic","q":q,"seed":seed,"complete_dlp":dlp==1,
            "k":k_ic.map(|k|k.to_string()),"verified":ic_ok,"matches_planted":k_ic==Some(k_secret),
            "attempts":attempts,"max_attempts":max_attempts,"censored":k_ic.is_none(),"census_attempts_per_success":census,"successful_attempts":succ,"rows":rows.len(),"unknowns":m+1,
            "attempts_per_success":attempts as f64/(succ.max(1) as f64),
            "linear_algebra_mulmods_final_solve":la_ops,"target_gen_muls_oracle_run":gen_muls,
            "C_trial_mean_used":c_trial,"online_muls_charged":online,
            "projected_f4_wall_s":attempts as f64*ms_trial/1e3,"oracle_wall_s":wall,
            "positive_checks":pos_rows,"rows_at_attempts":series.iter().step_by((series.len()/200).max(1)).collect::<Vec<_>>(),
            "rss_mb":rss_mb()}));
    }
    emit(&out, &json!({"kind":"cell_done","q":q,"seed":seed,"wall_s":cell_t0.elapsed().as_secs_f64(),
        "peak_rss_mb":rss_mb(),"threads":rayon::current_num_threads()}));
}
