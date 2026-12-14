//! The frozen panel (PROTOCOL.md): Part A (EDS height laws, K=7) and Part B (L6 KS + S_3 MI, K=3).

use crate::arith::{counters, reset_counters, ModPK};
use crate::curve::*;
use crate::fp;
use crate::rng::{cell_rng, SplitMix64};
use std::collections::HashSet;
use std::fmt::Write as _;

pub const PRIMES_A: [u64; 10] = [101, 199, 307, 503, 709, 1009, 1279, 1601, 2003, 3001];
pub const PRIMES_B: [u64; 4] = [503, 1009, 2003, 4001];
pub const EXHAUSTIVE_PRIMES: [u64; 4] = [101, 199, 307, 503];
pub const RANDOM_PAIRS_LARGE: usize = 200_000;
pub const TIER1_RANDOM_PAIRS: usize = 20;
pub const CHECK_POINTS: usize = 20;
pub const NULL_PERMUTATIONS: usize = 200;

/// Keys (hex) of the frozen streams, read from the manifest and re-derived from the root.
pub struct Streams {
    pub root: String,
    pub pairs_random: String,
    pub p2_points: String,
    pub check_points: String,
    pub s3_null: String,
}

pub fn lift_name(l: u64) -> &'static str {
    if l == 0 { "naive" } else { "shifted" }
}

fn lift_ab(p: u64, a: u64, b: u64, lift: u64) -> (u128, u128) {
    if lift == 0 {
        (u128::from(a), u128::from(b))
    } else {
        (u128::from(a) + u128::from(p), u128::from(b) + 3 * u128::from(p))
    }
}

#[derive(Default)]
pub struct Tally {
    pub pass_plus: u64,
    pub pass_minus: u64,
    pub pass_half_plus: u64,
    pub pass_half_minus: u64,
    pub total: u64,
}

struct Table<'a> {
    lam: &'a [u128],
    xs: &'a [u128],
    n: u64,
    m: ModPK,
    inv2: u128,
}

fn p1_check(tb: &Table, s: u64, t: u64, tl: &mut Tally) {
    let (lam, xs, n, m, inv2) = (tb.lam, tb.xs, tb.n, tb.m, tb.inv2);
    let (sp, sm) = ((s + t) % n, (s + n - t) % n);
    let lhs = m.sub(m.add(lam[sp as usize], lam[sm as usize]), m.add(m.mul(2, lam[s as usize]), m.mul(2, lam[t as usize])));
    let lg = m.padic_log(m.sub(xs[s as usize], xs[t as usize]));
    let half = m.mul(lg, inv2);
    tl.total += 1;
    tl.pass_plus += u64::from(lhs == lg);
    tl.pass_minus += u64::from(lhs == m.neg(lg));
    tl.pass_half_plus += u64::from(lhs == half);
    tl.pass_half_minus += u64::from(lhs == m.neg(half));
}

fn tally_json(t: &Tally) -> String {
    format!(
        "{{\"total\":{},\"plus\":{},\"minus\":{},\"half_plus\":{},\"half_minus\":{}}}",
        t.total, t.pass_plus, t.pass_minus, t.pass_half_plus, t.pass_half_minus
    )
}

/// One Part A cell (prime, lift). Returns (JSON object, all_laws_hold).
pub fn part_a_cell(p: u64, lift: u64, st: &Streams) -> (String, bool) {
    reset_counters();
    let (b, n) = fp::find_curve(p);
    let (x0, y0) = fp::generator(p, 3, b);
    let m = ModPK::new(p, 7);
    let (ah, bh) = lift_ab(p, 3, b, lift);
    let (_delta, g_tor) = delta_and_torsion_lift(x0, y0, n, ah, bh, m);
    assert!(is_identity(proj_mul(n, g_tor, ah, bh, m), m), "[N] G_tor = O mod p^7");
    let nu = n as usize;
    // Table of torsion lifts of sG, s = 1..N-1, by repeated complete addition.
    let mut xs = vec![0u128; nu];
    let mut lam = vec![0u128; nu];
    let mut ws = vec![[0u128; 11]; nu];
    let (mut h0_ok, mut h0_total) = (0u64, 0u64);
    let mut cur = g_tor;
    for s in 1..nu {
        if s > 1 {
            cur = proj_add(cur, g_tor, ah, bh, m);
        }
        let (x, y) = affine(cur, m);
        assert!(on_curve(x, y, ah, bh, m));
        let info = eds_info(x, y, n, ah, bh, m);
        h0_total += 1;
        h0_ok += u64::from(info.w_n_zero && info.period_ok);
        xs[s] = x;
        lam[s] = info.lambda;
        ws[s] = info.w;
    }
    // Cross-check: direct Hensel re-lift of F_p points sG against the table (check_points stream).
    let mut crng = cell_rng(&st.check_points, p, lift);
    let m1 = ModPK::new(p, 1);
    let g1 = ProjPt { x: u128::from(x0), y: u128::from(y0), z: 1 };
    let (mut chk_ok, mut chk_total) = (0u64, 0u64);
    for _ in 0..CHECK_POINTS {
        let s = crng.next_u64() % (n - 1) + 1;
        let q = proj_mul(s, g1, 3, u128::from(b), m1);
        let (qx, qy) = affine(q, m1);
        let (_, tor) = delta_and_torsion_lift(qx as u64, qy as u64, n, ah, bh, m);
        let (tx, _) = affine(tor, m);
        chk_total += 1;
        chk_ok += u64::from(tx == xs[s as usize]);
    }
    // H2 (P2'): fixed generator (s = 1) and exhaustive over all s.
    let (mut g_plus, mut g_naive) = (0u64, 0u64);
    let (mut all_plus, mut all_minus, mut all_naive, mut all_total) = (0u64, 0u64, 0u64, 0u64);
    for s in 1..nu {
        for k in 2..=10u64 {
            let ks = ((s as u64 * k) % n) as usize;
            let k2l = m.mul(u128::from(k * k), lam[s]);
            let diff = m.sub(lam[ks], k2l);
            let lw = m.padic_log(ws[s][k as usize]);
            all_total += 1;
            all_plus += u64::from(diff == lw);
            all_minus += u64::from(diff == m.neg(lw));
            all_naive += u64::from(diff == 0);
            if s == 1 {
                g_plus += u64::from(diff == lw);
                g_naive += u64::from(diff == 0);
            }
        }
    }
    // Direct (non-table) P2' re-derivation on p2_points: scalar multiplication of g_tor, own EDS.
    let mut prng = cell_rng(&st.p2_points, p, lift);
    let (mut d_ok, mut d_total) = (0u64, 0u64);
    for _ in 0..CHECK_POINTS {
        let s = prng.next_u64() % (n - 1) + 1;
        let rt = proj_mul(s, g_tor, ah, bh, m);
        let (rx, ry) = affine(rt, m);
        let ri = eds_info(rx, ry, n, ah, bh, m);
        for k in 2..=10u64 {
            let kt = proj_mul(k, rt, ah, bh, m);
            let (kx, ky) = affine(kt, m);
            let ki = eds_info(kx, ky, n, ah, bh, m);
            d_total += 1;
            d_ok += u64::from(ki.lambda == m.add(m.mul(u128::from(k * k), ri.lambda), m.padic_log(ri.w[k as usize])));
        }
    }
    // H1 (P1').
    let inv2 = m.inv(2).unwrap();
    let tb = Table { lam: &lam, xs: &xs, n, m, inv2 };
    let mut t1 = Tally::default();
    for i in 1..=5u64 {
        for j in 1..i {
            p1_check(&tb, i, j, &mut t1);
        }
    }
    let mut prng2 = cell_rng(&st.pairs_random, p, lift);
    let exhaustive = EXHAUSTIVE_PRIMES.contains(&p);
    let mut t_rand20 = Tally::default();
    let mut t_big = Tally::default();
    let mut drawn = 0usize;
    let want = if exhaustive { TIER1_RANDOM_PAIRS } else { RANDOM_PAIRS_LARGE };
    while drawn < want {
        let s = prng2.next_u64() % (n - 1) + 1;
        let t = prng2.next_u64() % (n - 1) + 1;
        if s == t || s + t == n {
            continue;
        }
        drawn += 1;
        if drawn <= TIER1_RANDOM_PAIRS {
            p1_check(&tb, s, t, &mut t_rand20);
        }
        if !exhaustive {
            p1_check(&tb, s, t, &mut t_big);
        }
    }
    if exhaustive {
        for s in 1..n {
            for t in 1..n {
                if s != t && s + t != n {
                    p1_check(&tb, s, t, &mut t_big);
                }
            }
        }
    }
    let (muls, invs) = counters();
    let lam_g = lam[1];
    let ok = h0_ok == h0_total
        && chk_ok == chk_total
        && g_plus == 9
        && g_naive == 0
        && all_plus == all_total
        && all_naive == 0
        && d_ok == d_total
        && t1.pass_plus == t1.total
        && t_rand20.pass_plus == t_rand20.total
        && t_big.pass_plus == t_big.total
        && t1.pass_minus == 0
        && t_big.pass_minus == 0;
    let mut o = String::new();
    write!(
        o,
        "{{\"part\":\"A\",\"p\":{p},\"lift\":\"{}\",\"a\":3,\"b\":{b},\"N\":{n},\"generator\":[{x0},{y0}],\"A_hat\":{ah},\"B_hat\":{bh},\
\"lambda_G\":{lam_g},\"vp_lambda_G\":{},\
\"H0_periodicity\":{{\"ok\":{h0_ok},\"total\":{h0_total}}},\
\"torsion_relift_crosscheck\":{{\"ok\":{chk_ok},\"total\":{chk_total}}},\
\"H2_generator\":{{\"plus_log_wk\":{g_plus},\"naive_k2\":{g_naive},\"total\":9}},\
\"H2_all_points\":{{\"plus_log_wk\":{all_plus},\"minus_log_wk\":{all_minus},\"naive_k2\":{all_naive},\"total\":{all_total}}},\
\"H2_direct_rederivation\":{{\"ok\":{d_ok},\"total\":{d_total}}},\
\"H1_tier1_pairs_i_le_5\":{},\"H1_random20\":{},\"H1_{}\":{},\
\"mulmod\":{muls},\"inv\":{invs},\"all_exact_laws_hold\":{ok}}}",
        lift_name(lift),
        m.valuation(lam_g),
        tally_json(&t1),
        tally_json(&t_rand20),
        if exhaustive { "exhaustive_ordered_pairs" } else { "random200000" },
        tally_json(&t_big),
    )
    .unwrap();
    (o, ok)
}

/// Exact integer KS check: returns (D as f64 for display, pass) for values d_i in [0, p).
fn ks_uniform(vals: &[u64], p: u64) -> (f64, bool) {
    let mut s = vals.to_vec();
    s.sort_unstable();
    let n = s.len() as u128;
    let pp = u128::from(p);
    let mut num_max = 0u128;
    for (i, &d) in s.iter().enumerate() {
        let (up, lo) = (((i as u128) + 1) * pp, (i as u128) * pp);
        let dn = u128::from(d) * n;
        num_max = num_max.max(up.abs_diff(dn)).max(dn.abs_diff(lo));
    }
    // D = num_max / (n p); pass iff D < 2/sqrt(n)  <=>  num_max^2 < 4 n p^2.
    let pass = num_max * num_max < 4 * n * pp * pp;
    (num_max as f64 / (n * pp) as f64, pass)
}

fn mutual_info_bits(y: &[u8], xb: &[usize], nbins: usize) -> f64 {
    let n = y.len() as f64;
    let (mut c0, mut c1, mut tot1) = (vec![0usize; nbins], vec![0usize; nbins], 0usize);
    for (yi, &b) in y.iter().zip(xb) {
        if *yi == 1 {
            c1[b] += 1;
            tot1 += 1;
        } else {
            c0[b] += 1;
        }
    }
    let py1 = tot1 as f64 / n;
    let py0 = 1.0 - py1;
    let mut mi = 0.0;
    for b in 0..nbins {
        let cb = (c0[b] + c1[b]) as f64;
        if cb == 0.0 {
            continue;
        }
        let px = cb / n;
        if c0[b] > 0 {
            let q = c0[b] as f64 / n;
            mi += q * (q / (px * py0)).log2();
        }
        if c1[b] > 0 {
            let q = c1[b] as f64 / n;
            mi += q * (q / (px * py1)).log2();
        }
    }
    mi
}

fn shuffle(v: &mut [u8], r: &mut SplitMix64) {
    for i in (1..v.len()).rev() {
        let j = (r.next_u64() % (i as u64 + 1)) as usize;
        v.swap(i, j);
    }
}

/// One Part B cell. Returns (JSON, pass_all).
pub fn part_b_cell(p: u64, lift: u64, st: &Streams) -> (String, bool) {
    reset_counters();
    let (b, n) = fp::find_curve(p);
    let m3 = ModPK::new(p, 3);
    let m1 = ModPK::new(p, 1);
    let (ah, bh) = lift_ab(p, 3, b, lift);
    let mut pts: Vec<(u64, u64)> = Vec::new();
    for x in 0..p {
        let rhs = (x * x % p * x % p + 3 * x + b) % p;
        if let Some(y) = fp::sqrt_mod(rhs, p) {
            if y != 0 {
                let lo = y.min(p - y);
                pts.push((x, lo));
                pts.push((x, p - lo));
            }
        }
    }
    assert_eq!(pts.len() as u64, n - 1);
    let fb_l6 = ((((p as f64).sqrt()) as usize) & !1).max(20);
    let fb_s3 = ((((p as f64).powf(0.35)) as usize) & !1).max(12);
    // S_3: all ordered 3-fold sums of the x-interval base in E(F_p).
    let base: Vec<ProjPt> = pts[..fb_s3].iter().map(|&(x, y)| ProjPt { x: u128::from(x), y: u128::from(y), z: 1 }).collect();
    let (a1, b1) = (3u128, u128::from(b));
    let norm = |s: ProjPt| -> Option<(u64, u64)> {
        if s.z == 0 {
            None
        } else {
            let iz = m1.inv(s.z).unwrap();
            Some((m1.mul(s.x, iz) as u64, m1.mul(s.y, iz) as u64))
        }
    };
    let mut s2: HashSet<(u64, u64)> = HashSet::new();
    for &p1 in &base {
        for &p2 in &base {
            if let Some(q) = norm(proj_add(p1, p2, a1, b1, m1)) {
                s2.insert(q);
            }
        }
    }
    let mut s2v: Vec<(u64, u64)> = s2.into_iter().collect();
    s2v.sort_unstable();
    let mut s3: HashSet<(u64, u64)> = HashSet::new();
    for &(x, y) in &s2v {
        let q12 = ProjPt { x: u128::from(x), y: u128::from(y), z: 1 };
        for &p3 in &base {
            if let Some(q) = norm(proj_add(q12, p3, a1, b1, m1)) {
                s3.insert(q);
            }
        }
    }
    let y_s3: Vec<u8> = pts.iter().map(|q| u8::from(s3.contains(q))).collect();
    let s3_count = y_s3.iter().filter(|&&v| v == 1).count();
    // delta_1(P) for all affine points.
    let mut d1 = Vec::with_capacity(pts.len());
    for &(x, y) in &pts {
        let (d, _) = delta_and_torsion_lift(x, y, n, ah, bh, m3);
        assert_eq!(d % u128::from(p), 0);
        d1.push(((d / u128::from(p)) % u128::from(p)) as u64);
    }
    let v_pos: Vec<u64> = d1[..fb_l6].iter().step_by(2).copied().collect();
    let all_pos: Vec<u64> = d1.iter().step_by(2).copied().collect();
    let (ks_v, pass_v) = ks_uniform(&v_pos, p);
    let (ks_all, pass_all_pos) = ks_uniform(&all_pos, p);
    let thr_v = 2.0 / (v_pos.len() as f64).sqrt();
    let thr_all = 2.0 / (all_pos.len() as f64).sqrt();
    let xb: Vec<usize> = d1.iter().map(|&d| (d * 16 / p) as usize).collect();
    let mi_obs = mutual_info_bits(&y_s3, &xb, 16);
    let mut r = cell_rng(&st.s3_null, p, lift);
    let mut yp = y_s3.clone();
    let mut nulls: Vec<f64> = (0..NULL_PERMUTATIONS)
        .map(|_| {
            shuffle(&mut yp, &mut r);
            mutual_info_bits(&yp, &xb, 16)
        })
        .collect();
    nulls.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (p50, p99) = (nulls[NULL_PERMUTATIONS / 2], nulls[197]);
    let pass_mi = mi_obs < p99;
    let (muls, invs) = counters();
    let ok = pass_v && pass_all_pos && pass_mi;
    let mut o = String::new();
    write!(
        o,
        "{{\"part\":\"B\",\"p\":{p},\"lift\":\"{}\",\"b\":{b},\"N\":{n},\"V_L6_size\":{fb_l6},\"V_pos\":{},\"ks_V_pos\":{ks_v:.6},\"ks_V_pos_threshold\":{thr_v:.6},\"ks_V_pos_pass\":{pass_v},\
\"all_pos_n\":{},\"ks_all_pos\":{ks_all:.6},\"ks_all_pos_threshold\":{thr_all:.6},\"ks_all_pos_pass\":{pass_all_pos},\
\"S3_base_size\":{fb_s3},\"S3_fraction\":{:.6},\"S3_count\":{s3_count},\"MI_bits\":{mi_obs:.8},\"MI_null_p50\":{p50:.8},\"MI_null_p99\":{p99:.8},\"MI_below_p99\":{pass_mi},\
\"mulmod\":{muls},\"inv\":{invs},\"all_pass\":{ok}}}",
        lift_name(lift),
        v_pos.len(),
        all_pos.len(),
        s3_count as f64 / pts.len() as f64,
    )
    .unwrap();
    (o, ok)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Planted controls: the KS and MI checks must be able to FAIL.
    #[test]
    fn ks_rejects_planted_nonuniform_and_accepts_uniform() {
        let p = 1009u64;
        let biased: Vec<u64> = (0..300).map(|i| (i * 7) % (p / 4)).collect();
        assert!(!ks_uniform(&biased, p).1, "biased sample must fail KS");
        let uniform: Vec<u64> = (0..300).map(|i| (i * 3 + 1) * p / 900 % p).collect();
        assert!(ks_uniform(&uniform, p).1, "evenly spread sample must pass KS");
    }

    #[test]
    fn mi_detects_planted_dependence_above_permutation_null() {
        let p = 1009u64;
        let n = 1000usize;
        let xb: Vec<usize> = (0..n).map(|i| (i * 16) / n).collect();
        // Indicator fully determined by the bin: MI should far exceed the permutation p99.
        let y: Vec<u8> = xb.iter().map(|&b| u8::from(b < 8)).collect();
        let obs = mutual_info_bits(&y, &xb, 16);
        let mut r = SplitMix64(p);
        let mut yp = y.clone();
        let mut nulls: Vec<f64> = (0..200)
            .map(|_| {
                shuffle(&mut yp, &mut r);
                mutual_info_bits(&yp, &xb, 16)
            })
            .collect();
        nulls.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!(obs > 10.0 * nulls[197], "planted MI {obs} vs null p99 {}", nulls[197]);
    }

    #[test]
    fn part_a_small_cell_is_deterministic_and_exact() {
        let root = "e2468e52c2e061c99290769db7627af46c5f4c2dd7a3c3f7cead94525fe031c0";
        let st = Streams {
            root: root.into(),
            pairs_random: crate::rng::stream_key_hex("pairs_random", root),
            p2_points: crate::rng::stream_key_hex("p2_points", root),
            check_points: crate::rng::stream_key_hex("check_points", root),
            s3_null: crate::rng::stream_key_hex("s3_null_permutations", root),
        };
        let (a, ok_a) = part_a_cell(101, 0, &st);
        let (b, ok_b) = part_a_cell(101, 0, &st);
        assert!(ok_a && ok_b);
        assert_eq!(a, b);
    }
}
