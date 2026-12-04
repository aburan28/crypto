//! Exhaustive CM-discriminant search for ECDLP reductions over prime fields.
//! Campaign cm-ecdlp-20261202; write-up in docs/research/cm_ecdlp_exhaustive_sweep_20261202.md.
//!
//! Modes:
//!   classes  — every isogeny class over every prime p < pmax (all traces t
//!              in the Hasse interval): the COMPLETE universe of ordinary
//!              E/F_p up to isogeny (Honda–Tate/Waterhouse), plus
//!              supersingular t=0 classes (p ≡ 3 mod 4). Detectors per class.
//!   cm       — the small-CM universe: every fundamental discriminant D with
//!              |D| ≤ dmax, every conductor f, every t with p = (t²+|D|f²)/4
//!              prime < pmax. Same detectors, aggregated per (D, f) and per D.
//!   anomcens — census of CM-anomalous families: t = 1, p = (|D|f²+1)/4,
//!              |D| ≤ dmax, p < 2^32 (parity forces D ≡ 1 mod 4, f odd).
//!   selftest — assertions on known small cases.
//!
//! Detectors (complete known list of prime-field ECDLP reductions):
//!   smart    : t = 1 (n = p) or t = -1 (twist n' = p)  [SSSA, poly-time]
//!   mov/fr   : min embedding degree k_r = ord_r(p) ≤ 12 over primes
//!              r | n, r ≥ rmin (default 4096)          [F_{p^k}^* transfer]
//!   glv      : D_f = -3 (j=0, |Aut|=6) or D_f = -4 (j=1728, |Aut|=4)
//!   ph       : largest prime factor of n (aggregated; toy sizes are
//!              intrinsically smooth, so this is a comparative datum)
//! Isogeny transfer is a non-detector: all detectors are class invariants.
//!
//! Headline results (see the doc referenced above): reduction incidence is
//! FLAT across |D_f| buckets over 11.49e9 classes (p < 2^24) — no CM regime
//! is enriched; anomalous curves force D_f ≡ 5 (mod 8) (no j=1728-anomalous,
//! D = -7 family impossible); endomorphism folding is capped at |Aut| ≤ 6.
//!
//! Self-contained (no crate dependencies), so it can also be built directly:
//!   rustc -O --edition 2021 examples/cm_exhaustive.rs -o /tmp/cm_exhaustive
//! Run:
//!   cargo run --release --example cm_exhaustive -- --mode selftest
//!   cargo run --release --example cm_exhaustive -- --mode classes --pmax 16777216 --out out/classes_p2p24
//!   cargo run --release --example cm_exhaustive -- --mode cm --pmax 268435456 --dmax 2000 --out out/cm_p2p28
//!   cargo run --release --example cm_exhaustive -- --mode anomcens --pmax 4294967296 --dmax 1000000 --out out/anomcens

//! Exhaustive CM-discriminant search for ECDLP reductions over prime fields.
//! Campaign: cm-ecdlp-campaign-20261202.
//!
//! Modes:
//!   classes  — every isogeny class over every prime p < pmax (all traces t
//!              in the Hasse interval). This is the COMPLETE universe of
//!              ordinary E/F_p up to isogeny (Honda–Tate/Waterhouse), plus
//!              supersingular t=0 classes (p ≡ 3 mod 4). Detectors per class.
//!   cm       — the small-CM universe: every fundamental discriminant D with
//!              |D| ≤ dmax, every conductor f, every t with p = (t²+|D|f²)/4
//!              prime < pmax. Same detectors, aggregated per (D, f) and per D.
//!   anomcens — census of CM-anomalous families: t = 1, p = (|D|f²+1)/4,
//!              |D| ≤ dmax, p < 2^32 (parity forces D ≡ 1 mod 4, f odd).
//!   selftest — assertions on known small cases.
//!
//! Detectors (complete known list of prime-field ECDLP reductions):
//!   smart    : t = 1 (n = p) or t = -1 (twist n' = p)  [SSSA, poly-time]
//!   mov/fr   : min embedding degree k_r = ord_r(p) ≤ 12 over primes
//!              r | n, r ≥ rmin (default 4096)          [F_{p^k}^* transfer]
//!   glv      : D_f = -3 (j=0, |Aut|=6) or D_f = -4 (j=1728, |Aut|=4)
//!   ph       : largest prime factor of n (aggregated; toy sizes are
//!              intrinsically smooth, so this is a comparative datum)
//! Isogeny transfer is a non-detector: all detectors are class invariants.
//!
//! Build: rustc -O --edition 2021 sweep_cm.rs -o sweep_cm
//! No external crates.

use std::env;
use std::fs;
use std::io::Write;
use std::process;
use std::thread;
use std::time::Instant;

// ── basic number theory ─────────────────────────────────────────────────────

fn isqrt(x: u64) -> u64 {
    if x == 0 {
        return 0;
    }
    let mut r = (x as f64).sqrt() as u64;
    while r > 0 && r.checked_mul(r).is_none_or(|s| s > x) {
        r -= 1;
    }
    while (r + 1).checked_mul(r + 1).is_some_and(|s| s <= x) {
        r += 1;
    }
    r
}

fn powmod(mut b: u64, mut e: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut r: u64 = 1;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = ((r as u128 * b as u128) % m as u128) as u64;
        }
        b = ((b as u128 * b as u128) % m as u128) as u64;
        e >>= 1;
    }
    r
}

/// Deterministic Miller–Rabin for u64.
fn mr_prime(x: u64) -> bool {
    if x < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if x.is_multiple_of(p) {
            return x == p;
        }
    }
    let mut d = x - 1;
    let mut s = 0;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    'outer: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut v = powmod(a, d, x);
        if v == 1 || v == x - 1 {
            continue;
        }
        for _ in 1..s {
            v = ((v as u128 * v as u128) % x as u128) as u64;
            if v == x - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

fn sieve_primes(n: u64) -> Vec<u64> {
    let mut composite = vec![false; (n + 1) as usize];
    let mut out = Vec::new();
    let mut i = 2u64;
    while i <= n {
        if !composite[i as usize] {
            out.push(i);
            let mut j = i * i;
            while j <= n {
                composite[j as usize] = true;
                j += i;
            }
        }
        i += 1;
    }
    out
}

/// Smallest-prime-factor table, 1-indexed; v[x] == x means x is prime.
struct Spf {
    v: Vec<u32>,
}

impl Spf {
    fn new(n: usize) -> Self {
        let mut v = vec![0u32; n + 1];
        let mut i = 2usize;
        while i <= n {
            if v[i] == 0 {
                let mut j = i;
                while j <= n {
                    if v[j] == 0 {
                        v[j] = i as u32;
                    }
                    j += i;
                }
            }
            i += 1;
        }
        Spf { v }
    }
}

/// Factor x (must be ≤ table size) into (prime, exponent) pairs, ascending.
fn factor_spf(spf: &Spf, mut x: u64, out: &mut Vec<(u64, u8)>) {
    out.clear();
    debug_assert!(x >= 1 && (x as usize) < spf.v.len());
    while x > 1 {
        let p = spf.v[x as usize] as u64;
        let mut e = 0u8;
        while x.is_multiple_of(p) {
            x /= p;
            e += 1;
        }
        out.push((p, e));
    }
}

/// Split m = |t² − 4p| into fundamental discriminant (negative) and conductor.
///
/// D_full = t² − 4p is itself a discriminant, so m ≡ 0 or 3 (mod 4).
///   m ≡ 3 (mod 4):  m = s·g² (s squarefree)      → D_f = −s,  f = g
///   m ≡ 0 (mod 4):  m/4 = s·g² (s squarefree);
///       s ≡ 3 (mod 4)   → D_f = −s,  f = 2g   (e.g. m = 12 → −3·2²)
///       s ≡ 1,2 (mod 4) → D_f = −4s, f = g     (e.g. m = 36 → −4·3²)
/// The decomposition D_full = D_f·f² with D_f fundamental is unique.
fn fundamental_split(spf: &Spf, m: u64, tmp: &mut Vec<(u64, u8)>) -> (i64, u64) {
    debug_assert!(m.is_multiple_of(4) || m % 4 == 3);
    let sqfree_part = |mm: u64, fac: &mut Vec<(u64, u8)>| -> (u64, u64) {
        factor_spf(spf, mm, fac);
        let mut s = 1u64;
        let mut g = 1u64;
        for &(p, e) in fac.iter() {
            if !e.is_multiple_of(2) {
                s *= p;
            }
            g *= p.pow((e / 2) as u32);
        }
        (s, g)
    };
    if m % 4 == 3 {
        let (s, g) = sqfree_part(m, tmp);
        (-(s as i64), g)
    } else {
        let (s, g) = sqfree_part(m / 4, tmp);
        if s % 4 == 3 {
            (-((s) as i64), 2 * g)
        } else {
            (-((4 * s) as i64), g)
        }
    }
}

/// min over primes r | n, r ≥ rmin, of ord_r(p), if ≤ 12.
/// Returns (k, r). Requires gcd(n, p) = 1 (caller skips anomalous n = p).
fn embedding_degree(p: u64, factors: &[(u64, u8)], rmin: u64) -> Option<(u8, u64)> {
    const FILTER: u64 = 27720; // lcm(1..=12)
    let mut best: Option<(u8, u64)> = None;
    for &(r, _) in factors.iter() {
        if r < rmin || r == p {
            continue;
        }
        if powmod(p % r, FILTER, r) != 1 {
            continue;
        }
        // exact order ≤ 12
        let mut pk = 1u64;
        for k in 1..=12u8 {
            pk = ((pk as u128 * p as u128) % r as u128) as u64;
            if pk == 1 {
                if best.is_none_or(|(bk, _)| k < bk) {
                    best = Some((k, r));
                }
                break;
            }
        }
    }
    best
}

/// Class number h(D) by counting reduced forms (D < 0 fundamental).
fn class_number(d: i64) -> u64 {
    let ad = (-d) as u64;
    let mut h = 0u64;
    let amax = isqrt(ad / 3);
    for a in 1..=amax {
        for b in -(a as i64)..=(a as i64) {
            if (b - d) % 2 != 0 {
                continue;
            }
            let num = (b * b - d) as u64;
            if !num.is_multiple_of(4 * a) {
                continue;
            }
            let c = num / (4 * a);
            if c < a {
                continue;
            }
            if (b.unsigned_abs() == a || a == c) && b < 0 {
                continue;
            }
            h += 1;
        }
    }
    h
}

fn is_squarefree(m: u64) -> bool {
    let mut d = 2u64;
    while d * d <= m {
        if m.is_multiple_of(d * d) {
            return false;
        }
        d += 1;
    }
    true
}

/// All fundamental discriminants D with 0 > D ≥ −dmax, ascending.
fn fundamental_discriminants(dmax: u64) -> Vec<i64> {
    let mut out = Vec::new();
    for m in (3..=dmax).step_by(4) {
        if is_squarefree(m) {
            out.push(-(m as i64));
        }
    }
    for m in 1..=dmax / 4 {
        if (m % 4 == 1 || m % 4 == 2) && is_squarefree(m) {
            out.push(-4 * m as i64);
        }
    }
    out.sort();
    out
}

// ── aggregates ──────────────────────────────────────────────────────────────

const NB: usize = 7; // |D_f| buckets
const NM: usize = 7; // metrics

fn dbucket(df: i64) -> usize {
    let a = (-df) as u64;
    match a {
        0..=8 => 0,
        9..=64 => 1,
        65..=512 => 2,
        513..=4096 => 3,
        4097..=65536 => 4,
        65537..=1048576 => 5,
        _ => 6,
    }
}

#[derive(Default)]
struct Agg {
    total: u64,
    anomalous: u64,
    twist_anomalous: u64,
    supersingular: u64,
    glv6: u64,
    glv4: u64,
    prime_n: u64,
    k_hist: [u64; 13],
    k6_prime: u64,
    k6_r16: u64,
    d_hist: Vec<u64>,
    lpf_hist: [u64; 9],
    cross: [[u64; NM]; NB],
}

impl Agg {
    fn new() -> Self {
        Agg {
            d_hist: vec![0; 513],
            ..Default::default()
        }
    }
    fn merge(&mut self, o: &Agg) {
        self.total += o.total;
        self.anomalous += o.anomalous;
        self.twist_anomalous += o.twist_anomalous;
        self.supersingular += o.supersingular;
        self.glv6 += o.glv6;
        self.glv4 += o.glv4;
        self.prime_n += o.prime_n;
        for i in 0..13 {
            self.k_hist[i] += o.k_hist[i];
        }
        self.k6_prime += o.k6_prime;
        self.k6_r16 += o.k6_r16;
        if self.d_hist.len() < o.d_hist.len() {
            self.d_hist.resize(o.d_hist.len(), 0);
        }
        for (i, &v) in o.d_hist.iter().enumerate() {
            self.d_hist[i] += v;
        }
        for i in 0..9 {
            self.lpf_hist[i] += o.lpf_hist[i];
        }
        for i in 0..NB {
            for j in 0..NM {
                self.cross[i][j] += o.cross[i][j];
            }
        }
    }
}

fn lpf_bucket(lpf: u64) -> usize {
    match lpf {
        0..=16 => 0,
        17..=64 => 1,
        65..=256 => 2,
        257..=1024 => 3,
        1025..=4096 => 4,
        4097..=16384 => 5,
        16385..=65536 => 6,
        65537..=1048576 => 7,
        _ => 8,
    }
}

// ── per-class classification ────────────────────────────────────────────────

struct ClassInfo {
    n: u64,
    df: i64,
    f: u64,
    lpf: u64,
    prime_n: bool,
    k: u8,
    kr: u64,
    anomalous: bool,
    twist_anomalous: bool,
    glv6: bool,
    glv4: bool,
    ss: bool,
}

/// Detector pass for one class (p, t). Returns (info, emit, record_body)
/// where record_body are the JSON fields WITHOUT the enclosing braces
/// (callers prefix mode-specific fields and add braces).
fn classify_class(
    p: u64,
    t: i64,
    spf: &Spf,
    tmpfac: &mut Vec<(u64, u8)>,
    rmin: u64,
) -> (ClassInfo, bool, String) {
    let n = (p as i64 + 1 - t) as u64;
    let anomalous = t == 1; // n = p
    let twist_anomalous = t == -1; // twist order p+1+t = p
    let df_full = 4 * p - (t * t) as u64; // |t² − 4p|
    let (df, f) = fundamental_split(spf, df_full, tmpfac);
    factor_spf(spf, n, tmpfac);
    // tmpfac now holds the factorization of n (borrowed, no clone)
    let lpf = tmpfac.last().map_or(1, |&(r, _)| r);
    let prime_n = tmpfac.len() == 1 && tmpfac[0].1 == 1;
    let glv6 = df == -3;
    let glv4 = df == -4;
    let ss = t == 0;
    let k = if n == p {
        None // anomalous: pairing degenerate (μ_p ⊄ F_p^*)
    } else {
        embedding_degree(p, tmpfac, rmin)
    };
    let (k, kr) = k.unwrap_or((0u8, 0u64));
    let k6 = (1..=6).contains(&k);
    let k12 = (1..=12).contains(&k);

    let info = ClassInfo {
        n,
        df,
        f,
        lpf,
        prime_n,
        k,
        kr,
        anomalous,
        twist_anomalous,
        glv6,
        glv4,
        ss,
    };
    let emit = anomalous || twist_anomalous || k12 || glv6 || glv4 || ss;
    if !emit {
        return (info, false, String::new());
    }
    let mut flags = String::new();
    if anomalous {
        flags.push_str("smart,");
    }
    if twist_anomalous {
        flags.push_str("smart_twist,");
    }
    if ss {
        flags.push_str("supersingular,");
    }
    if glv6 {
        flags.push_str("glv6,");
    }
    if glv4 {
        flags.push_str("glv4,");
    }
    if k6 {
        flags.push_str("mov_k6,");
    } else if k12 {
        flags.push_str("mov_k12,");
    }
    if prime_n {
        flags.push_str("prime_n,");
    }
    flags.pop();
    let nfac_str = tmpfac
        .iter()
        .map(|&(r, e)| {
            if e == 1 {
                r.to_string()
            } else {
                format!("{}^{}", r, e)
            }
        })
        .collect::<Vec<_>>()
        .join("*");
    let body = format!(
        "\"p\":{},\"t\":{},\"n\":{},\"Df\":{},\"f\":{},\"k\":{},\"kr\":{},\"lpf\":{},\"nfac\":\"{}\",\"flags\":\"{}\"",
        p, t, n, df, f, k, kr, lpf, nfac_str, flags
    );
    (info, true, body)
}

fn agg_update(agg: &mut Agg, info: &ClassInfo) {
    agg.total += 1;
    if info.anomalous {
        agg.anomalous += 1;
    }
    if info.twist_anomalous {
        agg.twist_anomalous += 1;
    }
    if info.ss {
        agg.supersingular += 1;
    }
    if info.glv6 {
        agg.glv6 += 1;
    }
    if info.glv4 {
        agg.glv4 += 1;
    }
    if info.prime_n {
        agg.prime_n += 1;
    }
    if info.k >= 1 {
        agg.k_hist[info.k as usize] += 1;
    }
    let k6 = info.k >= 1 && info.k <= 6;
    if k6 && info.prime_n {
        agg.k6_prime += 1;
    }
    if k6 && info.kr >= 65536 {
        agg.k6_r16 += 1;
    }
    let d = (-info.df) as u64;
    if (d as usize) < agg.d_hist.len() {
        agg.d_hist[d as usize] += 1;
    }
    agg.lpf_hist[lpf_bucket(info.lpf)] += 1;
    let b = dbucket(info.df);
    agg.cross[b][0] += 1;
    if info.anomalous || info.twist_anomalous {
        agg.cross[b][1] += 1;
    }
    if k6 {
        agg.cross[b][2] += 1;
    }
    if info.k >= 1 {
        agg.cross[b][3] += 1;
    }
    if info.glv6 || info.glv4 {
        agg.cross[b][4] += 1;
    }
    if info.prime_n {
        agg.cross[b][5] += 1;
    }
    if info.lpf <= 4096 {
        agg.cross[b][6] += 1;
    }
}

// ── mode: classes (exhaustive over all p, all t) ────────────────────────────

fn mode_classes(pmax: u64, rmin: u64, out_prefix: &str, nthreads: usize) {
    let t0 = Instant::now();
    eprintln!("[classes] sieving primes to {} ...", pmax);
    let primes = sieve_primes(pmax);
    let primes: Vec<u64> = primes.into_iter().filter(|&p| p >= 5).collect();
    eprintln!(
        "[classes] {} primes; building SPF table to {} ...",
        primes.len(),
        4 * pmax + 1
    );
    let spf = Spf::new((4 * pmax + 1) as usize);
    eprintln!(
        "[classes] SPF built ({:.1}s); sweeping ...",
        t0.elapsed().as_secs_f64()
    );

    let nthreads = nthreads.max(1);
    // strided assignment: work per prime grows like sqrt(p), so contiguous
    // chunks leave a straggler tail on the largest-prime chunk
    let mut aggs: Vec<Agg> = Vec::new();
    let mut recs: Vec<Vec<String>> = Vec::new();
    thread::scope(|scope| {
        let mut handles = Vec::new();
        for ci in 0..nthreads {
            let spf = &spf;
            let prime_chunk: Vec<u64> = primes.iter().skip(ci).step_by(nthreads).copied().collect();
            handles.push((
                ci,
                scope.spawn(move || {
                    let mut agg = Agg::new();
                    let mut recs: Vec<String> = Vec::new();
                    let mut fac = Vec::new();
                    for &p in prime_chunk.iter() {
                        let s = isqrt(4 * p) as i64; // floor(2√p)
                        for t in -s..=s {
                            if t == 0 && p % 4 != 3 {
                                continue; // t=0 class exists iff p ≡ 3 mod 4
                            }
                            let (info, emit, body) = classify_class(p, t, spf, &mut fac, rmin);
                            agg_update(&mut agg, &info);
                            if emit {
                                recs.push(format!("{{{}}}", body));
                            }
                        }
                    }
                    (agg, recs)
                }),
            ));
        }
        for (ci, h) in handles {
            let (a, r) = h.join().unwrap();
            eprintln!("[classes] chunk {} done", ci);
            aggs.push(a);
            recs.push(r);
        }
    });

    let mut agg = Agg::new();
    for a in &aggs {
        agg.merge(a);
    }
    let jsonl_path = format!("{}_records.jsonl", out_prefix);
    let mut f = fs::File::create(&jsonl_path).expect("create jsonl");
    for r in recs.iter().flat_map(|v| v.iter()) {
        writeln!(f, "{}", r).unwrap();
    }
    drop(f);

    let mut summary = String::new();
    summary.push_str("{\n");
    summary.push_str(&format!(
        "  \"mode\": \"classes\",\n  \"pmax\": {},\n  \"rmin\": {},\n",
        pmax, rmin
    ));
    summary.push_str(&format!("  \"primes\": {},\n", primes.len()));
    summary.push_str(&format!("  \"total_classes\": {},\n", agg.total));
    summary.push_str(&format!(
        "  \"supersingular_classes\": {},\n",
        agg.supersingular
    ));
    summary.push_str(&format!("  \"anomalous\": {},\n", agg.anomalous));
    summary.push_str(&format!(
        "  \"twist_anomalous\": {},\n",
        agg.twist_anomalous
    ));
    summary.push_str(&format!(
        "  \"glv6\": {},\n  \"glv4\": {},\n",
        agg.glv6, agg.glv4
    ));
    summary.push_str(&format!("  \"prime_order_classes\": {},\n", agg.prime_n));
    summary.push_str(&format!("  \"k_hist\": {:?},\n", agg.k_hist));
    summary.push_str(&format!("  \"k6_prime_order\": {},\n", agg.k6_prime));
    summary.push_str(&format!("  \"k6_r_ge_2p16\": {},\n", agg.k6_r16));
    summary.push_str("  \"lpf_hist\": [");
    for (i, &v) in agg.lpf_hist.iter().enumerate() {
        if i > 0 {
            summary.push(',');
        }
        summary.push_str(&v.to_string());
    }
    summary.push_str("],\n  \"d_hist_nonzero\": {");
    let mut first = true;
    for (i, &v) in agg.d_hist.iter().enumerate() {
        if v > 0 {
            if !first {
                summary.push(',');
            }
            summary.push_str(&format!("\"{}\":{}", i, v));
            first = false;
        }
    }
    summary.push_str("},\n  \"cross_bucket_metrics\": {\n");
    let bnames = [
        "|D|<=8",
        "9..64",
        "65..512",
        "513..4096",
        "4097..65536",
        "65537..2^20",
        ">2^20",
    ];
    let mnames = [
        "total",
        "smart",
        "k<=6",
        "k<=12",
        "glv",
        "prime_n",
        "lpf<=4096",
    ];
    for (b, bn) in bnames.iter().enumerate() {
        summary.push_str(&format!("    \"{}\": {{", bn));
        for (m, mn) in mnames.iter().enumerate() {
            if m > 0 {
                summary.push(',');
            }
            summary.push_str(&format!("\"{}\":{}", mn, agg.cross[b][m]));
        }
        summary.push_str(&format!("}}{}\n", if b + 1 < NB { "," } else { "" }));
    }
    summary.push_str("  },\n");
    summary.push_str(&format!(
        "  \"elapsed_s\": {:.1}\n}}\n",
        t0.elapsed().as_secs_f64()
    ));
    let sum_path = format!("{}_summary.json", out_prefix);
    fs::write(&sum_path, &summary).expect("write summary");
    eprintln!("[classes] wrote {} and {}", jsonl_path, sum_path);
    eprintln!(
        "[classes] total {} classes in {:.1}s",
        agg.total,
        t0.elapsed().as_secs_f64()
    );
}

// ── mode: cm (small-|D| universe, ascending) ────────────────────────────────

#[derive(Default, Clone)]
struct DStats {
    tested: u64,
    primes: u64,
    classes: u64,
    anom: u64,
    k6: u64,
    k12: u64,
    prime_n: u64,
    min_k: u8,
    max_r_k6: u64,
}

impl DStats {
    fn add(&mut self, o: &DStats) {
        self.tested += o.tested;
        self.primes += o.primes;
        self.classes += o.classes;
        self.anom += o.anom;
        self.k6 += o.k6;
        self.k12 += o.k12;
        self.prime_n += o.prime_n;
        if o.min_k != 0 && (self.min_k == 0 || o.min_k < self.min_k) {
            self.min_k = o.min_k;
        }
        self.max_r_k6 = self.max_r_k6.max(o.max_r_k6);
    }
}

fn mode_cm(pmax: u64, dmax: u64, rmin: u64, out_prefix: &str, nthreads: usize) {
    let t0 = Instant::now();
    eprintln!("[cm] fundamentals to {} ...", dmax);
    let discs = fundamental_discriminants(dmax);
    eprintln!("[cm] {} fundamental discriminants", discs.len());
    let spf_size = (4 * pmax + 1).max(pmax + 2 * isqrt(pmax) + 2) as usize;
    let spf = Spf::new(spf_size);
    eprintln!("[cm] SPF to {} built", spf_size);

    let nthreads = nthreads.max(1);
    // strided assignment over D (cost per D grows with sqrt(pmax/|D|)-ish,
    // so contiguous chunks are imbalanced)
    type PerD = Vec<(i64, u64, u64, DStats)>; // (D, h(D), #f, per-D stats)
    let mut per_d: PerD = Vec::new();
    let mut recs: Vec<Vec<String>> = Vec::new();
    thread::scope(|scope| {
        let mut handles = Vec::new();
        for ci in 0..nthreads {
            let spf = &spf;
            let dchunk: Vec<i64> = discs.iter().skip(ci).step_by(nthreads).copied().collect();
            handles.push(scope.spawn(move || {
                let mut per_d: PerD = Vec::new();
                let mut recs: Vec<String> = Vec::new();
                let mut fac = Vec::new();
                for &d in dchunk.iter() {
                    let ad = (-d) as u64;
                    let h = class_number(d);
                    let mut dstats = DStats::default();
                    let mut fcount = 0u64;
                    let mut f = 1u64;
                    while ad * f * f <= 4 * pmax {
                        fcount += 1;
                        // parity: D ≡ 1 mod 4 → t ≡ f (mod 2); D ≡ 0 mod 4 → t even
                        let t0v = if (d & 3) == 1 {
                            if f % 2 == 1 {
                                1
                            } else {
                                2
                            }
                        } else {
                            2
                        };
                        let tmax = isqrt(4 * pmax - ad * f * f);
                        let mut t = t0v;
                        while t <= tmax {
                            dstats.tested += 1;
                            let p = (t * t + ad * f * f) / 4;
                            if p >= 5
                                && !p.is_multiple_of(3)
                                && !p.is_multiple_of(5)
                                && !p.is_multiple_of(7)
                                && mr_prime(p)
                            {
                                dstats.primes += 1;
                                for sign in [1i64, -1] {
                                    let ts = t as i64 * sign;
                                    let (info, _emit, body) =
                                        classify_class(p, ts, spf, &mut fac, rmin);
                                    dstats.classes += 1;
                                    let smart = info.anomalous || info.twist_anomalous;
                                    if smart {
                                        dstats.anom += 1;
                                    }
                                    let k6 = info.k >= 1 && info.k <= 6;
                                    if k6 {
                                        dstats.k6 += 1;
                                        dstats.max_r_k6 = dstats.max_r_k6.max(info.kr);
                                    }
                                    if info.k >= 1 {
                                        dstats.k12 += 1;
                                        if dstats.min_k == 0 || info.k < dstats.min_k {
                                            dstats.min_k = info.k;
                                        }
                                    }
                                    if info.prime_n {
                                        dstats.prime_n += 1;
                                    }
                                    // emission: smart, k ≤ 6, or (k ≤ 12 ∧ prime order)
                                    if smart || k6 || (info.k >= 1 && info.prime_n) {
                                        recs.push(format!(
                                            "{{\"D\":{},\"h\":{},\"cf\":{},{}}}",
                                            d, h, f, body
                                        ));
                                    }
                                }
                            }
                            t += 2;
                        }
                        f += 1;
                    }
                    per_d.push((d, h, fcount, dstats.clone()));
                }
                (per_d, recs)
            }));
        }
        for h in handles {
            let (pd, r) = h.join().unwrap();
            per_d.extend(pd);
            recs.push(r);
        }
    });

    per_d.sort_by_key(|&(d, _, _, _)| d);
    let tsv_path = format!("{}_perD.tsv", out_prefix);
    let mut f = fs::File::create(&tsv_path).expect("create tsv");
    writeln!(
        f,
        "D\th(D)\tn_f\ttested\tprimes\tclasses\tanom\tk6\tk12\tprime_n\tmin_k\tmax_r_k6"
    )
    .unwrap();
    for &(d, h, fc, ref s) in per_d.iter() {
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            d,
            h,
            fc,
            s.tested,
            s.primes,
            s.classes,
            s.anom,
            s.k6,
            s.k12,
            s.prime_n,
            s.min_k,
            s.max_r_k6
        )
        .unwrap();
    }
    drop(f);
    let jsonl_path = format!("{}_records.jsonl", out_prefix);
    let mut f = fs::File::create(&jsonl_path).expect("create jsonl");
    for r in recs.iter().flat_map(|v| v.iter()) {
        writeln!(f, "{}", r).unwrap();
    }
    drop(f);
    let tot = per_d.iter().fold(DStats::default(), |mut a, b| {
        a.add(&b.3);
        a
    });
    eprintln!(
        "[cm] done in {:.1}s: tested={} primes={} classes={} anom={} k6={} k12={} prime_n={}",
        t0.elapsed().as_secs_f64(),
        tot.tested,
        tot.primes,
        tot.classes,
        tot.anom,
        tot.k6,
        tot.k12,
        tot.prime_n
    );
    eprintln!("[cm] wrote {} and {}", tsv_path, jsonl_path);
}

// ── mode: anomcens (CM-anomalous census to 2^32) ────────────────────────────

fn mode_anomcens(pmax: u64, dmax: u64, out_prefix: &str, nthreads: usize) {
    let t0 = Instant::now();
    eprintln!(
        "[anomcens] anomalous CM census: |D| ≤ {}, p < {}",
        dmax, pmax
    );
    // Parity: t = 1 forces D ≡ 1 mod 4 and f odd (D_full = 1 − 4p ≡ 1 mod 4).
    let mut discs: Vec<i64> = Vec::new();
    for m in (3..=dmax).step_by(4) {
        if is_squarefree(m) {
            discs.push(-(m as i64));
        }
    }
    discs.sort();
    eprintln!(
        "[anomcens] {} candidate D (≡ 1 mod 4 branch only)",
        discs.len()
    );

    let nthreads = nthreads.max(1);
    // strided assignment over D (same balance argument as mode cm)
    let mut per_d: Vec<(i64, u64, u64)> = Vec::new(); // (D, #f tested, #prime p)
    let mut recs: Vec<Vec<String>> = Vec::new();
    thread::scope(|scope| {
        let mut handles = Vec::new();
        for ci in 0..nthreads {
            let dchunk: Vec<i64> = discs.iter().skip(ci).step_by(nthreads).copied().collect();
            handles.push(scope.spawn(move || {
                let mut per_d: Vec<(i64, u64, u64)> = Vec::new();
                let mut recs: Vec<String> = Vec::new();
                for &d in dchunk.iter() {
                    let ad = (-d) as u64;
                    let mut tested = 0u64;
                    let mut found = 0u64;
                    let mut f = 1u64;
                    while ad * f * f <= 4 * pmax {
                        tested += 1;
                        let p = (1 + ad * f * f) / 4;
                        if p >= 5
                            && !p.is_multiple_of(3)
                            && !p.is_multiple_of(5)
                            && !p.is_multiple_of(7)
                            && !p.is_multiple_of(11)
                            && mr_prime(p)
                        {
                            found += 1;
                            let marker = if d == -3 { "j0" } else { "" };
                            recs.push(format!(
                                "{{\"D\":{},\"f\":{},\"p\":{},\"twist_n\":{},\"mark\":\"{}\"}}",
                                d,
                                f,
                                p,
                                p + 2,
                                marker
                            ));
                        }
                        f += 2; // f odd
                    }
                    per_d.push((d, tested, found));
                }
                (per_d, recs)
            }));
        }
        for h in handles {
            let (pd, r) = h.join().unwrap();
            per_d.extend(pd);
            recs.push(r);
        }
    });
    per_d.sort_by_key(|&(d, _, _)| d);
    let tsv_path = format!("{}_perD.tsv", out_prefix);
    let mut f = fs::File::create(&tsv_path).expect("create tsv");
    writeln!(f, "D\tf_tested\tanomalous_primes").unwrap();
    let mut total_found = 0u64;
    for &(d, te, fo) in per_d.iter() {
        writeln!(f, "{}\t{}\t{}", d, te, fo).unwrap();
        total_found += fo;
    }
    drop(f);
    let jsonl_path = format!("{}_records.jsonl", out_prefix);
    let mut f = fs::File::create(&jsonl_path).expect("create jsonl");
    for r in recs.iter().flat_map(|v| v.iter()) {
        writeln!(f, "{}", r).unwrap();
    }
    drop(f);
    eprintln!(
        "[anomcens] {} anomalous (D, f, p) with |D| ≤ {}, p < {} in {:.1}s; wrote {} + {}",
        total_found,
        dmax,
        pmax,
        t0.elapsed().as_secs_f64(),
        tsv_path,
        jsonl_path
    );
}

// ── selftest ────────────────────────────────────────────────────────────────

fn selftest() {
    let spf = Spf::new(1 << 19);
    let mut fac = Vec::new();

    // p = 7, t = 1: anomalous, D_full = −27 = −3·3²
    let (info, emit, rec) = classify_class(7, 1, &spf, &mut fac, 2);
    assert!(
        info.anomalous && info.df == -3 && info.f == 3 && emit,
        "p=7 t=1: {}",
        rec
    );
    // p = 61, t = 1: anomalous j=0 family, D_full = −243 = −3·9²
    let (info, _, _) = classify_class(61, 1, &spf, &mut fac, 2);
    assert!(
        info.anomalous && info.df == -3 && info.f == 9 && info.glv6,
        "p=61 t=1"
    );
    // p = 13, t = 4: D_full = 16−52 = −36 = −4·3² → glv4
    let (info, _, _) = classify_class(13, 4, &spf, &mut fac, 2);
    assert!(info.df == -4 && info.f == 3 && info.glv4, "p=13 t=4");
    // supersingular p = 11 (≡ 3 mod 4), t = 0: n = 12, ord_3(11) = 2
    // (rmin = 3 skips the trivial r = 2 → k = 1 noise)
    let (info, _, _) = classify_class(11, 0, &spf, &mut fac, 3);
    assert!(
        info.ss && info.n == 12 && info.k == 2,
        "p=11 t=0: k={} n={}",
        info.k,
        info.n
    );
    // Hasse bound arithmetic
    assert!(isqrt(404) == 20);
    // anomaly parity theorem: t = 1 ⇒ D_f ≡ 1 (mod 4) and f odd
    for p in [7u64, 61, 101, 211, 3079, 65537] {
        let (info, _, _) = classify_class(p, 1, &spf, &mut fac, 2);
        assert!(info.df & 3 == 1 && info.f % 2 == 1, "p={} t=1 parity", p);
        assert_eq!(info.df, -(((4 * p - 1) / (info.f * info.f)) as i64));
    }
    // fundamental discriminants sanity
    let ds = fundamental_discriminants(100);
    for d in [
        -3i64, -4, -7, -8, -11, -15, -19, -20, -24, -35, -40, -43, -51, -52, -88,
    ] {
        assert!(ds.contains(&d), "missing {}", d);
    }
    for d in [-12i64, -16, -28] {
        assert!(!ds.contains(&d), "spurious {}", d);
    }
    // class numbers (Heegner D have h = 1)
    for (d, h) in [
        (-3i64, 1u64),
        (-4, 1),
        (-7, 1),
        (-8, 1),
        (-11, 1),
        (-19, 1),
        (-43, 1),
        (-67, 1),
        (-163, 1),
        (-15, 2),
        (-20, 2),
        (-23, 3),
        (-31, 3),
    ] {
        assert_eq!(class_number(d), h, "h({})", d);
    }
    // Miller–Rabin
    assert!(mr_prime(65537) && mr_prime(2147483647));
    assert!(!mr_prime(2147483647 * 2 - 1));
    eprintln!("[selftest] all assertions passed");
}

// ── main ────────────────────────────────────────────────────────────────────

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args
        .iter()
        .position(|a| a == "--mode")
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| "help".into());
    let getn = |name: &str, default: u64| -> u64 {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .and_then(|v| v.parse().ok())
            .unwrap_or(default)
    };
    let pmax = getn("--pmax", 1 << 21);
    let dmax = getn("--dmax", 2000);
    let rmin = getn("--rmin", 4096);
    let out = args
        .iter()
        .position(|a| a == "--out")
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| "out/sweep".into());
    let nthreads = getn(
        "--threads",
        thread::available_parallelism()
            .map(|n| n.get() as u64)
            .unwrap_or(8),
    ) as usize;

    match mode.as_str() {
        "classes" => mode_classes(pmax, rmin, &out, nthreads),
        "cm" => mode_cm(pmax, dmax, rmin, &out, nthreads),
        "anomcens" => mode_anomcens(pmax.min(1 << 32), dmax, &out, nthreads),
        "selftest" => selftest(),
        _ => {
            eprintln!("usage: sweep_cm --mode classes|cm|anomcens|selftest [--pmax N] [--dmax N] [--rmin N] [--out PREFIX] [--threads N]");
            process::exit(1);
        }
    }
}
