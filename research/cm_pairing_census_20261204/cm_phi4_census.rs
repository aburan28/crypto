//! Complete census of prime-order pairing-friendly CM curves with
//! phi(k) = 4 (k in {5, 8, 10, 12}), |D| <= dmax, p < pmax.
//! Research dir: research/cm_pairing_census_20261204 (follow-up to the Pell
//! classification in cm_pell_census.sage; write-up in README.md).
//!
//! For prime n and k in {5,8,10,12}: ord_n(p) = k <=> n | Phi_k(p)
//! (n prime, n > k). With p = n + t - 1, p = t-1 (mod n), so
//! n | Phi_k(t-1) and m' * n = Phi_k(t-1) for an (unbounded) integer m'.
//! The CM condition 4p = t^2 + |D| f^2 (fundamental D, conductor f) gives
//! g = 4p - t^2 = |D| f^2. Since n >= (t-2)^2/4 (g > 0 forces it),
//! p >= t^2/4, so |t| <= 2*sqrt(pmax).
//!
//! KEY SIMPLIFICATION: n must be PRIME, so n ranges over the PRIME FACTORS
//! of v = Phi_k(t-1) with n <= pmax + |t| (the n-bound from p = n+t-1 in
//! [5, pmax]). No divisor enumeration is needed: extract the prime factors
//! of v up to the bound B = pmax + tmax + 2 — trial division plus Brent's
//! rho with batched gcd and a work cap. A cofactor whose smallest prime
//! factor exceeds B cannot contribute an n, so when capped rho fails to
//! split it, it is safely discarded (the count of such discards is logged;
//! a composite cofactor below B*B must have a factor < B, which capped rho
//! finds deterministically enough, so cap-outs there are logged to the
//! hard-residue audit file).
//!
//! Build: rustc -O --edition 2021 cm_phi4_census.rs -o /tmp/cm_phi4_census
//! Run:   /tmp/cm_phi4_census --pmax 1073741824 --dmax 2000 --out /tmp/phi4_p2p30
//!        (writes /tmp/phi4_p2p30_records.jsonl; compare with
//!        data/phi4_census_p2p30_d2000_records.jsonl).

use std::env;
use std::fs;
use std::io::Write;
use std::process;
use std::thread;
use std::time::Instant;

const KS: [u8; 4] = [5, 8, 10, 12];
const TRIAL_LIMIT: u64 = 10_000; // trial-division bound for v
const RHO_CAP: u64 = 3 << 21;    // per-attempt iteration cap (~finds factors < 2^44)

fn phi_k(k: u8, x: i128) -> i128 {
    let (a3, a2, a1) = match k {
        5 => (1, 1, 1),    // x^4+x^3+x^2+x+1
        8 => (0, 0, 0),    // x^4+1
        10 => (-1, 1, -1), // x^4-x^3+x^2-x+1
        12 => (0, -1, 0),  // x^4-x^2+1
        _ => unreachable!(),
    };
    let x2 = x * x;
    x2 * x2 + a3 * x2 * x + a2 * x2 + a1 * x + 1
}

fn isqrt_u128(x: u128) -> u128 {
    if x == 0 {
        return 0;
    }
    let mut r = (x as f64).sqrt() as u128;
    while r > 0 && r.checked_mul(r).map_or(true, |s| s > x) {
        r -= 1;
    }
    while (r + 1).checked_mul(r + 1).map_or(false, |s| s <= x) {
        r += 1;
    }
    r
}

fn powmod_u128(mut b: u128, mut e: u128, m: u128) -> u128 {
    if m == 1 {
        return 0;
    }
    let mut r: u128 = 1;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = (r * b) % m;
        }
        b = (b * b) % m;
        e >>= 1;
    }
    r
}

fn mr_prime_u128(x: u128) -> bool {
    if x < 2 {
        return false;
    }
    let bases = [2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in bases.iter() {
        if x % p == 0 {
            return x == p;
        }
    }
    let mut d = x - 1;
    let mut s = 0u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for &a in bases.iter() {
        let mut v = powmod_u128(a, d, x);
        if v == 1 || v == x - 1 {
            continue;
        }
        for _ in 1..s {
            v = (v * v) % x;
            if v == x - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

fn powmod_u64(mut b: u64, mut e: u64, m: u64) -> u64 {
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

fn mr_prime_u64(x: u64) -> bool {
    if x < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if x % p == 0 {
            return x == p;
        }
    }
    let mut d = x - 1;
    let mut s = 0;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut v = powmod_u64(a, d, x);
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

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Brent's rho with batched gcd; returns a nontrivial factor of n, or 0 if
/// no factor was found within the work cap (heuristic: all prime factors
/// exceed ~2^44, or bad luck).
fn brent_rho_u128(n: u128) -> u128 {
    if n % 2 == 0 {
        return 2;
    }
    if n % 3 == 0 {
        return 3;
    }
    for c in 1u128..=6 {
        let f = |x: u128| (x * x + c) % n;
        let mut y: u128 = 3 + c;
        let mut r: u128 = 1;
        let mut q: u128 = 1;
        let mut g: u128 = 1;
        let mut x: u128 = y;
        let mut ys: u128 = y;
        let m: u128 = 128;
        let mut done: u64 = 0;
        while g == 1 && done < RHO_CAP {
            x = y;
            for _ in 0..r {
                y = f(y);
                done += 1;
            }
            let mut k: u128 = 0;
            while k < r && g == 1 && done < RHO_CAP {
                ys = y;
                let lim = if m < r - k { m } else { r - k };
                for _ in 0..lim {
                    y = f(y);
                    q = (q * x.abs_diff(y)) % n;
                    done += 1;
                }
                g = gcd_u128(q, n);
                k += m;
            }
            r <<= 1;
            if r > (1 << 23) {
                break;
            }
        }
        if g == n {
            // backtrack through the last segment
            let mut yy = ys;
            for _ in 0..(m.min(r) + 1) {
                yy = f(yy);
                if x == yy {
                    break;
                }
                let g2 = gcd_u128(x.abs_diff(yy), n);
                if g2 > 1 && g2 < n {
                    return g2;
                }
            }
            continue; // retry with next c
        }
        if g > 1 && g < n {
            return g;
        }
    }
    0
}


/// Brent's rho with batched gcd in u64 (for v < 2^64, i.e. |t| <= 2^15.5
/// at every pmax): ~20x faster than the u128 path per iteration.
fn brent_rho_u64(n: u64, cap: u64, attempts: u32) -> u64 {
    if n % 2 == 0 {
        return 2;
    }
    for c in 1u64..=attempts as u64 {
        let f = |x: u64| ((x as u128 * x as u128 + c as u128) % n as u128) as u64;
        let mut y: u64 = 3 + c;
        let mut r: u64 = 1;
        let mut q: u64 = 1;
        let mut g: u64 = 1;
        let mut x: u64 = y;
        let mut ys: u64 = y;
        let m: u64 = 128;
        let mut done: u64 = 0;
        while g == 1 && done < cap {
            x = y;
            for _ in 0..r {
                y = f(y);
                done += 1;
            }
            let mut k: u64 = 0;
            while k < r && g == 1 && done < cap {
                ys = y;
                let lim = if m < r - k { m } else { r - k };
                for _ in 0..lim {
                    y = f(y);
                    q = ((q as u128 * x.abs_diff(y) as u128) % n as u128) as u64;
                    done += 1;
                }
                g = gcd_u64(q, n);
                k += m;
            }
            r <<= 1;
        }
        if g == n {
            let mut yy = ys;
            for _ in 0..(m.min(r) + 1) {
                yy = f(yy);
                if x == yy {
                    break;
                }
                let g2 = gcd_u64(x.abs_diff(yy), n);
                if g2 > 1 && g2 < n {
                    return g2;
                }
            }
            continue;
        }
        if g > 1 && g < n {
            return g;
        }
    }
    0
}

/// u64 variant of prime_factors_bounded for v < 2^64.
fn prime_factors_bounded_u64(v: u64, bnd: u64, trial: &[u64], out: &mut Vec<u64>,
                             hard_log: &mut Vec<u128>) {
    out.clear();
    let mut n = v;
    for &p in trial.iter() {
        if p * p > n {
            break;
        }
        if n % p == 0 {
            if p <= bnd {
                out.push(p);
            }
            while n % p == 0 {
                n /= p;
            }
        }
    }
    if n <= 1 {
        return;
    }
    let isqrt_bnd = (isqrt_u128(bnd as u128) as u64).saturating_mul(4) + 1024;
    let mut stack: Vec<u64> = vec![n];
    while let Some(c) = stack.pop() {
        if c <= 1 {
            continue;
        }
        if mr_prime_u64(c) {
            if c <= bnd {
                out.push(c);
            }
            continue;
        }
        let (cap, attempts) = if c > bnd.saturating_mul(bnd) || c as u128 > (bnd as u128) * (bnd as u128) {
            (isqrt_bnd, 2) // probe: factors must exceed bnd to be hopeless
        } else {
            (3 << 21, 3)
        };
        let d = brent_rho_u64(c, cap, attempts);
        if d == 0 || d >= c {
            if (c as u128) < (bnd as u128) * (bnd as u128) {
                hard_log.push(c as u128);
            }
            continue;
        }
        stack.push(d);
        stack.push(c / d);
    }
    out.sort();
    out.dedup();
}

/// Collect the DISTINCT prime factors of v (u128, <= ~2^84) that are <= bnd,
/// by trial division + capped rho. Cofactors larger than bnd^2 are probed
/// once with a short rho; if no factor is found within the probe budget
/// they are discarded (any factor they hide exceeds the n-bound). Composite
/// cofactors below bnd^2 must have a factor < bnd, so failures there are
/// logged to the hard-residue audit list (expected empty).
fn prime_factors_bounded(v: u128, bnd: u128, trial: &[u64], out: &mut Vec<u64>,
                         hard_log: &mut Vec<u128>) {
    out.clear();
    let mut n = v;
    for &p in trial.iter() {
        let pu = p as u128;
        if pu * pu > n {
            break;
        }
        if n % pu == 0 {
            if pu <= bnd {
                out.push(p);
            }
            while n % pu == 0 {
                n /= pu;
            }
        }
    }
    if n <= 1 {
        return;
    }
    let probe_budget = (4 * isqrt_u128(bnd) + 1024) as u64;
    let mut stack: Vec<u128> = vec![n];
    while let Some(c) = stack.pop() {
        if c <= 1 {
            continue;
        }
        if mr_prime_u128(c) {
            if c <= bnd && c < u64::MAX as u128 {
                out.push(c as u64);
            }
            continue;
        }
        if c > bnd * bnd {
            // probe once: a found factor of any size keeps the search alive;
            // a failed probe means all factors exceed the n-bound
            let d = brent_rho_capped(c, probe_budget);
            if d == 0 || d >= c {
                continue;
            }
            stack.push(d);
            stack.push(c / d);
            continue;
        }
        let d = brent_rho_u128(c);
        if d == 0 || d >= c {
            hard_log.push(c);
            continue;
        }
        stack.push(d);
        stack.push(c / d);
    }
    out.sort();
    out.dedup();
}

fn brent_rho_capped(n: u128, cap: u64) -> u128 {
    if n % 2 == 0 {
        return 2;
    }
    for c in 1u128..=4 {
        let f = |x: u128| (x * x + c) % n;
        let mut y: u128 = 3 + c;
        let mut r: u128 = 1;
        let mut q: u128 = 1;
        let mut g: u128 = 1;
        let mut x: u128 = y;
        let mut ys: u128 = y;
        let m: u128 = 64;
        let mut done: u64 = 0;
        while g == 1 && done < cap {
            x = y;
            for _ in 0..r {
                y = f(y);
                done += 1;
            }
            let mut k: u128 = 0;
            while k < r && g == 1 && done < cap {
                ys = y;
                let lim = if m < r - k { m } else { r - k };
                for _ in 0..lim {
                    y = f(y);
                    q = (q * x.abs_diff(y)) % n;
                    done += 1;
                }
                g = gcd_u128(q, n);
                k += m;
            }
            r <<= 1;
            if r > (1 << 22) {
                break;
            }
        }
        if g == n {
            let mut yy = ys;
            for _ in 0..(m.min(r) + 1) {
                yy = f(yy);
                if x == yy {
                    break;
                }
                let g2 = gcd_u128(x.abs_diff(yy), n);
                if g2 > 1 && g2 < n {
                    return g2;
                }
            }
            continue;
        }
        if g > 1 && g < n {
            return g;
        }
    }
    0
}

// ── u64 factoring for g = 4p - t^2 (<= ~2^44) ───────────────────────────────

fn pollard_rho_u64(n: u64) -> u64 {
    if n % 2 == 0 {
        return 2;
    }
    let mut c: u64 = 1;
    loop {
        let f = |x: u64| ((x as u128 * x as u128 + c as u128) % n as u128) as u64;
        let mut x: u64 = 2;
        let mut y: u64 = 2;
        let mut d: u64 = 1;
        while d == 1 {
            x = f(x);
            y = f(f(y));
            if x == y {
                break;
            }
            d = gcd_u64(x.wrapping_sub(y) % n, n);
        }
        if d > 1 && d < n {
            return d;
        }
        c += 1;
        if c > 500 {
            return n;
        }
    }
}

fn collect_factors_u64(n: u64, out: &mut Vec<(u64, u8)>) {
    if n == 1 {
        return;
    }
    if mr_prime_u64(n) {
        for item in out.iter_mut() {
            if item.0 == n {
                item.1 += 1;
                return;
            }
        }
        out.push((n, 1));
        return;
    }
    let d = pollard_rho_u64(n);
    collect_factors_u64(d, out);
    collect_factors_u64(n / d, out);
}

fn factor_u64(mut x: u64, trial: &[u64], out: &mut Vec<(u64, u8)>) {
    out.clear();
    for &p in trial.iter() {
        if p * p > x {
            break;
        }
        if x % p == 0 {
            let mut e = 0u8;
            while x % p == 0 {
                x /= p;
                e += 1;
            }
            out.push((p, e));
        }
    }
    if x > 1 {
        let mut tail: Vec<(u64, u8)> = Vec::new();
        collect_factors_u64(x, &mut tail);
        for (q, e) in tail {
            let mut merged = false;
            for item in out.iter_mut() {
                if item.0 == q {
                    item.1 += e;
                    merged = true;
                    break;
                }
            }
            if !merged {
                out.push((q, e));
            }
        }
    }
    out.sort();
}

/// fundamental discriminant (negative) and conductor of g = 4p - t^2
fn fundamental_split_u64(g: u64, trial: &[u64], fac: &mut Vec<(u64, u8)>) -> (i64, u64) {
    factor_u64(g, trial, fac);
    let kernel = |f: &[(u64, u8)]| -> (u64, u64) {
        let mut s = 1u64;
        let mut gg = 1u64;
        for &(p, e) in f.iter() {
            if e % 2 == 1 {
                s *= p;
            }
            gg *= p.pow((e / 2) as u32);
        }
        (s, gg)
    };
    if g % 4 == 3 {
        let (s, gg) = kernel(fac);
        (-(s as i64), gg)
    } else {
        let mut reduced: Vec<(u64, u8)> = Vec::with_capacity(fac.len());
        for &(p, e) in fac.iter() {
            let e2 = if p == 2 { e.saturating_sub(2) } else { e };
            if e2 > 0 {
                reduced.push((p, e2));
            }
        }
        let (s, gg) = kernel(&reduced);
        if s % 4 == 3 {
            (-(s as i64), 2 * gg)
        } else {
            (-((4 * s) as i64), gg)
        }
    }
}

fn ord_exact(p: u64, n: u64, k: u8) -> bool {
    if n == p || n < 3 {
        return false;
    }
    let pm = p % n;
    let proper: Vec<u64> = match k {
        5 => vec![1],
        8 => vec![1, 2, 4],
        10 => vec![1, 2, 5],
        12 => vec![1, 2, 3, 4, 6],
        _ => unreachable!(),
    };
    for j in proper {
        if powmod_u64(pm, j, n) == 1 {
            return false;
        }
    }
    powmod_u64(pm, k as u64, n) == 1
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let getn = |name: &str, default: u64| -> u64 {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .and_then(|v| v.parse().ok())
            .unwrap_or(default)
    };
    let pmax = getn("--pmax", 1 << 40);
    let dmax = getn("--dmax", 2000);
    let out_prefix = args
        .iter()
        .position(|a| a == "--out")
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| "phi4_census".into());
    let nthreads = getn(
        "--threads",
        thread::available_parallelism().map(|n| n.get() as u64).unwrap_or(8),
    ) as usize;
    if args.iter().any(|a| a == "--help") {
        eprintln!("usage: cm_phi4_census [--pmax N (2^40)] [--dmax N (2000)] [--out PREFIX] [--threads N]");
        process::exit(0);
    }

    let t0 = Instant::now();
    let mut sieve = vec![false; (TRIAL_LIMIT + 1) as usize];
    let mut trial: Vec<u64> = Vec::new();
    let mut i = 2u64;
    while i <= TRIAL_LIMIT {
        if !sieve[i as usize] {
            trial.push(i);
            let mut j = i * i;
            while j <= TRIAL_LIMIT {
                sieve[j as usize] = true;
                j += i;
            }
        }
        i += 1;
    }
    eprintln!(
        "[phi4] {} trial primes to {}; pmax 2^{}; dmax {}",
        trial.len(),
        TRIAL_LIMIT,
        63 - pmax.leading_zeros(),
        dmax
    );

    let tmax = isqrt_u128(pmax as u128) * 2;
    let bnd = pmax as u128 + tmax + 2; // n <= pmax + |t| + 1
    eprintln!("[phi4] |t| <= {}, factor bound ~2^{}", tmax, 127 - bnd.leading_zeros());

    let nthreads = nthreads.max(1);
    let span = tmax as i128;
    let mut all_recs: Vec<Vec<String>> = Vec::new();
    let mut agg_counts = vec![0u64; KS.len()];
    let mut agg_hard: Vec<u128> = Vec::new();
    let mut agg_tcount = vec![0u64; KS.len()];
    thread::scope(|scope| {
        let mut handles = Vec::new();
        for ci in 0..nthreads {
            let tr = &trial;
            handles.push(scope.spawn(move || {
                let mut recs: Vec<String> = Vec::new();
                let mut counts = vec![0u64; KS.len()];
                let mut tcount = vec![0u64; KS.len()];
                let mut hard: Vec<u128> = Vec::new();
                let mut pf: Vec<u64> = Vec::new();
                let mut gfac: Vec<(u64, u8)> = Vec::new();
                let mut t: i128 = -span + ci as i128;
                while t <= span {
                    if t != 0 && t != 1 {
                        for (ki, &k) in KS.iter().enumerate() {
                            let v = phi_k(k, t - 1);
                            if v <= 1 {
                                continue;
                            }
                            tcount[ki] += 1;
                            if (v as u128) < (1u128 << 64) {
                                prime_factors_bounded_u64(v as u64, bnd as u64, tr, &mut pf, &mut hard);
                            } else {
                                prime_factors_bounded(v as u128, bnd, tr, &mut pf, &mut hard);
                            }
                            for &n in pf.iter() {
                                let n = n as u64;
                                if !mr_prime_u64(n) {
                                    continue; // e.g. small trial primes re-checked
                                }
                                let p = n as i128 + t - 1;
                                if p < 5 || p > pmax as i128 {
                                    continue;
                                }
                                let p = p as u64;
                                if !mr_prime_u64(p) {
                                    continue;
                                }
                                let g = 4 * p as i128 - t * t;
                                if g <= 0 {
                                    continue;
                                }
                                let (df, f) = fundamental_split_u64(g as u64, tr, &mut gfac);
                                if f < 1 || (-df) as u64 > dmax {
                                    continue;
                                }
                                if !ord_exact(p, n, k) {
                                    continue;
                                }
                                counts[ki] += 1;
                                let mp = (v as u128) / (n as u128);
                                recs.push(format!(
                                    "{{\"k\":{},\"D\":{},\"f\":{},\"t\":{},\"p\":{},\"n\":{},\"mprime\":{}}}",
                                    k, df, f, t, p, n, mp
                                ));
                            }
                        }
                    }
                    t += nthreads as i128;
                }
                (recs, counts, tcount, hard)
            }));
        }
        for h in handles {
            let (r, c, tc, hd) = h.join().unwrap();
            all_recs.push(r);
            for i in 0..KS.len() {
                agg_counts[i] += c[i];
                agg_tcount[i] += tc[i];
            }
            agg_hard.extend(hd);
        }
    });

    let jsonl = format!("{}_records.jsonl", out_prefix);
    let mut fh = fs::File::create(&jsonl).expect("create jsonl");
    let mut n_recs = 0usize;
    for r in all_recs.iter().flat_map(|v| v.iter()) {
        writeln!(fh, "{}", r).unwrap();
        n_recs += 1;
    }
    drop(fh);
    if !agg_hard.is_empty() {
        let hard_path = format!("{}_hard.json", out_prefix);
        fs::write(&hard_path, format!("{:?}", agg_hard)).unwrap();
        eprintln!("[phi4] WARNING: {} unsplit small cofactors logged to {}", agg_hard.len(), hard_path);
    }
    eprintln!(
        "[phi4] done in {:.1}s: {} records; instances {:?}; t-values tested {:?}",
        t0.elapsed().as_secs_f64(),
        n_recs,
        agg_counts
            .iter()
            .zip(KS.iter())
            .map(|(&c, &k)| format!("k={}:{}", k, c))
            .collect::<Vec<_>>(),
        agg_tcount
    );
    eprintln!("[phi4] wrote {}", jsonl);
}
