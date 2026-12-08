// cuberoot_fp — native end-to-end m=6 cube-root-regime ECDLP solver for prime fields.
//
// research/ecdlp_cuberoot_fp_20261206, continuing
// research/ecdlp-ic-frontier-20261204/ (GOAL_LOWMEM_CUBEROOT.md, MITM_BENCH.md).
// Native replacement of the prior Sage harness (cuberoot_solver.sage), which is
// kept as labelled historical diagnostic only (AGENTS.md "Implementation
// language: no Python": a working Python/Sage harness is not a final deliverable).
//
// Method (all scalars mod n, the prime group order):
//   1. Factor base FB = first B points with small x, smaller-y lift
//      (mirrors mitm_bench.sage / Sage lift_x(all=True)[0]). Default B
//      policy since the 2026-12-07 shuffle-era sweep: B = round(2.0 p^0.215), which
//      keeps the anchor misses at zero; the table keeps a seeded-random 55%
//      fraction of the 3-multisets (round-5 theta ratchet, sweep_20261207_
//      tablefrac/), which
//      eliminates the anchor misses that dominate the total at the frontier
//      bench's B = ceil(3 p^{1/6}); see REPORT.md "B-policy ratchet".
//      Coverage C(B+5,6)/n grows as B^6.
//   2. MITM 3+3 decomposition: all 3-multisets {i,j,k}, i<=j<=k, in a table
//      (first representation wins, insertion order preserved); a target R is
//      decomposed by scanning the table until R - s is also in the table.
//   3. Anchor relations: decompose [r]G for random r. log([r]G) = r is known,
//      so each relation is one equation sum x_Pi = r over the unknown FB logs.
//      Collect until the relation matrix has full column rank B (the b32 Sage
//      run showed B + slack can be rank deficient; keep generating, capped).
//   4. Target: decompose Q + [s]G for random s; k = sum x_Pi - s.
//   5. Verify: n prime (deterministic Miller-Rabin), [n]P = O on random points,
//      Hasse-interval uniqueness of the multiple of n, and exact kG == Q.
//
// Curve parameters are FROZEN with provenance: the smallest p >= 2^(bits-1)
// with #E(F_p) prime for E : y^2 = x^3 - 3x + 1, as selected by
// research/ecdlp-ic-frontier-20261204/scripts/mitm_bench.sage (Sage E.order()):
//   bits=20: p=524353     n=524219
//   bits=24: p=8388619    n=8385337
//   bits=28: p=134217877  n=134215507
//   bits=32: p=2147484083 n=2147549563
// Runtime re-verifies n prime, [n]P = O, and Hasse uniqueness (see verify_order).
//
// Arithmetic is u64 (p, n < 2^32), affine coordinates with extended-Euclid
// inversion: VARIABLE-TIME, public-input toy research only (mirrors the
// prime_radical_root.rs standing in this repo); never for secrets.
//
// Build and run:
//   rustc -O cuberoot_fp.rs -o cuberoot_fp
//   ./cuberoot_fp --selftest                       # b20 end-to-end + FB cross-check
//   ./cuberoot_fp --bits 32 --seed 20261206 --json-out results_b32.json

use std::collections::HashMap;
use std::time::Instant;

type Pt = (u64, u64); // (x, y); (0, 0) is the point at infinity (never on this curve: f(0)=1)

// ---------------- field arithmetic ----------------

fn modmul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r: u64 = 1;
    a %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = modmul(r, a, m);
        }
        a = modmul(a, a, m);
        e >>= 1;
    }
    r
}

/// Extended-Euclid inverse mod m (gcd(a, m) must be 1). Variable time.
fn inv(a: u64, m: u64) -> u64 {
    let (m1, m2) = (m as i128, a as i128);
    let (mut old_r, mut r) = (m1, m2);
    let (mut old_s, mut s) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r;
        old_r = r;
        r = t;
        let t2 = old_s - q * s;
        old_s = s;
        s = t2;
    }
    // old_r == gcd == 1; old_s is the inverse of a (sign-corrected below).
    let mut x = old_s;
    while x < 0 {
        x += m1;
    }
    while x >= m1 {
        x -= m1;
    }
    x as u64
}

/// Tonelli-Shanks square root; None if a is a nonresidue.
fn tsqrt(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if powmod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(powmod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while powmod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powmod(z, q, p);
    let mut t = powmod(a, q, p);
    let mut r = powmod(a, (q + 1) / 2, p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 0u32;
        let mut tt = t;
        while tt != 1 {
            tt = modmul(tt, tt, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = powmod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = modmul(b, b, p);
        t = modmul(t, c, p);
        r = modmul(r, b, p);
    }
}

// ---------------- curve arithmetic (y^2 = x^3 - 3x + 1) ----------------

const O: Pt = (0, 0);

fn is_o(pt: Pt) -> bool {
    pt == O
}

fn neg(pt: Pt, p: u64) -> Pt {
    if is_o(pt) {
        pt
    } else {
        (pt.0, (p - pt.1) % p)
    }
}

fn ec_add(p1: Pt, p2: Pt, p: u64) -> Pt {
    if is_o(p1) {
        return p2;
    }
    if is_o(p2) {
        return p1;
    }
    let (x1, y1) = p1;
    let (x2, y2) = p2;
    if x1 == x2 {
        if (y1 + y2) % p == 0 {
            return O;
        }
        if y1 == y2 {
            return ec_double(p1, p);
        }
        return O;
    }
    let lam = modmul((y2 + p - y1) % p, inv((x2 + p - x1) % p, p), p);
    let x3 = (modmul(lam, lam, p) + p - x1 - x2 + 2 * p) % p;
    let y3 = (modmul(lam, (x1 + p - x3) % p, p) + p - y1) % p;
    (x3, y3)
}

fn ec_double(pt: Pt, p: u64) -> Pt {
    if is_o(pt) || pt.1 == 0 {
        return O;
    }
    let (x, y) = pt;
    // lambda = (3x^2 + a) / (2y) with a = -3 for y^2 = x^3 - 3x + 1.
    // (The chord slope in ec_add needs no a-term; the tangent does.)
    let num = (modmul(3, modmul(x, x, p), p) + p - 3) % p;
    let lam = modmul(num, inv(2 * y % p, p), p);
    let x3 = (modmul(lam, lam, p) + 2 * p - 2 * x) % p;
    let y3 = (modmul(lam, (x + p - x3) % p, p) + p - y) % p;
    (x3, y3)
}

fn scalar_mul(k: u64, pt: Pt, p: u64) -> Pt {
    let mut r = O;
    let mut acc = pt;
    let mut kk = k;
    while kk > 0 {
        if kk & 1 == 1 {
            r = ec_add(r, acc, p);
        }
        acc = ec_double(acc, p);
        kk >>= 1;
    }
    r
}

fn curve_f(x: u64, p: u64) -> u64 {
    // x^3 - 3x + 1 mod p
    let xx = x % p;
    let x3 = modmul(modmul(xx, xx, p), xx, p);
    (x3 + p - modmul(3 % p, xx, p) + 1) % p
}

// ---------------- number theory helpers ----------------

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % small == 0 {
            return n == small;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = modmul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Hasse-interval uniqueness: exactly one multiple of n in
/// [p+1-floor(2 sqrt p), p+1+floor(2 sqrt p)]. With [n]P = O on a random point
/// (so n | #E) this forces #E = n.
fn hasse_unique_multiple(p: u64, n: u64) -> bool {
    let mut r = ((p as f64).sqrt() * 2.0) as u64;
    // adjust f64 sqrt error
    while r * r > p {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= p {
        r += 1;
    }
    let lo = p + 1 - 2 * r;
    let hi = p + 1 + 2 * r;
    let k_lo = (lo + n - 1) / n;
    let k_hi = hi / n;
    k_lo == k_hi && k_lo >= 1 && k_lo * n >= lo && k_lo * n <= hi
}

// ---------------- RNG (deterministic, platform-independent) ----------------

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Rng {
        Rng(seed)
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    /// Uniform in [1, m] for m >= 1 (rejection-free modulo bias negligible at
    /// these sizes; recorded as a known simplification).
    fn in_1_to_m(&mut self, m: u64) -> u64 {
        1 + self.next() % m
    }
}

// ---------------- solver ----------------

struct Ledger {
    fields: Vec<(String, String)>,
}

impl Ledger {
    fn new() -> Ledger {
        Ledger { fields: Vec::new() }
    }
    fn set(&mut self, k: &str, v: impl std::fmt::Display) {
        self.fields.push((k.to_string(), v.to_string()));
    }
    fn to_json(&self) -> String {
        let mut out = String::from("{\n");
        for (i, (k, v)) in self.fields.iter().enumerate() {
            let comma = if i + 1 < self.fields.len() { "," } else { "" };
            out.push_str(&format!("  \"{}\": {}{}\n", k, v, comma));
        }
        out.push_str("}\n");
        out
    }
}

fn frozen_curve(bits: u32) -> Option<(u64, u64)> {
    match bits {
        20 => Some((524353, 524219)),
        24 => Some((8388619, 8385337)),
        28 => Some((134217877, 134215507)),
        32 => Some((2147484083, 2147549563)),
        _ => None,
    }
}

fn build_factor_base(p: u64, b_target: usize) -> Vec<Pt> {
    let mut fb = Vec::with_capacity(b_target);
    let mut x = 1u64;
    while fb.len() < b_target {
        let f = curve_f(x, p);
        if let Some(y) = tsqrt(f, p) {
            // Mirror Sage lift_x(all=True)[0]: the smaller-y lift.
            fb.push((x, std::cmp::min(y, (p - y) % p)));
        }
        x += 1;
    }
    fb
}

/// Diagnostic: where do the good positions sit in the table?
/// For N sampled anchors, full-scan (no early break) and record the
/// first-hit position and the total number of good positions g (table
/// entries s with R - s in table). Settles whether the measured first-hit
/// scan (~S/253 at b32, policy B) reflects a small g or late-arriving g
/// (clustering in insertion order, which a reordering could exploit).
fn diag_scan(bits: u32, fb_size: Option<usize>, n_samples: u64, seed: u64) -> i32 {
    let (p, n) = match frozen_curve(bits) {
        Some(c) => c,
        None => {
            eprintln!("no frozen curve for bits={bits}");
            return 2;
        }
    };
    let b_frontier = (3.0_f64 * (p as f64).powf(1.0 / 6.0)).ceil() as usize;
    let b_model = (2.0_f64 * (p as f64).powf(0.215)).round() as usize;
    let b = fb_size.unwrap_or(b_model);
    let fb = build_factor_base(p, b);
    let mut table: Vec<Pt> = Vec::new();
    let mut index: HashMap<(u64, u64), ()> = HashMap::new();
    for i in 0..b {
        for j in i..b {
            let pij = ec_add(fb[i], fb[j], p);
            for k in j..b {
                let s = ec_add(pij, fb[k], p);
                if index.insert(s, ()).is_none() {
                    table.push(s);
                }
            }
        }
    }
    let negs: Vec<Pt> = table.iter().map(|&t| neg(t, p)).collect();
    let s_len = table.len();
    let mut rng = Rng::new(seed);
    // generator
    let g = loop {
        let x = rng.in_1_to_m(p - 1);
        if let Some(y) = tsqrt(curve_f(x, p), p) {
            let pt = (x, y);
            if !is_o(pt) {
                break pt;
            }
        }
    };
    println!("{{\"bits\": {bits}, \"p\": {p}, \"n\": {n}, \"B\": {b}, \"S\": {s_len}, \"samples\": [");
    let mut first = true;
    let mut sum_first = 0f64;
    let mut sum_good = 0f64;
    for _ in 0..n_samples {
        let r = rng.in_1_to_m(n - 1);
        let r_point = scalar_mul(r, g, p);
        let mut first_hit: Option<usize> = None;
        let mut good = 0u64;
        for ti in 0..s_len {
            let d = ec_add(r_point, negs[ti], p);
            if index.contains_key(&(d.0, d.1)) {
                good += 1;
                if first_hit.is_none() {
                    first_hit = Some(ti);
                }
            }
        }
        let fh = first_hit.unwrap_or(s_len);
        sum_first += fh as f64;
        sum_good += good as f64;
        if !first {
            print!(",");
        }
        first = false;
        println!(
            "\n{{\"first_hit\": {fh}, \"total_good\": {good}, \"s_over_good\": {:.1}}}",
            s_len as f64 / (good.max(1)) as f64
        );
    }
    println!(
        "], \"mean_first_hit\": {:.1}, \"mean_total_good\": {:.1}, \"S\": {s_len}, \"expected_good_S2_over_n\": {:.1}}}",
        sum_first / n_samples as f64,
        sum_good / n_samples as f64,
        (s_len as f64) * (s_len as f64) / (n as f64)
    );
    0
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut bits: Option<u32> = None;
    let mut seed: u64 = 20261206;
    let mut slack: u64 = 2;
    let mut max_attempts_mult: u64 = 8;
    let mut json_out: Option<String> = None;
    let mut fb_size: Option<usize> = None;
    let mut diag_n: Option<u64> = None;
    let mut table_frac: Option<f64> = None;
    let mut selftest = false;
    let mut verify_order = true;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--bits" => {
                i += 1;
                bits = Some(args[i].parse().unwrap());
            }
            "--seed" => {
                i += 1;
                seed = args[i].parse().unwrap();
            }
            "--slack" => {
                i += 1;
                slack = args[i].parse().unwrap();
            }
            "--max-attempts-mult" => {
                i += 1;
                max_attempts_mult = args[i].parse().unwrap();
            }
            "--json-out" => {
                i += 1;
                json_out = Some(args[i].clone());
            }
            "--fb-size" => {
                i += 1;
                fb_size = Some(args[i].parse().unwrap());
            }
            "--diag-scan" => {
                i += 1;
                diag_n = Some(args[i].parse().unwrap());
            }
            "--table-frac" => {
                i += 1;
                table_frac = Some(args[i].parse().unwrap());
            }
            "--selftest" => selftest = true,
            "--dump-table" => {
                i += 1;
                let b: u32 = args[i].parse().unwrap();
                let (p, _) = frozen_curve(b).expect("frozen curve");
                let bt = (3.0_f64 * (p as f64).powf(1.0 / 6.0)).ceil() as usize;
                let fb = build_factor_base(p, bt);
                let mut table: Vec<Pt> = Vec::new();
                let mut index: HashMap<(u64, u64), ()> = HashMap::new();
                for i in 0..bt {
                    for j in i..bt {
                        let pij = ec_add(fb[i], fb[j], p);
                        if pij != O {
                            assert_eq!(modmul(pij.1, pij.1, p), curve_f(pij.0, p),
                                "pair sum off curve at i={i} j={j}: ({},{})", pij.0, pij.1);
                        }
                        for k in j..bt {
                            let s = ec_add(pij, fb[k], p);
                            if s != O {
                                assert_eq!(
                                    modmul(s.1, s.1, p),
                                    curve_f(s.0, p),
                                    "table point not on curve: ({},{}) at i={i} j={j} k={k}; pij=({},{})",
                                    s.0, s.1, pij.0, pij.1
                                );
                            }
                            if index.insert(s, ()).is_none() {
                                table.push(s);
                            }
                        }
                    }
                }
                println!("size {}", table.len());
                let mut v: Vec<(u64, u64)> = table.clone();
                v.sort();
                for pt in v {
                    println!("({},{})", pt.0, pt.1);
                }
                return;
            }
            "--dump-fb" => {
                i += 1;
                let b: u32 = args[i].parse().unwrap();
                let (p, _) = frozen_curve(b).expect("frozen curve");
                let bt = (3.0_f64 * (p as f64).powf(1.0 / 6.0)).ceil() as usize;
                let fb = build_factor_base(p, bt);
                for pt in &fb {
                    println!("({},{})", pt.0, pt.1);
                }
                return;
            }
            "--no-verify-order" => verify_order = false,
            "--help" | "-h" => {
                println!("usage: cuberoot_fp --bits {{20,24,28,32}} [--seed N] [--slack N] [--json-out PATH] [--selftest]");
                return;
            }
            other => {
                eprintln!("unknown arg: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    if let Some(n_samples) = diag_n {
        let bits = match bits {
            Some(b) => b,
            None => {
                eprintln!("--bits required (with --diag-scan)");
                std::process::exit(2);
            }
        };
        std::process::exit(diag_scan(bits, fb_size, n_samples, seed));
    }
    if selftest {
        std::process::exit(selftest_run());
    }
    let bits = match bits {
        Some(b) => b,
        None => {
            eprintln!("--bits required (or --selftest)");
            std::process::exit(2);
        }
    };
    std::process::exit(solve(
        bits,
        seed,
        slack,
        max_attempts_mult,
        json_out,
        verify_order,
        fb_size,
        table_frac,
    ));
}

fn solve(
    bits: u32,
    seed: u64,
    slack: u64,
    max_attempts_mult: u64,
    json_out: Option<String>,
    verify_order: bool,
    fb_size: Option<usize>,
    table_frac: Option<f64>,
) -> i32 {
    let t0 = Instant::now();
    let mut led = Ledger::new();
    led.set("harness", "\"rust-native-v1\"");
    led.set("bits", bits);
    led.set("seed", seed);
    led.set("slack", slack);

    let (p, n) = match frozen_curve(bits) {
        Some(c) => c,
        None => {
            eprintln!("no frozen curve for bits={bits}");
            return 2;
        }
    };
    led.set("p", p);
    led.set("n", n);
    led.set(
        "curve",
        "\"y^2 = x^3 - 3x + 1 over F_p, #E prime (frozen; provenance: mitm_bench.sage selector, Sage E.order())\"",
    );
    led.set("t_curve_s", 0);

    // Curve nonsingular: 4a^3 + 27b^2 = 4(-27) + 27 = -81 != 0 mod p.
    assert!((81u64) % p != 0, "curve singular mod p");

    // Order verification: n prime; [n]P = O on random points; Hasse uniqueness.
    if verify_order {
        if !is_prime_u64(n) {
            led.set("status", "\"FAILED: n not prime\"");
            emit(led, json_out);
            return 1;
        }
        let mut rng = Rng::new(seed ^ 0x5EED);
        let mut ok = true;
        for _ in 0..8 {
            let x = rng.in_1_to_m(p - 1);
            match tsqrt(curve_f(x, p), p) {
                Some(y) => {
                    let pt = (x, y);
                    if scalar_mul(n, pt, p) != O {
                        ok = false;
                        break;
                    }
                }
                None => {}
            }
        }
        if !ok || !hasse_unique_multiple(p, n) {
            led.set("status", "\"FAILED: order verification (n | #E or Hasse uniqueness)\"");
            emit(led, json_out);
            return 1;
        }
        led.set("verify_order", "true");
    }

    // Factor-base size policy. The frontier bench parameterization B =
    // 3*ceil(p^{1/6}) (coverage C(B+5,6) ~ n) was tuned for decomposition
    // FINDING, not for the solver's total cost: at that B, 20-37% of anchor
    // targets miss and each miss costs a full table scan. The 2026-12-06 B
    // sweep (b20..b32, ledgers in ../sweep_20261206/) showed larger B kills
    // the misses (coverage C(B+5,6)/n grows as B^6) at the price of build
    // (~B^3/6) and linear-algebra ops; the 2026-12-07 re-sweep after the
    // table shuffle (../sweep_20261207_shuffle/, 9 ledgers; cheap scans
    // shift the optimum smaller) fits the w=1 optima 35/64/100/219 at
    // b20/b24/b28/b32 as B* = round(2.0 p^0.215). Override with --fb-size;
    // the frontier value stays available as an explicit choice.
    let b_frontier = (3.0_f64 * (p as f64).powf(1.0 / 6.0)).ceil() as usize;
    let b_model = (2.0_f64 * (p as f64).powf(0.215)).round() as usize;
    let b_target = fb_size.unwrap_or(b_model);
    led.set("B", b_target);
    led.set("B_frontier_3p16", b_frontier);
    led.set(
        "B_policy",
        match fb_size {
            Some(_) => "\"override --fb-size\"",
            None => "\"model 2.0*p^0.215 (w=1 shuffle-era B-sweep fit, sweep_20261207_shuffle)\"",
        },
    );
    // coverage C(B+5, 6) / n
    let mut cov = 1.0_f64;
    for d in 0..6 {
        cov *= (b_target + 5 - d) as f64;
        cov /= (d + 1) as f64;
    }
    led.set("coverage_C_B5_6_over_n", format!("{:.10}", cov / n as f64));

    let fb = build_factor_base(p, b_target);
    let b = fb.len();
    assert_eq!(b, b_target);

    // ---- MITM 3+3 table (mirrors mitm_bench.sage: i<=j<=k, first wins) ----
    // Table-fraction build (round 5, 2026-12-07): enumerate all i<=j<=k
    // multisets in a seeded shuffled order and keep the first frac*count.
    // Build cost scales with frac (pair sums are computed once for all pairs
    // and reused); the scan's good-count scales with frac^2
    // (E[g] = (frac*S)^2/n), so scans/dec grows like 1/frac -- an interior
    // optimum exists (theta* ~ 0.5 at b32 by the build/scan balance model).
    // frac = 1.0 reproduces the v4 build (same set; enumeration order differs
    // but the round-4 shuffle re-permutes the table anyway).
    // Default policy since the 2026-12-07 2D sweep (../sweep_20261207_
    // tablefrac/, 29 ledgers): fixed frac = 0.55, within noise of the
    // model-optimal theta* = 6*sqrt(trials*n)/B^3 = 0.48..0.66 at b20..b32;
    // measured w=1 optima: b32 (B=203, 0.55) 1.28x, b28 (B=112, 0.7) 1.24x,
    // b24 (B=62, 0.6) 1.25x vs the v4 theta=1.0 ledgers. Trade recorded in
    // REPORT.md: total cost falls while the per-decomposition scan metric
    // rises (the pipeline moves from build-dominated to balanced).
    let frac: f64 = table_frac.unwrap_or(0.55);
    let m_total = (b as u64) * (b as u64 + 1) * (b as u64 + 2) / 6; // C(B+2,3)
    let kept = ((frac * m_total as f64).round() as usize).min(m_total as usize).max(1);
    led.set("table_frac", frac);
    let mut pairs: Vec<Pt> = vec![O; b * (b + 1) / 2];
    let mut ops_build: u64 = 0;
    for i in 0..b {
        for j in i..b {
            let pij = ec_add(fb[i], fb[j], p);
            pairs[j * (j + 1) / 2 + i] = pij;
            ops_build += 1;
        }
    }
    let mut ms: Vec<u64> = Vec::with_capacity(m_total as usize);
    for i in 0..b as u64 {
        for j in i..b as u64 {
            let base = (i << 42) | (j << 21);
            for k in j..b as u64 {
                ms.push(base | k);
            }
        }
    }
    {
        let mut srng = Rng::new(seed ^ 0x7A8E1F3D5C0B);
        for idx in (1..ms.len()).rev() {
            let j = (srng.next() % (idx as u64 + 1)) as usize;
            ms.swap(idx, j);
        }
    }
    let mut table: Vec<Pt> = Vec::new();
    let mut trips: Vec<(u32, u32, u32)> = Vec::new();
    let mut index: HashMap<(u64, u64), u32> = HashMap::with_capacity(kept);
    for &code in ms.iter().take(kept) {
        let i = (code >> 42) as usize;
        let j = ((code >> 21) & 0x1FFFFF) as usize;
        let k = (code & 0x1FFFFF) as usize;
        let s = ec_add(pairs[j * (j + 1) / 2 + i], fb[k], p);
        ops_build += 1;
        let key = (s.0, s.1);
        if !index.contains_key(&key) {
            index.insert(key, table.len() as u32);
            table.push(s);
            trips.push((i as u32, j as u32, k as u32));
        }
    }
    led.set("table_size", table.len());
    led.set("ops_build", ops_build);
    led.set("t_table_done_s", format!("{:.3}", t0.elapsed().as_secs_f64()));

    // Seeded shuffle of the table order (2026-12-07 scan diagnostic,
    // --diag-scan: mean total good positions 1,484 ~ S^2/n = 1,465 as
    // predicted, but insertion-order first hits averaged 5,338 vs the
    // uniform-placement mean (S+1)/(g+1) ~ 1,197 -- good positions cluster
    // late in lexicographic (i,j,k) order). A fixed pseudo-random permutation
    // restores uniform placement in expectation (~4.5x scan cut at b32).
    // Dedup (first representation wins) happened at build time and is
    // unaffected; the index is rebuilt over the permuted order.
    let (table, trips, negs, index) = {
        let mut order: Vec<usize> = (0..table.len()).collect();
        let mut srng = Rng::new(seed ^ 0x0A26E4C7B3D5);
        for idx in (1..order.len()).rev() {
            let j = (srng.next() % (idx as u64 + 1)) as usize;
            order.swap(idx, j);
        }
        let t2: Vec<Pt> = order.iter().map(|&i| table[i]).collect();
        let tr2: Vec<(u32, u32, u32)> = order.iter().map(|&i| trips[i]).collect();
        let n2: Vec<Pt> = t2.iter().map(|&t| neg(t, p)).collect();
        let mut ix2: HashMap<(u64, u64), u32> = HashMap::with_capacity(t2.len());
        for (pos, &pt) in t2.iter().enumerate() {
            ix2.insert(pt, pos as u32);
        }
        (t2, tr2, n2, ix2)
    };
    led.set("table_order", "\"seeded Fisher-Yates shuffle (scan-diag 20261207)\"");

    // Generator: prime order, any non-O point.
    let mut rng = Rng::new(seed);
    let g = loop {
        let x = rng.in_1_to_m(p - 1);
        if let Some(y) = tsqrt(curve_f(x, p), p) {
            let pt = (x, y);
            if !is_o(pt) {
                break pt;
            }
        }
    };

    // ---- Phase 2: anchor relations + GF(n) linear algebra ----
    let t2 = Instant::now();
    let need = (b as u64) + slack;
    let cap = max_attempts_mult * need;
    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut rhs: Vec<u64> = Vec::new();
    let mut echelon: Vec<(usize, Vec<u64>, u64)> = Vec::new(); // (pivot_col, row, rhs)
    let mut rank = 0usize;
    let mut attempts: u64 = 0;
    let mut misses: u64 = 0;
    let mut anchor_ops: u64 = 0;
    let mut echelon_ops: u64 = 0; // field ops for incremental rank reduction
    let mut rank_full_at: Option<u64> = None;
    while attempts < cap {
        let r = rng.in_1_to_m(n - 1);
        let r_point = scalar_mul(r, g, p);
        attempts += 1;
        let (ops, dec) = decompose(r_point, &table, &negs, &index, &trips, p);
        anchor_ops += ops;
        let dec = match dec {
            Some(d) => d,
            None => {
                misses += 1;
                continue;
            }
        };
        let (i, j, k, i2, j2, k2) = dec;
        let mut row = vec![0u64; b];
        for &idx in &[i, j, k, i2, j2, k2] {
            row[idx as usize] = (row[idx as usize] + 1) % n;
        }
        // Incremental rank: reduce against the echelon basis by pivot column,
        // tracking the right-hand side so the basis alone determines the
        // solution (back-substitution below; no fresh dense RREF).
        let mut red = row.clone();
        let mut red_rhs = r;
        for &(pc, ref prow, prow_rhs) in echelon.iter() {
            if red[pc] != 0 {
                // prow[pc] == 1: basis rows are normalized at insertion and
                // never modified afterwards, so no inversion is needed here.
                let f = red[pc];
                echelon_ops += 1;
                for col in pc..b {
                    red[col] = (red[col] + n - modmul(f, prow[col], n)) % n;
                    echelon_ops += 1;
                }
                red_rhs = (red_rhs + n - modmul(f, prow_rhs, n)) % n;
                echelon_ops += 1;
            }
        }
        if let Some(c) = (0..b).find(|&col| red[col] != 0) {
            let f = inv(red[c], n);
            echelon_ops += 1;
            for col in c..b {
                red[col] = modmul(red[col], f, n);
                echelon_ops += 1;
            }
            red_rhs = modmul(red_rhs, f, n);
            echelon_ops += 1;
            echelon.push((c, red, red_rhs));
            rank += 1;
        }
        rows.push(row);
        rhs.push(r);
        if rows.len() as u64 >= need && rows.len() % 4 == 0 && rank == b {
            rank_full_at = Some(rows.len() as u64);
            break;
        }
    }
    led.set("anchor_attempts", attempts);
    led.set("anchor_misses", misses);
    led.set("anchor_relations", rows.len());
    led.set("anchor_ops_scanned", anchor_ops);
    led.set("t_anchors_s", format!("{:.3}", t2.elapsed().as_secs_f64()));
    led.set("echelon_field_ops", echelon_ops);
    led.set("matrix_rank", rank);
    led.set("matrix_rank_full", rank == b);
    let zero_cols: Vec<usize> = (0..b).filter(|&c| rows.iter().all(|r| r[c] == 0)).collect();
    led.set("zero_columns", format!("[{}]", zero_cols.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(", ")));

    if rank < b {
        led.set("status", "\"FAILED: anchor system rank deficient\"");
        emit(led, json_out);
        return 1;
    }

    // Solve by back-substitution over the B rhs-tracked echelon rows: each row
    // is zero in every earlier pivot column and (at full rank, where the
    // pivots are all b columns) in every column before its pivot, so
    // processing pivots in reverse insertion order costs O(B^2/2) field ops
    // instead of a fresh dense RREF over all collected rows. Consistency is
    // by construction (every echelon row is a tracked combination of real
    // relations); a residual spot-check guards against logic errors.
    let t3 = Instant::now();
    let mut x = vec![0u64; b];
    let mut la_solve_ops = 0u64;
    for k in (0..b).rev() {
        let (ck, rrow, krhs) = {
            let e = &echelon[k];
            (e.0, e.1.clone(), e.2)
        };
        let mut acc = krhs;
        for j in (k + 1)..b {
            let cj = echelon[j].0;
            if rrow[cj] != 0 {
                acc = (acc + n - modmul(rrow[cj], x[cj], n)) % n;
                la_solve_ops += 1;
            }
        }
        x[ck] = acc; // rrow[ck] == 1 (normalized on insertion)
        la_solve_ops += 1;
    }
    // Residual spot-check on up to 8 relations.
    let mut residual_ok = true;
    for t in (0..rows.len()).step_by((rows.len() / 8).max(1)) {
        let mut s = 0u64;
        for col in 0..b {
            if rows[t][col] != 0 {
                s = (s + modmul(rows[t][col], x[col], n)) % n;
                la_solve_ops += 1;
            }
        }
        if s != rhs[t] {
            residual_ok = false;
            break;
        }
    }
    led.set("t_la_s", format!("{:.3}", t3.elapsed().as_secs_f64()));
    led.set("la_solve_field_ops", la_solve_ops);
    if !residual_ok {
        led.set("status", "\"FAILED: back-substitution residual mismatch\"");
        emit(led, json_out);
        return 1;
    }

    // ---- Phase 3: target recovery ----
    let t5 = Instant::now();
    let k_secret = rng.in_1_to_m(n - 1);
    let q = scalar_mul(k_secret, g, p);
    let mut target_attempts: u64 = 0;
    let mut target_misses: u64 = 0;
    let mut target_ops: u64 = 0;
    let mut k_rec: Option<u64> = None;
    while k_rec.is_none() && target_attempts < cap {
        let s = rng.in_1_to_m(n - 1);
        let r_point = ec_add(q, scalar_mul(s, g, p), p);
        target_attempts += 1;
        let (ops, dec) = decompose(r_point, &table, &negs, &index, &trips, p);
        target_ops += ops;
        let dec = match dec {
            Some(d) => d,
            None => {
                target_misses += 1;
                continue;
            }
        };
        let (i, j, k2, i2, j2, k3) = dec;
        let ssum = (x[i as usize] + x[j as usize] + x[k2 as usize]
            + x[i2 as usize] + x[j2 as usize] + x[k3 as usize])
            % n;
        k_rec = Some((ssum + n - s % n) % n);
    }
    led.set("target_attempts", target_attempts);
    led.set("target_misses", target_misses);
    led.set("target_ops_scanned", target_ops);
    led.set("t_target_s", format!("{:.3}", t5.elapsed().as_secs_f64()));

    let k_rec = match k_rec {
        Some(k) => k,
        None => {
            led.set("status", "\"FAILED: target never decomposed\"");
            emit(led, json_out);
            return 1;
        }
    };

    // ---- Phase 4: verification ----
    let ok_point = scalar_mul(k_rec, g, p) == q;
    let ok_scalar = k_rec % n == k_secret % n;
    led.set("k_recovered", k_rec);
    led.set("k_secret", k_secret);
    led.set("verify_point_kG_eq_Q", ok_point);
    led.set("verify_scalar_equal", ok_scalar);

    let total_decomps = attempts + target_attempts;
    let total_ops = ops_build + anchor_ops + target_ops;
    let field_ops = echelon_ops + la_solve_ops;
    led.set("total_ec_adds", total_ops);
    led.set("total_field_ops", field_ops);
    // §5a band: at weight w = 1 a field mulmod is charged one group-addition
    // equivalent; w = 0 is total_ec_adds. Both readings are reported.
    led.set("total_ops_w1", total_ops + field_ops);
    led.set("total_decompositions", total_decomps);
    led.set(
        "ops_per_decomposition",
        format!("{:.1}", total_ops as f64 / total_decomps as f64),
    );
    led.set(
        "scan_ops_per_decomposition",
        format!("{:.1}", (anchor_ops + target_ops) as f64 / total_decomps as f64),
    );
    led.set("t_total_s", format!("{:.3}", t0.elapsed().as_secs_f64()));
    led.set("host", format!("\"{}-{}\"", std::env::consts::ARCH, std::env::consts::OS));
    led.set(
        "status",
        if ok_point && ok_scalar { "\"OK\"" } else { "\"FAILED\"" },
    );
    if let Some(ra) = rank_full_at {
        led.set("rank_full_at_relations", ra);
    }
    emit(led, json_out);
    if ok_point && ok_scalar {
        0
    } else {
        1
    }
}

/// Scan the table in insertion order; first hit wins (mirrors the bench).
/// Returns (ops_scanned, Option<(i,j,k,i2,j2,k2)>); a miss scans the whole table.
fn decompose(
    r_point: Pt,
    table: &[Pt],
    negs: &[Pt],
    index: &HashMap<(u64, u64), u32>,
    trips: &[(u32, u32, u32)],
    p: u64,
) -> (u64, Option<(u32, u32, u32, u32, u32, u32)>) {
    let mut ops = 0u64;
    for ti in 0..table.len() {
        ops += 1;
        let d = ec_add(r_point, negs[ti], p);
        if let Some(&i2) = index.get(&(d.0, d.1)) {
            let (i, j, k) = trips[ti];
            let (i2b, j2, k2) = trips[i2 as usize];
            return (ops, Some((i, j, k, i2b, j2, k2)));
        }
    }
    (ops, None)
}

fn emit(led: Ledger, json_out: Option<String>) {
    let js = led.to_json();
    print!("{js}");
    if let Some(path) = json_out {
        std::fs::write(path, js).expect("write json");
    }
}

// ---------------- selftest ----------------

/// b20 end-to-end plus the factor-base cross-check against the Sage bench's
/// first five points ((1,140832),(2,26527),(4,234101),(5,21880),(6,104256),
/// Sage lift_x(all=True)[0], smaller-y lift) and the MITM_BENCH.md table sizes.
fn selftest_run() -> i32 {
    let expected_fb5: [(u64, u64); 5] = [
        (1, 140832),
        (2, 26527),
        (4, 234101),
        (5, 21880),
        (6, 104256),
    ];
    let expected_tables: [(u32, usize); 4] = [(20, 3646), (24, 14138), (28, 54727), (32, 215801)];

    // FB cross-check at b20 (fast): the Sage bench's first five points must be
    // present in the Rust factor base (smaller-y lift, x ascending).
    let (p20, _) = frozen_curve(20).unwrap();
    let b20 = (3.0_f64 * (p20 as f64).powf(1.0 / 6.0)).ceil() as usize;
    let fb = build_factor_base(p20, b20);
    for &(ex, ey) in expected_fb5.iter() {
        if !fb.contains(&(ex, ey)) {
            eprintln!("selftest FAIL: FB missing ({ex},{ey})");
            return 1;
        }
    }
    println!("selftest: FB cross-check vs Sage bench OK (first 5 expected points present)");

    // Table size cross-checks against MITM_BENCH.md (rebuild tables only).
    for &(bits, expect) in expected_tables.iter() {
        let (p, _) = frozen_curve(bits).unwrap();
        let b = (3.0_f64 * (p as f64).powf(1.0 / 6.0)).ceil() as usize;
        let fb = build_factor_base(p, b);
        let mut index: HashMap<(u64, u64), ()> = HashMap::new();
        for i in 0..b {
            for j in i..b {
                let pij = ec_add(fb[i], fb[j], p);
                for k in j..b {
                    let s = ec_add(pij, fb[k], p);
                    index.entry(s).or_insert(());
                }
            }
        }
        if index.len() != expect {
            eprintln!("selftest FAIL: bits={bits} table {} != MITM_BENCH.md {expect}", index.len());
            return 1;
        }
        println!("selftest: bits={bits} table size {} == MITM_BENCH.md OK", index.len());
    }

    // End-to-end at b20 (fast) via the full solver.
    let code = solve(20, 20261206, 2, 8, None, true, None, None);
    if code != 0 {
        eprintln!("selftest FAIL: b20 end-to-end exit {code}");
        return 1;
    }
    println!("selftest: b20 end-to-end OK");
    0
}
