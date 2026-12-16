// Prime-order a = -3 curves over three roles of prime, for the Solinas
// index-calculus yield comparison (research/solinas_ic_yield_20261210/).
//
//   design A (generic pair-table IC): Solinas-type primes of exactly n bits,
//     p = +-2^e1 +- 2^e2 ... +-1 with 3..5 nonzero signed digits (weight 3, 4,
//     5) and the lowest non-constant exponent >= 6; residue-matched random
//     primes (same p mod 480) and generic random primes of n bits.
//   design B (PKM tower): primes p = 1 + sum of 2..4 signed powers of two with
//     lowest exponent k >= t (2-adicity of p - 1 exactly k), against Proth primes
//     c * 2^k + 1 (c odd, random, same k and size).
//
// Each curve is y^2 = x^3 - 3x + b with the smallest b (scanning upward) whose
// group order is prime. The order is counted exactly (Legendre table, finite
// differences) and the generator is verified by the group law ([r]G = O).
// Output: one JSON object per curve, an ecbench `prime_explicit` spec plus role.
//
//   prime_role_curves --design A --sizes 20,24,28 --primes 9 --curves 2 --seed 20261210
//   prime_role_curves --design A --sizes 20 --list      (list the Solinas-type primes)
use std::collections::HashSet;

fn splitmix(s: &mut u64) -> u64 {
    *s = s.wrapping_add(0x9E3779B97F4A7C15);
    let mut z = *s;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    a %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, m);
        }
        a = mulmod(a, a, m);
        e >>= 1;
    }
    r
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % p == 0 {
            return n == p;
        }
    }
    let (mut d, mut s) = (n - 1, 0);
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'w: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'w;
            }
        }
        return false;
    }
    true
}

type Pt = Option<(u64, u64)>;

fn add(p1: Pt, p2: Pt, a: u64, p: u64) -> Pt {
    let (x1, y1) = p1?;
    let Some((x2, y2)) = p2 else { return p1 };
    let inv = |v: u64| powmod(v, p - 2, p);
    let lam = if x1 == x2 {
        if (y1 + y2) % p == 0 {
            return None;
        }
        mulmod((3 * mulmod(x1, x1, p) + a) % p, inv(2 * y1 % p), p)
    } else {
        mulmod((y2 + p - y1) % p, inv((x2 + p - x1) % p), p)
    };
    let x3 = (mulmod(lam, lam, p) + 2 * p - x1 - x2) % p;
    let y3 = (mulmod(lam, (x1 + p - x3) % p, p) + p - y1) % p;
    Some((x3, y3))
}

fn mul(mut k: u64, mut pt: Pt, a: u64, p: u64) -> Pt {
    let mut acc: Pt = None;
    while k > 0 {
        if k & 1 == 1 {
            acc = match (acc, pt) {
                (None, q) => q,
                (q, None) => q,
                (q, r) => add(q, r, a, p),
            };
        }
        pt = add(pt, pt, a, p);
        k >>= 1;
    }
    acc
}

struct Qr {
    bits: Vec<u64>,
}

impl Qr {
    fn new(p: u64) -> Qr {
        let mut bits = vec![0u64; (p as usize).div_ceil(64)];
        for x in 1..p {
            let s = (x * x % p) as usize;
            bits[s / 64] |= 1 << (s % 64);
        }
        Qr { bits }
    }
    fn is_sq(&self, t: u64) -> bool {
        self.bits[t as usize / 64] >> (t % 64) & 1 == 1
    }
}

// #E for y^2 = x^3 + a x + b, f(x) by finite differences (no multiplications).
fn order(p: u64, a: u64, b: u64, qr: &Qr) -> u64 {
    let mut f = b % p;
    let mut d1 = (1 + a) % p;
    let mut d2 = 6 % p;
    let d3 = 6 % p;
    let mut s: i64 = 0;
    for _ in 0..p {
        s += if f == 0 {
            0
        } else if qr.is_sq(f) {
            1
        } else {
            -1
        };
        f += d1;
        if f >= p {
            f -= p;
        }
        d1 += d2;
        if d1 >= p {
            d1 -= p;
        }
        d2 += d3;
        if d2 >= p {
            d2 -= p;
        }
    }
    (p as i64 + 1 + s) as u64
}

fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if powmod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    let (mut q, mut s) = (p - 1, 0);
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2;
    while powmod(z, (p - 1) / 2, p) == 1 {
        z += 1;
    }
    let (mut m, mut c, mut t, mut r) = (
        s,
        powmod(z, q, p),
        powmod(a, q, p),
        powmod(a, q.div_ceil(2), p),
    );
    while t != 1 {
        let (mut i, mut tt) = (0, t);
        while tt != 1 {
            tt = mulmod(tt, tt, p);
            i += 1;
        }
        let b = powmod(c, 1 << (m - i - 1), p);
        m = i;
        c = mulmod(b, b, p);
        t = mulmod(t, c, p);
        r = mulmod(r, b, p);
    }
    Some(r)
}

fn arg<T: std::str::FromStr>(args: &[String], name: &str, default: T) -> T {
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1)?.parse().ok())
        .unwrap_or(default)
}

fn v2(mut x: u64) -> u32 {
    let mut c = 0;
    while x % 2 == 0 {
        x /= 2;
        c += 1;
    }
    c
}

type Found = (u64, String, u32, u32); // prime, shape, lowest exponent k, weight

// Signed-binary primes of exactly n bits: nterms signed powers of two with the
// leading exponent n (sign -) or n - 1 (sign +), the others strictly decreasing and
// >= kmin; design A adds a final +-1, design B a final +1.
fn enumerate(
    n: u32,
    kmin: u32,
    nterms: usize,
    exps: &mut Vec<u32>,
    design: &str,
    out: &mut Vec<Found>,
) {
    if exps.len() == nterms {
        let consts: &[i64] = if design == "A" { &[1, -1] } else { &[1] };
        for mask in 0..(1u32 << (nterms - 1)) {
            for &sc in consts {
                let mut p: i64 = 0;
                let mut sh = String::from("2^");
                for (i, &e) in exps.iter().enumerate() {
                    let neg = i > 0 && mask >> (i - 1) & 1 == 1;
                    if i > 0 {
                        sh.push_str(if neg { "-2^" } else { "+2^" });
                    }
                    sh.push_str(&e.to_string());
                    p += if neg { -(1i64 << e) } else { 1i64 << e };
                }
                p += sc;
                if p > 0 && (p >> (n - 1)) == 1 && (p >> n) == 0 && is_prime(p as u64) {
                    sh.push_str(if sc < 0 { "-1" } else { "+1" });
                    out.push((p as u64, sh, *exps.last().unwrap(), nterms as u32 + 1));
                }
            }
        }
        return;
    }
    let (top, bottom) = if exps.is_empty() {
        (n, n - 1)
    } else {
        (exps[exps.len() - 1] - 1, kmin)
    };
    let mut e = top;
    while e >= bottom {
        exps.push(e);
        enumerate(n, kmin, nterms, exps, design, out);
        exps.pop();
        if e == 0 {
            break;
        }
        e -= 1;
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let design: String = arg(&args, "--design", "A".to_string());
    let sizes: Vec<u32> = arg(&args, "--sizes", "20,24,28".to_string())
        .split(',')
        .map(|v| v.parse().unwrap())
        .collect();
    let per_role: usize = arg(&args, "--primes", 9);
    let curves_per_prime: usize = arg(&args, "--curves", 2);
    let matched: usize = arg(&args, "--matched", 1);
    let mut seed: u64 = arg(&args, "--seed", 20261210);
    let list_only = args.iter().any(|a| a == "--list");
    let mut seen: HashSet<u64> = HashSet::new();
    // --exclude FILE (repeatable): primes of earlier curve files are never drawn again (disjoint replication).
    let mut excluded: HashSet<u64> = HashSet::new();
    for (i, a) in args.iter().enumerate() {
        if a == "--exclude" {
            for line in std::fs::read_to_string(&args[i + 1])
                .expect("--exclude file")
                .lines()
            {
                if let Some(pos) = line.find("\"p\": ") {
                    let tail = &line[pos + 5..];
                    let end = tail.find(',').unwrap_or(tail.len());
                    if let Ok(p) = tail[..end].trim().parse::<u64>() {
                        excluded.insert(p);
                    }
                }
            }
        }
    }
    seen.extend(excluded.iter().copied());

    for &n in &sizes {
        // 2-adicity floor of the frozen PKM ladder: t = 8 (20 bits), 9 (22, 24), 10 (26), 11 (else)
        let t = match n {
            20 => 8,
            22 | 24 => 9,
            26 => 10,
            _ => 11,
        };
        let (kmin, nmin, nmax) = if design == "A" {
            (6u32, 2usize, 4usize)
        } else {
            (t, 2usize, 4usize)
        };
        let mut found: Vec<Found> = Vec::new();
        for nterms in nmin..=nmax {
            let mut exps = Vec::new();
            enumerate(n, kmin, nterms, &mut exps, &design, &mut found);
        }
        found.sort();
        found.dedup_by_key(|x| x.0);
        found.retain(|x| !excluded.contains(&x.0));
        if list_only {
            for (p, sh, k, w) in &found {
                println!("{design}\t{n}\t{w}\t{k}\t{p}\t{sh}");
            }
            continue;
        }
        // Solinas role: an equal share of the requested count per weight, seeded order.
        let share = per_role.div_ceil(3);
        let mut solinas: Vec<Found> = Vec::new();
        for w in 3..=5u32 {
            let mut group: Vec<Found> = found.iter().filter(|x| x.3 == w).cloned().collect();
            for i in (1..group.len()).rev() {
                let j = (splitmix(&mut seed) % (i as u64 + 1)) as usize;
                group.swap(i, j);
            }
            group.truncate(share);
            solinas.extend(group);
        }
        for (p, ..) in &solinas {
            seen.insert(*p);
        }
        let (lo, hi) = (1u64 << (n - 1), 1u64 << n);
        let mut plan: Vec<(&str, u64, String, u32)> = Vec::new();
        for (p, sh, _, w) in &solinas {
            plan.push(("solinas", *p, sh.clone(), *w));
        }
        for (p, sh, k, _) in &solinas.clone() {
            let (mut got, mut tries) = (0, 0u32);
            while got < matched && tries < 200_000 {
                tries += 1;
                let cand = if design == "A" {
                    let r = p % 480; // residue-matched: same p mod 480 = 2^5 * 3 * 5
                    let m = splitmix(&mut seed) % ((hi - lo) / 480);
                    lo + (r + 480 - lo % 480) % 480 + 480 * m
                } else {
                    // Proth prime with the same 2-adicity k: c * 2^k + 1, c odd
                    let c = ((splitmix(&mut seed) % ((hi - lo) >> k)) | 1) + (lo >> k) | 1;
                    (c << k) + 1
                };
                if cand >= lo
                    && cand < hi
                    && is_prime(cand)
                    && !seen.contains(&cand)
                    && (design == "A" || v2(cand - 1) == *k)
                {
                    seen.insert(cand);
                    plan.push(("matched", cand, format!("matched to {}", sh), 0));
                    got += 1;
                }
            }
            if got < matched {
                eprintln!(
                    "prime {}: only {} matched primes exist or were found in 200000 draws",
                    p, got
                );
            }
            if design == "A" {
                let mut got = 0;
                while got < matched {
                    let cand = lo + splitmix(&mut seed) % (hi - lo) | 1;
                    if is_prime(cand) && !seen.contains(&cand) {
                        seen.insert(cand);
                        plan.push(("generic", cand, "random".to_string(), 0));
                        got += 1;
                    }
                }
            }
        }
        for (role, p, shape, weight) in plan {
            let qr = Qr::new(p);
            let (mut found_c, mut b) = (0, 1u64);
            while found_c < curves_per_prime && b < p {
                let a = p - 3;
                if (4 * mulmod(mulmod(a, a, p), a, p) + 27 * mulmod(b, b, p)) % p != 0 {
                    let nord = order(p, a, b, &qr);
                    if is_prime(nord) && nord > 4 * ((p as f64).sqrt() as u64 + 1) {
                        let mut x = 1 + splitmix(&mut seed) % (p - 1);
                        let (gx, gy) = loop {
                            let rhs = (mulmod(mulmod(x, x, p), x, p) + a * x % p + b) % p;
                            if let Some(y) = sqrt_mod(rhs, p) {
                                if y != 0 {
                                    break (x, y);
                                }
                            }
                            x = 1 + x % (p - 1);
                        };
                        assert!(mul(nord, Some((gx, gy)), a, p).is_none(), "[n]G != O");
                        println!(
                            "{{\"design\": \"{}\", \"role\": \"{}\", \"bits\": {}, \"shape\": \"{}\", \"weight\": {}, \"v2_pm1\": {}, \"kind\": \"prime_explicit\", \"p\": {}, \"a\": {}, \"b\": {}, \"group_order\": {nord}, \"r\": {nord}, \"gx\": {}, \"gy\": {}}}",
                            design, role, n, shape, weight, v2(p - 1), p, a, b, gx, gy
                        );
                        found_c += 1;
                    }
                }
                b += 1;
            }
            if found_c < curves_per_prime {
                eprintln!("p = {} ({}): only {} curves found", p, role, found_c);
            }
        }
    }
}
