//! Arbitrary-precision prime-field ECDLP harness.
//!
//! `ic bench` is u64-bound and refuses `--bits > 40`. This harness uses
//! `num-bigint`, so it runs the same curve/add/rho primitives at 256, 384 and
//! 521 bits. It is a measurement instrument, not a solver: at these sizes a
//! full rho solve is infeasible, so `--rho-steps` reports counted steps and
//! wall time, and `--bench-adds` prices one group addition.
//!
//! usage:
//!   prime-field-ic-big --curve secp256k1 --selftest
//!   prime-field-ic-big --curve p256 --bench-adds 1000
//!   prime-field-ic-big --curve secp256k1 --rho-steps 100000

use num_bigint::BigUint;
use num_traits::{One, Zero};
use std::str::FromStr;
use std::time::Instant;

mod ic;

type Pt = (BigUint, BigUint);

#[derive(Clone)]
struct Curve {
    p: BigUint,
    a: BigUint,
    b: BigUint,
    n: BigUint,
    g: Pt,
}

fn b(s: &str) -> BigUint {
    BigUint::from_str(s).expect("bad integer")
}
fn hex(s: &str) -> BigUint {
    BigUint::parse_bytes(s.as_bytes(), 16).expect("bad hex")
}
fn sub(a: &BigUint, m: &BigUint, p: &BigUint) -> BigUint {
    if a >= m { (a - m) % p } else { (a + p - m) % p }
}
fn inv(a: &BigUint, p: &BigUint) -> BigUint {
    a.modpow(&(p - 2u32), p)
}

/// Affine addition. `None` is the point at infinity.
fn add(p1: &Option<Pt>, p2: &Option<Pt>, a: &BigUint, p: &BigUint) -> Option<Pt> {
    let (x1, y1) = match p1 { Some(v) => v, None => return p2.clone() };
    let (x2, y2) = match p2 { Some(v) => v, None => return p1.clone() };
    let lam = if x1 == x2 {
        if ((y1 + y2) % p).is_zero() { return None; }
        let num = (((3u32 * x1 * x1) % p) + a) % p; // 3x^2 + a
        (num * inv(&((2u32 * y1) % p), p)) % p
    } else {
        (sub(y2, y1, p) * inv(&sub(x2, x1, p), p)) % p
    };
    let x3 = sub(&((&lam * &lam) % p), &((x1 + x2) % p), p);
    let y3 = sub(&((&lam * sub(x1, &x3, p)) % p), y1, p);
    Some((x3, y3))
}

fn mul(k: &BigUint, pt: &Option<Pt>, a: &BigUint, p: &BigUint) -> Option<Pt> {
    let mut r: Option<Pt> = None;
    let q = pt.clone();
    for i in (0..k.bits()).rev() {
        r = add(&r, &r, a, p);
        if k.bit(i) { r = add(&r, &q, a, p); }
    }
    r
}

/// Jacobian point (X : Y : Z), Z = 0 for infinity; affine is (X/Z^2, Y/Z^3).
#[derive(Clone)]
struct Jac { x: BigUint, y: BigUint, z: BigUint }

impl Jac {
    fn inf() -> Jac { Jac { x: BigUint::one(), y: BigUint::one(), z: BigUint::zero() } }
    fn from_affine(q: &Pt) -> Jac { Jac { x: q.0.clone(), y: q.1.clone(), z: BigUint::one() } }
    fn to_affine(&self, p: &BigUint) -> Option<Pt> {
        if self.z.is_zero() { return None; }
        let zi = inv(&self.z, p);
        let zi2 = (&zi * &zi) % p;
        Some(((&self.x * &zi2) % p, (&self.y * &zi2 * &zi) % p))
    }
}

fn jdbl(q: &Jac, c: &Curve) -> Jac {
    if q.z.is_zero() || q.y.is_zero() { return Jac::inf(); }
    let p = &c.p;
    let xx = (&q.x * &q.x) % p;
    let yy = (&q.y * &q.y) % p;
    let yyyy = (&yy * &yy) % p;
    let zz = (&q.z * &q.z) % p;
    let s = (2u32 * ((((&q.x + &yy) % p * ((&q.x + &yy) % p)) % p + p - &xx + p - &yyyy) % p)) % p;
    let zz2 = (&zz * &zz) % p;
    let m = ((3u32 * &xx) % p + (&c.a * &zz2) % p) % p;
    let x3 = (&m * &m + p + p - &s + p - &s) % p;
    let y3 = (&m * ((&s + p - &x3) % p) + p - (8u32 * &yyyy) % p) % p;
    let z3 = (((&q.y + &q.z) % p * ((&q.y + &q.z) % p)) % p + p - &yy + p - &zz) % p;
    Jac { x: x3, y: y3, z: z3 }
}

fn jadd(q1: &Jac, q2: &Jac, c: &Curve) -> Jac {
    if q1.z.is_zero() { return q2.clone(); }
    if q2.z.is_zero() { return q1.clone(); }
    let p = &c.p;
    let z1z1 = (&q1.z * &q1.z) % p;
    let z2z2 = (&q2.z * &q2.z) % p;
    let u1 = (&q1.x * &z2z2) % p;
    let u2 = (&q2.x * &z1z1) % p;
    let s1 = (&q1.y * &q2.z * &z2z2) % p;
    let s2 = (&q2.y * &q1.z * &z1z1) % p;
    let h = (&u2 + p - &u1) % p;
    let r = (&s2 + p - &s1) % p;
    if h.is_zero() {
        if r.is_zero() { return jdbl(q1, c); }
        return Jac::inf();
    }
    let hh = (&h * &h) % p;
    let hhh = (&h * &hh) % p;
    let v = (&u1 * &hh) % p;
    let x3 = (&r * &r + p - &hhh + p - &v + p - &v) % p;
    let y3 = (&r * ((&v + p - &x3) % p) + p - (&s1 * &hhh) % p) % p;
    let z3 = (&q1.z * &q2.z * &h) % p;
    Jac { x: x3, y: y3, z: z3 }
}

/// 4-bit windowed scalar multiplication in Jacobian coordinates.
fn mul_jac(k: &BigUint, pt: &Jac, c: &Curve) -> Jac {
    if k.is_zero() { return Jac::inf(); }
    let mut table = vec![Jac::inf(); 16];
    table[1] = pt.clone();
    for i in 2..16 {
        table[i] = jadd(&table[i - 1], pt, c);
    }
    let nibbles = (k.bits() + 3) / 4;
    let mut r = Jac::inf();
    for n in (0..nibbles).rev() {
        for _ in 0..4 { r = jdbl(&r, c); }
        let nib = ((k >> (4 * n)) % 16u32)
            .to_u32_digits()
            .first()
            .copied()
            .unwrap_or(0) as usize;
        if nib != 0 { r = jadd(&r, &table[nib], c); }
    }
    r
}

/// Montgomery batch inversion: one field inverse for the whole slice.
fn batch_inv(xs: &[BigUint], p: &BigUint) -> Vec<BigUint> {
    let mut prefix = Vec::with_capacity(xs.len());
    let mut acc = BigUint::one();
    for x in xs {
        prefix.push(acc.clone());
        acc = (&acc * x) % p;
    }
    let mut inv_acc = inv(&acc, p);
    let mut out = vec![BigUint::zero(); xs.len()];
    for i in (0..xs.len()).rev() {
        out[i] = (&inv_acc * &prefix[i]) % p;
        inv_acc = (&inv_acc * &xs[i]) % p;
    }
    out
}

/// Miller-Rabin with a fixed base set; adequate for validating curve orders.
fn is_probable_prime(n: &BigUint) -> bool {
    let two = BigUint::from(2u32);
    if n < &two { return false; }
    for p in [2u32, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let pb = BigUint::from(p);
        if n == &pb { return true; }
        if (n % &pb).is_zero() { return false; }
    }
    let one = BigUint::one();
    let n1 = n - 1u32;
    let mut d = n1.clone();
    let mut s = 0u32;
    while (&d % 2u32).is_zero() { d /= 2u32; s += 1; }
    'bases: for a in [2u32, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let ab = BigUint::from(a);
        let mut x = ab.modpow(&d, n);
        if x == one || x == n1 { continue; }
        for _ in 1..s {
            x = (&x * &x) % n;
            if x == n1 { continue 'bases; }
        }
        return false;
    }
    true
}

fn validate_curve(c: &Curve) -> Result<(), String> {
    if c.p < BigUint::from(5u32) { return Err("p < 5".into()); }
    if !is_probable_prime(&c.p) { return Err("p is not probable-prime".into()); }
    let disc = ((4u32 * &c.a * &c.a * &c.a) + (27u32 * &c.b * &c.b)) % &c.p;
    if disc.is_zero() { return Err("singular curve (discriminant = 0)".into()); }
    if !on_curve(&c.g, c) { return Err("G is not on the curve".into()); }
    if mul(&c.n, &Some(c.g.clone()), &c.a, &c.p).is_some() {
        return Err("[n]G != O".into());
    }
    if !is_probable_prime(&c.n) { return Err("n is not probable-prime".into()); }
    Ok(())
}

// ---- u64 known-order generator (j = 0, p = 7 mod 12) ----

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 { r = mulmod(r, a, p); }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}
fn isqrt(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while x > 0 && x > n / x { x -= 1; }
    while (x + 1) <= n / (x + 1) { x += 1; }
    x
}
fn mr_u64(n: u64) -> bool {
    if n < 2 { return false; }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p { return true; }
        if n % p == 0 { return false; }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d % 2 == 0 { d /= 2; s += 1; }
    'bases: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 { continue; }
        for _ in 1..s {
            x = mulmod(x, x, n);
            if x == n - 1 { continue 'bases; }
        }
        return false;
    }
    true
}

/// Find p = 7 mod 12 near 2^bits, 4p = A^2 + 3B^2, and a prime-order
/// j=0 curve y^2 = x^3 + b whose order is exactly p+1-A or p+1+A.
fn gen_j0(bits: u32) -> Option<Curve> {
    if bits < 8 || bits > 48 { return None; }
    let hi = 1u64 << bits;
    let lo = hi / 2;
    let mut p = hi - 1;
    while p % 12 != 7 { p -= 1; }
    let mut tried = 0u32;
    while p > lo && tried < 20_000 {
        tried += 1;
        if !mr_u64(p) { p -= 12; continue; }
        let four = 4 * p;
        let mut rep = None;
        let bmax = isqrt(four / 3);
        for b in 0..=bmax {
            let rem = four - 3 * b * b;
            let a = isqrt(rem);
            if a * a == rem { rep = Some(a); break; }
        }
        let a = match rep { Some(v) => v, None => { p -= 12; continue } };
        for n in [p + 1 + a, p + 1 - a] {
            if !mr_u64(n) { continue; }
            for bb in 1u64..64 {
                for x in 1u64..256 {
                    let rhs = (mulmod(mulmod(x, x, p), x, p) + bb) % p;
                    let y = powmod(rhs, (p + 1) / 4, p);
                    if mulmod(y, y, p) != rhs { continue; }
                    let c = Curve {
                        p: BigUint::from(p),
                        a: BigUint::zero(),
                        b: BigUint::from(bb),
                        n: BigUint::from(n),
                        g: (BigUint::from(x), BigUint::from(y)),
                    };
                    if validate_curve(&c).is_ok() { return Some(c); }
                }
            }
        }
        p -= 12;
    }
    None
}

fn on_curve(q: &Pt, c: &Curve) -> bool {
    let (x, y) = q;
    let lhs = (y * y) % &c.p;
    let rhs = (x * x * x + &c.a * x + &c.b) % &c.p;
    lhs == rhs
}

#[derive(Clone)]
struct State { q: Option<Pt>, ca: BigUint, cb: BigUint }

fn rho_step(s: &State, g: &Option<Pt>, q: &Option<Pt>, gq: &Option<Pt>, c: &Curve) -> State {
    let idx = match &s.q {
        Some((x, _)) => (x % 3u32).to_u32_digits().first().copied().unwrap_or(0),
        None => 0,
    };
    match idx {
        0 => State { q: add(&s.q, g, &c.a, &c.p), ca: &s.ca + 1u32, cb: s.cb.clone() },
        1 => State { q: add(&s.q, q, &c.a, &c.p), ca: s.ca.clone(), cb: &s.cb + 1u32 },
        _ => State { q: add(&s.q, gq, &c.a, &c.p), ca: &s.ca + 1u32, cb: &s.cb + 1u32 },
    }
}

fn presets(name: &str) -> Option<Curve> {
    let (p, a, bb, n, gx, gy) = match name {
        "secp256k1" => (
            "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F",
            "0",
            "7",
            "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141",
            "79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798",
            "483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8",
        ),
        "p256" => (
            "FFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF",
            "FFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFC",
            "5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B",
            "FFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551",
            "6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296",
            "4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5",
        ),
        "p384" => (
            "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFFFF0000000000000000FFFFFFFF",
            "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFFFF0000000000000000FFFFFFFC",
            "B3312FA7E23EE7E4988E056BE3F82D19181D9C6EFE8141120314088F5013875AC656398D8A2ED19D2A85C8EDD3EC2AEF",
            "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973",
            "AA87CA22BE8B05378EB1C71EF320AD746E1D3B628BA79B9859F741E082542A385502F25DBF55296C3A545E3872760AB7",
            "3617DE4A96262C6F5D9E98BF9292DC29F8F41DBD289A147CE9DA3113B5F0B8C00A60B1CE1D7E819D7A431D7C90EA0E5F",
        ),
        "p521" => (
            "01FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            "01FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC",
            "0051953EB9618E1C9A1F929A21A0B68540EEA2DA725B99B315F3B8B489918EF109E156193951EC7E937B1652C0BD3BB1BF073573DF883D2C34F1EF451FD46B503F00",
            "01FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFA51868783BF2F966B7FCC0148F709A5D03BB5C9B8899C47AEBB6FB71E91386409",
            "00C6858E06B70404E9CD9E3ECB662395B4429C648139053FB521F828AF606B4D3DBAA14B5E77EFE75928FE1DC127A2FFA8DE3348B3C1856A429BF97E7E31C2E5BD66",
            "011839296A789A3BC0045C8A5FB42C7D1BD998F54449579B446817AFBD17273E662C97EE72995EF42640C550B9013FAD0761353C7086A272C24088BE94769FD16650",
        ),
        _ => return None,
    };
    Some(Curve { p: hex(p), a: hex(a), b: hex(bb), n: hex(n), g: (hex(gx), hex(gy)) })
}

fn splitmix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn rho_solve(c: &Curve, cap: u64, salt: u64) -> (u64, f64, Option<BigUint>) {
    let g = Some(c.g.clone());
    let d = (BigUint::from(0x9E37_79B9u32) + BigUint::from(salt)) % &c.n;
    let q = mul(&d, &g, &c.a, &c.p);
    // 16-way partition with independent step points R_j = a_j G + b_j Q.
    // The coefficients are full-width pseudo-random, not small integers: small
    // coefficients make a low-dimensional walk whose collision time grows
    // faster than sqrt(n).
    let m = 16u32;
    let mut rs: Vec<Option<Pt>> = Vec::new();
    let mut cas: Vec<BigUint> = Vec::new();
    let mut cbs: Vec<BigUint> = Vec::new();
    for j in 0..m as u64 {
        let aj = BigUint::from(splitmix(2 * j + 1)) % &c.n;
        let bj = BigUint::from(splitmix(2 * j + 2)) % &c.n;
        let p1 = mul(&aj, &g, &c.a, &c.p);
        let p2 = mul(&bj, &q, &c.a, &c.p);
        rs.push(add(&p1, &p2, &c.a, &c.p));
        cas.push(aj);
        cbs.push(bj);
    }
    let step = |s: &State| -> State {
        let idx = match &s.q {
            Some((x, _)) => {
                let h = (x * BigUint::from(0x9E37_79B9_7F4A_7C15u64)
                    + BigUint::from(0x1234_567u32))
                    % &c.p;
                (h % m).to_u32_digits().first().copied().unwrap_or(0) as usize
            }
            None => 0,
        };
        State {
            q: add(&s.q, &rs[idx], &c.a, &c.p),
            ca: (&s.ca + &cas[idx]) % &c.n,
            cb: (&s.cb + &cbs[idx]) % &c.n,
        }
    };
    let start = State { q: g.clone(), ca: BigUint::one(), cb: BigUint::one() };
    let t = Instant::now();
    let mut tort = start.clone();
    let mut hare = start;
    let mut steps = 0u64;
    let mut found = None;
    while steps < cap {
        tort = step(&tort);
        hare = step(&step(&hare));
        steps += 2;
        if tort.q == hare.q {
            let db = sub(&hare.cb, &tort.cb, &c.n);
            if !db.is_zero() {
                let x = (sub(&tort.ca, &hare.ca, &c.n) * inv(&db, &c.n)) % &c.n;
                if mul(&x, &g, &c.a, &c.p) == q { found = Some(x); }
            }
            break;
        }
    }
    (steps, t.elapsed().as_secs_f64(), found)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut name = "secp256k1".to_string();
    let mut selftest = false;
    let mut bench_adds = 0u64;
    let mut bench_jac = 0u64;
    let mut rho_steps = 0u64;
    let mut gen_bits = 0u32;
    let mut ic_bits = 0u32;
    let mut bsgs_bits = 0u32;
    let mut ksum_bits = 0u32;
    let mut semaev_bits = 0u32;
    let mut hw_bits = 0u32;
    let mut hw_w = 0u32;
    let mut rho_solve_flag = false;
    let mut cp: Option<String> = None;
    let mut ca: Option<String> = None;
    let mut cb: Option<String> = None;
    let mut cn: Option<String> = None;
    let mut cgx: Option<String> = None;
    let mut cgy: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--curve" => { i += 1; name = args[i].clone(); }
            "--p" => { i += 1; cp = Some(args[i].clone()); }
            "--a" => { i += 1; ca = Some(args[i].clone()); }
            "--b" => { i += 1; cb = Some(args[i].clone()); }
            "--n" => { i += 1; cn = Some(args[i].clone()); }
            "--gx" => { i += 1; cgx = Some(args[i].clone()); }
            "--gy" => { i += 1; cgy = Some(args[i].clone()); }
            "--selftest" => selftest = true,
            "--bench-adds" => { i += 1; bench_adds = args[i].parse().unwrap(); }
            "--bench-jac" => { i += 1; bench_jac = args[i].parse().unwrap(); }
            "--gen-j0" => { i += 1; gen_bits = args[i].parse().unwrap(); }
            "--ic-mitm" => { i += 1; ic_bits = args[i].parse().unwrap(); }
            "--bsgs" => { i += 1; bsgs_bits = args[i].parse().unwrap(); }
            "--ic-ksum" => { i += 1; ksum_bits = args[i].parse().unwrap(); }
            "--ic-semaev" => { i += 1; semaev_bits = args[i].parse().unwrap(); }
            "--ic-hw" => { i += 1; hw_bits = args[i].parse().unwrap(); i += 1; hw_w = args[i].parse().unwrap(); }
            "--rho-solve" => rho_solve_flag = true,
            "--rho-steps" => { i += 1; rho_steps = args[i].parse().unwrap(); }
            other => { eprintln!("unknown {other}"); std::process::exit(2); }
        }
        i += 1;
    }
    if hw_bits > 0 {
        match ic::mitm_hw(hw_bits, Some(hw_w)) {
            Some(line) => println!("{line}"),
            None => { eprintln!("hw mitm failed at {hw_bits} bits w={hw_w}"); std::process::exit(1); }
        }
        return;
    }

    if semaev_bits > 0 {
        match ic::semaev(semaev_bits) {
            Some(line) => println!("{line}"),
            None => { eprintln!("semaev failed at {semaev_bits} bits"); std::process::exit(1); }
        }
        return;
    }

    if ksum_bits > 0 {
        match ic::ksum(ksum_bits) {
            Some(line) => println!("{line}"),
            None => { eprintln!("ksum failed at {ksum_bits} bits"); std::process::exit(1); }
        }
        return;
    }

    if bsgs_bits > 0 {
        match ic::bsgs(bsgs_bits) {
            Some(line) => println!("{line}"),
            None => { eprintln!("bsgs failed at {bsgs_bits} bits"); std::process::exit(1); }
        }
        return;
    }

    if ic_bits > 0 {
        match ic::mitm(ic_bits) {
            Some(line) => println!("{line}"),
            None => { eprintln!("mitm failed at {ic_bits} bits"); std::process::exit(1); }
        }
        return;
    }

    if gen_bits > 0 {
        let c = gen_j0(gen_bits).unwrap_or_else(|| {
            eprintln!("no j0 curve found at {gen_bits} bits");
            std::process::exit(1)
        });
        validate_curve(&c).expect("generated curve failed validation");
        let h = |v: &BigUint| v.to_str_radix(16).to_uppercase();
        println!("gen_j0 bits={gen_bits} p_bits={} n_bits={}", c.p.bits(), c.n.bits());
        println!("--p {} --a {} --b {} --n {} --gx {} --gy {}",
                 h(&c.p), h(&c.a), h(&c.b), h(&c.n), h(&c.g.0), h(&c.g.1));
        println!("validated=ok");
        if rho_solve_flag {
            let exp = (gen_bits / 2 + 6).min(34);
            let cap = 1u64 << exp;
            let reps = 5u64;
            let mut steps_v = Vec::new();
            let mut secs = 0.0;
            let mut ok = 0;
            for s in 0..reps {
                let (st, se, found) = rho_solve(&c, cap, s);
                steps_v.push(st);
                secs += se;
                if found.is_some() { ok += 1; }
            }
            steps_v.sort_unstable();
            println!(
                "rho_solve bits={gen_bits} log2n={:.3} reps={reps} median_steps={} \
                 min_steps={} max_steps={} seconds={secs:.3} found={ok}/{reps}",
                c.n.bits() as f64,
                steps_v[steps_v.len() / 2],
                steps_v[0],
                steps_v[steps_v.len() - 1],
            );
        }
        return;
    }

    let c = if let (Some(p), Some(a), Some(bb), Some(n), Some(gx), Some(gy)) =
        (&cp, &ca, &cb, &cn, &cgx, &cgy)
    {
        Curve { p: hex(p), a: hex(a), b: hex(bb), n: hex(n), g: (hex(gx), hex(gy)) }
    } else {
        presets(&name).unwrap_or_else(|| { eprintln!("unknown curve {name}"); std::process::exit(2) })
    };
    let g = Some(c.g.clone());
    println!("curve={name} bits={} p_bits={}", c.n.bits(), c.p.bits());

    if selftest {
        assert!(on_curve(&c.g, &c), "G not on curve");
        validate_curve(&c).expect("curve validation");
        let inf = mul(&c.n, &g, &c.a, &c.p);
        assert!(inf.is_none(), "[n]G != O");
        let two = add(&g, &g, &c.a, &c.p);
        assert_eq!(mul(&b("2"), &g, &c.a, &c.p), two, "2G mismatch");
        let gj = Jac::from_affine(&c.g);
        for k in [0u32, 1, 2, 15, 16, 17, 12345] {
            let kb = BigUint::from(k);
            assert_eq!(
                mul_jac(&kb, &gj, &c).to_affine(&c.p),
                mul(&kb, &g, &c.a, &c.p),
                "windowed {k}G mismatch"
            );
        }
        let xs: Vec<BigUint> = (1u32..9).map(|i| (&c.g.0 + i) % &c.p).collect();
        let invs = batch_inv(&xs, &c.p);
        let prod = xs.iter().zip(&invs).fold(BigUint::one(), |a, (x, y)| (a * x * y) % &c.p);
        assert!(prod.is_one(), "batch inversion product != 1");
        println!("selftest=ok windowed=ok batch_inv=ok");
    }

    if bench_adds > 0 {
        let t = Instant::now();
        let mut q: Option<Pt> = None;
        for _ in 0..bench_adds { q = add(&q, &g, &c.a, &c.p); }
        let ns = t.elapsed().as_nanos() as f64 / bench_adds as f64;
        assert_eq!(q, mul(&BigUint::from(bench_adds), &g, &c.a, &c.p), "add loop mismatch");
        println!("bench_adds={bench_adds} ns_per_add={ns:.1} adds_per_s={:.1}", 1e9 / ns);
    }

    if bench_jac > 0 {
        let g = Jac::from_affine(&c.g);
        let two = Some(c.g.clone());
        assert_eq!(
            jdbl(&g, &c).to_affine(&c.p),
            add(&two, &two, &c.a, &c.p),
            "jac double mismatch"
        );
        let t = Instant::now();
        let mut q = Jac::inf();
        for _ in 0..bench_jac { q = jadd(&q, &g, &c); }
        let ns = t.elapsed().as_nanos() as f64 / bench_jac as f64;
        assert_eq!(
            q.to_affine(&c.p),
            mul(&BigUint::from(bench_jac), &two, &c.a, &c.p),
            "jac loop mismatch"
        );
        println!("bench_jac={bench_jac} ns_per_add={ns:.1} adds_per_s={:.1}", 1e9 / ns);
    }

    if rho_steps > 0 {
        let (steps, secs, found) = rho_solve(&c, rho_steps, 0);
        println!("rho_steps={steps} seconds={secs:.3} steps_per_s={:.0} found={found:?}",
                 steps as f64 / secs.max(1e-9));
    }
}
