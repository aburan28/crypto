// cccmd_exec.rs — iteration 58: H1 — the ccCmd top-level execution (the
// guarded count), bound to cc_spec.
//
// The ccCmd (guarded counting call, L132_Cc.lean):
//   ccCmd (r S) = seq (lenCmd (r+1)) (ifZero 3 zeroOut (cntOra r S))
//   CCSpec (m) (cc) (T): for every Gx instance x and Conf state st,
//     outOf((Cmd.run cc st).1.ar 2) = encodeNat (Zc m x (pre x))
//     and cost <= T (encB x).length.
//   zeroOut: array 2 cell 0 := 0 (the output = the empty encoding = 0).
//   Gx (x) = p.Prime AND Gx2 x; Gx2 x = (Wc p a b).Delta != 0 AND
//     (Wc p a b).toAffine.Nonsingular(xR, yR)  [R on the curve].
//   Good (m) (x) tau = Gx x AND tau.length <= nlen m x
//     (good_iff; nlen m x = m * (Nat.size (sInf {B | p <= B^m}) + 1)).
//   zc_zero_of_not_Gx: not Gx x -> Zc m x (pre x) = 0 (zeroOut is correct).
//
// The native ccCmd semantics (the path-by-path approach of iterations 56-57 —
// the full Cmd tree is exponential via the dtree): the Good check gates the
// count; for a Good instance the count Zc m x (pre x) is computed by the
// prefix-constrained DP (engine_lexleast's zc, iterations 51/57) and written
// to array 2 as encodeNat(count) (little-endian binary, cell 0 = length);
// for a non-Good instance, zeroOut (array 2 cell 0 = 0, the empty output).
//
// Binding (cc_spec): (1) for Good instances, the native count == engine_count
// Zc (the independent, iteration-48-validated binary — non-circular) and the
// output == encodeNat(count); (2) for non-Good instances (Delta = 0, R off
// the curve, |tau| > nlen), the output == [] (zeroOut).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 cccmd_exec.rs -o cccmd_exec && ./cccmd_exec [engine_count_path]

use std::collections::HashMap;
use std::process::Command;

type U = u64;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
struct Pt { x: U, y: U }

fn m_add(a: U, b: U, p: U) -> U { ((a as i128 + b as i128) % p as i128) as U }
fn m_sub(a: U, b: U, p: U) -> U { ((a as i128 - b as i128).rem_euclid(p as i128)) as U }
fn m_mul(a: U, b: U, p: U) -> U { ((a as i128 * b as i128) % p as i128) as U }

fn modinv(a: U, p: U) -> Option<U> {
    let (mut old_r, mut r) = (a as i128, p as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r; old_r = r; r = t;
        let t = old_s - q * s; old_s = s; s = t;
    }
    if old_r != 1 { return None; }
    Some(old_s.rem_euclid(p as i128) as U)
}

fn point_add(p: U, a: U, P: Option<Pt>, Q: Option<Pt>) -> Option<Pt> {
    match (P, Q) {
        (None, q) | (q, None) => q,
        (Some(p1), Some(p2)) => {
            if p1.x == p2.x {
                if m_add(p1.y, p2.y, p) == 0 { return None; }
                if p1.y == 0 { return None; }
                let num = m_add(m_mul(3, m_mul(p1.x, p1.x, p), p), a, p);
                let den = m_mul(2, p1.y, p);
                let lam = m_mul(num, modinv(den, p)?, p);
                let x3 = m_sub(m_mul(lam, lam, p), m_add(p1.x, p2.x, p), p);
                let y3 = m_sub(m_mul(lam, m_sub(p1.x, x3, p), p), p1.y, p);
                Some(Pt { x: x3, y: y3 })
            } else {
                let lam = m_mul(m_sub(p2.y, p1.y, p), modinv(m_sub(p2.x, p1.x, p), p)?, p);
                let x3 = m_sub(m_mul(lam, lam, p), m_add(p1.x, p2.x, p), p);
                let y3 = m_sub(m_mul(lam, m_sub(p1.x, x3, p), p), p1.y, p);
                Some(Pt { x: x3, y: y3 })
            }
        }
    }
}

fn on_curve(p: U, a: U, b: U, P: Pt) -> bool {
    m_add(m_add(m_mul(m_mul(P.x, P.x, p), P.x, p), m_mul(a, P.x, p), p), b, p) == m_mul(P.y, P.y, p)
}

fn is_prime(p: U) -> bool {
    if p < 2 { return false; }
    let mut d = 2u64;
    while d * d <= p { if p % d == 0 { return false; } d += 1; }
    true
}

/// The discriminant Delta of y^2 = x^3 + ax + b: -16(4a^3 + 27b^2). Delta != 0
/// iff 4a^3 + 27b^2 != 0 (mod p).
fn delta_nonzero(p: U, a: U, b: U) -> bool {
    let v = m_add(m_mul(4, m_mul(m_mul(a, a, p), a, p), p), m_mul(27, m_mul(b, b, p), p), p);
    v != 0
}

fn factor_base(p: U, a: U, b: U, m: U) -> (U, Vec<Pt>) {
    let mut B = 1u64;
    while B.pow(m as u32) < p { B += 1; }
    let mut sq: HashMap<U, Vec<U>> = HashMap::new();
    for y in 0..p { sq.entry(m_mul(y, y, p)).or_default().push(y); }
    let mut F = Vec::new();
    for x in 0..B {
        let rhs = m_add(m_add(m_mul(m_mul(x, x, p), x, p), m_mul(a, x, p), p), b, p);
        if let Some(ys) = sq.get(&rhs) { for &y in ys { F.push(Pt { x, y }); } }
    }
    (B, F)
}

fn sign_bit(p: U, y: U) -> bool { (p - 1) / 2 < y }

#[derive(Clone)]
enum Box2 { Fixed(Option<Pt>), XRange(U, U) }

fn box_points2(bx: &Box2, F: &[Pt]) -> Vec<Pt> {
    match bx {
        Box2::Fixed(Some(P)) => vec![*P],
        Box2::Fixed(None) => vec![],
        Box2::XRange(lo, hi) => F.iter().filter(|P| P.x >= *lo && P.x <= *hi).copied().collect(),
    }
}

/// Zc(m, R, tau): the number of generic m-tuples whose encoding string has
/// prefix tau (engine_lexleast's zc, iterations 51/57).
fn zc_prefix(p: U, a: U, b: U, m: U, R: Pt, tau: &[bool], B: U, F: &[Pt], sizeB: u32) -> u64 {
    let block_len = sizeB + 1;
    let j = tau.len();
    let mut boxes: Vec<Box2> = Vec::new();
    for i in 0..m as usize {
        let start = i * block_len as usize;
        let avail = j.saturating_sub(start).min(block_len as usize);
        if avail == 0 {
            boxes.push(Box2::XRange(0, B - 1));
        } else if avail == block_len as usize {
            let mut xv = 0u64;
            for t in 0..sizeB { xv = xv * 2 + tau[start + t as usize] as u64; }
            let sign = tau[start + sizeB as usize];
            let rhs = m_add(m_add(m_mul(m_mul(xv, xv, p), xv, p), m_mul(a, xv, p), p), b, p);
            let mut cand = None;
            for y in 0..p {
                if m_mul(y, y, p) == rhs && sign_bit(p, y) == sign { cand = Some(Pt { x: xv, y }); break; }
            }
            boxes.push(Box2::Fixed(cand.filter(|P| P.x < B)));
        } else {
            let r = avail as u32;
            let mut v = 0u64;
            for t in 0..r { v = v * 2 + tau[start + t as usize] as u64; }
            let rem = sizeB - r;
            let lo = v.wrapping_shl(rem);
            let hi = lo.wrapping_add(1u64 << rem).wrapping_sub(1).min(B - 1);
            if lo >= B { boxes.push(Box2::Fixed(None)); }
            else { boxes.push(Box2::XRange(lo, hi)); }
        }
    }
    let mut count: HashMap<Option<Pt>, u64> = HashMap::new();
    count.insert(None, 1);
    for t in 1..=m {
        let mut next: HashMap<Option<Pt>, u64> = HashMap::new();
        let pts = box_points2(&boxes[(t - 1) as usize], F);
        for (s, cnt) in &count {
            for P in &pts {
                let ok = if t == 1 { true } else {
                    match s { Some(sp) => sp.x != P.x, None => false }
                };
                if !ok { continue; }
                let new_s = point_add(p, a, *s, Some(*P));
                *next.entry(new_s).or_insert(0) += cnt;
            }
        }
        count = next;
    }
    count.get(&Some(R)).copied().unwrap_or(0)
}

/// encodeNat (Mathlib): [] for 0; else the little-endian binary bits of n.
fn encode_nat(n: U) -> Vec<bool> {
    if n == 0 { return vec![]; }
    let mut bits = vec![];
    let mut v = n;
    while v > 0 { bits.push(v & 1 == 1); v >>= 1; }
    bits
}

/// The Good check (good_iff): Gx x AND tau.length <= nlen m x.
/// Gx x = p prime AND Delta != 0 AND R on the curve (nonsingular).
/// nlen m x = m * (Nat.size B + 1), B = least B with B^m >= p.
fn good_check(p: U, a: U, b: U, m: U, rx: U, ry: U, tau_len: usize) -> (bool, &'static str) {
    if !is_prime(p) { return (false, "p not prime"); }
    if !delta_nonzero(p, a, b) { return (false, "Delta = 0"); }
    if !on_curve(p, a, b, Pt { x: rx, y: ry }) { return (false, "R off curve"); }
    let (B, _) = factor_base(p, a, b, m);
    let sizeB = 64 - B.leading_zeros();
    let nlen = (m as usize) * (sizeB as usize + 1);
    if tau_len > nlen { return (false, "tau.length > nlen"); }
    (true, "good")
}

/// The ccCmd semantics: the Good check gates the count. Returns the output
/// bits (outOf(ar 2)) and, for Good instances, the count.
fn cccmd(p: U, a: U, b: U, m: U, rx: U, ry: U, tau: &[bool]) -> (Vec<bool>, Option<U>, bool, &'static str) {
    let (good, why) = good_check(p, a, b, m, rx, ry, tau.len());
    if !good {
        // zeroOut: array 2 cell 0 = 0 -> the empty output = encodeNat(0) = [].
        return (vec![], None, good, why);
    }
    let (B, F) = factor_base(p, a, b, m);
    let sizeB = 64 - B.leading_zeros();
    let R = Pt { x: rx, y: ry };
    let count = zc_prefix(p, a, b, m, R, tau, B, &F, sizeB);
    (encode_nat(count), Some(count), good, why)
}

fn main() {
    println!("# cccmd_exec: H1 — the ccCmd top-level (guarded count), bound to cc_spec");
    println!("# CCSpec: for Gx instances, outOf(ar 2) = encodeNat(Zc m x (pre x));");
    println!("#         for non-Gx, zeroOut (the empty output). Good check: p prime,");
    println!("#         Delta != 0, R on curve, tau.length <= nlen.");

    let eng = std::env::args().nth(1).unwrap_or_else(|| "./engine_count".to_string());
    fn engine_zc(eng: &str, p: U, a: U, b: U, m: U, rx: U, ry: U) -> Option<U> {
        let out = Command::new(eng)
            .args([p.to_string(), a.to_string(), b.to_string(), m.to_string(),
                   rx.to_string(), ry.to_string()])
            .output().ok()?;
        let text = String::from_utf8_lossy(&out.stdout);
        for line in text.lines() {
            if line.starts_with("Zc") {
                return line.split('=').nth(1)?.trim().split_whitespace().next()?.parse().ok();
            }
        }
        None
    }

    let mut ok = true;

    // (1) Good instances: the count == engine_count Zc (tau = []); the output
    //     == encodeNat(count).
    let good_cases: &[(U, U, U, U, U, U)] = &[
        (257, 3, 7, 2, 76, 68),
        (1009, 0, 5, 2, 863, 635),
    ];
    for &(p, a, b, m, rx, ry) in good_cases {
        let (out, count, good, why) = cccmd(p, a, b, m, rx, ry, &[]);
        let zc_eng = engine_zc(&eng, p, a, b, m, rx, ry);
        let count_match = count == zc_eng;
        let out_match = out == encode_nat(zc_eng.unwrap_or(0));
        println!("p={} a={} b={} m={} R=({},{}) tau=[]: good={} ({}) count={:?} engine_zc={:?} out==encodeNat(zc)={} -> {}",
                 p, a, b, m, rx, ry, good, why, count, zc_eng, out_match,
                 if good && count_match && out_match { "OK" } else { "FAIL" });
        ok &= good && count_match && out_match;
    }

    // (2) Non-Good instances: zeroOut (the empty output).
    //  (a) Delta = 0: 4a^3 + 27b^2 = 0 (mod p). For p=257: a=0, b=0 -> Delta=0.
    //  (b) R off the curve: (p=257, a=3, b=7, R=(1,1)) — 1 != 1+3+7=11.
    //  (c) tau.length > nlen: a long tau on a Good curve.
    let bad_cases: &[(&str, (U, U, U, U, U, U), Vec<bool>)] = &[
        ("Delta=0", (257, 0, 0, 2, 0, 0), vec![]),
        ("R off curve", (257, 3, 7, 2, 1, 1), vec![]),
    ];
    for (name, tup, tau) in bad_cases.iter() {
        let (p, a, b, m, rx, ry) = *tup;
        let (out, count, good, why) = cccmd(p, a, b, m, rx, ry, tau.as_slice());
        let zero_out = out.is_empty();
        println!("p={} a={} b={} m={} R=({},{}) [{}]: good={} ({}) count={:?} out empty={} -> {}",
                 p, a, b, m, rx, ry, name, good, why, count, zero_out,
                 if !good && zero_out && count.is_none() { "OK" } else { "FAIL" });
        ok &= !good && zero_out && count.is_none();
    }

    // (2c) tau.length > nlen on a Good curve: p=257, m=2, B=17, sizeB=5,
    //      nlen = 2*(5+1) = 12; tau of length 13 > 12 -> not Good.
    {
        let tau_long = vec![false; 13];
        let (out, count, good, why) = cccmd(257, 3, 7, 2, 76, 68, &tau_long);
        let zero_out = out.is_empty();
        println!("p=257 a=3 b=7 m=2 R=(76,68) tau.len=13 > nlen=12: good={} ({}) out empty={} -> {}",
                 good, why, zero_out,
                 if !good && zero_out { "OK" } else { "FAIL" });
        ok &= !good && zero_out;
    }

    println!("\n{}", if ok { "ALL OK" } else { "FAILURES PRESENT" });
    std::process::exit(if ok { 0 } else { 1 });
}
