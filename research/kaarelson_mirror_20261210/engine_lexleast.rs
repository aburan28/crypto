// engine_lexleast.rs — iteration 51: the native lexLeast prefix walk (the
// engine search structure) + the prefix-constrained counting oracle.
//
// The reference (L35_Challenge.lean `strings`, L61_Final.lean walk):
// - B = sInf {B | p <= B^m}; the factor base = affine points with x(P) < B.
// - The string of a tuple (P_1..P_m): for each i, the Nat.size B bits of
//   x(P_i) (big-endian) then the sign bit [(p-1)/2 < y(P_i)] — (sizeB + 1)
//   bits per point.
// - strings m x = the strings of GENERIC decompositions R = P_1+...+P_m
//   (each partial sum S_k = P_1+..+P_k, 0 < k < m, affine and x(S_k) !=
//   x(P_{k+1}); the full sum R != O).
// - lexLeast m x = the lexicographically least string (false < true).
// - The walk (stepF/walk_inv): start at the empty prefix; at each of
//   m*(sizeB+1) bit positions, try [false] then [true], querying the
//   counting oracle Zc(m, R, tau) > 0 (the number of generic m-tuples whose
//   encoding has prefix tau); move to the first extension with a completion.
//
// This tool: the prefix-constrained counting oracle via the per-level DP
// (the engine_count machinery, generalized to per-level constrained boxes:
// the prefix fixes the leading bits of the points' encodings — fully fixed
// points become single-point boxes; partially fixed points get an x-interval
// box), then the bit walk, then decode + verify (on-curve, x < B, sum = R,
// genericity). Cross-checked against brute-force lexLeast enumeration
// (crosscheck_lexleast.py).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 engine_lexleast.rs -o engine_lexleast
//   ./engine_lexleast <p> <a> <b> <m> <Rx> <Ry>

use std::collections::HashMap;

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

fn sign_bit(p: U, y: U) -> bool { (p - 1) / 2 < y }

/// The factor base: all affine points with x < B, B = least B with B^m >= p.
fn factor_base(p: U, a: U, b: U, m: U) -> (U, Vec<Pt>) {
    let mut B = 1u64;
    while B.pow(m as u32) < p { B += 1; }
    let mut sq: HashMap<U, Vec<U>> = HashMap::new();
    for y in 0..p {
        sq.entry(m_mul(y, y, p)).or_default().push(y);
    }
    let mut F = Vec::new();
    for x in 0..B {
        let rhs = m_add(m_add(m_mul(m_mul(x, x, p), x, p), m_mul(a, x, p), p), b, p);
        if let Some(ys) = sq.get(&rhs) {
            for &y in ys { F.push(Pt { x, y }); }
        }
    }
    (B, F)
}

/// A per-level box: the points of the factor base allowed at a level under
/// the prefix constraint. `Fixed(Some(P))`: one point; `Fixed(None)`: none;
/// `XRange(lo, hi)`: all factor-base points with lo <= x <= hi (sign free).
#[derive(Clone)]
enum Box {
    Fixed(Option<Pt>),
    XRange(U, U),
}

fn box_points(bx: &Box, F: &[Pt]) -> Vec<Pt> {
    match bx {
        Box::Fixed(Some(P)) => vec![*P],
        Box::Fixed(None) => vec![],
        Box::XRange(lo, hi) => F.iter().filter(|P| P.x >= *lo && P.x <= *hi).copied().collect(),
    }
}

/// Zc(m, R, tau): the number of generic m-tuples whose encoding string has
/// prefix tau, via the per-level DP (count[t][S] over partial sums).
///
/// The prefix tau (length j) fixes blocks of (sizeB + 1) bits: block i covers
/// bits [i*(sizeB+1), (i+1)*(sizeB+1)). For level i (0-based):
/// - whole block covered: the point is fixed — x = the block's x bits, sign =
///   the block's last bit (the single point, if on the curve with x < B);
/// - r bits covered, 0 < r <= sizeB: x in the interval
///   [v*2^(sizeB-r), (v+1)*2^(sizeB-r)) where v = the r fixed x bits
///   (big-endian), clipped to [0, B-1];
/// - r = 0: the full factor base.
fn zc(p: U, a: U, b: U, m: U, R: Pt, tau: &[bool], B: U, F: &[Pt], sizeB: u32) -> u64 {
    let block_len = sizeB + 1;
    let j = tau.len();
    // Per-level boxes.
    let mut boxes: Vec<Box> = Vec::new();
    for i in 0..m as usize {
        let start = i * block_len as usize;
        let avail = j.saturating_sub(start).min(block_len as usize);
        if avail == 0 {
            boxes.push(Box::XRange(0, B - 1));
        } else if avail == block_len as usize {
            // whole block: x bits + sign bit
            let mut xv = 0u64;
            for t in 0..sizeB {
                xv = xv * 2 + tau[start + t as usize] as u64;
            }
            let sign = tau[start + sizeB as usize];
            // the single candidate point (if on the curve)
            let rhs = m_add(m_add(m_mul(m_mul(xv, xv, p), xv, p), m_mul(a, xv, p), p), b, p);
            let mut cand = None;
            for y in 0..p {
                if m_mul(y, y, p) == rhs {
                    if sign_bit(p, y) == sign { cand = Some(Pt { x: xv, y }); break; }
                }
            }
            boxes.push(Box::Fixed(cand.filter(|P| P.x < B)));
        } else {
            // partial: r x-bits fixed (r = avail <= sizeB)
            let r = avail as u32;
            let mut v = 0u64;
            for t in 0..r {
                v = v * 2 + tau[start + t as usize] as u64;
            }
            let rem = sizeB - r;
            let lo = v.wrapping_shl(rem);
            let hi = lo.wrapping_add(1u64 << rem).wrapping_sub(1);
            let hi = hi.min(B - 1);
            if lo >= B { boxes.push(Box::Fixed(None)); }
            else { boxes.push(Box::XRange(lo, hi)); }
        }
    }
    // Per-level DP over partial sums (the engine_count machinery).
    let mut count: HashMap<Option<Pt>, u64> = HashMap::new();
    count.insert(None, 1); // count[0][O] = 1
    for t in 1..=m {
        let mut next: HashMap<Option<Pt>, u64> = HashMap::new();
        let pts = box_points(&boxes[(t - 1) as usize], F);
        for (s, cnt) in &count {
            for P in &pts {
                let ok = if t == 1 {
                    true // adding P_0 to the empty sum: no condition
                } else {
                    match s {
                        Some(sp) => sp.x != P.x, // S affine and x(S) != x(P)
                        None => false,           // S = O: not affine
                    }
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

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 7 {
        eprintln!("usage: engine_lexleast <p> <a> <b> <m> <Rx> <Ry>");
        std::process::exit(2);
    }
    let p: U = args[1].parse().unwrap();
    let a: U = args[2].parse().unwrap();
    let b: U = args[3].parse().unwrap();
    let m: U = args[4].parse().unwrap();
    let rx: U = args[5].parse().unwrap();
    let ry: U = args[6].parse().unwrap();

    let R = Pt { x: rx, y: ry };
    if !on_curve(p, a, b, R) {
        println!("R=({},{}) not on the curve", rx, ry);
        return;
    }
    let (B, F) = factor_base(p, a, b, m);
    let sizeB = 64 - B.leading_zeros(); // Nat.size B
    let block_len = sizeB + 1;
    println!("p={} a={} b={} m={} B={} sizeB={} |F|={}", p, a, b, m, B, sizeB, F.len());
    println!("target R=({},{})", rx, ry);

    // The walk (stepF/walk_inv): at each bit position, try [false] then
    // [true], querying Zc > 0; move to the first extension with a completion.
    // Stuck (neither extension) only at the empty prefix <=> no decomposition
    // (the invariant Zc(tau) > 0 forces one extension to have a completion).
    let mut tau: Vec<bool> = Vec::new();
    let mut stuck = false;
    for _pos in 0..(m as usize) * block_len as usize {
        tau.push(false);
        if zc(p, a, b, m, R, &tau, B, &F, sizeB) > 0 {
            continue; // keep [false]
        }
        tau.pop();
        tau.push(true);
        if zc(p, a, b, m, R, &tau, B, &F, sizeB) > 0 {
            continue; // keep [true]
        }
        tau.pop();
        stuck = true;
        break;
    }
    if stuck {
        println!("lexLeast = none (no generic decomposition with this prefix structure)");
        return;
    }

    // Decode the string: m blocks of (sizeB + 1) bits.
    let mut pts = Vec::new();
    let mut valid = true;
    for i in 0..m as usize {
        let mut xv = 0u64;
        for t in 0..sizeB {
            xv = xv * 2 + tau[i * block_len as usize + t as usize] as u64;
        }
        let sign = tau[i * block_len as usize + sizeB as usize];
        let rhs = m_add(m_add(m_mul(m_mul(xv, xv, p), xv, p), m_mul(a, xv, p), p), b, p);
        // the lower root y0 <= (p-1)/2; sign false -> y0, true -> p - y0
        let mut y0 = None;
        for y in 0..= (p - 1) / 2 {
            if m_mul(y, y, p) == rhs { y0 = Some(y); break; }
        }
        let Some(y0) = y0 else { valid = false; break };
        let y = if sign { (p - y0) % p } else { y0 };
        if xv >= B || !on_curve(p, a, b, Pt { x: xv, y }) { valid = false; break; }
        pts.push(Pt { x: xv, y });
    }
    if !valid {
        println!("decode failed (unexpected)");
        return;
    }

    // Verify: sum = R, genericity.
    let mut s: Option<Pt> = None;
    let mut gen = true;
    for (k, P) in pts.iter().enumerate() {
        if k > 0 {
            if let Some(sp) = s {
                if sp.x == P.x { gen = false; } // x(S) != x(P_{k+1})
            } else { gen = false; } // S = O
        }
        s = point_add(p, a, s, Some(*P));
    }
    if s != Some(R) { gen = false; }
    let bits: String = tau.iter().map(|&t| if t { '1' } else { '0' }).collect();
    println!("lexLeast string ({} bits): {}", tau.len(), bits);
    println!("decomposition: {:?}", pts);
    println!("verified: sum == R: {}, generic: {}", s == Some(R), gen);
}
