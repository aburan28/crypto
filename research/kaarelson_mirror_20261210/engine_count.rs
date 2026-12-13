// Iteration 48: native counting oracle — the general-m decomposition count
// Zc(R) = the number of generic m-tuples of factor-base points summing to R,
// via the DP over partial sums (count_zc). The generic condition
// (brute_force.distribution): for each k >= 1, the partial sum before adding
// P_k must be affine and have x != x(P_k).
//
// This extends the iteration-47 m=2 building block (the pair enumeration,
// which agreed with this DP 141/141) to general m. The DP is O(m*|G|*|F|) --
// efficient for large m at moderate p. The mirror-size (p ~ 2^L) count still
// needs the ETH engine (the edge network value, p^{o(1)}, per edge_value /
// forced_value) -- the DP state space is |G| ~ p. See ENGINE-SEARCH-SCOPE.md
// §7-§8.
//
// Validated against the reference (brute_force.distribution + check_network
// Part 1): p=37, a=2, b=5, m=2, R=(18,8) -> Zc = 4; and 141/141 curve points
// at p=37/13/101, m=2 (iteration 47), plus general m=2/3/4 at p=37/101/251
// (iteration 48).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 engine_count.rs -o engine_count && ./engine_count <p> <a> <b> <m> <Rx> <Ry>

fn modinv(a: u64, p: u64) -> Option<u64> {
    if a % p == 0 { return None; }
    // Fermat: a^{p-2} mod p (p prime)
    Some(powmod(a % p, p - 2, p))
}

fn powmod(base: u64, exp: u64, p: u64) -> u64 {
    let mut r = 1u64;
    let mut b = base % p;
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 { r = r * b % p; }
        b = b * b % p;
        e >>= 1;
    }
    r
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
struct Pt { x: u64, y: u64 }

// Modular helpers (i128 intermediates + rem_euclid: safe for p < 2^63).
fn m_add(a: u64, b: u64, p: u64) -> u64 { ((a as i128 + b as i128) % p as i128) as u64 }
fn m_sub(a: u64, b: u64, p: u64) -> u64 { ((a as i128 - b as i128).rem_euclid(p as i128)) as u64 }
fn m_mul(a: u64, b: u64, p: u64) -> u64 { ((a as i128 * b as i128) % p as i128) as u64 }
fn m_neg(a: u64, p: u64) -> u64 { m_sub(0, a, p) }

// Point at infinity is represented by None.
fn point_add(p: u64, a: u64, P: Option<Pt>, Q: Option<Pt>) -> Option<Pt> {
    match (P, Q) {
        (None, q) | (q, None) => q,
        (Some(p1), Some(p2)) => {
            if p1.x == p2.x {
                if m_add(p1.y, p2.y, p) == 0 { return None; } // P + (-P) = O
                if p1.y == 0 { return None; }                  // doubling with y=0
                // doubling: lam = (3x^2 + a) / (2y)
                let num = m_add(m_mul(3, m_mul(p1.x, p1.x, p), p), a, p);
                let den = m_mul(2, p1.y, p);
                let lam = m_mul(num, modinv(den, p)?, p);
                let x3 = m_sub(m_mul(lam, lam, p), m_add(p1.x, p2.x, p), p);
                let y3 = m_sub(m_mul(lam, m_sub(p1.x, x3, p), p), p1.y, p);
                Some(Pt { x: x3, y: y3 })
            } else {
                // addition: lam = (y2 - y1) / (x2 - x1)
                let lam = m_mul(m_sub(p2.y, p1.y, p), modinv(m_sub(p2.x, p1.x, p), p)?, p);
                let x3 = m_sub(m_mul(lam, lam, p), m_add(p1.x, p2.x, p), p);
                let y3 = m_sub(m_mul(lam, m_sub(p1.x, x3, p), p), p1.y, p);
                Some(Pt { x: x3, y: y3 })
            }
        }
    }
}

fn on_curve(p: u64, a: u64, b: u64, P: Pt) -> bool {
    let lhs = P.y * P.y % p;
    let rhs = (P.x * P.x % p * P.x % p + a * P.x % p + b) % p;
    lhs == rhs
}

// Factor base: affine points with x < B (B = least b with b^m >= p).
// Modular sqrt by enumeration (small p); Tonelli-Shanks is the large-p path.
fn factor_base(p: u64, a: u64, b: u64, m: u64) -> (u64, Vec<Pt>) {
    let mut B = 1u64;
    while B.pow(m as u32) < p { B += 1; }
    let mut F = Vec::new();
    for x in 0..B {
        let rhs = (x * x % p * x % p + a * x % p + b) % p;
        for y in 0..p {
            if y * y % p == rhs {
                let P = Pt { x, y };
                if on_curve(p, a, b, P) { F.push(P); }
            }
        }
    }
    (B, F)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 7 {
        eprintln!("usage: engine_count <p> <a> <b> <m> <Rx> <Ry>");
        std::process::exit(2);
    }
    let p: u64 = args[1].parse().unwrap();
    let a: u64 = args[2].parse().unwrap();
    let b: u64 = args[3].parse().unwrap();
    let m: u64 = args[4].parse().unwrap();
    let rx: u64 = args[5].parse().unwrap();
    let ry: u64 = args[6].parse().unwrap();
    let (B, F) = factor_base(p, a, b, m);
    let R = Pt { x: rx, y: ry };
    // Zc(R) = the number of generic m-tuples of factor-base points summing to
    // R, via the DP over partial sums (iteration 48: general m).
    let zc = count_zc(p, a, m, &F, R);
    println!("p={} a={} b={} m={} B={} |F|={}", p, a, b, m, B, F.len());
    println!("Zc({},{}) = {} (native general-m generic count, DP)", rx, ry, zc);
}

// General-m counting oracle via DP over partial sums (iteration 48).
//
// count[t][S] = the number of generic t-tuples (P_0..P_{t-1}) of factor-base
// points with partial sum S. The generic condition (brute_force.distribution):
// for each k >= 1, the partial sum S_{k-1} = P_0+..+P_{k-1} before adding P_k
// must be affine (not the point at infinity O) and x(S_{k-1}) != x(P_k).
//
//   count[0][O] = 1
//   count[t][S'+P] += count[t-1][S']  for P in F, where
//     t == 1: S' = O (the empty sum), no condition (j = 0);
//     t >= 2: S' affine and x(S') != x(P).
//
// Zc(R) = count[m][R]. Group elements are Option<Pt> (None = O). This is the
// efficient-for-large-m count (O(m*|G|*|F|)); the m=2 pair enumeration it
// replaces agreed with it (141/141, iteration 47). The mirror-size (p ~ 2^L)
// count still needs the ETH engine (p^{o(1)}) -- the DP state space is |G| ~ p.
fn count_zc(p: u64, a: u64, m: u64, F: &[Pt], R: Pt) -> u64 {
    use std::collections::HashMap;
    let mut count: HashMap<Option<Pt>, u64> = HashMap::new();
    count.insert(None, 1); // count[0][O] = 1
    for t in 1..=m {
        let mut next: HashMap<Option<Pt>, u64> = HashMap::new();
        for (s, cnt) in &count {
            for &pt in F {
                let ok = if t == 1 {
                    true // j = 0: adding P_0 to the empty sum, no condition
                } else {
                    match s {
                        Some(sp) => sp.x != pt.x, // S' affine, x(S') != x(P)
                        None => false,            // S' = O, not affine
                    }
                };
                if !ok { continue; }
                let new_s = point_add(p, a, *s, Some(pt));
                *next.entry(new_s).or_insert(0) += cnt;
            }
        }
        count = next;
    }
    count.get(&Some(R)).copied().unwrap_or(0)
}
