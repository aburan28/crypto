// coverage_gen.rs — iteration 50: native GENERIC decomposition coverage over
// dilations (the H2 acceptance-rate object, engine semantics).
//
// Theorem 3 (paper, Section 5.3): G_u = the set of points R in E(F_p) such
// that phi_u(R) has a GENERIC decomposition into points of F(u) (the dilated
// factor base on the model E_u). The H2/Chernoff acceptance rate is
// |G_u|/n: the presented point R (uniform in G) is accepted by the
// decomposition oracle iff it has a generic m-decomposition.
//
// Genericity (paper, proof of Theorem 3 + the reference brute_force): the
// m-tuple (P_1..P_m) of box points is generic iff for each i in {2..m},
// the partial sum S_{i-1} = P_1+...+P_{i-1} is affine (not O) and
// S_{i-1} != ±P_i (equivalently x(S_{i-1}) != x(P_i)). (The final sum
// S_m = R = O is excluded from G_u automatically: rg(R) vanishes at R = O.)
//
// This tool measures |G_u|/n natively for every dilation w = u^2, via a
// level DP over the dlog representation of the cyclic group:
//   states_1 = Box_w (dlog indices);
//   states_t = { (S + b) mod n : S in states_{t-1}, b in Box_w,
//               S != O, x(S) != x(b) }   (deduplicated reachability);
//   coverage = |states_m \ {O}| / n.
// (States at level >= 2 are never O: S_t = O would force b_t = -S_{t-1},
// hence x equal, excluded — the S != O guard is defensive.)
//
// Cross-checks:
//  - The paper's own report: "Over all dilations at p in {1009, 4099, 10007}
//    the mean coverage is 0.39-0.42" (m = 2, X = floor(p^{1/2})).
//  - generic coverage <= all-sums coverage (coverage_dilate.rs) per config.
//  - small-p brute force: the DP reachability vs independent enumeration of
//    all m-tuples with the filter (crosscheck_coverage_gen.py).
//
// The Theorem 3 bound: |G_u|/n >= f(u)^{2m}/(4 E_m(F(u))) >= c_m(kappa) =
// 1/(8 * 16^m * kappa * c'_m), c'_m = Theta_m + 3 * 4^m * D'_{2m}; for m=2:
// c'_2 = 624, c_2(kappa) = 1/(1.28e6 * kappa). The paper: "The truth is far
// better" — the H2 test verifies the bound holds at the measured sizes and
// records the measured/c_m slack.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 coverage_gen.rs -o coverage_gen
//   ./coverage_gen <p> <A> <B> <m> <X>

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

fn curve_points(p: U, a: U, b: U) -> Vec<Pt> {
    let mut sq: HashMap<U, Vec<U>> = HashMap::new();
    for y in 0..p {
        sq.entry(m_mul(y, y, p)).or_default().push(y);
    }
    let mut pts = Vec::new();
    for x in 0..p {
        let r = m_add(m_add(m_mul(m_mul(x, x, p), x, p), m_mul(a, x, p), p), b, p);
        if let Some(ys) = sq.get(&r) {
            for &y in ys { pts.push(Pt { x, y }); }
        }
    }
    pts
}

fn generator_and_order(p: U, a: U, pts: &[Pt]) -> Option<(Pt, Vec<Option<Pt>>)> {
    let n = pts.len() as u64 + 1;
    'cand: for &g in pts {
        let mut r = Some(g);
        let mut k = 1u64;
        loop {
            r = point_add(p, a, r, Some(g));
            k += 1;
            if r.is_none() { break; }
            if k > n { continue 'cand; }
        }
        if k == n {
            let mut order: Vec<Option<Pt>> = vec![None; n as usize];
            let mut cur = Some(g);
            for slot in order.iter_mut().skip(1) {
                *slot = cur;
                cur = point_add(p, a, cur, Some(g));
            }
            debug_assert!(cur.is_none(), "order walk must close at O");
            return Some((g, order));
        }
    }
    None
}

/// Generic coverage |G_u|/n via the level DP (reachability with the
/// x-condition). Returns the count of states_m \ {O}.
fn coverage_gen(n: u64, box_idx: &[U], x_by_idx: &[U], x_box: &[U], m: u64) -> u64 {
    let n_us = n as usize;
    let mut states: Vec<U> = box_idx.to_vec(); // level 1: box points, unconstrained
    for _t in 2..=m {
        let mut visited = vec![false; n_us];
        let mut next: Vec<U> = Vec::new();
        for &s in &states {
            if s == 0 { continue; } // not affine (defensive; cannot happen)
            let xs = x_by_idx[s as usize];
            for j in 0..box_idx.len() {
                if x_box[j] == xs { continue; } // genericity: x(S) != x(P)
                let ns = (s + box_idx[j]) % n;
                if !visited[ns as usize] {
                    visited[ns as usize] = true;
                    next.push(ns);
                }
            }
        }
        states = next;
        if states.is_empty() { return 0; }
    }
    states.iter().filter(|&&s| s != 0).count() as u64
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 6 {
        eprintln!("usage: coverage_gen <p> <A> <B> <m> <X>");
        std::process::exit(2);
    }
    let p: U = args[1].parse().unwrap();
    let a: U = args[2].parse().unwrap();
    let b: U = args[3].parse().unwrap();
    let m: u64 = args[4].parse().unwrap();
    let x_bound: U = args[5].parse().unwrap();

    let pts = curve_points(p, a, b);
    let n = pts.len() as u64 + 1;
    let (_g, order) = match generator_and_order(p, a, &pts) {
        Some(v) => v,
        None => { println!("not cyclic {} {} {}", p, a, b); return; }
    };
    println!("p={} A={} B={} n={} cyclic", p, a, b, n);

    // x-coordinate by dlog index (affine points only; O = index 0).
    let mut x_by_idx = vec![u64::MAX; n as usize];
    let mut x_to_idx: HashMap<U, Vec<U>> = HashMap::new();
    for (k, pt) in order.iter().enumerate() {
        if let Some(pt) = pt {
            x_by_idx[k] = pt.x;
            x_to_idx.entry(pt.x).or_default().push(k as U);
        }
    }

    let mut squares: Vec<U> = Vec::new();
    let mut seen = vec![false; p as usize];
    for u in 1..p {
        let w = m_mul(u, u, p);
        if !seen[w as usize] { seen[w as usize] = true; squares.push(w); }
    }

    let mut cov_sum = 0f64;
    let mut cov_min = f64::INFINITY;
    let mut cov_max = 0f64;
    let mut f_sum = 0u64;
    let mut frac_gt_01 = 0u64;
    let mut w1: Option<(u64, f64)> = None;
    for &w in &squares {
        let w_inv = modinv(w, p).expect("w != 0");
        let mut box_idx: Vec<U> = Vec::new();
        let mut x_box: Vec<U> = Vec::new();
        for u in 1..=x_bound {
            let v = m_mul(u, w_inv, p);
            if let Some(idxs) = x_to_idx.get(&v) {
                for &idx in idxs {
                    box_idx.push(idx);
                    x_box.push(v);
                }
            }
        }
        let f = box_idx.len() as u64;
        f_sum += f;
        let cov = coverage_gen(n, &box_idx, &x_by_idx, &x_box, m) as f64 / n as f64;
        cov_sum += cov;
        cov_min = cov_min.min(cov);
        cov_max = cov_max.max(cov);
        if cov > 0.1 { frac_gt_01 += 1; }
        if w == 1 { w1 = Some((f, cov)); }
    }
    let nd = squares.len();
    println!(" m={} X={} #dil={}: mean f={:.1}  GENERIC cov mean={:.3} min={:.3} frac(cov>0.1)={:.3}",
             m, x_bound, nd, f_sum as f64 / nd as f64, cov_sum / nd as f64,
             cov_min, frac_gt_01 as f64 / nd as f64);
    if let Some((f, cov)) = w1 {
        println!("    w=1 box: f={} GENERIC cov={:.3}", f, cov);
    }
    println!("    (max cov={:.3}; generic DP, engine semantics)", cov_max);
}
