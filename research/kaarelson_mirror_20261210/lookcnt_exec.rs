// lookcnt_exec.rs — iteration 56: H1 — the native lookCnt execution (the L92
// counting lookup) with the iteration-48 DP Zc leaf, bound to lookCnt_spec.
//
// The L92 counting lookup (L92_Look.lean / L92_Tree.lean / L72_Init.lean):
//   lookCnt (m T0) = dispatch (fun l => dtree (probesL l) (tabCnt m l)) T0
//   dispatch leaf k: while sc0 < k, descend; run leaf (sc0)  [dispatch_run]
//   dtree P f: probe the cells P (nonzero = 1), build the pattern, set
//     sc3 = f(pattern)                                [dtree_run, 5|P|+1]
//   probesL l = seg 0 l ++ (seg 1 l ++ (seg 2 l ++ (seg 4 l ++ (seg 5 l ++
//     (seg 9 l ++ seg 6 l))))),  seg a l = cells (a, 1..l)  [7l probes]
//   tabCnt m l bs = decode l bs -> (p,a,b,xR,yR,pi), Zc m (p,a,b,xR,yR,pi) pi
//   bval is LITTLE-endian (head bit = LSB); bitCells v 1: cell 1+j = bit j.
//
// The state (stOf r i, L72): sc0 = i.len, all other scalars 0; arrays
//   0,1,2,4,5 = bitCells(p,a,b,xR,yR) 1; 6 = pi (cell q+1 = pi[q]);
//   9 = bitCells(pi.length) 1; 3,7,8,10,11 zero (NOT probed by lookCnt).
// FrameIn holds for stOf when 9 <= Nat.size p (reads72_stOf) — the binding
// instances use p >= 256.
//
// The dtree Cmd tree is a full binary tree (2^|P| leaves) — infeasible to
// build for |P| = 7*i.len ~ 100+. The path-by-path executor below implements
// the PROVED behaviour (dtree_run: sc3 = f(probeBits), cost 5|P|+1;
// dispatch_run: cost 3k + leaf), executing only the taken path. The tabCnt
// leaf is the iteration-48 DP Zc (engine_count, validated 360/360).
//
// Binding per instance: (1) the decoded instance == the original (the
// encode/decode round-trip); (2) scalar 3 == the DP Zc == engine_count's Zc
// (run as a subprocess); (3) cost <= 38*T0 + 1 (lookCnt_spec).
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 lookcnt_exec.rs -o lookcnt_exec && ./lookcnt_exec

use std::collections::HashMap;
use std::process::Command;

type U = u64;

const N_SC: usize = 256;
const N_ARR: usize = 16;
const N_CELL: usize = 4096;

#[derive(Clone, Debug)]
struct St {
    sc: [u64; N_SC],
    ar: [[u64; N_CELL]; N_ARR],
}

impl St {
    fn zero() -> St { St { sc: [0; N_SC], ar: [[0; N_CELL]; N_ARR] } }
}

// ---- the elliptic-curve machinery (reused from engine_count) ----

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

/// Zc(m, R): the number of generic m-tuples of factor-base points summing to
/// R (the iteration-48 DP, engine_count's count_zc).
fn count_zc(p: U, a: U, m: U, F: &[Pt], R: Pt) -> u64 {
    let mut count: HashMap<Option<Pt>, u64> = HashMap::new();
    count.insert(None, 1);
    for t in 1..=m {
        let mut next: HashMap<Option<Pt>, u64> = HashMap::new();
        for (s, cnt) in &count {
            for &pt in F {
                let ok = if t == 1 {
                    true
                } else {
                    match s { Some(sp) => sp.x != pt.x, None => false }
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

// ---- the L92 lookup machinery ----

/// bval: little-endian binary value (head bit = LSB).
fn bval(bits: &[bool]) -> U {
    let mut v = 0u64;
    for (j, &b) in bits.iter().enumerate() {
        if b { v |= 1u64 << j; }
    }
    v
}

/// bitCells v 1: cell 1+j = bit j of v (testBit j), little-endian.
fn bit_cells(v: U, arr: &mut [[u64; N_CELL]; N_ARR], a: usize) {
    for j in 0..N_CELL - 1 {
        arr[a][1 + j] = if v >> j & 1 == 1 { 1 } else { 0 };
    }
}

/// decode (L92_Look.decode): the 7*ell-bit pattern -> (p, a, b, xR, yR, pi).
fn decode(bits: &[bool], ell: usize) -> (U, U, U, U, U, Vec<bool>) {
    let p = bval(&bits[0..ell]);
    let a = bval(&bits[ell..2 * ell]);
    let b = bval(&bits[2 * ell..3 * ell]);
    let xr = bval(&bits[3 * ell..4 * ell]);
    let yr = bval(&bits[4 * ell..5 * ell]);
    let plen = bval(&bits[5 * ell..6 * ell]) as usize;
    let pi: Vec<bool> = bits[6 * ell..6 * ell + plen.min(ell)].to_vec();
    (p, a, b, xr, yr, pi)
}

/// probesL ell: the 7*ell probe cells (array, index) — arrays 0,1,2,4,5,9,6,
/// cells (a, 1..ell), in that block order.
fn probes_l(ell: usize) -> Vec<(usize, u64)> {
    let mut v = Vec::new();
    for a in [0usize, 1, 2, 4, 5, 9, 6] {
        for j in 0..ell { v.push((a, 1 + j as u64)); }
    }
    v
}

/// The dtree executor (path-by-path; dtree_run: sc3 = f(probeBits), cost
/// 5|P|+1). `f` is the tabCnt leaf.
fn dtree_exec(probes: &[(usize, u64)], f: &dyn Fn(&[bool]) -> U, st: &mut St) -> U {
    let mut pattern = vec![false; probes.len()];
    let mut cost = 0u64;
    for (j, &(a, i)) in probes.iter().enumerate() {
        st.sc[20] = 0;                       // setK 20 0
        st.sc[21] = st.ar[a][(st.sc[20] + i) as usize]; // rd 21 a 20 i
        pattern[j] = st.sc[21] != 0;         // ifZero 21 branch (nonzero = true)
        cost += 5;                           // the seq/setK/rd/ifZero level
    }
    st.sc[3] = f(&pattern);                  // leaf: setK 3 (f pattern)
    cost + 1
}

/// The dispatch executor (dispatch_run: leaf (sc0), cost 3k + leaf).
fn dispatch_exec(leaf: &dyn Fn(usize, &mut St) -> U, k: usize, st: &mut St) -> U {
    // dispatch leaf k: while sc0 < k, descend (setK 22 k'; ifLt 0 22 ...);
    // run leaf (sc0). Cost: 3 per descent level + the leaf.
    let sc0 = st.sc[0] as usize;
    if sc0 >= k {
        return leaf(sc0, st);
    }
    let mut cost = 0u64;
    let mut kk = k;
    while kk > sc0 {
        // one dispatch level: setK 22 (kk-1); ifLt 0 22 (descend) (leaf (kk-1))
        st.sc[22] = (kk - 1) as u64;
        cost += 3; // setK + ifLt + seq wrapper
        if st.sc[0] < (kk - 1) as u64 {
            kk -= 1;
        } else {
            // sc0 == kk-1: run leaf (kk-1)
            return cost + leaf(kk - 1, st);
        }
    }
    cost + leaf(kk, st)
}

// ---- the state construction (stOf r i, the probed arrays) ----

fn nat_size(v: U) -> usize {
    if v == 0 { 0 } else { 64 - v.leading_zeros() as usize }
}

/// Construct the stOf state for the edge input i = (p, a, b, xR, yR, pi):
/// sc0 = i.len; arrays 0,1,2,4,5 = bitCells(p,a,b,xR,yR); 6 = pi;
/// 9 = bitCells(pi.length). Arrays 3,7,8,10,11 zero (not probed by lookCnt).
fn st_of(p: U, a: U, b: U, xr: U, yr: U, pi: &[bool]) -> St {
    let mut st = St::zero();
    let len = nat_size(p) + nat_size(a) + nat_size(b) + nat_size(xr) + nat_size(yr)
        + pi.len() + 1;
    st.sc[0] = len as u64;
    bit_cells(p, &mut st.ar, 0);
    bit_cells(a, &mut st.ar, 1);
    bit_cells(b, &mut st.ar, 2);
    bit_cells(xr, &mut st.ar, 4);
    bit_cells(yr, &mut st.ar, 5);
    for (q, &bit) in pi.iter().enumerate() {
        st.ar[6][q + 1] = if bit { 1 } else { 0 };
    }
    bit_cells(pi.len() as U, &mut st.ar, 9);
    st
}

/// The lookCnt execution: dispatch (fun l => dtree (probesL l) (tabCnt m l)) T0.
/// Returns (scalar 3, cost, the decoded instance).
fn lookcnt_exec(m: U, t0: usize, st: &mut St) -> (U, U, (U, U, U, U, U, Vec<bool>)) {
    let decoded = std::cell::RefCell::new((0u64, 0u64, 0u64, 0u64, 0u64, Vec::new()));
    let cost = dispatch_exec(
        &|l: usize, st: &mut St| -> U {
            let probes = probes_l(l);
            dtree_exec(&probes,
                &|bits: &[bool]| -> U {
                    let d = decode(bits, l);
                    *decoded.borrow_mut() = d.clone();
                    // tabCnt leaf: Zc m (p,a,b,xR,yR,pi) pi — the DP count.
                    let (p, a, b, xr, yr, pi) = d;
                    let (_, F) = factor_base(p, a, b, m);
                    let R = Pt { x: xr, y: yr };
                    count_zc(p, a, m, &F, R)
                },
                st)
        },
        t0, st);
    (st.sc[3], cost, decoded.into_inner())
}

fn main() {
    println!("# lookcnt_exec: H1 — the native lookCnt execution (L92 lookup + DP Zc leaf)");
    println!("# binding: (1) encode/decode round-trip; (2) scalar 3 == engine_count Zc");
    println!("#          (subprocess, the iteration-48-validated binary — non-circular);");
    println!("#          (3) cost <= 38*T0+1 (lookCnt_spec). FrameIn needs Nat.size p >= 9.");

    let eng = std::env::args().nth(1)
        .unwrap_or_else(|| "./engine_count".to_string());

    fn engine_zc(eng: &str, p: U, a: U, b: U, m: U, rx: U, ry: U) -> Option<U> {
        let out = Command::new(eng)
            .args([p.to_string(), a.to_string(), b.to_string(), m.to_string(), rx.to_string(), ry.to_string()])
            .output().ok()?;
        let text = String::from_utf8_lossy(&out.stdout);
        for line in text.lines() {
            if line.starts_with("Zc") {
                return line.split('=').nth(1)?.trim().split_whitespace().next()?.parse().ok();
            }
        }
        None
    }

    // Test instances (p >= 256 so FrameIn holds). For each (p, a, b, m): find
    // a decomposable target R, run lookCnt m T0, compare against engine_count.
    let tests: &[(U, U, U, U)] = &[
        (257, 3, 7, 2),
        (1009, 0, 5, 2),
        (1009, 0, 5, 3),
        (257, 3, 7, 3),
    ];

    let mut ok = true;
    for &(p, a, b, m) in tests {
        // Find a decomposable target R on the curve (Zc > 0 via the DP).
        let (_, F) = factor_base(p, a, b, m);
        let mut R = None;
        'outer: for &pt in &F {
            for &pt2 in &F {
                if pt.x == pt2.x { continue; }
                if let Some(s) = point_add(p, a, Some(pt), Some(pt2)) {
                    let zc = count_zc(p, a, m, &F, s);
                    if zc > 0 {
                        R = Some((s, zc));
                        break 'outer;
                    }
                }
            }
        }
        let Some((Rpt, _zc_internal)) = R else {
            println!("p={}: no decomposable target found", p);
            ok = false;
            continue;
        };
        // The instance: i = redInp x [] = (p, a%p, b%p, xR%p, yR%p, []).
        let i = (p, a % p, b % p, Rpt.x % p, Rpt.y % p);
        let st = st_of(i.0, i.1, i.2, i.3, i.4, &[]);
        let t0 = (st.sc[0] as usize) + 50; // T0 > len
        let (sc3, cost, decoded) = lookcnt_exec(m, t0, &mut st.clone());

        // (2) scalar 3 == engine_count's Zc (the independent, iteration-48-
        // validated binary — non-circular).
        let zc_eng = engine_zc(&eng, p, a, b, m, i.3, i.4);

        // (1) round-trip: the decoded instance == the original.
        let rt = decoded.0 == i.0 && decoded.1 == i.1 && decoded.2 == i.2
            && decoded.3 == i.3 && decoded.4 == i.4 && decoded.5.is_empty();
        // (2) scalar 3 == engine_count Zc.
        let zc_match = zc_eng == Some(sc3);
        // (3) cost <= 38*T0 + 1.
        let cost_ok = cost <= 38 * t0 as u64 + 1;

        println!("p={} a={} b={} R=({},{}) m={}: sc3={} (engine_count Zc={:?}) round-trip={} cost={} <= 38*{}+1={} -> {}",
                 p, a, b, Rpt.x, Rpt.y, m, sc3, zc_eng, rt, cost, t0, cost_ok,
                 if rt && zc_match && cost_ok { "OK" } else { "FAIL" });
        ok &= rt && zc_match && cost_ok;
    }

    println!("\n{}", if ok { "ALL OK" } else { "FAILURES PRESENT" });
    std::process::exit(if ok { 0 } else { 1 });
}
