// Iteration 35: native engine evaluation, increment 1 — the witness integer
// identities (computable-engine extraction, T3 obligation 1 H1 gap).
//
// The reference (upstream_fast_ecdlp/scripts/network/netlib.py) evaluates the
// Kaarelson decomposition via two paths:
//   (a) integer identities: Spec.witness computes the witness values from a
//       point tuple; each gadget accepts iff Gad.value(vals) == 0 (exact
//       integer polynomial);
//   (b) gate-level: Sim.accept runs FA->MID->IB->CAR per gadget (the topology
//       node count, iteration 32, measures this path's work).
// The reference's exhaustive tests prove (a) <=> (b) per gadget. This increment
// ports path (a) natively (Rust): the witness computation and the gadget
// integer-identity evaluation, with an operation counter. Cross-check:
// crosscheck_engine.py compares native vs reference on exhaustive small-p
// tuples and random larger tuples.
//
// Gadget structure (netlib.py Spec.__init__, lines 84-135):
//   per point i:  sq_i:    -x_i^2 + u_i = 0
//                 curve_i: y_i^2 - u_i*x_i - a*x_i - p*qc_i - b + O*p = 0
//   per chain k:  inv_k:   w_k*(bx-ax) - p*q0 - 1 + O*p = 0
//                 slope_k: lam_k*(bx-ax) - by + ay - p*q1 + O*p = 0
//                 xsum_k:  lam^2 - ax - bx - sx - p*q2 + O*p (- R.x if last) = 0
//                 ysum_k:  lam*ax - lam*sx - ay - p*q3 - (R.x*lam if last)
//                          + O*p (- R.y if last) = 0
//   |G| = 2m + 4(m-1) = 6m-4.
//
// Witness (netlib.py Spec.witness, lines 137-168): u_i = x_i^2;
// qc_i = (y_i^2 - u_i*x_i - a*x_i - b) // p + O; dx = (bx-ax) mod p;
// w = dx^{-1} mod p (None if dx == 0); lam = (by-ay)*w mod p;
// q0 = ((bx-ax)*w - 1)//p + O; q1 = (bx*lam - ax*lam - by + ay)//p + O;
// sx = R.x if last else (lam^2 - ax - bx) mod p;
// q2 = (lam^2 - ax - bx - sx)//p + O; sy = R.y if last else (lam*(ax-sx) - ay) mod p;
// q3 = (lam*ax - lam*sx - sy - ay)//p + O; range check 0 <= v < 2^{d*nd}.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 engine_witness.rs -o engine_witness && ./engine_witness

use std::collections::BTreeMap;

/// Modular inverse via extended Euclid; None if not invertible.
fn modinv(a: i128, m: i128) -> Option<i128> {
    if a % m == 0 { return None; }
    let mut old_r = a.rem_euclid(m);
    let mut r = m;
    let mut old_s = 1i128;
    let mut s = 0i128;
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r; old_r = r; r = t;
        let t = old_s - q * s; old_s = s; s = t;
    }
    if old_r != 1 { return None; }
    Some(old_s.rem_euclid(m))
}

/// Python floor division (Rust `/` truncates toward zero; the witness q-values
/// use floor so the gadget identities are exactly 0 for negative numerators).
fn fdiv(a: i128, b: i128) -> i128 {
    let q = a / b;
    if (a % b != 0) && ((a < 0) != (b < 0)) { q - 1 } else { q }
}

/// A gadget: bilinear terms (sign, var_u, var_v), linear terms (sign, var, cnum),
/// constant. Values are exact integers (the witness values fit i128 at the
/// tested sizes; the reference uses Python ints).
#[derive(Clone)]
struct Gad {
    name: String,
    bil: Vec<(i128, String, String)>,
    lin: Vec<(i128, String, i128)>,
    konst: i128,
}

impl Gad {
    /// Gad.value(vals): the integer polynomial. Returns (value, muls, adds).
    fn value(&self, vals: &BTreeMap<String, i128>) -> (i128, u64, u64) {
        let mut acc: i128 = 0;
        let mut muls = 0u64;
        let mut adds = 0u64;
        for (sg, u, v) in &self.bil {
            acc += sg * vals[u] * vals[v];
            muls += 2; // sg*x*y: one var mul + one sign mul (counted as 2 field muls)
            adds += 1;
        }
        for (sg, v, c) in &self.lin {
            acc += sg * vals[v] * c;
            muls += 2;
            adds += 1;
        }
        acc += self.konst;
        adds += 1;
        (acc, muls, adds)
    }
}

/// Build the gadget list for (p, a, b, m, R) — mirrors netlib.py Spec.__init__.
fn build_gadgets(p: i128, a: i128, b: i128, m: u64, R: (i128, i128)) -> Vec<Gad> {
    let O = 1i128 << (bit_length(p) + 1); // s.O = 2^(L+1), L = p.bit_length()
    let mut G = Vec::new();
    for i in 0..m {
        // sq_i: -x_i^2 + u_i = 0
        G.push(Gad {
            name: format!("sq{}", i),
            bil: vec![(-1, format!("x{}", i), format!("x{}", i))],
            lin: vec![(1, format!("u{}", i), 1)],
            konst: 0,
        });
        // curve_i: y_i^2 - u_i*x_i - a*x_i - p*qc_i - b + O*p = 0
        G.push(Gad {
            name: format!("curve{}", i),
            bil: vec![
                (1, format!("y{}", i), format!("y{}", i)),
                (-1, format!("u{}", i), format!("x{}", i)),
            ],
            lin: vec![
                (-1, format!("x{}", i), a),
                (-1, format!("qc{}", i), p),
            ],
            konst: -b + O * p,
        });
    }
    let mut ax = "x0".to_string();
    let mut ay = "y0".to_string();
    for k in 1..m {
        let bx = format!("x{}", k);
        let by = format!("y{}", k);
        let w = format!("w{}", k);
        let lam = format!("lam{}", k);
        let last = k == m - 1;
        let (sx, sy) = if last {
            (None, None)
        } else {
            (Some(format!("sx{}", k)), Some(format!("sy{}", k)))
        };
        let q0 = format!("q0_{}", k);
        let q1 = format!("q1_{}", k);
        let q2 = format!("q2_{}", k);
        let q3 = format!("q3_{}", k);
        // inv_k: w*(bx-ax) - p*q0 - 1 + O*p = 0
        G.push(Gad {
            name: format!("inv{}", k),
            bil: vec![(1, bx.clone(), w.clone()), (-1, ax.clone(), w.clone())],
            lin: vec![(-1, q0.clone(), p)],
            konst: -1 + O * p,
        });
        // slope_k: lam*(bx-ax) - by + ay - p*q1 + O*p = 0
        G.push(Gad {
            name: format!("slope{}", k),
            bil: vec![(1, bx.clone(), lam.clone()), (-1, ax.clone(), lam.clone())],
            lin: vec![(-1, by.clone(), 1), (1, ay.clone(), 1), (-1, q1.clone(), p)],
            konst: O * p,
        });
        // xsum_k: lam^2 - ax - bx - sx - p*q2 + O*p (- R.x if last) = 0
        let mut lin2 = vec![(-1i128, ax.clone(), 1i128), (-1, bx.clone(), 1), (-1, q2.clone(), p)];
        let mut c2 = O * p;
        match &sx {
            Some(s) => lin2.push((-1, s.clone(), 1)),
            None => c2 -= R.0,
        }
        G.push(Gad {
            name: format!("xsum{}", k),
            bil: vec![(1, lam.clone(), lam.clone())],
            lin: lin2,
            konst: c2,
        });
        // ysum_k: lam*ax - lam*sx - ay - p*q3 - (R.x*lam if last) + O*p (- R.y if last) = 0
        let mut bil3 = vec![(1i128, lam.clone(), ax.clone())];
        let mut lin3 = vec![(-1i128, ay.clone(), 1i128), (-1, q3.clone(), p)];
        let mut c3 = O * p;
        if last {
            c3 -= R.1;
            lin3.push((-1, lam.clone(), R.0));
        } else {
            bil3.push((-1, lam.clone(), sx.clone().unwrap()));
            lin3.push((-1, sy.clone().unwrap(), 1));
        }
        G.push(Gad {
            name: format!("ysum{}", k),
            bil: bil3,
            lin: lin3,
            konst: c3,
        });
        ax = sx.clone().unwrap_or_else(|| "x0".to_string());
        ay = sy.clone().unwrap_or_else(|| "y0".to_string());
        // NOTE: the reference sets ax, ay = sx, sy after each step; for the last
        // step sx/sy are R.x/R.y but the loop ends, so the placeholder is unused.
        let _ = (&mut ax, &mut ay);
    }
    G
}

fn bit_length(v: i128) -> u32 {
    if v <= 0 { return 0; }
    (128 - v.leading_zeros()) as u32
}

/// Spec.witness: compute the witness values from a point tuple.
/// Returns (vals, ops) or None (dx == 0 or range failure).
fn witness(p: i128, a: i128, b: i128, m: u64, R: (i128, i128),
           d: u64, nd_bits: &BTreeMap<String, u64>,
           tup: &[(i128, i128)]) -> Option<(BTreeMap<String, i128>, u64)> {
    let O = 1i128 << (bit_length(p) + 1);
    let mut vals: BTreeMap<String, i128> = BTreeMap::new();
    let mut ops = 0u64;
    for i in 0..m as usize {
        let (x, y) = tup[i];
        vals.insert(format!("x{}", i), x);
        vals.insert(format!("y{}", i), y);
        let u = x * x; ops += 1;
        vals.insert(format!("u{}", i), u);
        // qc = (y^2 - u*x - a*x - b) // p + O  (exact: y^2 - x^3 - ax - b = 0 on curve)
        let qc = fdiv(y * y - u * x - a * x - b, p) + O;
        ops += 5;
        vals.insert(format!("qc{}", i), qc);
    }
    let mut ax = tup[0].0;
    let mut ay = tup[0].1;
    for k in 1..m as usize {
        let (bx, by) = tup[k];
        let last = (k as u64) == m - 1;
        let dx = (bx - ax).rem_euclid(p);
        ops += 1;
        if dx == 0 { return None; }
        let w = modinv(dx, p)?;
        ops += 1;
        let lam = (by - ay).rem_euclid(p) * w % p;
        ops += 2;
        vals.insert(format!("w{}", k), w);
        vals.insert(format!("lam{}", k), lam);
        let q0 = fdiv((bx - ax) * w - 1, p) + O;
        ops += 3;
        vals.insert(format!("q0_{}", k), q0);
        let q1 = fdiv(bx * lam - ax * lam - by + ay, p) + O;
        ops += 4;
        vals.insert(format!("q1_{}", k), q1);
        let sx = if last { R.0 } else { (lam * lam - ax - bx).rem_euclid(p) };
        ops += if last { 0 } else { 3 };
        let q2 = fdiv(lam * lam - ax - bx - sx, p) + O;
        ops += 4;
        vals.insert(format!("q2_{}", k), q2);
        let sy = if last { R.1 } else { (lam * (ax - sx) - ay).rem_euclid(p) };
        ops += if last { 0 } else { 3 };
        let q3 = fdiv(lam * ax - lam * sx - sy - ay, p) + O;
        ops += 5;
        vals.insert(format!("q3_{}", k), q3);
        if !last {
            vals.insert(format!("sx{}", k), sx);
            vals.insert(format!("sy{}", k), sy);
        }
        ax = sx;
        ay = sy;
    }
    // range check: 0 <= v < 2^(d*nd_v), nd_v = cdiv(bits_v, d) (reference:
    // V[name]['nd'] = cdiv(bits, d); the bound is 2^(d*nd) = 2^(bits rounded
    // up to a multiple of d)).
    for (name, v) in &vals {
        if let Some(&bits) = nd_bits.get(name) {
            let nd = (bits + d - 1) / d;
            let hi = 1i128 << (d * nd);
            if *v < 0 || *v >= hi { return None; }
        }
    }
    Some((vals, ops))
}

/// The variable bit-widths (nd = cdiv(bits, d)) and d for a given (p, m, D) —
/// mirrors netlib.py Spec (ell = bit_length(B-1), nd = cdiv(bits, d)).
fn var_bits(p: i128, m: u64) -> (u64, u64, BTreeMap<String, u64>) {
    // B = least b with b^m >= p; ell = bit_length(B - 1)
    let L = bit_length(p) as u64;
    let ell = (L + m - 1) / m; // validated = ceil(L/m) in iteration 32
    let mut nd_bits: BTreeMap<String, u64> = BTreeMap::new();
    for i in 0..m {
        nd_bits.insert(format!("x{}", i), ell);
        nd_bits.insert(format!("y{}", i), L);
        nd_bits.insert(format!("u{}", i), 2 * ell);
        nd_bits.insert(format!("qc{}", i), L + 2);
    }
    for k in 1..m {
        nd_bits.insert(format!("w{}", k), L);
        nd_bits.insert(format!("lam{}", k), L);
        for t in 0..4 { nd_bits.insert(format!("q{}_{}", t, k), L + 2); }
        if k < m - 1 {
            nd_bits.insert(format!("sx{}", k), L);
            nd_bits.insert(format!("sy{}", k), L);
        }
    }
    (L, ell, nd_bits)
}

/// Group-law point addition on y^2 = x^3 + a x + b over F_p; None for the
/// point at infinity (P == -Q).
fn point_add(p: i128, a: i128, P: (i128, i128), Q: (i128, i128)) -> Option<(i128, i128)> {
    let (x1, y1) = P; let (x2, y2) = Q;
    let lam = if x1 == x2 {
        if (y1 + y2).rem_euclid(p) == 0 { return None; }
        (3 * x1 * x1 + a).rem_euclid(p) * modinv((2 * y1).rem_euclid(p), p)? % p
    } else {
        (y2 - y1).rem_euclid(p) * modinv((x2 - x1).rem_euclid(p), p)? % p
    };
    let x3 = (lam * lam - x1 - x2).rem_euclid(p);
    let y3 = (lam * (x1 - x3) - y1).rem_euclid(p);
    Some((x3, y3))
}

fn tuple_sum(p: i128, a: i128, tup: &[(i128, i128)]) -> Option<(i128, i128)> {
    let mut s = tup[0];
    for &q in &tup[1..] {
        s = point_add(p, a, s, q)?;
    }
    Some(s)
}

fn main() {
    // Test configurations: small p (exhaustive), m = 2, 3 — the reference's
    // gadget-test curves. choose_par picks D = 2 for these L (verified),
    // matching the hardcoded d = cdiv(L+2, 2) range check.
    // stdout: cross-check lines (format matches crosscheck_engine.py).
    // stderr: operation-count measurement (the kappa anchor).
    let configs: &[(i128, i128, i128, u64, i128, i128)] = &[
        (7, 1, 3, 2, 3, 2),
        (13, 2, 3, 2, 4, 1),
        (13, 2, 3, 3, 4, 1),
    ];
    let mut tot_gadgets = 0u64;
    let mut tot_muls = 0u64;
    let mut tot_adds = 0u64;
    let mut tot_wops = 0u64;
    let mut n_some = 0u64;
    let mut n_none = 0u64;
    let mut n_all_zero = 0u64;
    for &(p, a, b, m, rx, ry) in configs {
        let R = (rx, ry);
        let mut B = 1i128;
        while B.pow(m as u32) < p { B += 1; }
        let points: Vec<(i128, i128)> = (0..B).flat_map(|x| {
            let rhs = (x * x * x + a * x + b).rem_euclid(p);
            (0..p).filter(move |&y| y * y % p == rhs).map(move |y| (x, y))
        }).collect();
        let (L, _ell, nd_bits) = var_bits(p, m);
        let d = (L + 2 + 1) / 2; // D = 2
        let gadgets = build_gadgets(p, a, b, m, R);
        for tup in tuples(&points, m as usize) {
            match witness(p, a, b, m, R, d, &nd_bits, &tup) {
                None => {
                    n_none += 1;
                    println!("{},{},{},{},{},{},{:?},none", p, a, b, m, rx, ry, tup);
                }
                Some((vals, wops)) => {
                    n_some += 1;
                    let (mut muls, mut adds, mut all_zero) = (0u64, 0u64, true);
                    for g in &gadgets {
                        let (v, gm, ga) = g.value(&vals);
                        muls += gm; adds += ga;
                        if v != 0 { all_zero = false; }
                    }
                    if all_zero { n_all_zero += 1; }
                    tot_gadgets += gadgets.len() as u64;
                    tot_muls += muls; tot_adds += adds; tot_wops += wops;
                    println!("{},{},{},{},{},{},{:?},some,{}", p, a, b, m, rx, ry, tup, all_zero);
                }
            }
        }
    }
    // valid-decomposition pass: R := the group-law sum of a tuple that is a
    // valid generic decomposition (defined sum AND witness success), so the
    // all_zero=true acceptance path is exercised (the planted R above is
    // off-curve for p=7; p=13 m=2 has the valid tuple below).
    for &(p, a, b, m, _rx, _ry) in configs {
        let mut B = 1i128;
        while B.pow(m as u32) < p { B += 1; }
        let points: Vec<(i128, i128)> = (0..B).flat_map(|x| {
            let rhs = (x * x * x + a * x + b).rem_euclid(p);
            (0..p).filter(move |&y| y * y % p == rhs).map(move |y| (x, y))
        }).collect();
        let (_L, _ell, nd_bits) = var_bits(p, m);
        let d = (_L + 2 + 1) / 2;
        for cand in tuples(&points, m as usize) {
            let cand_ref: &[(i128, i128)] = &cand;
            let S = match tuple_sum(p, a, cand_ref) { Some(s) => s, None => continue };
            let gadgets = build_gadgets(p, a, b, m, S);
            match witness(p, a, b, m, S, d, &nd_bits, cand_ref) {
                None => continue,
                Some((vals, _wops)) => {
                    let mut all_zero = true;
                    for g in &gadgets {
                        let (v, _, _) = g.value(&vals);
                        if v != 0 { all_zero = false; }
                    }
                    println!("VALID,{},{},{},{},{},{},{:?},some,{}",
                             p, a, b, m, S.0, S.1, cand, all_zero);
                    break;
                }
            }
        }
    }
    eprintln!("# engine_witness measurement (kappa anchor):");
    eprintln!("#   configs: {} (p=7 m=2; p=13 m=2,3), exhaustive tuples", configs.len());
    eprintln!("#   tuples: some={} none={} all_zero={} (valid decompositions)",
               n_some, n_none, n_all_zero);
    eprintln!("#   per-accept gadget evaluations: |G| = 6m-4; muls+adds counted");
    eprintln!("#   total muls={} adds={} witness_ops={} over {} accepts",
               tot_muls, tot_adds, tot_wops, n_some);
    if n_some > 0 {
        eprintln!("#   per-accept: muls={:.1} adds={:.1} witness_ops={:.1} (|G|={:.1})",
                   tot_muls as f64 / n_some as f64, tot_adds as f64 / n_some as f64,
                   tot_wops as f64 / n_some as f64, tot_gadgets as f64 / n_some as f64);
    }
}

/// All ordered tuples of length n from the list (for small lists).
fn tuples(list: &[(i128, i128)], n: usize) -> Vec<Vec<(i128, i128)>> {
    if n == 0 { return vec![vec![]]; }
    let mut out = Vec::new();
    for item in list {
        for mut rest in tuples(list, n - 1) {
            let mut v = vec![*item];
            v.append(&mut rest);
            out.push(v);
        }
    }
    out
}
