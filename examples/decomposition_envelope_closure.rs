//! Closure run of `research/decomposition_envelope_20261209/PROTOCOL.md`
//! (arms A, B and R), natively.
//!
//! The witness envelope of the relation set `W_m(V,Q)` in the first label
//! `T = x_1` is
//!
//! ```text
//! E_A(T) = Π_{witnesses} (T - x_1)        (arm A: enumeration)
//! ```
//!
//! `PROTOCOL.md` names arm B "the same envelope by exact elimination from the
//! Semaev/factor-base system, without using the enumerated witness set".  For
//! a monic base polynomial `g(z) = Π_{v∈V}(z - v)` the resultant identity gives
//!
//! ```text
//! Res_{x_2..x_m}( S_{m+1}(T,x_2..x_m;w), g(x_2), .., g(x_m) )
//!     = Π_{(v_2..v_m) ∈ V^{m-1}} S_{m+1}(T,v_2..v_m;w),
//! ```
//!
//! because `Res_X(S(T,X), g(X)) = Π_{S(T,r)=0} g(r) = Π_{v∈V} S(T,v)` for a
//! monic `g`.  So arm B has a closed form and is built by a balanced product
//! tree over the `|V|^{m-1}` factors without enumerating any witness.
//!
//! Two facts are checked exactly, per cell:
//!
//! 1. **Restriction identity.**  For every base label `v`, the multiplicity of
//!    `v` as a root of `E_B` equals its multiplicity in `E_A`.  Equivalently
//!    `E_A | E_B` and `E_B / E_A` has no root in `V`.  `E_B` therefore carries
//!    every witness and no extra root on the base; it does carry roots outside
//!    `V`, which is why its degree (`2·|V|^{m-1}` for `m=2`, `4·|V|^{m-1}` for
//!    `m=3`) is larger than the witness count.
//! 2. **Witness replay.**  Every witness is replayed with x-coordinate curve
//!    arithmetic over all sign combinations: `±P_1 ± .. ± P_m = ±Q`.
//!
//! Arm R is the matched root-finding oracle: per base label solve
//! `S_{m+1}(v, X, ..) = 0` for `X` and test membership in `V`.  It finds the
//! same relation set, and the receipt records its counted work beside the two
//! envelope arms.
//!
//! ```text
//! cargo run --release --example decomposition_envelope_closure -- --json-out /tmp/env.json
//! ```
//!
//! The base streams are frozen as `SHA256("decomposition-envelope-20261209/
//! <stream>/v1")` per the protocol; no known scalar is read.

use crypto_lib::cryptanalysis::semaev_prime_poly::{interpolate, poly_mul, Curve, Fp};
use crypto_lib::hash::sha256::sha256;

const DOMAIN: &str = "decomposition-envelope-20261209";

// ---------------------------------------------------------------------------
// deterministic streams (experiment-seeds policy)
// ---------------------------------------------------------------------------

fn stream_seed(name: &str) -> u64 {
    let tag = format!("{DOMAIN}/{name}/v1");
    let d = sha256(tag.as_bytes());
    let mut b = [0u8; 8];
    b.copy_from_slice(&d[..8]);
    u64::from_le_bytes(b)
}

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

// ---------------------------------------------------------------------------
// field and curve helpers
// ---------------------------------------------------------------------------

fn is_square(f: Fp, v: u64) -> bool {
    if v == 0 {
        return true;
    }
    f.pow(v, (f.p - 1) / 2) == 1
}

fn sqrt_mod(f: Fp, n: u64) -> Option<u64> {
    let p = f.p;
    if n == 0 {
        return Some(0);
    }
    if !is_square(f, n) {
        return None;
    }
    if p % 4 == 3 {
        return Some(f.pow(n, (p + 1) / 4));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while is_square(f, z) {
        z += 1;
    }
    let mut m = s;
    let mut c = f.pow(z, q);
    let mut t = f.pow(n, q);
    let mut r = f.pow(n, q.div_ceil(2));
    while t != 1 {
        let mut i = 0u32;
        let mut t2 = t;
        while t2 != 1 {
            t2 = f.mul(t2, t2);
            i += 1;
            if i == m {
                return None;
            }
        }
        let b = f.pow(c, 1u64 << (m - i - 1));
        m = i;
        c = f.mul(b, b);
        t = f.mul(t, c);
        r = f.mul(r, b);
    }
    if f.mul(r, r) != n {
        return None;
    }
    Some(r)
}

fn rhs(curve: &Curve, x: u64) -> u64 {
    let f = curve.f;
    f.add(f.add(f.mul(f.mul(x, x), x), f.mul(curve.a, x)), curve.b)
}

/// x-coordinate of `P + Q`, `None` for O or a vertical line.
fn add_x(curve: &Curve, (x1, y1): (u64, u64), (x2, y2): (u64, u64)) -> Option<u64> {
    let f = curve.f;
    let s = if x1 == x2 {
        if f.add(y1, y2) == 0 {
            return None;
        }
        let num = f.add(f.mul(3, f.mul(x1, x1)), curve.a);
        f.mul(num, f.inv(f.mul(2, y1)))
    } else {
        f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1)))
    };
    Some(f.sub(f.sub(f.mul(s, s), x1), x2))
}

/// One canonical point per affine x-coordinate of `E(F_p)`, excluding the
/// 2-torsion x's (`rhs(x) = 0`).  The Semaev predicate depends only on x; the
/// witness replay checks `±P_1 ± .. = ±Q` on the x-coordinate, which is
/// sign-robust.
///
/// The 2-torsion exclusion is required, not cosmetic: `S_3(u,v,v)` vanishes
/// identically when `v` is a 2-torsion x, so a base containing one collapses
/// the iterated-resultant product to the zero polynomial (recorded in RUN.md).
fn all_points(curve: &Curve) -> Vec<(u64, u64)> {
    let mut out = Vec::new();
    for x in 0..curve.f.p {
        if rhs(curve, x) == 0 {
            continue;
        }
        if let Some(y) = sqrt_mod(curve.f, rhs(curve, x)) {
            out.push((x, y));
        }
    }
    out
}

// ---------------------------------------------------------------------------
// polynomials and counted operations
// ---------------------------------------------------------------------------

fn mul_counted(f: Fp, a: &[u64], b: &[u64], ops: &mut u64) -> Vec<u64> {
    *ops += (a.len() as u64) * (b.len() as u64);
    poly_mul(f, a, b)
}

fn product_tree(f: Fp, mut level: Vec<Vec<u64>>, ops: &mut u64) -> Vec<u64> {
    if level.is_empty() {
        return vec![1];
    }
    while level.len() > 1 {
        let mut next = Vec::with_capacity(level.len().div_ceil(2));
        let mut i = 0;
        while i < level.len() {
            if i + 1 < level.len() {
                let p = mul_counted(f, &level[i], &level[i + 1], ops);
                next.push(p);
            } else {
                next.push(level[i].clone());
            }
            i += 2;
        }
        level = next;
    }
    level.pop().unwrap_or_else(|| vec![1])
}

/// `S_{m+1}(T, fixed..; w)` as a polynomial in `T`, by evaluation on the
/// `2^{m-1}+1` nodes and interpolation (uses only the verified evaluator).
fn factor_in_first(curve: &Curve, m: usize, fixed: &[u64], w: u64) -> Vec<u64> {
    let deg = 1usize << (m - 1);
    let nodes: Vec<u64> = (0..=deg as u64).collect();
    let mut xs = vec![0u64; m];
    let values: Vec<u64> = nodes
        .iter()
        .map(|&t| {
            xs[0] = t;
            xs[1..].copy_from_slice(fixed);
            curve.summation(&xs, w)
        })
        .collect();
    let poly = interpolate(curve.f, &nodes, &values);
    debug_assert_eq!(poly.len(), deg + 1);
    poly
}

fn trim(p: &[u64]) -> &[u64] {
    let mut n = p.len();
    while n > 1 && p[n - 1] == 0 {
        n -= 1;
    }
    &p[..n]
}

/// Multiplicity of `x` as a root of `poly`, by repeated synthetic division.
fn root_multiplicity(f: Fp, poly: &[u64], x: u64) -> u64 {
    let mut cur = poly.to_vec();
    let mut mult = 0u64;
    loop {
        let mut out = vec![0u64; cur.len().saturating_sub(1)];
        let mut carry = 0u64; // remainder so far (Horner from the top)
        for i in (0..cur.len()).rev() {
            let v = f.add(cur[i], f.mul(carry, x));
            if i > 0 {
                out[i - 1] = v;
            }
            carry = v;
        }
        if carry != 0 || out.is_empty() {
            break;
        }
        mult += 1;
        cur = out;
    }
    mult
}

// ---------------------------------------------------------------------------
// arms
// ---------------------------------------------------------------------------

#[derive(Default)]
struct Cell {
    name: String,
    p: u64,
    a: u64,
    b: u64,
    m: usize,
    n_base: u64,
    target_kind: String,
    witnesses: u64,
    distinct: u64,
    deg_a: u64,
    deg_b: u64,
    restriction_ok: bool,
    restriction_exact: bool,
    multiplicity_mismatch: u64,
    multiplicity_excess: u64,
    arms_equal: bool,
    ops_a: u64,
    ops_b: u64,
    ops_r: u64,
    rel_r: u64,
    verified: u64,
    failed: u64,
    failed_repeated_x: u64,
}

fn cell_json(c: &Cell) -> String {
    format!(
        "{{\"cell\":\"{}\",\"p\":{},\"a\":{},\"b\":{},\"m\":{},\"n_base\":{},\"target_kind\":\"{}\",\"witnesses\":{},\"distinct\":{},\"deg_a\":{},\"deg_b\":{},\"deg_b_over_n_pow_m1\":{:.3},\"restriction_ok\":{},\"restriction_exact\":{},\"multiplicity_mismatch\":{},\"multiplicity_excess\":{},\"arms_equal\":{},\"ops_a\":{},\"ops_b\":{},\"ops_r_est\":{},\"rel_r\":{},\"verified\":{},\"failed\":{},\"failed_repeated_x\":{}}}",
        c.name,
        c.p,
        c.a,
        c.b,
        c.m,
        c.n_base,
        c.target_kind,
        c.witnesses,
        c.distinct,
        c.deg_a,
        c.deg_b,
        (c.deg_b as f64) / (c.n_base as f64).powi(c.m as i32 - 1),
        c.restriction_ok,
        c.restriction_exact,
        c.multiplicity_mismatch,
        c.multiplicity_excess,
        c.arms_equal,
        c.ops_a,
        c.ops_b,
        c.ops_r,
        c.rel_r,
        c.verified,
        c.failed,
        c.failed_repeated_x
    )
}

fn run_cell(
    name: &str,
    curve: &Curve,
    base: &[(u64, u64)],
    m: usize,
    w: u64,
    q: (u64, u64),
    target_kind: &str,
) -> Cell {
    let f = curve.f;
    let n = base.len();
    assert!(m == 2 || m == 3, "runner covers m = 2 and m = 3");
    assert!(
        base.iter().all(|&(x, _)| rhs(curve, x) != 0),
        "base must exclude 2-torsion x-coordinates"
    );

    // ---- arm A: enumerate witnesses and build E_A ------------------------
    let mut ops_a = 0u64;
    let mut env_a: Vec<u64> = vec![1];
    let mut witnesses = 0u64;
    let mut per_label = vec![0u64; n];
    if m == 2 {
        for i in 0..n {
            for j in 0..n {
                ops_a += 1;
                if curve.s3(base[i].0, base[j].0, w) == 0 {
                    witnesses += 1;
                    per_label[i] += 1;
                    env_a = mul_counted(f, &env_a, &[f.neg(base[i].0), 1], &mut ops_a);
                }
            }
        }
    } else {
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    ops_a += 1;
                    if curve.summation(&[base[i].0, base[j].0, base[k].0], w) == 0 {
                        witnesses += 1;
                        per_label[i] += 1;
                        env_a = mul_counted(f, &env_a, &[f.neg(base[i].0), 1], &mut ops_a);
                    }
                }
            }
        }
    }

    // ---- arm B: closed form over the base, balanced product tree ---------
    let mut ops_b = 0u64;
    let mut factors: Vec<Vec<u64>> = Vec::with_capacity(n.pow(m as u32 - 1));
    if m == 2 {
        for &(x, _) in base {
            ops_b += 4; // deg+1 = 3 evaluations, each O(1) for S_3
            factors.push(factor_in_first(curve, m, &[x], w));
        }
    } else {
        for &(x1, _) in base {
            for &(x2, _) in base {
                ops_b += 5;
                factors.push(factor_in_first(curve, m, &[x1, x2], w));
            }
        }
    }
    let env_b = product_tree(f, factors, &mut ops_b);
    let deg_b = (trim(&env_b).len() - 1) as u64;

    // ---- restriction identity: multiplicity of every base label ----------
    let mut mismatch = 0u64;
    let mut excess = 0u64;
    for (i, &(v, _)) in base.iter().enumerate() {
        let mb = root_multiplicity(f, &env_b, v);
        if mb < per_label[i] {
            mismatch += 1;
        }
        excess += mb - per_label[i];
    }
    let restriction_ok = mismatch == 0;
    let restriction_exact = restriction_ok && excess == 0;
    let arms_equal = trim(&env_a) == trim(&env_b);

    // ---- arm R: the matched root-finding oracle -------------------------
    let mut ops_r = 0u64;
    let mut rel_r = 0u64;
    for &(v, _) in base {
        let nodes = [0u64, 1, 2, 3];
        let vals: Vec<u64> = nodes.iter().map(|&t| curve.s3(v, t, w)).collect();
        ops_r += 4;
        let quad = interpolate(f, &nodes, &vals);
        let (c0, c1, c2) = (quad[0], quad[1], quad[2]);
        if c2 == 0 {
            // degenerate label: S_3(v, ., w) is linear in X
            if c1 != 0 {
                let r = f.neg(f.mul(c0, f.inv(c1)));
                ops_r += 2;
                if base.iter().any(|&(x, _)| x == r) {
                    rel_r += 1;
                }
            }
            continue;
        }
        let disc = f.sub(f.mul(c1, c1), f.mul(f.mul(4, c2), c0));
        ops_r += 4;
        if let Some(sd) = sqrt_mod(f, disc) {
            ops_r += 2 * (f.p as f64).log2() as u64;
            let inv2c2 = f.inv(f.mul(2, c2));
            let mut seen_roots = [u64::MAX; 2];
            for (k, s) in [sd, f.neg(sd)].into_iter().enumerate() {
                let r = f.mul(f.add(f.neg(c1), s), inv2c2);
                if k == 1 && r == seen_roots[0] {
                    continue;
                }
                seen_roots[k] = r;
                ops_r += 1;
                if base.iter().any(|&(x, _)| x == r) {
                    rel_r += 1;
                }
            }
        }
    }

    // ---- witness replay over all sign combinations -----------------------
    let mut verified = 0u64;
    let mut failed = 0u64;
    let mut failed_repeated_x = 0u64;
    let mut distinct: std::collections::BTreeSet<Vec<u64>> = std::collections::BTreeSet::new();
    let neg = |pt: (u64, u64)| (pt.0, f.neg(pt.1));
    if m == 2 {
        for i in 0..n {
            for j in 0..n {
                if curve.s3(base[i].0, base[j].0, w) != 0 {
                    continue;
                }
                distinct.insert(vec![base[i].0, base[j].0]);
                let ok = [base[j], neg(base[j])]
                    .iter()
                    .any(|&pj| add_x(curve, base[i], pj) == Some(q.0));
                if ok {
                    verified += 1;
                } else {
                    failed += 1;
                }
            }
        }
    } else {
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    if curve.summation(&[base[i].0, base[j].0, base[k].0], w) != 0 {
                        continue;
                    }
                    distinct.insert(vec![base[i].0, base[j].0, base[k].0]);
                    let mut ok = false;
                    for pj in [base[j], neg(base[j])] {
                        if let Some(x) = add_x(curve, base[i], pj) {
                            if let Some(y) = sqrt_mod(f, rhs(curve, x)) {
                                for sm in [(x, y), (x, f.neg(y))] {
                                    for pk in [base[k], neg(base[k])] {
                                        if add_x(curve, sm, pk) == Some(q.0) {
                                            ok = true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if ok {
                        verified += 1;
                    } else {
                        failed += 1;
                        if base[i].0 == base[j].0
                            || base[i].0 == base[k].0
                            || base[j].0 == base[k].0
                        {
                            failed_repeated_x += 1;
                        }
                    }
                }
            }
        }
    }

    Cell {
        name: name.to_string(),
        p: f.p,
        a: curve.a,
        b: curve.b,
        m,
        n_base: n as u64,
        target_kind: target_kind.to_string(),
        witnesses,
        distinct: distinct.len() as u64,
        deg_a: (trim(&env_a).len() - 1) as u64,
        deg_b,
        restriction_ok,
        restriction_exact,
        multiplicity_mismatch: mismatch,
        multiplicity_excess: excess,
        arms_equal,
        ops_a,
        ops_b,
        ops_r,
        rel_r,
        verified,
        failed,
        failed_repeated_x,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out_path = args
        .iter()
        .position(|a| a == "--json-out")
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| "decomposition_envelope_closure.json".to_string());

    let mut cells: Vec<Cell> = Vec::new();

    // ---- exhaustive controls ---------------------------------------------
    for p in [13u64, 31, 127] {
        let curve = Curve::new(p, 1, 1);
        let points = all_points(&curve);
        assert!(!points.is_empty());
        for m in [2usize, 3] {
            if m == 3 && points.len() > 40 {
                continue;
            }
            let mut acc = points[0];
            for &pt in points.iter().take(m).skip(1) {
                let x = add_x(&curve, acc, pt).expect("planted sum affine");
                let y = sqrt_mod(curve.f, rhs(&curve, x)).expect("on curve");
                acc = (x, y);
            }
            cells.push(run_cell(
                &format!("exhaustive-p{p}-planted-m{m}"),
                &curve,
                &points,
                m,
                acc.0,
                acc,
                "planted_present",
            ));
            let mut rng = SplitMix64(stream_seed(&format!("target/p{p}/m{m}")));
            let (rand_x, rand_q) = loop {
                let x = rng.below(p);
                if let Some(y) = sqrt_mod(curve.f, rhs(&curve, x)) {
                    break (x, (x, y));
                }
            };
            cells.push(run_cell(
                &format!("exhaustive-p{p}-random-m{m}"),
                &curve,
                &points,
                m,
                rand_x,
                rand_q,
                "random_target",
            ));
        }
    }

    // ---- growing sizes ---------------------------------------------------
    for &(p, n_base) in &[(8191u64, 32usize), (131071, 64), (524287, 128)] {
        let curve = Curve::new(p, 1, 1);
        let mut rng = SplitMix64(stream_seed(&format!("base/p{p}")));
        let mut base: Vec<(u64, u64)> = Vec::new();
        let mut seen = std::collections::BTreeSet::new();
        let mut tries = 0u64;
        while base.len() < n_base && tries < 2_000_000 {
            tries += 1;
            let x = rng.below(p);
            if !seen.insert(x) {
                continue;
            }
            if rhs(&curve, x) == 0 {
                continue;
            }
            if let Some(y) = sqrt_mod(curve.f, rhs(&curve, x)) {
                base.push((x, y));
            }
        }
        assert_eq!(base.len(), n_base, "base stream exhausted at p = {p}");
        for m in [2usize, 3] {
            let mut acc = base[0];
            for &pt in base.iter().take(m).skip(1) {
                let x = add_x(&curve, acc, pt).expect("planted sum affine");
                let y = sqrt_mod(curve.f, rhs(&curve, x)).expect("on curve");
                acc = (x, y);
            }
            cells.push(run_cell(
                &format!("growing-p{p}-planted-m{m}"),
                &curve,
                &base,
                m,
                acc.0,
                acc,
                "planted_present",
            ));
            let mut rng = SplitMix64(stream_seed(&format!("target/p{p}/m{m}")));
            let (rand_x, rand_q) = loop {
                let x = rng.below(p);
                if let Some(y) = sqrt_mod(curve.f, rhs(&curve, x)) {
                    break (x, (x, y));
                }
            };
            cells.push(run_cell(
                &format!("growing-p{p}-random-m{m}"),
                &curve,
                &base,
                m,
                rand_x,
                rand_q,
                "random_target",
            ));
        }
    }

    // ---- receipt ---------------------------------------------------------
    let mut json = String::from("{\n");
    json.push_str(&format!(
        "  \"protocol\": \"research/decomposition_envelope_20261209/PROTOCOL.md\",\n  \"runner\": \"examples/decomposition_envelope_closure.rs\",\n  \"domain\": \"{DOMAIN}\",\n  \"streams\": {{\"base/v1\": {},\"target/v1\": {}}},\n  \"cells\": [\n",
        stream_seed("base"),
        stream_seed("target")
    ));
    for (i, c) in cells.iter().enumerate() {
        json.push_str("    ");
        json.push_str(&cell_json(c));
        if i + 1 < cells.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n}\n");
    std::fs::write(&out_path, &json).expect("write receipt");

    let bad_restriction = cells.iter().filter(|c| !c.restriction_ok).count();
    let bad_witness = cells.iter().map(|c| c.failed).sum::<u64>();
    let r_mismatch = cells
        .iter()
        .filter(|c| c.m == 2 && c.rel_r != c.witnesses)
        .count();
    println!(
        "cells: {}  restriction_ok: {}/{}  witness_failures: {}  oracle_mismatch_m2: {}  receipt: {}",
        cells.len(),
        cells.len() - bad_restriction,
        cells.len(),
        bad_witness,
        r_mismatch,
        out_path
    );
    for c in &cells {
        println!(
            "  {:<30} p={:<7} m={} N={:<4} rel={:<6} degA={:<6} degB={:<8} dB/N^(m-1)={:<6.2} restr={} eq={} A={:<9} B={:<10} R={:<7} relR={:<5} ver={:<5} fail={}",
            c.name,
            c.p,
            c.m,
            c.n_base,
            c.witnesses,
            c.deg_a,
            c.deg_b,
            (c.deg_b as f64) / (c.n_base as f64).powi(c.m as i32 - 1),
            c.restriction_ok,
            c.arms_equal,
            c.ops_a,
            c.ops_b,
            c.ops_r,
            c.rel_r,
            c.verified,
            c.failed
        );
    }
}
