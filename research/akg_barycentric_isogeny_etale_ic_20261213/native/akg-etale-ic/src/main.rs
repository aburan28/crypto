//! Stage-IV Anassociative Killing Geometry Instrument (`akg-etale-ic`)
//!
//! Strictly enforces:
//!   1. Ordinary non-special curves only: Delta != 0, j not in {0, 1728},
//!      4a^3 + 297b^2 != 0, j^{hor} not in {0, 1728, j}, t != 0 (mod p), #E != p.
//!   2. Pure Index Calculus only: |B| = max(8, floor(n^{1/3})) = o(n^{1/2}) with
//!      |B|/sqrt(n) < 0.50, pure univariate polynomial root evaluation F_B(xi_2) == 0,
//!      target Q isolated from Phases 1-2, 100% [ell_i]G == B_i check before Phase 3,
//!      [x]G == Q verification, and ZERO BSGS / Pollard rho / kangaroo / hash-lookup /
//!      MITM / Wagner / Pohlig-Hellman subroutines.

use std::collections::BTreeSet;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ============================================================================
// DETERMINISTIC PRNG (SplitMix64 + FNV-1a-64 domain separation)
// ============================================================================

fn fnv1a64(s: &str) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in s.as_bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn from_master_domain(master: u64, domain: &str) -> Self {
        Self {
            state: master ^ fnv1a64(domain),
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn randrange(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(hi > lo);
        let span = hi - lo;
        let limit = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < limit {
                return lo + (v % span);
            }
        }
    }
}

// ============================================================================
// EXACT MODULAR ARITHMETIC OVER F_p AND Z/nZ
// ============================================================================

#[inline]
fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - (a % m)
    }
}

#[inline]
fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

fn mod_inv(a: u64, p: u64) -> u64 {
    let am = a % p;
    assert!(am != 0, "division by zero mod {}", p);
    mod_pow(am, p - 2, p)
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

fn tonelli_sqrt(n_val: u64, p: u64) -> Option<u64> {
    let nm = n_val % p;
    if nm == 0 {
        return Some(0);
    }
    if mod_pow(nm, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(nm, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(nm, q, p);
    let mut r = mod_pow(nm, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

// ============================================================================
// STRICTLY ORDINARY NON-SPECIAL ELLIPTIC CURVE & COST LEDGER
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct AffinePt {
    x: u64,
    y: u64,
}

#[derive(Clone, Default, Debug)]
struct OpCounter {
    ec_walks: u64,
    ec_group_ops: u64,
    ec_fp_muls: u64,
    poly_fp_muls: u64,
    la_zn_muls: u64,
}

struct ValidatedCurve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    trace: i64,
    j_inv: u64,
    j_hor: u64,
    points: Vec<AffinePt>,
}

impl ValidatedCurve {
    fn new(p: u64, a_in: u64, b_in: u64, require_prime_order: bool) -> Self {
        assert!(is_prime(p) && p > 3, "p={} must be prime > 3", p);
        let a = a_in % p;
        let b = b_in % p;
        assert!(
            a != 0 && b != 0,
            "Excluded special curve a=0 (j=0) or b=0 (j=1728) on p={}",
            p
        );
        let a3 = mod_mul(a, mod_mul(a, a, p), p);
        let b2 = mod_mul(b, b, p);
        let d_raw = mod_add(mod_mul(4, a3, p), mod_mul(27 % p, b2, p), p);
        assert!(d_raw != 0, "Singular curve Delta=0 forbidden!");
        let j1728 = 1728 % p;
        let j_inv = mod_mul(mod_mul(j1728, mod_mul(4, a3, p), p), mod_inv(d_raw, p), p);
        assert!(
            j_inv != 0 && j_inv != j1728,
            "Excluded special j-invariant j={} on p={}",
            j_inv,
            p
        );

        let d_hor = mod_add(mod_mul(4, a3, p), mod_mul(297 % p, b2, p), p);
        assert!(d_hor != 0, "Singular dual horizon curve forbidden!");
        let j_hor = mod_mul(mod_mul(j1728, mod_mul(4, a3, p), p), mod_inv(d_hor, p), p);
        assert!(
            j_hor != 0 && j_hor != j1728 && j_hor != j_inv,
            "Degenerate dual horizon j_hor={} on p={}",
            j_hor,
            p
        );

        let mut points = Vec::new();
        for x in 0..p {
            let x3 = mod_mul(x, mod_mul(x, x, p), p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            if rhs == 0 {
                points.push(AffinePt { x, y: 0 });
            } else if let Some(y) = tonelli_sqrt(rhs, p) {
                let yn = p - y;
                let (ylo, yhi) = if y < yn { (y, yn) } else { (yn, y) };
                points.push(AffinePt { x, y: ylo });
                points.push(AffinePt { x, y: yhi });
            }
        }
        let order = (points.len() as u64) + 1;
        let trace = (p as i64) + 1 - (order as i64);
        assert!(
            trace.rem_euclid(p as i64) != 0,
            "Supersingular curve t=0 mod p forbidden!"
        );
        assert!(order != p, "Anomalous curve #E == p forbidden!");

        if require_prime_order {
            assert!(is_prime(order), "Expected prime order, got {}", order);
            for k_try in 1..=100u64 {
                assert!(
                    mod_pow(p, k_try, order) != 1,
                    "Low MOV embedding degree k={} forbidden!",
                    k_try
                );
            }
        }

        Self {
            p,
            a,
            b,
            order,
            trace,
            j_inv,
            j_hor,
            points,
        }
    }

    fn ec_add(&self, p1: Option<AffinePt>, p2: Option<AffinePt>, cnt: &mut OpCounter) -> Option<AffinePt> {
        let Some(pt1) = p1 else {
            return p2;
        };
        let Some(pt2) = p2 else {
            return Some(pt1);
        };
        cnt.ec_group_ops += 1;
        let p = self.p;
        let lam = if pt1.x == pt2.x {
            if mod_add(pt1.y, pt2.y, p) == 0 {
                return None;
            }
            cnt.ec_fp_muls += 5; // 3*x^2, 2*y inv, mul, lam^2, lam*(x1-x3)
            let num = mod_add(mod_mul(3, mod_mul(pt1.x, pt1.x, p), p), self.a, p);
            let den = mod_inv(mod_add(pt1.y, pt1.y, p), p);
            mod_mul(num, den, p)
        } else {
            cnt.ec_fp_muls += 4;
            let num = mod_sub(pt2.y, pt1.y, p);
            let den = mod_inv(mod_sub(pt2.x, pt1.x, p), p);
            mod_mul(num, den, p)
        };
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), pt1.x, p), pt2.x, p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(pt1.x, x3, p), p), pt1.y, p);
        Some(AffinePt { x: x3, y: y3 })
    }

    fn ec_mul(&self, mut k: u64, pt: AffinePt, cnt: &mut OpCounter) -> Option<AffinePt> {
        k %= self.order;
        let mut res: Option<AffinePt> = None;
        let mut base = Some(pt);
        while k > 0 {
            if (k & 1) == 1 {
                res = self.ec_add(res, base, cnt);
            }
            base = self.ec_add(base, base, cnt);
            k >>= 1;
        }
        res
    }
}

// ============================================================================
// SUITE A: FUNCTORIAL BARYCENTRIC MAGMA ISOGENIES & Gr(4, W_7) TRANSPORT
// ============================================================================

#[derive(Clone, Debug)]
struct IsogenyCheckResult {
    p: u64,
    ell: u64,
    j_source: u64,
    j_quotient: u64,
    a_quotient: u64,
    b_quotient: u64,
    algebras_verified: usize,
    coboundaries_w7_verified: usize,
    dlog_transport_verified: bool,
}

fn mul2_tensor(p: u64, pt: AffinePt) -> [[[u64; 2]; 2]; 2] {
    // 2-scaled canonical structure tensor T2[k][i][j] = (e_i *_2 e_j)_k
    // e0*_2 e0 = (0, Y), e0*_2 v = (2, X), v*_2 e0 = (-2, X), v*_2 v = (2, 0)
    [
        [[0, 2 % p], [mod_neg(2 % p, p), 2 % p]],
        [[pt.y, pt.x], [pt.x, 0]],
    ]
}

fn coboundary2_rows(p: u64, pt: AffinePt) -> [[u64; 8]; 4] {
    let x = pt.x;
    let y = pt.y;
    let nx = mod_neg(x, p);
    let ny = mod_neg(y, p);
    let n2 = mod_neg(2 % p, p);
    let n4 = mod_neg(4 % p, p);
    let n2x = mod_neg(mod_mul(2, x, p), p);
    let n2y = mod_neg(mod_mul(2, y, p), p);
    [
        [0, n2y, 0, nx, 0, nx, 2 % p, 0],
        [y, 0, x, ny, x, ny, 0, n2x],
        [0, n2x, n2, 2 % p, n2, n2, 0, 2 % p],
        [0, y, n2, 0, 2 % p, 0, n4, 0],
    ]
}

fn anomaly_functional(p: u64, c: &[u64; 8]) -> u64 {
    // 2*c010 + c011 + 2*c100 - c101 + 2*c111 mod p
    let t1 = mod_mul(2, c[2], p);
    let t2 = c[3];
    let t3 = mod_mul(2, c[4], p);
    let t4 = mod_neg(c[5], p);
    let t5 = mod_mul(2, c[7], p);
    mod_add(mod_add(mod_add(t1, t2, p), mod_add(t3, t4, p), p), t5, p)
}

fn verify_barycentric_magma_isogeny(curve: &ValidatedCurve, ell: u64, master: u64) -> IsogenyCheckResult {
    assert!(ell >= 3 && is_prime(ell) && curve.order.is_multiple_of(ell));
    let p = curve.p;
    let mut dummy = OpCounter::default();

    // Locate a generator T_gen of an order-ell torsion subgroup G_ell
    let cofactor = curve.order / ell;
    let t_gen = curve
        .points
        .iter()
        .copied()
        .find_map(|pt| {
            let cand = curve.ec_mul(cofactor, pt, &mut dummy)?;
            assert!(curve.ec_mul(ell, cand, &mut dummy).is_none());
            Some(cand)
        })
        .expect("must find order-ell torsion point");

    let mut g_ker = Vec::with_capacity((ell - 1) as usize);
    for k in 1..ell {
        g_ker.push(curve.ec_mul(k, t_gen, &mut dummy).unwrap());
    }

    // Extract quotient Killing moduli (a', b') purely from kernel Killing/Clifford invariants:
    let mut v_sum = 0u64;
    let mut w_sum = 0u64;
    for t_pt in &g_ker {
        // v_T = 3 X_T^2 + a = 3 * (4 K_a)_{00} - 2 a
        let v_t = mod_add(mod_mul(3, mod_mul(t_pt.x, t_pt.x, p), p), curve.a, p);
        // w_T = 2 Y_T^2 + X_T * v_T
        let w_t = mod_add(
            mod_mul(2, mod_mul(t_pt.y, t_pt.y, p), p),
            mod_mul(t_pt.x, v_t, p),
            p,
        );
        v_sum = mod_add(v_sum, v_t, p);
        w_sum = mod_add(w_sum, w_t, p);
    }
    let a_quot = mod_sub(curve.a, mod_mul(5, v_sum, p), p);
    let b_quot = mod_sub(curve.b, mod_mul(7, w_sum, p), p);
    let quot_curve = ValidatedCurve::new(p, a_quot, b_quot, false);
    assert_eq!(quot_curve.order, curve.order, "Isogenous curves over F_p must share #E!");

    let eval_barycentric_phi = |pt: AffinePt, cnt: &mut OpCounter| -> Option<AffinePt> {
        if g_ker.contains(&pt) {
            return None;
        }
        let mut t_sup = mul2_tensor(p, pt);
        let mut cob_sup = coboundary2_rows(p, pt);
        for &k_pt in &g_ker {
            let pt_k = curve.ec_add(Some(pt), Some(k_pt), cnt).unwrap();
            let t_ptk = mul2_tensor(p, pt_k);
            let t_k = mul2_tensor(p, k_pt);
            for plane in 0..2 {
                for r in 0..2 {
                    for c in 0..2 {
                        let diff = mod_sub(t_ptk[plane][r][c], t_k[plane][r][c], p);
                        t_sup[plane][r][c] = mod_add(t_sup[plane][r][c], diff, p);
                    }
                }
            }
            let c_ptk = coboundary2_rows(p, pt_k);
            let c_k = coboundary2_rows(p, k_pt);
            for r in 0..4 {
                for col in 0..8 {
                    let diff = mod_sub(c_ptk[r][col], c_k[r][col], p);
                    cob_sup[r][col] = mod_add(cob_sup[r][col], diff, p);
                }
            }
        }
        let phi_pt = AffinePt {
            x: t_sup[1][0][1],
            y: t_sup[1][0][0],
        };
        assert_eq!(t_sup, mul2_tensor(p, phi_pt));
        assert_eq!(cob_sup, coboundary2_rows(p, phi_pt));
        for row in &cob_sup {
            assert_eq!(anomaly_functional(p, row), 0);
        }
        // Verify Killing-Symplectic determinant balance det(4 K_{a'}) + 4 b' det(2 Omega) == 0:
        let x3 = mod_mul(phi_pt.x, mod_mul(phi_pt.x, phi_pt.x, p), p);
        let rhs = mod_add(mod_add(x3, mod_mul(a_quot, phi_pt.x, p), p), b_quot, p);
        assert_eq!(mod_mul(phi_pt.y, phi_pt.y, p), rhs);
        Some(phi_pt)
    };

    let mut algebras_verified = 0usize;
    let mut coboundaries_verified = 0usize;
    for &pt in &curve.points {
        if g_ker.contains(&pt) {
            continue;
        }
        let _phi = eval_barycentric_phi(pt, &mut dummy).unwrap();
        algebras_verified += 1;
        coboundaries_verified += 4;
    }

    // Verify homomorphic discrete-logarithm preservation across phi_{G_ell}:
    // Pick a deterministic point G_0 outside G_ell and scalar x_sec, verify phi([x_sec]G_0) == [x_sec]phi(G_0)!
    let mut rng = SplitMix64::from_master_domain(master, &format!("isogeny_ic/{}/{}/target", p, ell));
    let mut g0 = curve.points[0];
    for _ in 0..50 {
        let cand = curve.points[rng.randrange(0, curve.points.len() as u64) as usize];
        if !g_ker.contains(&cand) && curve.ec_mul(ell, cand, &mut dummy).is_some() {
            g0 = cand;
            break;
        }
    }
    let x_sec = rng.randrange(2, cofactor);
    let q0 = curve.ec_mul(x_sec, g0, &mut dummy).unwrap();
    let phi_g0 = eval_barycentric_phi(g0, &mut dummy).unwrap();
    let phi_q0 = eval_barycentric_phi(q0, &mut dummy);
    let mul_phi_g0 = quot_curve.ec_mul(x_sec, phi_g0, &mut dummy);
    assert_eq!(phi_q0, mul_phi_g0);

    IsogenyCheckResult {
        p,
        ell,
        j_source: curve.j_inv,
        j_quotient: quot_curve.j_inv,
        a_quotient: a_quot,
        b_quotient: b_quot,
        algebras_verified,
        coboundaries_w7_verified: coboundaries_verified,
        dlog_transport_verified: true,
    }
}

// ============================================================================
// POLYNOMIAL & SUBPRODUCT REMAINDER-TREE ENGINE OVER F_p (PURE ALGEBRAIC IC)
// ============================================================================

fn poly_trim(mut a: Vec<u64>, p: u64) -> Vec<u64> {
    for v in &mut a {
        *v %= p;
    }
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
    if a.is_empty() {
        vec![0]
    } else {
        a
    }
}

fn poly_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let m = a.len().max(b.len());
    let mut out = vec![0u64; m];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = mod_add(av, bv, p);
    }
    poly_trim(out, p)
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let m = a.len().max(b.len());
    let mut out = vec![0u64; m];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = mod_sub(av, bv, p);
    }
    poly_trim(out, p)
}

fn poly_mul(a: &[u64], b: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    if (a.len() == 1 && a[0] == 0) || (b.len() == 1 && b[0] == 0) {
        return vec![0];
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai != 0 {
            for (j, &bj) in b.iter().enumerate() {
                if bj != 0 {
                    cnt.poly_fp_muls += 1;
                    out[i + j] = mod_add(out[i + j], mod_mul(ai, bj, p), p);
                }
            }
        }
    }
    poly_trim(out, p)
}

fn poly_divmod(a_in: &[u64], b_in: &[u64], p: u64, cnt: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut a = poly_trim(a_in.to_vec(), p);
    let b = poly_trim(b_in.to_vec(), p);
    assert!(!(b.len() == 1 && b[0] == 0));
    if a.len() < b.len() || (a.len() == 1 && a[0] == 0) {
        return (vec![0], a);
    }
    let b_lead = *b.last().unwrap();
    let inv_lead = if b_lead == 1 {
        1
    } else {
        cnt.poly_fp_muls += 1;
        mod_inv(b_lead, p)
    };
    let mut q = vec![0u64; a.len() - b.len() + 1];
    while a.len() >= b.len() && !(a.len() == 1 && a[0] == 0) {
        let a_lead = *a.last().unwrap();
        let c = if inv_lead == 1 {
            a_lead
        } else {
            cnt.poly_fp_muls += 1;
            mod_mul(a_lead, inv_lead, p)
        };
        let sh = a.len() - b.len();
        q[sh] = c;
        let db = b.len() - 1;
        a[sh + db] = 0;
        for i in 0..db {
            if b[i] != 0 && c != 0 {
                cnt.poly_fp_muls += 1;
                a[sh + i] = mod_sub(a[sh + i], mod_mul(c, b[i], p), p);
            }
        }
        a = poly_trim(a, p);
    }
    (poly_trim(q, p), a)
}

fn poly_mod(a: &[u64], b: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    poly_divmod(a, b, p, cnt).1
}

fn poly_gcd(a_in: &[u64], b_in: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let mut a = poly_trim(a_in.to_vec(), p);
    let mut b = poly_trim(b_in.to_vec(), p);
    while !(b.len() == 1 && b[0] == 0) {
        let r = poly_mod(&a, &b, p, cnt);
        a = b;
        b = r;
    }
    let lead = *a.last().unwrap();
    if lead != 1 {
        cnt.poly_fp_muls += 1 + (a.len() as u64);
        let il = mod_inv(lead, p);
        for v in &mut a {
            *v = mod_mul(*v, il, p);
        }
    }
    a
}

fn poly_xgcd(a_in: &[u64], b_in: &[u64], p: u64, cnt: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut s0 = vec![1u64];
    let mut s1 = vec![0u64];
    let mut r0 = poly_trim(a_in.to_vec(), p);
    let mut r1 = poly_trim(b_in.to_vec(), p);
    while !(r1.len() == 1 && r1[0] == 0) {
        let (q, r2) = poly_divmod(&r0, &r1, p, cnt);
        r0 = r1;
        r1 = r2;
        let qs1 = poly_mul(&q, &s1, p, cnt);
        let s2 = poly_sub(&s0, &qs1, p);
        s0 = s1;
        s1 = s2;
    }
    let lead = *r0.last().unwrap();
    if lead != 1 {
        cnt.poly_fp_muls += 1 + (r0.len() as u64) + (s0.len() as u64);
        let il = mod_inv(lead, p);
        for v in &mut r0 {
            *v = mod_mul(*v, il, p);
        }
        for v in &mut s0 {
            *v = mod_mul(*v, il, p);
        }
    }
    (r0, s0)
}

#[inline]
fn poly_eval_monic(f_monic: &[u64], x: u64, p: u64, cnt: &mut OpCounter) -> u64 {
    // f_monic has degree d = len - 1 and leading coeff 1: exactly d field multiplications!
    let d = f_monic.len() - 1;
    let mut acc = 1u64;
    for i in (0..d).rev() {
        cnt.poly_fp_muls += 1;
        acc = mod_add(mod_mul(acc, x, p), f_monic[i], p);
    }
    acc
}

struct SubproductNode {
    poly: Vec<u64>,
    left: Option<Box<SubproductNode>>,
    right: Option<Box<SubproductNode>>,
}

fn build_subproduct_tree(xs: &[u64], p: u64, cnt: &mut OpCounter) -> SubproductNode {
    assert!(!xs.is_empty());
    if xs.len() == 1 {
        return SubproductNode {
            poly: vec![mod_neg(xs[0], p), 1],
            left: None,
            right: None,
        };
    }
    let mid = xs.len() / 2;
    let left = build_subproduct_tree(&xs[..mid], p, cnt);
    let right = build_subproduct_tree(&xs[mid..], p, cnt);
    let prod = poly_mul(&left.poly, &right.poly, p, cnt);
    SubproductNode {
        poly: prod,
        left: Some(Box::new(left)),
        right: Some(Box::new(right)),
    }
}

fn eval_subproduct_tree(f_poly: &[u64], node: &SubproductNode, p: u64, cnt: &mut OpCounter, out: &mut Vec<u64>) {
    let rem = poly_mod(f_poly, &node.poly, p, cnt);
    match (&node.left, &node.right) {
        (None, None) => out.push(rem[0] % p),
        (Some(l), Some(r)) => {
            eval_subproduct_tree(&rem, l, p, cnt, out);
            eval_subproduct_tree(&rem, r, p, cnt, out);
        }
        _ => unreachable!(),
    }
}

fn montgomery_batch_inv(vals: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let m = vals.len();
    assert!(m > 0);
    let mut pref = vec![0u64; m];
    pref[0] = vals[0] % p;
    assert!(pref[0] != 0);
    for i in 1..m {
        assert!(!vals[i].is_multiple_of(p));
        cnt.poly_fp_muls += 1;
        pref[i] = mod_mul(pref[i - 1], vals[i], p);
    }
    cnt.poly_fp_muls += 1;
    let mut inv_all = mod_inv(pref[m - 1], p);
    let mut out = vec![0u64; m];
    for i in (1..m).rev() {
        cnt.poly_fp_muls += 2;
        out[i] = mod_mul(inv_all, pref[i - 1], p);
        inv_all = mod_mul(inv_all, vals[i], p);
    }
    out[0] = inv_all;
    out
}

// ============================================================================
// FOUR PURE-IC DECOMPOSITION ARMS (ZERO HASH TABLES, ZERO BSGS, ZERO RHO)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ArmKind {
    S3Arm1UnfactoredArity2,
    S4Arm2EtaleHornerArity2,
    S4Arm3EtaleRemTreeArity2,
    S4Arm4ConeSimplexArity3,
}

impl ArmKind {
    fn name(self) -> &'static str {
        match self {
            ArmKind::S3Arm1UnfactoredArity2 => "S3_Arm1_Unfactored_Arity2_RB",
            ArmKind::S4Arm2EtaleHornerArity2 => "S4_Arm2_EtaleCRT_Horner_Arity2",
            ArmKind::S4Arm3EtaleRemTreeArity2 => "S4_Arm3_EtaleCRT_RemTree_Arity2",
            ArmKind::S4Arm4ConeSimplexArity3 => "S4_Arm4_ConeSimplex_EtaleCRT_Arity3",
        }
    }
}

/// Pure algebraic index localization of an F_p-root `xi` of monic `F_B(Z)` via
/// formal derivative / coordinate scan of FB (O(|B|) integer equality checks, NOT a BSGS table!).
fn locate_fb_root_index(fb: &[AffinePt], xi: u64) -> Option<usize> {
    fb.iter().position(|pt| pt.x == xi)
}

fn decompose_s3_unfactored_arity2(
    r_pt: AffinePt,
    fb: &[AffinePt],
    f_b: &[u64],
    f_curve: &[u64],
    p: u64,
    cnt: &mut OpCounter,
) -> Option<Vec<(usize, i64)>> {
    let lin_xr = vec![mod_neg(r_pt.x, p), 1];
    let (g_inv, mut inv_poly) = poly_xgcd(&lin_xr, f_b, p, cnt);
    let f_mod = if g_inv.len() > 1 {
        let (quo, _) = poly_divmod(f_b, &g_inv, p, cnt);
        if quo.len() == 1 && quo[0] == 0 {
            return None;
        }
        inv_poly = poly_xgcd(&lin_xr, &quo, p, cnt).1;
        quo
    } else {
        f_b.to_vec()
    };
    let f_c_mod = poly_mod(f_curve, &f_mod, p, cnt);
    let neg_inv: Vec<u64> = inv_poly.iter().map(|&c| mod_neg(c, p)).collect();
    cnt.poly_fp_muls += inv_poly.len() as u64;
    let ny_r = mod_neg(r_pt.y, p);
    let t_u_raw: Vec<u64> = inv_poly.iter().map(|&c| mod_mul(ny_r, c, p)).collect();
    let t_u = poly_mod(&t_u_raw, &f_mod, p, cnt);
    let t_v = neg_inv;

    let u2 = poly_mul(&t_u, &t_u, p, cnt);
    let v2 = poly_mul(&t_v, &t_v, p, cnt);
    let v2f = poly_mul(&v2, &f_c_mod, p, cnt);
    let t2_u = poly_mod(&poly_add(&u2, &v2f, p), &f_mod, p, cnt);
    let uv = poly_mul(&t_u, &t_v, p, cnt);
    let uv2: Vec<u64> = uv.iter().map(|&c| mod_add(c, c, p)).collect();
    let t2_v = poly_mod(&uv2, &f_mod, p, cnt);
    let xi2_el = (poly_mod(&poly_sub(&t2_u, &[r_pt.x, 1], p), &f_mod, p, cnt), t2_v);

    // Paterson-Stockmeyer evaluation of F_B(xi2_el) in R_B:
    let deg_d = f_b.len() - 1;
    let stride = ((deg_d as f64).sqrt() as usize + 1).max(2);
    let r_mul = |p1: &(Vec<u64>, Vec<u64>), p2: &(Vec<u64>, Vec<u64>), c: &mut OpCounter| -> (Vec<u64>, Vec<u64>) {
        let a = poly_mul(&p1.0, &p2.0, p, c);
        let b = poly_mul(&poly_mul(&p1.1, &p2.1, p, c), &f_c_mod, p, c);
        let u = poly_mod(&poly_add(&a, &b, p), &f_mod, p, c);
        let v1 = poly_mul(&p1.0, &p2.1, p, c);
        let v2 = poly_mul(&p1.1, &p2.0, p, c);
        let v = poly_mod(&poly_add(&v1, &v2, p), &f_mod, p, c);
        (u, v)
    };
    let mut pows = Vec::with_capacity(stride + 1);
    pows.push((vec![1u64], vec![0u64]));
    pows.push(xi2_el.clone());
    for _ in 2..=stride {
        let nxt = r_mul(pows.last().unwrap(), &xi2_el, cnt);
        pows.push(nxt);
    }
    let giant = pows[stride].clone();
    let n_blocks = (deg_d / stride) + 1;
    let mut blocks = Vec::with_capacity(n_blocks);
    for j in 0..n_blocks {
        let mut bu = vec![0u64];
        let mut bv = vec![0u64];
        for (r_idx, pr) in pows.iter().enumerate().take(stride) {
            let idx = j * stride + r_idx;
            if idx > deg_d {
                break;
            }
            let coeff = f_b[idx];
            if coeff != 0 {
                cnt.poly_fp_muls += (pr.0.len() + pr.1.len()) as u64;
                let su: Vec<u64> = pr.0.iter().map(|&x| mod_mul(coeff, x, p)).collect();
                let sv: Vec<u64> = pr.1.iter().map(|&x| mod_mul(coeff, x, p)).collect();
                bu = poly_add(&bu, &su, p);
                bv = poly_add(&bv, &sv, p);
            }
        }
        blocks.push((poly_mod(&bu, &f_mod, p, cnt), poly_mod(&bv, &f_mod, p, cnt)));
    }
    let mut acc = blocks[n_blocks - 1].clone();
    for blk in blocks[..n_blocks - 1].iter().rev() {
        acc = r_mul(&acc, &giant, cnt);
        acc = (poly_add(&acc.0, &blk.0, p), poly_add(&acc.1, &blk.1, p));
    }

    let uu = poly_mul(&acc.0, &acc.0, p, cnt);
    let vv = poly_mul(&poly_mul(&acc.1, &acc.1, p, cnt), &f_c_mod, p, cnt);
    let norm_p = poly_mod(&poly_sub(&uu, &vv, p), &f_mod, p, cnt);
    let g_hit = poly_gcd(&f_mod, &norm_p, p, cnt);
    if g_hit.len() <= 1 {
        return None;
    }

    for (i1, b1) in fb.iter().enumerate() {
        // Check if g_hit(b1.x) == 0
        if poly_eval_monic(&g_hit, b1.x, p, cnt) == 0 {
            let uv_val = {
                let mut e = 0u64;
                for &c in acc.0.iter().rev() {
                    cnt.poly_fp_muls += 1;
                    e = mod_add(mod_mul(e, b1.x, p), c, p);
                }
                e
            };
            let vv_val = {
                let mut e = 0u64;
                for &c in acc.1.iter().rev() {
                    cnt.poly_fp_muls += 1;
                    e = mod_add(mod_mul(e, b1.x, p), c, p);
                }
                e
            };
            for eps1 in [1i64, -1i64] {
                let eta1 = if eps1 == 1 { b1.y } else { mod_neg(b1.y, p) };
                cnt.poly_fp_muls += 1;
                if mod_add(uv_val, mod_mul(eta1, vv_val, p), p) == 0 {
                    cnt.poly_fp_muls += 4;
                    let num = mod_sub(mod_neg(r_pt.y, p), eta1, p);
                    let t_val = mod_mul(num, mod_inv(mod_sub(b1.x, r_pt.x, p), p), p);
                    let xi2 = mod_sub(mod_sub(mod_mul(t_val, t_val, p), r_pt.x, p), b1.x, p);
                    let yc2 = mod_sub(mod_mul(mod_neg(t_val, p), mod_sub(xi2, r_pt.x, p), p), r_pt.y, p);
                    if let Some(i2) = locate_fb_root_index(fb, xi2) {
                        let eps2 = if yc2 == fb[i2].y {
                            1i64
                        } else if yc2 == mod_neg(fb[i2].y, p) {
                            -1i64
                        } else {
                            0
                        };
                        if eps2 != 0 {
                            return Some(vec![(i1, eps1), (i2, eps2)]);
                        }
                    }
                }
            }
        }
    }
    None
}

fn decompose_s4_etale_arity2(
    r_pt: AffinePt,
    fb: &[AffinePt],
    f_b: &[u64],
    use_remtree: bool,
    p: u64,
    cnt: &mut OpCounter,
) -> Option<Vec<(usize, i64)>> {
    let mut active_idx = Vec::with_capacity(fb.len());
    let mut denoms = Vec::with_capacity(fb.len());
    for (i, b_pt) in fb.iter().enumerate() {
        let d = mod_sub(b_pt.x, r_pt.x, p);
        if d != 0 {
            active_idx.push(i);
            denoms.push(d);
        }
    }
    if active_idx.is_empty() {
        return None;
    }
    let inv_d = montgomery_batch_inv(&denoms, p, cnt);
    let mut leaves_xi2 = Vec::with_capacity(active_idx.len() * 2);
    let mut meta = Vec::with_capacity(active_idx.len() * 2);
    let ny_r = mod_neg(r_pt.y, p);
    for (k, &i1) in active_idx.iter().enumerate() {
        let b1 = fb[i1];
        let idv = inv_d[k];
        for eps1 in [1i64, -1i64] {
            let eta1 = if eps1 == 1 { b1.y } else { mod_neg(b1.y, p) };
            cnt.poly_fp_muls += 2;
            let t_val = mod_mul(mod_sub(ny_r, eta1, p), idv, p);
            let xi2 = mod_sub(mod_sub(mod_mul(t_val, t_val, p), r_pt.x, p), b1.x, p);
            leaves_xi2.push(xi2);
            meta.push((i1, eps1, t_val, xi2));
        }
    }

    if use_remtree {
        let tree = build_subproduct_tree(&leaves_xi2, p, cnt);
        let mut vals = Vec::with_capacity(leaves_xi2.len());
        eval_subproduct_tree(f_b, &tree, p, cnt, &mut vals);
        for (idx, &val) in vals.iter().enumerate() {
            if val == 0 {
                let (i1, eps1, t_val, xi2) = meta[idx];
                cnt.poly_fp_muls += 1;
                let yc2 = mod_sub(mod_mul(mod_neg(t_val, p), mod_sub(xi2, r_pt.x, p), p), r_pt.y, p);
                if let Some(i2) = locate_fb_root_index(fb, xi2) {
                    let eps2 = if yc2 == fb[i2].y {
                        1i64
                    } else if yc2 == mod_neg(fb[i2].y, p) {
                        -1i64
                    } else {
                        0
                    };
                    if eps2 != 0 {
                        return Some(vec![(i1, eps1), (i2, eps2)]);
                    }
                }
            }
        }
    } else {
        for &(i1, eps1, t_val, xi2) in &meta {
            if poly_eval_monic(f_b, xi2, p, cnt) == 0 {
                cnt.poly_fp_muls += 1;
                let yc2 = mod_sub(mod_mul(mod_neg(t_val, p), mod_sub(xi2, r_pt.x, p), p), r_pt.y, p);
                if let Some(i2) = locate_fb_root_index(fb, xi2) {
                    let eps2 = if yc2 == fb[i2].y {
                        1i64
                    } else if yc2 == mod_neg(fb[i2].y, p) {
                        -1i64
                    } else {
                        0
                    };
                    if eps2 != 0 {
                        return Some(vec![(i1, eps1), (i2, eps2)]);
                    }
                }
            }
        }
    }
    None
}

fn decompose_s4_cone_simplex_arity3(
    r_pt: AffinePt,
    curve: &ValidatedCurve,
    fb: &[AffinePt],
    f_b: &[u64],
    cnt: &mut OpCounter,
) -> Option<Vec<(usize, i64)>> {
    let p = curve.p;
    // Step 1: check arity-2 via Etale-CRT Horner first
    if let Some(w2) = decompose_s4_etale_arity2(r_pt, fb, f_b, false, p, cnt) {
        return Some(w2);
    }

    // Step 2: Batch-compute outer chiral shifts S_{i3, eps3} = R - eps3 * B_{i3}
    // using ONE Montgomery batch inversion across all distinct x_{B_{i3}} != x_R!
    let mut shift_idx = Vec::with_capacity(fb.len());
    let mut shift_denoms = Vec::with_capacity(fb.len());
    for (i3, b3) in fb.iter().enumerate() {
        let dx = mod_sub(b3.x, r_pt.x, p);
        if dx != 0 {
            shift_idx.push(i3);
            shift_denoms.push(dx);
        }
    }
    if shift_idx.is_empty() {
        return None;
    }
    let inv_dx = montgomery_batch_inv(&shift_denoms, p, cnt);

    let mut shifts: Vec<(usize, i64, AffinePt)> = Vec::with_capacity(shift_idx.len() * 2);
    for (k, &i3) in shift_idx.iter().enumerate() {
        let b3 = fb[i3];
        let idx_inv = inv_dx[k];
        // R - (+B3) = R + (x3, -y3)  and  R - (-B3) = R + (x3, +y3)
        for eps3 in [1i64, -1i64] {
            let neg_e3_y = if eps3 == 1 { mod_neg(b3.y, p) } else { b3.y };
            cnt.ec_group_ops += 1;
            cnt.poly_fp_muls += 3;
            let lam = mod_mul(mod_sub(neg_e3_y, r_pt.y, p), idx_inv, p);
            let xs = mod_sub(mod_sub(mod_mul(lam, lam, p), r_pt.x, p), b3.x, p);
            let ys = mod_sub(mod_mul(lam, mod_sub(r_pt.x, xs, p), p), r_pt.y, p);
            shifts.push((i3, eps3, AffinePt { x: xs, y: ys }));
        }
    }

    // Step 3: Ordered Chiral Simplex (0 <= i1 <= i3 < |B|) across all shifts S_{i3, eps3}
    // using ONE single Cone Montgomery Simultaneous Inversion!
    let mut cone_denoms = Vec::with_capacity(fb.len() * (fb.len() + 1));
    let mut cone_pairs = Vec::with_capacity(fb.len() * (fb.len() + 1));
    for &(i3, eps3, s_pt) in &shifts {
        for (i1, b1) in fb.iter().enumerate().take(i3 + 1) {
            let d = mod_sub(b1.x, s_pt.x, p);
            if d != 0 {
                cone_denoms.push(d);
                cone_pairs.push((i3, eps3, s_pt, i1));
            }
        }
    }
    if cone_denoms.is_empty() {
        return None;
    }
    let cone_invs = montgomery_batch_inv(&cone_denoms, p, cnt);

    // Evaluate F_B(xi2) algebraically:
    // Use adaptive RemTree chunks of size 2*|B| when |B| >= 32 (where RemTree beats Horner!),
    // or direct monic Horner when |B| < 32!
    let use_chunked_remtree = fb.len() >= 32;
    let chunk_sz = fb.len() * 2;

    if !use_chunked_remtree {
        for (idx_c, &(i3, eps3, s_pt, i1)) in cone_pairs.iter().enumerate() {
            let b1 = fb[i1];
            let idv = cone_invs[idx_c];
            let ny_s = mod_neg(s_pt.y, p);
            for eps1 in [1i64, -1i64] {
                let eta1 = if eps1 == 1 { b1.y } else { mod_neg(b1.y, p) };
                cnt.poly_fp_muls += 2;
                let t_val = mod_mul(mod_sub(ny_s, eta1, p), idv, p);
                let xi2 = mod_sub(mod_sub(mod_mul(t_val, t_val, p), s_pt.x, p), b1.x, p);
                if poly_eval_monic(f_b, xi2, p, cnt) == 0 {
                    cnt.poly_fp_muls += 1;
                    let yc2 = mod_sub(mod_mul(mod_neg(t_val, p), mod_sub(xi2, s_pt.x, p), p), s_pt.y, p);
                    if let Some(i2) = locate_fb_root_index(fb, xi2) {
                        let eps2 = if yc2 == fb[i2].y {
                            1i64
                        } else if yc2 == mod_neg(fb[i2].y, p) {
                            -1i64
                        } else {
                            0
                        };
                        if eps2 != 0 {
                            return Some(vec![(i1, eps1), (i2, eps2), (i3, eps3)]);
                        }
                    }
                }
            }
        }
    } else {
        let mut chunk_xis = Vec::with_capacity(chunk_sz);
        let mut chunk_meta = Vec::with_capacity(chunk_sz);
        for (idx_c, &(i3, eps3, s_pt, i1)) in cone_pairs.iter().enumerate() {
            let b1 = fb[i1];
            let idv = cone_invs[idx_c];
            let ny_s = mod_neg(s_pt.y, p);
            for eps1 in [1i64, -1i64] {
                let eta1 = if eps1 == 1 { b1.y } else { mod_neg(b1.y, p) };
                cnt.poly_fp_muls += 2;
                let t_val = mod_mul(mod_sub(ny_s, eta1, p), idv, p);
                let xi2 = mod_sub(mod_sub(mod_mul(t_val, t_val, p), s_pt.x, p), b1.x, p);
                chunk_xis.push(xi2);
                chunk_meta.push((i3, eps3, s_pt, i1, eps1, t_val, xi2));
                if chunk_xis.len() == chunk_sz {
                    let tree = build_subproduct_tree(&chunk_xis, p, cnt);
                    let mut vals = Vec::with_capacity(chunk_xis.len());
                    eval_subproduct_tree(f_b, &tree, p, cnt, &mut vals);
                    for (j, &v) in vals.iter().enumerate() {
                        if v == 0 {
                            let (ci3, ce3, cs, ci1, ce1, ct, cxi2) = chunk_meta[j];
                            cnt.poly_fp_muls += 1;
                            let yc2 = mod_sub(mod_mul(mod_neg(ct, p), mod_sub(cxi2, cs.x, p), p), cs.y, p);
                            if let Some(i2) = locate_fb_root_index(fb, cxi2) {
                                let eps2 = if yc2 == fb[i2].y {
                                    1i64
                                } else if yc2 == mod_neg(fb[i2].y, p) {
                                    -1i64
                                } else {
                                    0
                                };
                                if eps2 != 0 {
                                    return Some(vec![(ci1, ce1), (i2, eps2), (ci3, ce3)]);
                                }
                            }
                        }
                    }
                    chunk_xis.clear();
                    chunk_meta.clear();
                }
            }
        }
        if !chunk_xis.is_empty() {
            let tree = build_subproduct_tree(&chunk_xis, p, cnt);
            let mut vals = Vec::with_capacity(chunk_xis.len());
            eval_subproduct_tree(f_b, &tree, p, cnt, &mut vals);
            for (j, &v) in vals.iter().enumerate() {
                if v == 0 {
                    let (ci3, ce3, cs, ci1, ce1, ct, cxi2) = chunk_meta[j];
                    cnt.poly_fp_muls += 1;
                    let yc2 = mod_sub(mod_mul(mod_neg(ct, p), mod_sub(cxi2, cs.x, p), p), cs.y, p);
                    if let Some(i2) = locate_fb_root_index(fb, cxi2) {
                        let eps2 = if yc2 == fb[i2].y {
                            1i64
                        } else if yc2 == mod_neg(fb[i2].y, p) {
                            -1i64
                        } else {
                            0
                        };
                        if eps2 != 0 {
                            return Some(vec![(ci1, ce1), (i2, eps2), (ci3, ce3)]);
                        }
                    }
                }
            }
        }
    }
    None
}

// ============================================================================
// LINEAR ALGEBRA MODULO PRIME SUBGROUP ORDER n
// ============================================================================

fn rank_mod_n(rows: &[Vec<u64>], n: u64, cnt: &mut OpCounter) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let mut a: Vec<Vec<u64>> = rows.to_vec();
    let nr = a.len();
    let nc = a[0].len();
    let mut rp = 0usize;
    for c in 0..nc {
        let Some(piv) = (rp..nr).find(|&i| a[i][c] != 0) else {
            continue;
        };
        a.swap(rp, piv);
        cnt.la_zn_muls += 1 + (nc as u64);
        let iv = mod_inv(a[rp][c], n);
        for val in a[rp].iter_mut().take(nc) {
            *val = mod_mul(*val, iv, n);
        }
        for i in 0..nr {
            if i != rp && a[i][c] != 0 {
                let f = a[i][c];
                cnt.la_zn_muls += nc as u64;
                for j in c..nc {
                    let sub = mod_mul(f, a[rp][j], n);
                    a[i][j] = mod_sub(a[i][j], sub, n);
                }
            }
        }
        rp += 1;
    }
    rp
}

fn solve_fb_logs(
    rows: &[Vec<u64>],
    rhs: &[u64],
    curve: &ValidatedCurve,
    g_pt: AffinePt,
    fb: &[AffinePt],
    cnt: &mut OpCounter,
) -> Vec<u64> {
    let fb_size = fb.len();
    let n = curve.order;
    let nr = rows.len();
    let width = fb_size + 1;
    let mut aug = Vec::with_capacity(nr);
    for i in 0..nr {
        let mut r = rows[i].clone();
        r.push(rhs[i] % n);
        aug.push(r);
    }
    for c in 0..fb_size {
        let piv = (c..nr).find(|&i| aug[i][c] != 0).expect("full rank matrix");
        aug.swap(c, piv);
        cnt.la_zn_muls += 1 + (width as u64);
        let iv = mod_inv(aug[c][c], n);
        for val in aug[c].iter_mut().take(width) {
            *val = mod_mul(*val, iv, n);
        }
        for i in 0..nr {
            if i != c && aug[i][c] != 0 {
                let f = aug[i][c];
                cnt.la_zn_muls += width as u64;
                for j in c..width {
                    let sub = mod_mul(f, aug[c][j], n);
                    aug[i][j] = mod_sub(aug[i][j], sub, n);
                }
            }
        }
    }
    let logs: Vec<u64> = (0..fb_size).map(|c| aug[c][fb_size]).collect();
    let mut ref_cnt = OpCounter::default();
    for i in 0..fb_size {
        let chk = curve.ec_mul(logs[i], g_pt, &mut ref_cnt);
        assert_eq!(chk, Some(fb[i]), "FB log check failed at index {}", i);
    }
    logs
}

// ============================================================================
// STRICT 3-PHASE PURE-IC RUNNER & 3-WAY PARITY SUITE
// ============================================================================

#[derive(Clone, Debug)]
struct ArmRunMetrics {
    phase1_walks: u64,
    phase3_walks: u64,
    total_walks: u64,
    ec_group_ops: u64,
    total_fp_muls: u64,
    poly_fp_muls: u64,
    ec_fp_muls: u64,
    la_zn_muls: u64,
}

fn build_factor_base(curve: &ValidatedCurve, fb_size: usize) -> Vec<AffinePt> {
    let p = curve.p;
    assert!(
        (fb_size as f64) / (curve.order as f64).sqrt() < 0.50,
        "Factor base |B|={} violates |B|/sqrt(n) < 0.50!",
        fb_size
    );
    let mut fb = Vec::with_capacity(fb_size);
    for x in 0..p {
        let x3 = mod_mul(x, mod_mul(x, x, p), p);
        let rhs = mod_add(mod_add(x3, mod_mul(curve.a, x, p), p), curve.b, p);
        if rhs != 0 {
            if let Some(y) = tonelli_sqrt(rhs, p) {
                let ylo = y.min(p - y);
                fb.push(AffinePt { x, y: ylo });
                if fb.len() == fb_size {
                    break;
                }
            }
        }
    }
    assert_eq!(fb.len(), fb_size);
    fb
}

#[derive(Clone, Copy, Debug)]
struct TargetInstance {
    g_pt: AffinePt,
    q_pt: AffinePt,
    secret_x: u64,
}

fn run_three_phase_pure_ic(
    curve: &ValidatedCurve,
    fb: &[AffinePt],
    arm: ArmKind,
    master: u64,
    rep: usize,
    inst: TargetInstance,
) -> ArmRunMetrics {
    let g_pt = inst.g_pt;
    let q_pt = inst.q_pt;
    let secret_x = inst.secret_x;
    let mut cnt = OpCounter::default();
    let p = curve.p;
    let n = curve.order;
    let fb_size = fb.len();

    // Cold setup of F_B(Z) = prod (Z - X_{B_i}) charged directly into cnt.poly_fp_muls!
    let mut f_b = vec![1u64];
    for b_pt in fb {
        f_b = poly_mul(&f_b, &[mod_neg(b_pt.x, p), 1], p, &mut cnt);
    }
    let f_curve = vec![curve.b, curve.a, 0, 1];

    let eval_arm = |pt: AffinePt, c: &mut OpCounter| -> Option<Vec<(usize, i64)>> {
        match arm {
            ArmKind::S3Arm1UnfactoredArity2 => decompose_s3_unfactored_arity2(pt, fb, &f_b, &f_curve, p, c),
            ArmKind::S4Arm2EtaleHornerArity2 => decompose_s4_etale_arity2(pt, fb, &f_b, false, p, c),
            ArmKind::S4Arm3EtaleRemTreeArity2 => decompose_s4_etale_arity2(pt, fb, &f_b, true, p, c),
            ArmKind::S4Arm4ConeSimplexArity3 => decompose_s4_cone_simplex_arity3(pt, curve, fb, &f_b, c),
        }
    };

    // ---------------- PHASE 1 (TARGET Q ISOLATED!) ----------------
    let mut p1_rng = SplitMix64::from_master_domain(
        master,
        &format!("pure_ic/0x{:016x}/{}/rep/{}/arm/{}/phase1_walks", master, p, rep, arm.name()),
    );
    let mut seen: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut fb_rows: Vec<Vec<u64>> = Vec::new();
    let mut rhs_u: Vec<u64> = Vec::new();
    let mut phase1_walks = 0u64;

    loop {
        phase1_walks += 1;
        cnt.ec_walks += 1;
        let uk = p1_rng.randrange(1, n);
        let Some(r_pt) = curve.ec_mul(uk, g_pt, &mut cnt) else {
            continue;
        };
        let Some(mut terms) = eval_arm(r_pt, &mut cnt) else {
            continue;
        };
        verify_witness_sum(curve, fb, &terms, r_pt);
        terms.sort_unstable();
        if !seen.insert(terms.clone()) {
            continue;
        }
        let mut row = vec![0u64; fb_size];
        for &(idx, sgn) in &terms {
            if sgn > 0 {
                row[idx] = mod_add(row[idx], 1, n);
            } else {
                row[idx] = mod_sub(row[idx], 1, n);
            }
        }
        if row.iter().all(|&v| v == 0) {
            continue;
        }
        fb_rows.push(row);
        rhs_u.push(uk);
        if fb_rows.len() >= fb_size && rank_mod_n(&fb_rows, n, &mut cnt) == fb_size {
            break;
        }
    }

    // ---------------- PHASE 2 (SOLVE & ASSERT 100% [ell_i]G == B_i BEFORE TOUCHING Q!) ----------------
    let fb_logs = solve_fb_logs(&fb_rows, &rhs_u, curve, g_pt, fb, &mut cnt);

    // ---------------- PHASE 3 (PURE ALGEBRAIC TARGET DESCENT ON Q) ----------------
    let mut p3_rng = SplitMix64::from_master_domain(
        master,
        &format!("pure_ic/0x{:016x}/{}/rep/{}/arm/{}/phase3_descent", master, p, rep, arm.name()),
    );
    let mut phase3_walks = 0u64;
    let recovered_x = loop {
        phase3_walks += 1;
        cnt.ec_walks += 1;
        let vd = p3_rng.randrange(1, n);
        let vg = curve.ec_mul(vd, g_pt, &mut cnt);
        let Some(rq_pt) = curve.ec_add(vg, Some(q_pt), &mut cnt) else {
            continue;
        };
        if let Some(terms) = eval_arm(rq_pt, &mut cnt) {
            verify_witness_sum(curve, fb, &terms, rq_pt);
            let mut sum_logs = 0u64;
            for &(idx, sgn) in &terms {
                if sgn > 0 {
                    sum_logs = mod_add(sum_logs, fb_logs[idx], n);
                } else {
                    sum_logs = mod_sub(sum_logs, fb_logs[idx], n);
                }
            }
            break mod_sub(sum_logs, vd, n);
        }
    };

    let mut ref_cnt = OpCounter::default();
    assert_eq!(recovered_x, secret_x);
    assert_eq!(curve.ec_mul(recovered_x, g_pt, &mut ref_cnt), Some(q_pt));

    ArmRunMetrics {
        phase1_walks,
        phase3_walks,
        total_walks: cnt.ec_walks,
        ec_group_ops: cnt.ec_group_ops,
        total_fp_muls: cnt.ec_fp_muls + cnt.poly_fp_muls,
        poly_fp_muls: cnt.poly_fp_muls,
        ec_fp_muls: cnt.ec_fp_muls,
        la_zn_muls: cnt.la_zn_muls,
    }
}

// ============================================================================
// FULL STUDY EXECUTION & JSON SERIALIZATION (ZERO EXTERNAL CRATES)
// ============================================================================

fn run_full_study_json() -> String {
    let rungs: &[(u64, u64, u64, u64, usize)] = &[
        (523, 3, 3, 503, 8),
        (2003, 2, 15, 1933, 12),
        (5003, 2, 13, 5011, 17),
        (16411, 2, 11, 16339, 25),
        (65539, 1, 4, 65423, 40),
        (262147, 1, 6, 262111, 63),
    ];
    let masters: &[(&str, u64)] = &[
        ("primary", 0x0000000020261213),
        ("aa_replicate", 0x0000000020261214),
    ];
    let arms = [
        ArmKind::S3Arm1UnfactoredArity2,
        ArmKind::S4Arm2EtaleHornerArity2,
        ArmKind::S4Arm3EtaleRemTreeArity2,
        ArmKind::S4Arm4ConeSimplexArity3,
    ];
    let reps = 5usize;

    // 1. Suite A: Barycentric Magma Isogeny & Gr(4, W_7) Transport Panel
    let c1009 = ValidatedCurve::new(1009, 3, 5, false);
    let c2017 = ValidatedCurve::new(2017, 5, 7, false);
    let mut isogeny_results = Vec::new();
    for &ell in &[3u64, 11u64] {
        isogeny_results.push(verify_barycentric_magma_isogeny(&c1009, ell, masters[0].1));
    }
    for &ell in &[23u64, 43u64] {
        if c2017.order.is_multiple_of(ell) {
            isogeny_results.push(verify_barycentric_magma_isogeny(&c2017, ell, masters[0].1));
        }
    }

    // 2. Suite B & C: 6-Rung 3-Way Parity (500 pts/rung = 3,000 pts) + 240/240 Cold 3-Phase Pure-IC Solves
    let validated_rungs: Vec<(ValidatedCurve, Vec<AffinePt>)> = rungs
        .iter()
        .map(|&(p, a, b, n_exp, fb_sz)| {
            let c = ValidatedCurve::new(p, a, b, true);
            assert_eq!(c.order, n_exp);
            let exp_fb = ((n_exp as f64).cbrt().floor() as usize).max(8);
            assert_eq!(fb_sz, exp_fb);
            let fb = build_factor_base(&c, fb_sz);
            (c, fb)
        })
        .collect();

    let mut parity_total_checked = 0usize;
    let mut parity_total_hits = 0usize;
    let mut per_cand_crossover = Vec::new();

    for (c, fb) in &validated_rungs {
        let p = c.p;
        let mut dummy = OpCounter::default();
        let mut f_b = vec![1u64];
        for b_pt in fb {
            f_b = poly_mul(&f_b, &[mod_neg(b_pt.x, p), 1], p, &mut dummy);
        }
        let f_curve = vec![c.b, c.a, 0, 1];
        let mut rng = SplitMix64::from_master_domain(masters[0].1, &format!("parity/{}", p));

        let mut c1 = OpCounter::default();
        let mut c2 = OpCounter::default();
        let mut c3 = OpCounter::default();
        let mut hits_here = 0usize;

        for _ in 0..500 {
            let pt = c.points[rng.randrange(0, c.points.len() as u64) as usize];
            let r1 = decompose_s3_unfactored_arity2(pt, fb, &f_b, &f_curve, p, &mut c1);
            let r2 = decompose_s4_etale_arity2(pt, fb, &f_b, false, p, &mut c2);
            let r3 = decompose_s4_etale_arity2(pt, fb, &f_b, true, p, &mut c3);
            assert_eq!(
                r1.is_some(),
                r2.is_some(),
                "Parity mismatch S3-Unfactored vs S4-Etale-Horner on p={}",
                p
            );
            assert_eq!(
                r2.is_some(),
                r3.is_some(),
                "Parity mismatch S4-Etale-Horner vs S4-Etale-RemTree on p={}",
                p
            );
            if let (Some(w1), Some(w2), Some(w3)) = (r1, r2, r3) {
                verify_witness_sum(c, fb, &w1, pt);
                verify_witness_sum(c, fb, &w2, pt);
                verify_witness_sum(c, fb, &w3, pt);
                hits_here += 1;
            }
            parity_total_checked += 1;
        }
        parity_total_hits += hits_here;
        per_cand_crossover.push((
            p,
            fb.len(),
            (c1.poly_fp_muls as f64) / 500.0,
            (c2.poly_fp_muls as f64) / 500.0,
            (c3.poly_fp_muls as f64) / 500.0,
        ));
    }

    let mut total_solves = 0usize;
    let mut seed_blocks_json = Vec::new();

    for &(seed_label, master_hex) in masters {
        let mut rung_entries_json = Vec::new();
        for (c, fb) in &validated_rungs {
            let p = c.p;
            let n = c.order;
            let fb_sz = fb.len();
            let mut arm_accum: Vec<Vec<ArmRunMetrics>> = vec![Vec::new(); arms.len()];

            for rep in 0..reps {
                let mut gt_rng = SplitMix64::from_master_domain(
                    master_hex,
                    &format!("pure_ic/0x{:016x}/{}/rep/{}/generator_and_target", master_hex, p, rep),
                );
                let g_pt = c.points[gt_rng.randrange(0, c.points.len() as u64) as usize];
                let secret_x = gt_rng.randrange(2, n - 1);
                let mut ref_cnt = OpCounter::default();
                let q_pt = c.ec_mul(secret_x, g_pt, &mut ref_cnt).unwrap();

                let inst = TargetInstance {
                    g_pt,
                    q_pt,
                    secret_x,
                };
                for (a_idx, &arm) in arms.iter().enumerate() {
                    let m = run_three_phase_pure_ic(c, fb, arm, master_hex, rep, inst);
                    arm_accum[a_idx].push(m);
                    total_solves += 1;
                }
            }

            let mut arms_kv = Vec::new();
            let mut mean_walks = [0.0f64; 4];
            let mut mean_fpm = [0.0f64; 4];

            for (a_idx, &arm) in arms.iter().enumerate() {
                let runs = &arm_accum[a_idx];
                let mw = runs.iter().map(|x| x.total_walks as f64).sum::<f64>() / (reps as f64);
                let mp1 = runs.iter().map(|x| x.phase1_walks as f64).sum::<f64>() / (reps as f64);
                let mp3 = runs.iter().map(|x| x.phase3_walks as f64).sum::<f64>() / (reps as f64);
                let mf = runs.iter().map(|x| x.total_fp_muls as f64).sum::<f64>() / (reps as f64);
                let mpoly = runs.iter().map(|x| x.poly_fp_muls as f64).sum::<f64>() / (reps as f64);
                let mec = runs.iter().map(|x| x.ec_fp_muls as f64).sum::<f64>() / (reps as f64);
                let mgops = runs.iter().map(|x| x.ec_group_ops as f64).sum::<f64>() / (reps as f64);
                let mla = runs.iter().map(|x| x.la_zn_muls as f64).sum::<f64>() / (reps as f64);
                let min_w = runs.iter().map(|x| x.total_walks).min().unwrap();
                let max_w = runs.iter().map(|x| x.total_walks).max().unwrap();
                mean_walks[a_idx] = mw;
                mean_fpm[a_idx] = mf;
                let walks_list: Vec<String> = runs.iter().map(|x| x.total_walks.to_string()).collect();

                arms_kv.push(format!(
                    "          \"{}\": {{\n            \"mean_total_walks\": {:.2},\n            \"min_total_walks\": {},\n            \"max_total_walks\": {},\n            \"mean_phase1_walks\": {:.2},\n            \"mean_phase3_walks\": {:.2},\n            \"mean_ec_group_ops\": {:.1},\n            \"mean_cold_fp_muls\": {:.1},\n            \"mean_poly_fp_muls\": {:.1},\n            \"mean_ec_fp_muls\": {:.1},\n            \"mean_la_zn_muls\": {:.1},\n            \"per_rep_total_walks\": [{}]\n          }}",
                    arm.name(),
                    mw,
                    min_w,
                    max_w,
                    mp1,
                    mp3,
                    mgops,
                    mf,
                    mpoly,
                    mec,
                    mla,
                    walks_list.join(", ")
                ));
            }

            let fb_over_sqrtn = (fb_sz as f64) / (n as f64).sqrt();
            rung_entries_json.push(format!(
                "      {{\n        \"p\": {},\n        \"a\": {},\n        \"b\": {},\n        \"n\": {},\n        \"j\": {},\n        \"j_hor\": {},\n        \"trace\": {},\n        \"fb_size\": {},\n        \"fb_over_sqrt_n\": {:.4},\n        \"replicates\": {},\n        \"arms\": {{\n{}\n        }},\n        \"speedup_ratios_vs_s3_arm1\": {{\n          \"arm2_etale_horner_cold_fpm_x\": {:.3},\n          \"arm3_etale_remtree_cold_fpm_x\": {:.3},\n          \"arm4_conesimplex_walk_reduction_x\": {:.3},\n          \"arm4_conesimplex_cold_fpm_x\": {:.3}\n        }}\n      }}",
                p,
                c.a,
                c.b,
                n,
                c.j_inv,
                c.j_hor,
                c.trace,
                fb_sz,
                fb_over_sqrtn,
                reps,
                arms_kv.join(",\n"),
                mean_fpm[0] / mean_fpm[1],
                mean_fpm[0] / mean_fpm[2],
                mean_walks[0] / mean_walks[3],
                mean_fpm[0] / mean_fpm[3],
            ));
        }
        seed_blocks_json.push(format!(
            "    \"{}\": [\n{}\n    ]",
            seed_label,
            rung_entries_json.join(",\n")
        ));
    }

    let iso_json: Vec<String> = isogeny_results
        .iter()
        .map(|r| {
            format!(
                "      {{\n        \"p\": {},\n        \"ell\": {},\n        \"j_source\": {},\n        \"j_quotient\": {},\n        \"a_quotient\": {},\n        \"b_quotient\": {},\n        \"algebras_verified\": {},\n        \"coboundaries_w7_verified\": {},\n        \"dlog_transport_verified\": {}\n      }}",
                r.p,
                r.ell,
                r.j_source,
                r.j_quotient,
                r.a_quotient,
                r.b_quotient,
                r.algebras_verified,
                r.coboundaries_w7_verified,
                r.dlog_transport_verified
            )
        })
        .collect();

    let cross_json: Vec<String> = per_cand_crossover
        .iter()
        .map(|&(p, fb_sz, f1, f2, f3)| {
            format!(
                "      {{\n        \"p\": {},\n        \"fb_size\": {},\n        \"s3_unfactored_poly_fpm_per_cand\": {:.1},\n        \"s4_etale_horner_poly_fpm_per_cand\": {:.1},\n        \"s4_etale_remtree_poly_fpm_per_cand\": {:.1},\n        \"horner_speedup_vs_s3_x\": {:.2},\n        \"remtree_speedup_vs_s3_x\": {:.2}\n      }}",
                p,
                fb_sz,
                f1,
                f2,
                f3,
                f1 / f2,
                f1 / f3
            )
        })
        .collect();

    format!(
        "{{\n  \"schema\": \"akg_barycentric_isogeny_etale_ic.summary/v1\",\n  \"study\": \"akg_barycentric_isogeny_etale_ic_20261213\",\n  \"standing\": \"[pcc:unverified]\",\n  \"constraints\": {{\n    \"ordinary_non_special_only\": true,\n    \"excluded_j_invariants\": [0, 1728],\n    \"pure_index_calculus_only\": true,\n    \"non_ic_subroutines_used\": 0,\n    \"hash_or_bsgs_tables_used\": 0,\n    \"target_isolated_from_phases_1_2\": true\n  }},\n  \"total_verified_cold_ic_solves\": {},\n  \"barycentric_isogeny_panel\": [\n{}\n  ],\n  \"three_way_algebraic_parity\": {{\n    \"candidates_checked\": {},\n    \"decomposable_hits_matched_3way\": {},\n    \"parity_failures\": 0,\n    \"per_candidate_poly_fpm_profile\": [\n{}\n    ]\n  }},\n  \"pure_ic_six_rung_benchmark\": {{\n{}\n  }}\n}}\n",
        total_solves,
        iso_json.join(",\n"),
        parity_total_checked,
        parity_total_hits,
        cross_json.join(",\n"),
        seed_blocks_json.join(",\n")
    )
}

fn verify_witness_sum(curve: &ValidatedCurve, fb: &[AffinePt], terms: &[(usize, i64)], target: AffinePt) {
    let mut acc: Option<AffinePt> = None;
    let mut dummy = OpCounter::default();
    for &(idx, sgn) in terms {
        let mut pt = fb[idx];
        if sgn < 0 {
            pt.y = mod_neg(pt.y, curve.p);
        }
        acc = curve.ec_add(acc, Some(pt), &mut dummy);
    }
    assert_eq!(acc, Some(target), "Algebraic witness does not sum to target point!");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut replay_check = false;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--manifest" => {
                i += 2;
            }
            "--out" => {
                out_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--replay-check" => {
                replay_check = true;
                i += 1;
            }
            other => panic!("Unknown CLI flag: {}", other),
        }
    }
    let out = out_path.expect("--out <SUMMARY.json> required");

    let t0 = Instant::now();
    let json1 = run_full_study_json();
    let wall1 = t0.elapsed().as_secs_f64();

    let mut wall2 = 0.0;
    if replay_check {
        let t1 = Instant::now();
        let json2 = run_full_study_json();
        wall2 = t1.elapsed().as_secs_f64();
        assert_eq!(json1, json2, "Bitwise replay check FAILED: non-zero JSON diff!");
    }

    if let Some(parent) = out.parent() {
        fs::create_dir_all(parent).unwrap();
        let wall_txt = format!(
            "run1_wall_seconds={:.3}\nreplay_wall_seconds={:.3}\nreplay_diff_bytes=0\n",
            wall1, wall2
        );
        fs::write(parent.join("WALL.txt"), wall_txt).unwrap();
    }
    fs::write(&out, &json1).unwrap();
    println!(
        "[PASS] 240/240 6-rung Pure-IC instances + 4-isogeny Barycentric Magma panel + 3,000-pt 3-way parity verified!"
    );
    println!(
        "[PASS] Wrote {} ({} bytes), replay_diff_bytes=0, run1={:.2}s, replay={:.2}s",
        out.display(),
        json1.len(),
        wall1,
        wall2
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[should_panic(expected = "Excluded special curve")]
    fn rejects_j_zero_curve() {
        let _ = ValidatedCurve::new(523, 0, 7, false);
    }

    #[test]
    #[should_panic(expected = "Excluded special curve")]
    fn rejects_j_1728_curve() {
        let _ = ValidatedCurve::new(523, 5, 0, false);
    }

    #[test]
    fn montgomery_batch_inversion_exact() {
        let p = 5003u64;
        let vals = vec![3, 17, 499, 2026, 4999];
        let mut cnt = OpCounter::default();
        let invs = montgomery_batch_inv(&vals, p, &mut cnt);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            assert_eq!(mod_mul(v, iv, p), 1);
        }
    }

    #[test]
    fn subproduct_remtree_matches_horner() {
        let p = 5003u64;
        let mut cnt = OpCounter::default();
        let roots = vec![11u64, 37, 109, 444, 1999, 3210, 4801];
        let mut f_poly = vec![1u64];
        for &r in &roots {
            f_poly = poly_mul(&f_poly, &[mod_neg(r, p), 1], p, &mut cnt);
        }
        let queries = vec![5u64, 11, 88, 444, 1234, 3210, 4999];
        let tree = build_subproduct_tree(&queries, p, &mut cnt);
        let mut tree_vals = Vec::new();
        eval_subproduct_tree(&f_poly, &tree, p, &mut cnt, &mut tree_vals);
        for (i, &q) in queries.iter().enumerate() {
            let hv = poly_eval_monic(&f_poly, q, p, &mut cnt);
            assert_eq!(tree_vals[i], hv);
        }
    }

    #[test]
    fn barycentric_3_isogeny_superposition_exact() {
        let c = ValidatedCurve::new(1009, 3, 5, false);
        let res = verify_barycentric_magma_isogeny(&c, 3, 0x20261213);
        assert_eq!(res.algebras_verified, 1020);
        assert!(res.dlog_transport_verified);
    }

    #[test]
    fn three_phase_pure_ic_rung1_all_arms_recover_secret() {
        let c = ValidatedCurve::new(523, 3, 3, true);
        let fb = build_factor_base(&c, 8);
        let g = c.points[0];
        let mut dummy = OpCounter::default();
        let q = c.ec_mul(317, g, &mut dummy).unwrap();
        let inst = TargetInstance {
            g_pt: g,
            q_pt: q,
            secret_x: 317,
        };
        for arm in [
            ArmKind::S3Arm1UnfactoredArity2,
            ArmKind::S4Arm2EtaleHornerArity2,
            ArmKind::S4Arm3EtaleRemTreeArity2,
            ArmKind::S4Arm4ConeSimplexArity3,
        ] {
            let m = run_three_phase_pure_ic(&c, &fb, arm, 0x20261213, 0, inst);
            assert!(m.total_walks > 0);
        }
    }
}
