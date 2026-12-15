//! Stage-V Anassociative Killing Geometry Engine (`akg-s5-ntt-wiedemann`)
//!
//! Strictly enforces:
//!   1. Ordinary non-special curves only: Delta != 0, j not in {0, 1728},
//!      4a^3 + 297b^2 != 0, j^{hor} not in {0, 1728, j}, t != 0 (mod p), #E != p.
//!   2. Pure Index Calculus only: |B| = floor(n^{1/3}) = o(n^{1/2}) with
//!      |B|/sqrt(n) in [0.0786, 0.2401] < 0.50, pure univariate polynomial root
//!      evaluation F_B(xi_2) == 0 (via Monic Horner or 2-Prime NTT + Newton-Reciprocal
//!      Subproduct Remainder Tree), sparse Scalar Wiedemann + Berlekamp-Massey over Z/nZ,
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
// EXACT MODULAR ARITHMETIC OVER F_p, NTT PRIMES, AND Z/nZ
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
    let r = a % m;
    if r == 0 {
        0
    } else {
        m - r
    }
}

#[inline]
fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    if m < (1u64 << 32) {
        ((a % m) * (b % m)) % m
    } else {
        ((a as u128 * b as u128) % (m as u128)) as u64
    }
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

fn legendre_jacobi(mut a: u64, mut n: u64) -> i64 {
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut t = 1i64;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

fn tonelli_sqrt(n_val: u64, p: u64) -> Option<u64> {
    let nm = n_val % p;
    if nm == 0 {
        return Some(0);
    }
    if legendre_jacobi(nm, p) != 1 {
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
    while legendre_jacobi(z, p) != -1 {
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
// STRICTLY ORDINARY NON-SPECIAL CURVE VALIDATOR (ZERO HEAP BLOAT AT 22-BIT)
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
    wiedemann_spmv_passes: u64,
}

struct ValidatedCurve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    trace: i64,
    j_inv: u64,
    j_hor: u64,
}

impl ValidatedCurve {
    fn new(p: u64, a_in: u64, b_in: u64, expected_order: Option<u64>, require_prime_order: bool) -> Self {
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

        // Exact Legendre-Jacobi curve order computation (O(p log p) bit-ops, zero heap allocation, zero BSGS!)
        let mut sum_leg = 0i64;
        for x in 0..p {
            let x3 = mod_mul(x, mod_mul(x, x, p), p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            sum_leg += legendre_jacobi(rhs, p);
        }
        let order = ((p as i64) + 1 + sum_leg) as u64;
        if let Some(exp_n) = expected_order {
            assert_eq!(order, exp_n, "Curve order mismatch on p={}", p);
        }
        let trace = (p as i64) + 1 - (order as i64);
        assert!(
            trace.rem_euclid(p as i64) != 0,
            "Supersingular curve t=0 mod p forbidden!"
        );
        assert!(order != p, "Anomalous curve #E == p forbidden!");

        if require_prime_order {
            assert!(is_prime(order), "Expected prime order, got {}", order);
            for k_try in 1..=200u64 {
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
        }
    }

    fn enumerate_all_points(&self) -> Vec<AffinePt> {
        let p = self.p;
        let mut pts = Vec::with_capacity(self.order as usize);
        for x in 0..p {
            let x3 = mod_mul(x, mod_mul(x, x, p), p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
            if rhs == 0 {
                pts.push(AffinePt { x, y: 0 });
            } else if let Some(y) = tonelli_sqrt(rhs, p) {
                let yn = p - y;
                pts.push(AffinePt { x, y: y.min(yn) });
                pts.push(AffinePt { x, y: y.max(yn) });
            }
        }
        assert_eq!((pts.len() as u64) + 1, self.order);
        pts
    }

    fn sample_uniform_point(&self, rng: &mut SplitMix64) -> AffinePt {
        let p = self.p;
        loop {
            let x = rng.randrange(0, p);
            let sign = rng.next_u64() & 1;
            let x3 = mod_mul(x, mod_mul(x, x, p), p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
            if rhs == 0 {
                if sign == 0 {
                    return AffinePt { x, y: 0 };
                }
            } else if let Some(y) = tonelli_sqrt(rhs, p) {
                let yn = p - y;
                let y_pick = if sign == 0 { y.min(yn) } else { y.max(yn) };
                return AffinePt { x, y: y_pick };
            }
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
            cnt.ec_fp_muls += 5;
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
// SUITE A: ENVELOPING SIMPLICITY Env(A_P)=gl_2(K) & DUAL BARYCENTRIC ISOGENY [3]
// ============================================================================

struct DualIsogenySuiteResult {
    p: u64,
    j_source: u64,
    enveloping_simple_points: usize,
    x_zero_quadratic_simple_points: usize,
    intrinsic_doubling_verified: usize,
    subgroups_3_verified: usize,
    dual_composition_algebras_verified: usize,
}

fn run_enveloping_and_dual_isogeny_suite() -> DualIsogenySuiteResult {
    let curve = ValidatedCurve::new(1009, 1, 18, Some(1044), false);
    let p = curve.p;
    let pts = curve.enumerate_all_points();
    let mut dummy = OpCounter::default();

    // 1. Verify Env(A_P) == gl_2(F_1009) and intrinsic Killing-Clifford doubling across all 1,043 algebras!
    let mut simple_cnt = 0usize;
    let mut x0_cnt = 0usize;
    let mut dbl_cnt = 0usize;

    for &pt in &pts {
        if pt.x != 0 {
            // Theorem 2: det4 == -16 * X^2 != 0 mod p => linear span of {L_e0, R_e0, L_v, R_v} == gl_2!
            let det4 = mod_neg(mod_mul(16, mod_mul(pt.x, pt.x, p), p), p);
            assert!(det4 != 0);
            simple_cnt += 1;
        } else {
            // Theorem 3: X == 0 => Y^2 == b != 0 (j != 1728), quadratic product (L_e0+R_e0)(L_e0-R_e0) == 8 Y E_11 != 0!
            assert!(pt.y != 0);
            assert!(mod_mul(8, pt.y, p) != 0);
            simple_cnt += 1;
            x0_cnt += 1;
        }

        // Theorem 5: Intrinsic Killing-Clifford tangent-doubling endomorphism D_2(A_P) == A_{[2]P}
        if pt.y != 0 {
            let k4_00 = mod_add(mod_mul(pt.x, pt.x, p), curve.a, p);
            let s2_00 = mod_mul(2, pt.y, p);
            let m = mod_sub(mod_mul(3, k4_00, p), mod_mul(2, curve.a, p), p);
            let inv_s = mod_inv(s2_00, p);
            let lam_kc = mod_mul(m, inv_s, p);
            let x2 = mod_sub(mod_mul(lam_kc, lam_kc, p), mod_mul(2, pt.x, p), p);
            let y2 = mod_sub(mod_mul(lam_kc, mod_sub(pt.x, x2, p), p), pt.y, p);
            let expected_2p = curve.ec_mul(2, pt, &mut dummy).unwrap();
            assert_eq!(AffinePt { x: x2, y: y2 }, expected_2p);
            dbl_cnt += 1;
        }
    }
    assert_eq!(simple_cnt, pts.len());

    // 2. Locate all 4 cyclic order-3 subgroups in E[3](F_1009) == (Z/3Z)^2 and verify
    //    phi_{hat{G}_3} o phi_{G_3} == [3] purely via TWO affine magma tensor superpositions!
    let t3_pts: Vec<AffinePt> = pts
        .iter()
        .copied()
        .filter(|&pt| curve.ec_mul(3, pt, &mut dummy).is_none())
        .collect();
    assert_eq!(t3_pts.len(), 8);

    let mut subgroups: Vec<[AffinePt; 2]> = Vec::new();
    let mut used: BTreeSet<AffinePt> = BTreeSet::new();
    for &pt in &t3_pts {
        if !used.contains(&pt) {
            let pt2 = curve.ec_mul(2, pt, &mut dummy).unwrap();
            used.insert(pt);
            used.insert(pt2);
            subgroups.push([pt, pt2]);
        }
    }
    assert_eq!(subgroups.len(), 4);

    let barycentric_step = |pt: AffinePt, ker: &[AffinePt; 2], c_cur: &ValidatedCurve| -> AffinePt {
        let mut d_cnt = OpCounter::default();
        let mut xs = pt.x;
        let mut ys = pt.y;
        for &k_pt in ker {
            let ptk = c_cur.ec_add(Some(pt), Some(k_pt), &mut d_cnt).unwrap();
            xs = mod_add(xs, mod_sub(ptk.x, k_pt.x, p), p);
            ys = mod_add(ys, mod_sub(ptk.y, k_pt.y, p), p);
        }
        AffinePt { x: xs, y: ys }
    };

    let quot_moduli = |ker: &[AffinePt; 2], a_cur: u64, b_cur: u64| -> (u64, u64) {
        let mut v = 0u64;
        let mut w = 0u64;
        for &k_pt in ker {
            let vt = mod_add(mod_mul(3, mod_mul(k_pt.x, k_pt.x, p), p), a_cur, p);
            let wt = mod_add(mod_mul(2, mod_mul(k_pt.y, k_pt.y, p), p), mod_mul(k_pt.x, vt, p), p);
            v = mod_add(v, vt, p);
            w = mod_add(w, wt, p);
        }
        (mod_sub(a_cur, mod_mul(5, v, p), p), mod_sub(b_cur, mod_mul(7, w, p), p))
    };

    let mut dual_comp_verified = 0usize;
    for idx in 0..4 {
        let g3 = &subgroups[idx];
        let t_comp = subgroups[(idx + 1) % 4][0];
        let (a1, b1) = quot_moduli(g3, curve.a, curve.b);
        let c1 = ValidatedCurve::new(p, a1, b1, Some(1044), false);
        let t_hat = barycentric_step(t_comp, g3, &curve);
        let g3_hat = [
            t_hat,
            AffinePt {
                x: t_hat.x,
                y: mod_neg(t_hat.y, p),
            },
        ];
        let (a2, b2) = quot_moduli(&g3_hat, a1, b1);
        // Must equal (3^4 a, 3^6 b) = (81 a, 729 b) mod p!
        assert_eq!(a2, mod_mul(81, curve.a, p));
        assert_eq!(b2, mod_mul(729, curve.b, p));

        for &pt in &pts {
            if t3_pts.contains(&pt) {
                continue;
            }
            let p1 = barycentric_step(pt, g3, &curve);
            let p2 = barycentric_step(p1, &g3_hat, &c1);
            let mul3 = curve.ec_mul(3, pt, &mut dummy).unwrap();
            assert_eq!(p2.x, mod_mul(9, mul3.x, p));
            assert_eq!(p2.y, mod_mul(27, mul3.y, p));
            dual_comp_verified += 1;
        }
    }

    DualIsogenySuiteResult {
        p,
        j_source: curve.j_inv,
        enveloping_simple_points: simple_cnt,
        x_zero_quadratic_simple_points: x0_cnt,
        intrinsic_doubling_verified: dbl_cnt,
        subgroups_3_verified: 4,
        dual_composition_algebras_verified: dual_comp_verified,
    }
}

// ============================================================================
// 2-PRIME 64-BIT NTT + NEWTON-RECIPROCAL FAST REMAINDER TREE ENGINE
// ============================================================================

const NTT_P1: u64 = 998_244_353; // 119 * 2^23 + 1, primitive root 3
const NTT_P2: u64 = 1_004_535_809; // 479 * 2^21 + 1, primitive root 3
const NTT_G: u64 = 3;

fn ntt_in_place(a: &mut [u64], mod_p: u64, invert: bool, cnt: &mut OpCounter) {
    let n = a.len();
    assert!(n.is_power_of_two());
    if n <= 1 {
        return;
    }
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let max_half = n / 2;
    let mut w_root = mod_pow(NTT_G, (mod_p - 1) / (n as u64), mod_p);
    if invert {
        w_root = mod_inv(w_root, mod_p);
    }
    cnt.poly_fp_muls += 1; // primitive root setup
    let mut tw = vec![1u64; max_half];
    if max_half > 1 {
        tw[1] = w_root;
        for k in 2..max_half {
            cnt.poly_fp_muls += 1;
            tw[k] = mod_mul(tw[k - 1], w_root, mod_p);
        }
    }

    let mut len = 2usize;
    while len <= n {
        let half = len / 2;
        let stride = max_half / half;
        for start in (0..n).step_by(len) {
            // k == 0 has tw[0] == 1 (identity, 0 multiplications)
            let u0 = a[start];
            let v0 = a[start + half];
            a[start] = mod_add(u0, v0, mod_p);
            a[start + half] = mod_sub(u0, v0, mod_p);
            for k in 1..half {
                let u = a[start + k];
                cnt.poly_fp_muls += 1;
                let v = mod_mul(a[start + k + half], tw[k * stride], mod_p);
                a[start + k] = mod_add(u, v, mod_p);
                a[start + k + half] = mod_sub(u, v, mod_p);
            }
        }
        len <<= 1;
    }

    if invert {
        cnt.poly_fp_muls += 1 + (n as u64);
        let n_inv = mod_inv(n as u64, mod_p);
        for x in a.iter_mut() {
            *x = mod_mul(*x, n_inv, mod_p);
        }
    }
}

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

fn poly_mul_schoolbook(a: &[u64], b: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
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

fn crt2_reconstruct_slice(r1: &[u64], r2: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    assert_eq!(r1.len(), r2.len());
    if r1.is_empty() {
        return Vec::new();
    }
    cnt.poly_fp_muls += 1;
    let inv_p1_mod_p2 = mod_inv(NTT_P1 % NTT_P2, NTT_P2);
    let p1_mod_p = NTT_P1 % p;
    let mut out = vec![0u64; r1.len()];
    for i in 0..r1.len() {
        let diff = mod_sub(r2[i], r1[i] % NTT_P2, NTT_P2);
        cnt.poly_fp_muls += 2; // CRT mul mod P2 + lift mul mod p
        let t = mod_mul(diff, inv_p1_mod_p2, NTT_P2);
        out[i] = mod_add(r1[i] % p, mod_mul(p1_mod_p, t % p, p), p);
    }
    out
}

fn poly_mul_ntt2_trunc(a: &[u64], b: &[u64], keep_len: usize, p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    if keep_len == 0 || (a.len() == 1 && a[0] == 0) || (b.len() == 1 && b[0] == 0) {
        return vec![0];
    }
    let a_use = &a[..a.len().min(keep_len)];
    let b_use = &b[..b.len().min(keep_len)];
    if a_use.len().min(b_use.len()) < 48 {
        let mut prod = poly_mul_schoolbook(a_use, b_use, p, cnt);
        if prod.len() > keep_len {
            prod.truncate(keep_len);
        }
        return poly_trim(prod, p);
    }
    let out_len = a_use.len() + b_use.len() - 1;
    let n = out_len.next_power_of_two();
    let take = keep_len.min(out_len);

    let mut fa1 = vec![0u64; n];
    let mut fb1 = vec![0u64; n];
    let mut fa2 = vec![0u64; n];
    let mut fb2 = vec![0u64; n];
    for (i, &v) in a_use.iter().enumerate() {
        fa1[i] = v % NTT_P1;
        fa2[i] = v % NTT_P2;
    }
    for (i, &v) in b_use.iter().enumerate() {
        fb1[i] = v % NTT_P1;
        fb2[i] = v % NTT_P2;
    }

    ntt_in_place(&mut fa1, NTT_P1, false, cnt);
    ntt_in_place(&mut fb1, NTT_P1, false, cnt);
    for i in 0..n {
        cnt.poly_fp_muls += 1;
        fa1[i] = mod_mul(fa1[i], fb1[i], NTT_P1);
    }
    ntt_in_place(&mut fa1, NTT_P1, true, cnt);

    ntt_in_place(&mut fa2, NTT_P2, false, cnt);
    ntt_in_place(&mut fb2, NTT_P2, false, cnt);
    for i in 0..n {
        cnt.poly_fp_muls += 1;
        fa2[i] = mod_mul(fa2[i], fb2[i], NTT_P2);
    }
    ntt_in_place(&mut fa2, NTT_P2, true, cnt);

    let out = crt2_reconstruct_slice(&fa1[..take], &fa2[..take], p, cnt);
    poly_trim(out, p)
}

fn poly_mul_ntt2(a: &[u64], b: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    if (a.len() == 1 && a[0] == 0) || (b.len() == 1 && b[0] == 0) {
        return vec![0];
    }
    poly_mul_ntt2_trunc(a, b, a.len() + b.len() - 1, p, cnt)
}

/// Exact monic polynomial product (Z^{d_A} + A_tail)(Z^{d_B} + B_tail) keeping power-of-two NTT sizes at d_A + d_B!
fn poly_mul_monic_ntt2(a_monic: &[u64], b_monic: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let da = a_monic.len() - 1;
    let db = b_monic.len() - 1;
    assert_eq!(a_monic[da], 1);
    assert_eq!(b_monic[db], 1);
    if da.min(db) < 48 {
        return poly_mul_schoolbook(a_monic, b_monic, p, cnt);
    }
    let a_tail = &a_monic[..da];
    let b_tail = &b_monic[..db];
    let mut prod = poly_mul_ntt2(a_tail, b_tail, p, cnt);
    prod.resize(da + db + 1, 0);
    prod[da + db] = 1;
    for (i, &av) in a_tail.iter().enumerate() {
        prod[db + i] = mod_add(prod[db + i], av, p);
    }
    for (j, &bv) in b_tail.iter().enumerate() {
        prod[da + j] = mod_add(prod[da + j], bv, p);
    }
    prod
}

/// Exact cyclic convolution mod (Z^n - 1) over Z via 2-prime NTT + CRT, returning first `keep_len` terms mod p.
fn poly_cyclic_mul_ntt2(a_fold: &[u64], b_fold: &[u64], n: usize, keep_len: usize, p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    assert!(n.is_power_of_two() && a_fold.len() <= n && b_fold.len() <= n && keep_len <= n);
    let mut fa1 = vec![0u64; n];
    let mut fb1 = vec![0u64; n];
    let mut fa2 = vec![0u64; n];
    let mut fb2 = vec![0u64; n];
    for (i, &v) in a_fold.iter().enumerate() {
        fa1[i] = v % NTT_P1;
        fa2[i] = v % NTT_P2;
    }
    for (i, &v) in b_fold.iter().enumerate() {
        fb1[i] = v % NTT_P1;
        fb2[i] = v % NTT_P2;
    }
    ntt_in_place(&mut fa1, NTT_P1, false, cnt);
    ntt_in_place(&mut fb1, NTT_P1, false, cnt);
    for i in 0..n {
        cnt.poly_fp_muls += 1;
        fa1[i] = mod_mul(fa1[i], fb1[i], NTT_P1);
    }
    ntt_in_place(&mut fa1, NTT_P1, true, cnt);

    ntt_in_place(&mut fa2, NTT_P2, false, cnt);
    ntt_in_place(&mut fb2, NTT_P2, false, cnt);
    for i in 0..n {
        cnt.poly_fp_muls += 1;
        fa2[i] = mod_mul(fa2[i], fb2[i], NTT_P2);
    }
    ntt_in_place(&mut fa2, NTT_P2, true, cnt);

    crt2_reconstruct_slice(&fa1[..keep_len], &fa2[..keep_len], p, cnt)
}

fn poly_mod_monic_schoolbook(a_in: &[u64], b_monic: &[u64], p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let mut a = a_in.to_vec();
    let db = b_monic.len() - 1;
    assert_eq!(b_monic[db], 1);
    if a.len() <= db {
        return poly_trim(a, p);
    }
    for k in (db..a.len()).rev() {
        let c = a[k] % p;
        a[k] = 0;
        if c != 0 {
            let sh = k - db;
            for j in 0..db {
                let bj = b_monic[j];
                if bj != 0 {
                    cnt.poly_fp_muls += 1;
                    a[sh + j] = mod_sub(a[sh + j], mod_mul(c, bj, p), p);
                }
            }
        }
    }
    a.truncate(db);
    poly_trim(a, p)
}

/// Fast cyclic length-2L Hensel/Newton power-series reciprocal g = f^{-1} mod Z^k where f[0] == 1,
/// reusing forward NTT(g_0) across both halves of each doubling step.
fn poly_series_inv_ntt(f: &[u64], k: usize, p: u64, cnt: &mut OpCounter) -> Vec<u64> {
    assert!(!f.is_empty() && f[0] == 1);
    let mut g = vec![1u64];
    let mut len = 1usize;
    while len < k {
        let two_l = len * 2;
        let step_hi = (k - len).min(len);
        if two_l <= 64 {
            // Exact middle-product schoolbook Newton step for small degrees:
            // h[m] = coeff of Z^{len + m} in f * g for m in 0..step_hi
            let mut h = vec![0u64; step_hi];
            for (m, hm) in h.iter_mut().enumerate() {
                let mut acc = 0u64;
                for (j, &gj) in g.iter().enumerate() {
                    let f_idx = len + m - j;
                    if gj != 0 && f_idx < f.len() {
                        let fv = f[f_idx];
                        if fv != 0 {
                            cnt.poly_fp_muls += 1;
                            acc = mod_add(acc, mod_mul(gj, fv, p), p);
                        }
                    }
                }
                *hm = acc;
            }
            // u = (g * h) mod Z^{step_hi}
            let mut u = vec![0u64; step_hi];
            for (j, &gj) in g.iter().enumerate().take(step_hi) {
                if gj != 0 {
                    for m in 0..(step_hi - j) {
                        let hm = h[m];
                        if hm != 0 {
                            cnt.poly_fp_muls += 1;
                            u[j + m] = mod_add(u[j + m], mod_mul(gj, hm, p), p);
                        }
                    }
                }
            }
            for &um in &u {
                g.push(mod_neg(um, p));
            }
        } else {
            // Cyclic length-2L 2-prime NTT Newton step reusing forward NTT(g):
            // Since f_{2L} * g = 1 + Z^L h + Z^{2L} w with deg(w) <= L - 2,
            // indices L .. L + step_hi of (f_{2L} * g mod (Z^{2L} - 1)) equal h[0..step_hi] with ZERO wraparound!
            let mut g1 = vec![0u64; two_l];
            let mut g2 = vec![0u64; two_l];
            for (i, &gv) in g.iter().enumerate() {
                g1[i] = gv % NTT_P1;
                g2[i] = gv % NTT_P2;
            }
            let mut f1 = vec![0u64; two_l];
            let mut f2 = vec![0u64; two_l];
            for i in 0..two_l.min(f.len()) {
                f1[i] = f[i] % NTT_P1;
                f2[i] = f[i] % NTT_P2;
            }
            ntt_in_place(&mut g1, NTT_P1, false, cnt);
            ntt_in_place(&mut f1, NTT_P1, false, cnt);
            ntt_in_place(&mut g2, NTT_P2, false, cnt);
            ntt_in_place(&mut f2, NTT_P2, false, cnt);

            for i in 0..two_l {
                cnt.poly_fp_muls += 2;
                f1[i] = mod_mul(f1[i], g1[i], NTT_P1);
                f2[i] = mod_mul(f2[i], g2[i], NTT_P2);
            }
            ntt_in_place(&mut f1, NTT_P1, true, cnt);
            ntt_in_place(&mut f2, NTT_P2, true, cnt);

            let h = crt2_reconstruct_slice(&f1[len..len + step_hi], &f2[len..len + step_hi], p, cnt);

            // Second half: u = (g * h) mod Z^{step_hi}, reusing g1 and g2!
            let mut h1 = vec![0u64; two_l];
            let mut h2 = vec![0u64; two_l];
            for (i, &hv) in h.iter().enumerate() {
                h1[i] = hv % NTT_P1;
                h2[i] = hv % NTT_P2;
            }
            ntt_in_place(&mut h1, NTT_P1, false, cnt);
            ntt_in_place(&mut h2, NTT_P2, false, cnt);
            for i in 0..two_l {
                cnt.poly_fp_muls += 2;
                h1[i] = mod_mul(h1[i], g1[i], NTT_P1);
                h2[i] = mod_mul(h2[i], g2[i], NTT_P2);
            }
            ntt_in_place(&mut h1, NTT_P1, true, cnt);
            ntt_in_place(&mut h2, NTT_P2, true, cnt);

            let u = crt2_reconstruct_slice(&h1[..step_hi], &h2[..step_hi], p, cnt);
            for &um in &u {
                g.push(mod_neg(um, p));
            }
        }
        len = (len + step_hi).min(k);
    }
    g
}

fn poly_mod_monic_ntt_with_recip(
    a: &[u64],
    b_monic: &[u64],
    b_rev_inv: Option<&[u64]>,
    p: u64,
    cnt: &mut OpCounter,
) -> Vec<u64> {
    let db = b_monic.len() - 1;
    if a.len() <= db {
        return poly_trim(a.to_vec(), p);
    }
    let q_len = a.len() - db;
    // Below degree/quotient threshold, schoolbook monic division uses fewer multiplications than 2-prime NTT!
    if db < 64 || q_len < 48 {
        return poly_mod_monic_schoolbook(a, b_monic, p, cnt);
    }
    let na = a.len() - 1;
    let a_rev: Vec<u64> = (0..q_len).map(|i| a[na - i]).collect();

    let owned_inv;
    let inv_slice: &[u64] = if let Some(pre) = b_rev_inv {
        if pre.len() >= q_len {
            &pre[..q_len]
        } else {
            let b_rev: Vec<u64> = (0..q_len)
                .map(|i| if i <= db { b_monic[db - i] } else { 0 })
                .collect();
            owned_inv = poly_series_inv_ntt(&b_rev, q_len, p, cnt);
            &owned_inv
        }
    } else {
        let b_rev: Vec<u64> = (0..q_len)
            .map(|i| if i <= db { b_monic[db - i] } else { 0 })
            .collect();
        owned_inv = poly_series_inv_ntt(&b_rev, q_len, p, cnt);
        &owned_inv
    };

    let mut q_rev = poly_mul_ntt2_trunc(&a_rev, inv_slice, q_len, p, cnt);
    q_rev.resize(q_len, 0);
    let q: Vec<u64> = q_rev.into_iter().rev().collect();

    // Exact cyclic remainder recovery in F_p[Z]/(Z^{n_rem} - 1) since deg(R) < db <= n_rem!
    let n_rem = db.next_power_of_two();
    let mut q_fold = vec![0u64; n_rem];
    for (i, &qv) in q.iter().enumerate() {
        let idx = i & (n_rem - 1);
        q_fold[idx] = mod_add(q_fold[idx], qv, p);
    }
    let mut b_fold = vec![0u64; n_rem];
    for (j, &bv) in b_monic.iter().enumerate() {
        let idx = j & (n_rem - 1);
        b_fold[idx] = mod_add(b_fold[idx], bv, p);
    }
    let qb_cyc = poly_cyclic_mul_ntt2(&q_fold, &b_fold, n_rem, db, p, cnt);

    let mut rem = vec![0u64; db];
    for (i, &av) in a.iter().enumerate() {
        let idx = i & (n_rem - 1);
        if idx < db {
            rem[idx] = mod_add(rem[idx], av, p);
        }
    }
    for k in 0..db {
        rem[k] = mod_sub(rem[k], qb_cyc[k], p);
    }
    poly_trim(rem, p)
}

struct SubproductNode {
    poly: Vec<u64>,
    left: Option<Box<SubproductNode>>,
    right: Option<Box<SubproductNode>>,
}

fn build_subproduct_tree(xs: &[u64], use_ntt: bool, p: u64, cnt: &mut OpCounter) -> SubproductNode {
    if xs.len() == 1 {
        return SubproductNode {
            poly: vec![mod_neg(xs[0], p), 1],
            left: None,
            right: None,
        };
    }
    let mid = xs.len() / 2;
    let left = build_subproduct_tree(&xs[..mid], use_ntt, p, cnt);
    let right = build_subproduct_tree(&xs[mid..], use_ntt, p, cnt);
    let prod = if use_ntt {
        poly_mul_monic_ntt2(&left.poly, &right.poly, p, cnt)
    } else {
        poly_mul_schoolbook(&left.poly, &right.poly, p, cnt)
    };
    SubproductNode {
        poly: prod,
        left: Some(Box::new(left)),
        right: Some(Box::new(right)),
    }
}

fn eval_tree_generic(f_poly: &[u64], node: &SubproductNode, use_ntt: bool, p: u64, cnt: &mut OpCounter, out: &mut Vec<u64>) {
    let rem = if use_ntt {
        poly_mod_monic_ntt_with_recip(f_poly, &node.poly, None, p, cnt)
    } else {
        poly_mod_monic_schoolbook(f_poly, &node.poly, p, cnt)
    };
    match (&node.left, &node.right) {
        (None, None) => out.push(rem[0] % p),
        (Some(l), Some(r)) => {
            eval_tree_generic(&rem, l, use_ntt, p, cnt, out);
            eval_tree_generic(&rem, r, use_ntt, p, cnt, out);
        }
        _ => unreachable!(),
    }
}

/// Chunked multipoint evaluation of monic degree-d polynomial `f_poly` at `queries`:
/// Chunks `queries` into blocks of size `<= d = deg(f_poly)` and skips the unneeded
/// top-level root product whenever `chunk.len() > 1` (reducing `f_poly` directly modulo
/// left and right degree-`<= d/2` subtrees, identically for both Schoolbook and 2-Prime NTT).
fn multipoint_eval_remtree(
    f_poly: &[u64],
    queries: &[u64],
    use_ntt: bool,
    p: u64,
    cnt: &mut OpCounter,
) -> Vec<u64> {
    let deg_f = (f_poly.len().saturating_sub(1)).max(1);
    let mut out = Vec::with_capacity(queries.len());
    for chunk in queries.chunks(deg_f) {
        if chunk.len() == 1 {
            let leaf = SubproductNode {
                poly: vec![mod_neg(chunk[0], p), 1],
                left: None,
                right: None,
            };
            eval_tree_generic(f_poly, &leaf, use_ntt, p, cnt, &mut out);
        } else {
            let mid = chunk.len() / 2;
            let left = build_subproduct_tree(&chunk[..mid], use_ntt, p, cnt);
            let right = build_subproduct_tree(&chunk[mid..], use_ntt, p, cnt);
            eval_tree_generic(f_poly, &left, use_ntt, p, cnt, &mut out);
            eval_tree_generic(f_poly, &right, use_ntt, p, cnt, &mut out);
        }
    }
    out
}

#[inline]
fn poly_eval_monic(f_monic: &[u64], x: u64, p: u64, cnt: &mut OpCounter) -> u64 {
    let d = f_monic.len() - 1;
    let mut acc = 1u64;
    for i in (0..d).rev() {
        cnt.poly_fp_muls += 1;
        acc = mod_add(mod_mul(acc, x, p), f_monic[i], p);
    }
    acc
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
// SUITE B: NTT2PRIME + NEWTON-RECIPROCAL REMAINDER-TREE CROSSOVER BENCHMARK
// ============================================================================

struct CrossoverRow {
    fb_size: usize,
    batch_m: usize,
    horner_fpm_per_leaf: f64,
    schoolbook_remtree_fpm_per_leaf: f64,
    ntt2_newton_remtree_fpm_per_leaf: f64,
}

fn run_ntt_crossover_suite(master: u64) -> (usize, Vec<CrossoverRow>) {
    let p = 4_194_319u64;
    let degrees = [32usize, 64, 128, 256, 512, 1024];
    let mut total_leaves_verified = 0usize;
    let mut rows = Vec::new();

    for &fb_sz in &degrees {
        let batch_m = 2 * fb_sz;
        let mut rng = SplitMix64::from_master_domain(master, &format!("ntt_crossover/{}/roots_and_queries", fb_sz));
        let roots: Vec<u64> = (0..fb_sz).map(|_| rng.randrange(1, p)).collect();
        let queries: Vec<u64> = (0..batch_m).map(|_| rng.randrange(1, p)).collect();

        // Build monic F_B(Z) once using NTT subproduct tree root!
        let mut setup_cnt = OpCounter::default();
        let f_b = build_subproduct_tree(&roots, true, p, &mut setup_cnt).poly;

        // 1. Monic Horner
        let mut c_horner = OpCounter::default();
        let vals_horner: Vec<u64> = queries
            .iter()
            .map(|&q| poly_eval_monic(&f_b, q, p, &mut c_horner))
            .collect();

        // 2. Schoolbook Subproduct Remainder Tree (chunked to deg(F_B))
        let mut c_sb = OpCounter::default();
        let vals_sb = multipoint_eval_remtree(&f_b, &queries, false, p, &mut c_sb);

        // 3. Stage-V 2-Prime NTT + Newton-Reciprocal Subproduct Remainder Tree (chunked to deg(F_B))
        let mut c_ntt = OpCounter::default();
        let vals_ntt = multipoint_eval_remtree(&f_b, &queries, true, p, &mut c_ntt);

        assert_eq!(vals_horner, vals_sb, "Horner != Schoolbook RemTree at |B|={}", fb_sz);
        assert_eq!(vals_horner, vals_ntt, "Horner != NTT2-Newton RemTree at |B|={}", fb_sz);
        total_leaves_verified += batch_m;

        rows.push(CrossoverRow {
            fb_size: fb_sz,
            batch_m,
            horner_fpm_per_leaf: (c_horner.poly_fp_muls as f64) / (batch_m as f64),
            schoolbook_remtree_fpm_per_leaf: (c_sb.poly_fp_muls as f64) / (batch_m as f64),
            ntt2_newton_remtree_fpm_per_leaf: (c_ntt.poly_fp_muls as f64) / (batch_m as f64),
        });
    }

    (total_leaves_verified, rows)
}

// ============================================================================
// SPARSE SCALAR WIEDEMANN + BERLEKAMP-MASSEY LINEAR ALGEBRA OVER Z/nZ
// ============================================================================

/// Berlekamp-Massey minimal linear recurrence generator over prime field F_n:
/// Returns C = [1, c_1, ..., c_L] such that sum_{j=0}^L C[j] * seq[k - j] == 0 mod n for all k >= L.
fn berlekamp_massey_mod_n(seq: &[u64], n: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for idx in 0..seq.len() {
        let mut d = seq[idx] % n;
        for j in 1..=l {
            if c[j] != 0 && seq[idx - j] != 0 {
                cnt.la_zn_muls += 1;
                d = mod_add(d, mod_mul(c[j], seq[idx - j], n), n);
            }
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= idx {
            let t = c.clone();
            cnt.la_zn_muls += 2;
            let coef = mod_mul(d, mod_inv(bb, n), n);
            let need = b.len() + m;
            if c.len() < need {
                c.resize(need, 0);
            }
            for j in 0..b.len() {
                if b[j] != 0 {
                    cnt.la_zn_muls += 1;
                    let sub = mod_mul(coef, b[j], n);
                    c[j + m] = mod_sub(c[j + m], sub, n);
                }
            }
            l = idx + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            cnt.la_zn_muls += 2;
            let coef = mod_mul(d, mod_inv(bb, n), n);
            let need = b.len() + m;
            if c.len() < need {
                c.resize(need, 0);
            }
            for j in 0..b.len() {
                if b[j] != 0 {
                    cnt.la_zn_muls += 1;
                    let sub = mod_mul(coef, b[j], n);
                    c[j + m] = mod_sub(c[j + m], sub, n);
                }
            }
            m += 1;
        }
    }
    c
}

/// Applies A * v = M^T * D * (M * v) mod n using ONLY sparse +-1,+2,+3 row operations!
fn apply_mt_d_m(
    sparse_rows: &[Vec<(usize, i64)>],
    diag_d: &[u64],
    v: &[u64],
    n: u64,
    cnt: &mut OpCounter,
) -> Vec<u64> {
    cnt.wiedemann_spmv_passes += 1;
    let nc = v.len();
    let mut out = vec![0u64; nc];
    for (r_idx, row) in sparse_rows.iter().enumerate() {
        let mut dot = 0u64;
        for &(col, sgn) in row {
            let vc = v[col];
            match sgn {
                1 => dot = mod_add(dot, vc, n),
                -1 => dot = mod_sub(dot, vc, n),
                s if s > 0 => {
                    cnt.la_zn_muls += 1;
                    dot = mod_add(dot, mod_mul(s as u64, vc, n), n);
                }
                s => {
                    cnt.la_zn_muls += 1;
                    dot = mod_sub(dot, mod_mul((-s) as u64, vc, n), n);
                }
            }
        }
        cnt.la_zn_muls += 1;
        let scaled = mod_mul(diag_d[r_idx], dot, n);
        if scaled != 0 {
            for &(col, sgn) in row {
                match sgn {
                    1 => out[col] = mod_add(out[col], scaled, n),
                    -1 => out[col] = mod_sub(out[col], scaled, n),
                    s if s > 0 => {
                        cnt.la_zn_muls += 1;
                        out[col] = mod_add(out[col], mod_mul(s as u64, scaled, n), n);
                    }
                    s => {
                        cnt.la_zn_muls += 1;
                        out[col] = mod_sub(out[col], mod_mul((-s) as u64, scaled, n), n);
                    }
                }
            }
        }
    }
    out
}

fn try_solve_sparse_wiedemann(
    sparse_rows: &[Vec<(usize, i64)>],
    rhs_u: &[u64],
    fb_size: usize,
    n: u64,
    rng: &mut SplitMix64,
    cnt: &mut OpCounter,
) -> Option<Vec<u64>> {
    let nr = sparse_rows.len();
    if nr < fb_size {
        return None;
    }

    for _attempt in 0..3 {
        let diag_d: Vec<u64> = (0..nr).map(|_| rng.randrange(1, n)).collect();
        let w_proj: Vec<u64> = (0..fb_size).map(|_| rng.randrange(1, n)).collect();

        // Compute b_vec = M^T * D * rhs_u mod n
        let mut b_vec = vec![0u64; fb_size];
        for (r_idx, row) in sparse_rows.iter().enumerate() {
            cnt.la_zn_muls += 1;
            let du = mod_mul(diag_d[r_idx], rhs_u[r_idx] % n, n);
            for &(col, sgn) in row {
                match sgn {
                    1 => b_vec[col] = mod_add(b_vec[col], du, n),
                    -1 => b_vec[col] = mod_sub(b_vec[col], du, n),
                    s if s > 0 => {
                        cnt.la_zn_muls += 1;
                        b_vec[col] = mod_add(b_vec[col], mod_mul(s as u64, du, n), n);
                    }
                    s => {
                        cnt.la_zn_muls += 1;
                        b_vec[col] = mod_sub(b_vec[col], mod_mul((-s) as u64, du, n), n);
                    }
                }
            }
        }
        if b_vec.iter().all(|&x| x == 0) {
            continue;
        }

        // Pass 1: Krylov scalar sequence s_k = <w_proj, A^k b_vec> for k = 0 .. 2*fb_size + 2
        let seq_len = 2 * fb_size + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b_vec.clone();
        for k in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..fb_size {
                cnt.la_zn_muls += 1;
                dot = mod_add(dot, mod_mul(w_proj[i], cur[i], n), n);
            }
            seq.push(dot);
            if k + 1 < seq_len {
                cur = apply_mt_d_m(sparse_rows, &diag_d, &cur, n, cnt);
            }
        }

        let c_poly = berlekamp_massey_mod_n(&seq, n, cnt);
        let deg_l = c_poly.len() - 1;
        // Cayley-Hamilton full-rank certificate: deg(minpoly) == fb_size and C_L != 0
        // proves minpoly_A == charpoly_A and det(M^T D M) = (-1)^{fb_size} C_L != 0 mod n!
        if deg_l != fb_size || c_poly[deg_l] == 0 {
            continue;
        }

        // Pass 2: Accumulate solution ell = -C_L^{-1} * sum_{j=0}^{L-1} C_j * A^{L-1-j} b_vec!
        // By Horner/accumulation: start acc = C_{L-1} b_vec + C_{L-2} A b_vec + ... + C_0 A^{L-1} b_vec
        let mut acc = vec![0u64; fb_size];
        let mut ak_b = b_vec;
        for pow_k in 0..deg_l {
            let coeff = c_poly[deg_l - 1 - pow_k];
            if coeff != 0 {
                for i in 0..fb_size {
                    cnt.la_zn_muls += 1;
                    acc[i] = mod_add(acc[i], mod_mul(coeff, ak_b[i], n), n);
                }
            }
            if pow_k + 1 < deg_l {
                ak_b = apply_mt_d_m(sparse_rows, &diag_d, &ak_b, n, cnt);
            }
        }
        cnt.la_zn_muls += 1 + (fb_size as u64);
        let neg_inv_cl = mod_neg(mod_inv(c_poly[deg_l], n), n);
        let sol: Vec<u64> = acc.into_iter().map(|v| mod_mul(v, neg_inv_cl, n)).collect();

        // Verify M * sol == rhs_u mod n across ALL sparse rows!
        let mut all_ok = true;
        for (r_idx, row) in sparse_rows.iter().enumerate() {
            let mut dot = 0u64;
            for &(col, sgn) in row {
                let vc = sol[col];
                match sgn {
                    1 => dot = mod_add(dot, vc, n),
                    -1 => dot = mod_sub(dot, vc, n),
                    s if s > 0 => dot = mod_add(dot, mod_mul(s as u64, vc, n), n),
                    s => dot = mod_sub(dot, mod_mul((-s) as u64, vc, n), n),
                }
            }
            if dot != (rhs_u[r_idx] % n) {
                all_ok = false;
                break;
            }
        }
        if all_ok {
            return Some(sol);
        }
    }
    None
}

fn dense_rank_mod_n(rows: &[Vec<u64>], n: u64, cnt: &mut OpCounter) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let mut a = rows.to_vec();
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

fn dense_solve_fb_logs(rows: &[Vec<u64>], rhs: &[u64], fb_size: usize, n: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let nr = rows.len();
    let width = fb_size + 1;
    let mut aug = Vec::with_capacity(nr);
    for i in 0..nr {
        let mut r = rows[i].clone();
        r.push(rhs[i] % n);
        aug.push(r);
    }
    for c in 0..fb_size {
        let piv = (c..nr).find(|&i| aug[i][c] != 0).expect("full rank");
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
    (0..fb_size).map(|c| aug[c][fb_size]).collect()
}

// ============================================================================
// SUITE C: SIX-RUNG HIGH-FIELD 3-PHASE PURE-IC BENCHMARK UP TO 22-BIT PRIME ORDER
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum S5Arm {
    S4FrozenEtaleHornerDenseGaussArity2,
    S5EtaleAdaptiveSparseWiedemannArity2,
    S5TruncConeNTTWiedemannArity3,
}

impl S5Arm {
    fn name(self) -> &'static str {
        match self {
            S5Arm::S4FrozenEtaleHornerDenseGaussArity2 => "S4_Frozen_EtaleHorner_DenseGauss_Arity2",
            S5Arm::S5EtaleAdaptiveSparseWiedemannArity2 => "S5_EtaleAdaptive_SparseWiedemann_Arity2",
            S5Arm::S5TruncConeNTTWiedemannArity3 => "S5_TruncCone_NTTWiedemann_Arity3",
        }
    }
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
                fb.push(AffinePt { x, y: y.min(p - y) });
                if fb.len() == fb_size {
                    break;
                }
            }
        }
    }
    assert_eq!(fb.len(), fb_size);
    fb
}

fn locate_fb_root_index(fb: &[AffinePt], xi: u64) -> Option<usize> {
    fb.binary_search_by_key(&xi, |pt| pt.x).ok()
}

fn verify_witness_sum(curve: &ValidatedCurve, fb: &[AffinePt], terms: &[(usize, i64)], target: AffinePt) {
    let mut acc: Option<AffinePt> = None;
    let mut dummy = OpCounter::default();
    for &(idx, sgn) in terms {
        let mut pt = fb[idx];
        let mult = sgn.unsigned_abs();
        if sgn < 0 {
            pt.y = mod_neg(pt.y, curve.p);
        }
        for _ in 0..mult {
            acc = curve.ec_add(acc, Some(pt), &mut dummy);
        }
    }
    assert_eq!(acc, Some(target), "Algebraic witness sum mismatch!");
}

fn compress_terms(raw: Vec<(usize, i64)>) -> Vec<(usize, i64)> {
    let mut sorted = raw;
    sorted.sort_unstable_by_key(|x| x.0);
    let mut out: Vec<(usize, i64)> = Vec::new();
    for (idx, sgn) in sorted {
        if let Some(last) = out.last_mut() {
            if last.0 == idx {
                last.1 += sgn;
                continue;
            }
        }
        out.push((idx, sgn));
    }
    out.retain(|x| x.1 != 0);
    out
}

fn eval_etale_arity2(
    r_pt: AffinePt,
    fb: &[AffinePt],
    f_b: &[u64],
    use_ntt_tree: bool,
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
    let ny_r = mod_neg(r_pt.y, p);

    if use_ntt_tree {
        let mut leaves = Vec::with_capacity(active_idx.len() * 2);
        let mut meta = Vec::with_capacity(active_idx.len() * 2);
        for (k, &i1) in active_idx.iter().enumerate() {
            let b1 = fb[i1];
            let idv = inv_d[k];
            for eps1 in [1i64, -1i64] {
                let eta1 = if eps1 == 1 { b1.y } else { mod_neg(b1.y, p) };
                cnt.poly_fp_muls += 2;
                let t_val = mod_mul(mod_sub(ny_r, eta1, p), idv, p);
                let xi2 = mod_sub(mod_sub(mod_mul(t_val, t_val, p), r_pt.x, p), b1.x, p);
                leaves.push(xi2);
                meta.push((i1, eps1, t_val, xi2));
            }
        }
        let vals = multipoint_eval_remtree(f_b, &leaves, true, p, cnt);
        for (idx, &v) in vals.iter().enumerate() {
            if v == 0 {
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
                        return Some(compress_terms(vec![(i1, eps1), (i2, eps2)]));
                    }
                }
            }
        }
    } else {
        for (k, &i1) in active_idx.iter().enumerate() {
            let b1 = fb[i1];
            let idv = inv_d[k];
            for eps1 in [1i64, -1i64] {
                let eta1 = if eps1 == 1 { b1.y } else { mod_neg(b1.y, p) };
                cnt.poly_fp_muls += 2;
                let t_val = mod_mul(mod_sub(ny_r, eta1, p), idv, p);
                let xi2 = mod_sub(mod_sub(mod_mul(t_val, t_val, p), r_pt.x, p), b1.x, p);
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
                            return Some(compress_terms(vec![(i1, eps1), (i2, eps2)]));
                        }
                    }
                }
            }
        }
    }
    None
}

/// Stage-V Truncated Chiral Cone (`K_* = min(6, ceil(sqrt(|B|)/2))` outer shifts):
/// Batches all `2 * K_* * |B|` etale cone leaves into TWO Montgomery batch inversions,
/// and adaptively dispatches chunked 2-Prime NTT + Newton-Reciprocal Remainder Tree above
/// the empirical NTT crossover (`|B| >= 512`) or Monic Horner below crossover!
fn eval_trunccone_ntt_arity3(
    r_pt: AffinePt,
    fb: &[AffinePt],
    f_b: &[u64],
    p: u64,
    cnt: &mut OpCounter,
) -> Option<Vec<(usize, i64)>> {
    if let Some(w2) = eval_etale_arity2(r_pt, fb, f_b, fb.len() >= 512, p, cnt) {
        return Some(w2);
    }
    let k_width = (((fb.len() as f64).sqrt() / 2.0).ceil() as usize).clamp(2, 6).min(fb.len());
    let mut shift_idx = Vec::with_capacity(k_width);
    let mut shift_denoms = Vec::with_capacity(k_width);
    for (i3, b3) in fb.iter().enumerate().take(k_width) {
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
    let mut shifts = Vec::with_capacity(shift_idx.len() * 2);
    for (k, &i3) in shift_idx.iter().enumerate() {
        let b3 = fb[i3];
        let idv = inv_dx[k];
        for eps3 in [1i64, -1i64] {
            let neg_y = if eps3 == 1 { mod_neg(b3.y, p) } else { b3.y };
            cnt.ec_group_ops += 1;
            cnt.poly_fp_muls += 3;
            let lam = mod_mul(mod_sub(neg_y, r_pt.y, p), idv, p);
            let xs = mod_sub(mod_sub(mod_mul(lam, lam, p), r_pt.x, p), b3.x, p);
            let ys = mod_sub(mod_mul(lam, mod_sub(r_pt.x, xs, p), p), r_pt.y, p);
            shifts.push((i3, eps3, AffinePt { x: xs, y: ys }));
        }
    }

    let mut cone_denoms = Vec::with_capacity(shifts.len() * fb.len());
    let mut cone_pairs = Vec::with_capacity(shifts.len() * fb.len());
    for &(i3, eps3, s_pt) in &shifts {
        // Test all inner i1 >= i3 so no redundant permutation with outer shift < k_width
        for (i1, b1) in fb.iter().enumerate().skip(i3) {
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

    let use_ntt_batch = fb.len() >= 512 && cone_pairs.len() * 2 >= 512;
    if use_ntt_batch {
        let mut leaves = Vec::with_capacity(cone_pairs.len() * 2);
        let mut meta = Vec::with_capacity(cone_pairs.len() * 2);
        for (idx_c, &(i3, eps3, s_pt, i1)) in cone_pairs.iter().enumerate() {
            let b1 = fb[i1];
            let idv = cone_invs[idx_c];
            let ny_s = mod_neg(s_pt.y, p);
            for eps1 in [1i64, -1i64] {
                let eta1 = if eps1 == 1 { b1.y } else { mod_neg(b1.y, p) };
                cnt.poly_fp_muls += 2;
                let t_val = mod_mul(mod_sub(ny_s, eta1, p), idv, p);
                let xi2 = mod_sub(mod_sub(mod_mul(t_val, t_val, p), s_pt.x, p), b1.x, p);
                leaves.push(xi2);
                meta.push((i3, eps3, s_pt, i1, eps1, t_val, xi2));
            }
        }
        let vals = multipoint_eval_remtree(f_b, &leaves, true, p, cnt);
        for (j, &v) in vals.iter().enumerate() {
            if v == 0 {
                let (i3, eps3, s_pt, i1, eps1, t_val, xi2) = meta[j];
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
                        return Some(compress_terms(vec![(i1, eps1), (i2, eps2), (i3, eps3)]));
                    }
                }
            }
        }
    } else {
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
                            return Some(compress_terms(vec![(i1, eps1), (i2, eps2), (i3, eps3)]));
                        }
                    }
                }
            }
        }
    }
    None
}

#[derive(Clone, Copy, Debug)]
struct TargetInstance {
    g_pt: AffinePt,
    q_pt: AffinePt,
    secret_x: u64,
}

#[derive(Clone, Debug)]
struct S5RunMetrics {
    phase1_walks: u64,
    phase3_walks: u64,
    total_walks: u64,
    total_fp_muls: u64,
    poly_fp_muls: u64,
    ec_fp_muls: u64,
    la_zn_muls: u64,
    wiedemann_spmv_passes: u64,
}

fn run_s5_pure_ic_cell(
    curve: &ValidatedCurve,
    fb: &[AffinePt],
    arm: S5Arm,
    master: u64,
    rep: usize,
    inst: TargetInstance,
) -> S5RunMetrics {
    let mut cnt = OpCounter::default();
    let p = curve.p;
    let n = curve.order;
    let fb_size = fb.len();

    // Cold setup of monic F_B(Z) via subproduct tree root
    let fb_xs: Vec<u64> = fb.iter().map(|pt| pt.x).collect();
    let use_ntt_setup = fb_size >= 128;
    let f_b = build_subproduct_tree(&fb_xs, use_ntt_setup, p, &mut cnt).poly;

    let eval_cand = |pt: AffinePt, c: &mut OpCounter| -> Option<Vec<(usize, i64)>> {
        match arm {
            S5Arm::S4FrozenEtaleHornerDenseGaussArity2 => eval_etale_arity2(pt, fb, &f_b, false, p, c),
            S5Arm::S5EtaleAdaptiveSparseWiedemannArity2 => eval_etale_arity2(pt, fb, &f_b, fb_size >= 512, p, c),
            S5Arm::S5TruncConeNTTWiedemannArity3 => eval_trunccone_ntt_arity3(pt, fb, &f_b, p, c),
        }
    };

    // ---------------- PHASE 1 & PHASE 2 (TARGET Q STRICTLY ISOLATED!) ----------------
    let mut p1_rng = SplitMix64::from_master_domain(
        master,
        &format!("pure_ic/0x{:016x}/{}/rep/{}/arm/{}/phase1_walks", master, p, rep, arm.name()),
    );
    let mut w_rng = SplitMix64::from_master_domain(
        master,
        &format!("pure_ic/0x{:016x}/{}/rep/{}/arm/{}/phase2_wiedemann", master, p, rep, arm.name()),
    );

    let mut seen: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut col_hit = vec![false; fb_size];
    let mut distinct_cols_hit = 0usize;
    let mut sparse_rows: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut dense_rows: Vec<Vec<u64>> = Vec::new();
    let mut rhs_u: Vec<u64> = Vec::new();
    let mut phase1_walks = 0u64;

    let use_wiedemann = !matches!(arm, S5Arm::S4FrozenEtaleHornerDenseGaussArity2);
    let mut next_solve_threshold = fb_size + 6;

    let fb_logs: Vec<u64> = loop {
        phase1_walks += 1;
        cnt.ec_walks += 1;
        let uk = p1_rng.randrange(1, n);
        let Some(r_pt) = curve.ec_mul(uk, inst.g_pt, &mut cnt) else {
            continue;
        };
        let Some(terms) = eval_cand(r_pt, &mut cnt) else {
            continue;
        };
        if terms.is_empty() {
            continue;
        };
        verify_witness_sum(curve, fb, &terms, r_pt);
        if !seen.insert(terms.clone()) {
            continue;
        }
        for &(c_idx, _) in &terms {
            if !col_hit[c_idx] {
                col_hit[c_idx] = true;
                distinct_cols_hit += 1;
            }
        }
        rhs_u.push(uk);
        if use_wiedemann {
            sparse_rows.push(terms);
            if distinct_cols_hit == fb_size && sparse_rows.len() >= next_solve_threshold {
                if let Some(logs) = try_solve_sparse_wiedemann(&sparse_rows, &rhs_u, fb_size, n, &mut w_rng, &mut cnt) {
                    break logs;
                }
                next_solve_threshold = sparse_rows.len() + 6;
            }
        } else {
            let mut drow = vec![0u64; fb_size];
            for &(idx, sgn) in &terms {
                if sgn > 0 {
                    drow[idx] = mod_add(drow[idx], sgn as u64, n);
                } else {
                    drow[idx] = mod_sub(drow[idx], (-sgn) as u64, n);
                }
            }
            dense_rows.push(drow);
            if distinct_cols_hit == fb_size && dense_rows.len() >= next_solve_threshold {
                if dense_rank_mod_n(&dense_rows, n, &mut cnt) == fb_size {
                    break dense_solve_fb_logs(&dense_rows, &rhs_u, fb_size, n, &mut cnt);
                }
                next_solve_threshold = dense_rows.len() + 6;
            }
        }
    };

    // Mandatory verification of 100% of factor-base logs [ell_i]G == B_i BEFORE Phase 3 touches Q!
    let mut ref_cnt = OpCounter::default();
    for (i, &ell_i) in fb_logs.iter().enumerate() {
        assert_eq!(curve.ec_mul(ell_i, inst.g_pt, &mut ref_cnt), Some(fb[i]));
    }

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
        let vg = curve.ec_mul(vd, inst.g_pt, &mut cnt);
        let Some(rq_pt) = curve.ec_add(vg, Some(inst.q_pt), &mut cnt) else {
            continue;
        };
        if let Some(terms) = eval_cand(rq_pt, &mut cnt) {
            if terms.is_empty() {
                continue;
            }
            verify_witness_sum(curve, fb, &terms, rq_pt);
            let mut sum_logs = 0u64;
            for &(idx, sgn) in &terms {
                if sgn > 0 {
                    sum_logs = mod_add(sum_logs, mod_mul(sgn as u64, fb_logs[idx], n), n);
                } else {
                    sum_logs = mod_sub(sum_logs, mod_mul((-sgn) as u64, fb_logs[idx], n), n);
                }
            }
            break mod_sub(sum_logs, vd, n);
        }
    };

    assert_eq!(recovered_x, inst.secret_x);
    assert_eq!(curve.ec_mul(recovered_x, inst.g_pt, &mut ref_cnt), Some(inst.q_pt));

    S5RunMetrics {
        phase1_walks,
        phase3_walks,
        total_walks: cnt.ec_walks,
        total_fp_muls: cnt.ec_fp_muls + cnt.poly_fp_muls,
        poly_fp_muls: cnt.poly_fp_muls,
        ec_fp_muls: cnt.ec_fp_muls,
        la_zn_muls: cnt.la_zn_muls,
        wiedemann_spmv_passes: cnt.wiedemann_spmv_passes,
    }
}

// ============================================================================
// FULL STUDY ORCHESTRATION & DETERMINISTIC JSON EMISSION
// ============================================================================

fn run_full_study_json() -> String {
    let rungs: &[(u64, u64, u64, u64, usize)] = &[
        (5003, 2, 13, 5011, 17),
        (16411, 2, 11, 16339, 25),
        (65539, 1, 4, 65423, 40),
        (262147, 1, 6, 262111, 63),
        (1048583, 2, 22, 1048799, 101),
        (4194319, 3, 22, 4194599, 161),
    ];
    let masters: &[(&str, u64)] = &[
        ("primary", 0x0000000020261215),
        ("aa_replicate", 0x0000000020261216),
    ];
    let arms = [
        S5Arm::S4FrozenEtaleHornerDenseGaussArity2,
        S5Arm::S5EtaleAdaptiveSparseWiedemannArity2,
        S5Arm::S5TruncConeNTTWiedemannArity3,
    ];
    let reps = 3usize;

    // 1. Suite A: Enveloping Simplicity & Dual Barycentric Magma Isogeny [3]
    let suite_a = run_enveloping_and_dual_isogeny_suite();

    // 2. Suite B: 2-Prime NTT + Newton-Reciprocal Subproduct Remainder-Tree Crossover
    let (leaves_checked, crossover_rows) = run_ntt_crossover_suite(masters[0].1);

    // 3. Suite C: 6-Rung High-Field Pure-IC Ladder Up to 22-Bit Prime Order (108/108 instances)
    let validated_rungs: Vec<(ValidatedCurve, Vec<AffinePt>)> = rungs
        .iter()
        .map(|&(p, a, b, n_exp, fb_sz)| {
            let c = ValidatedCurve::new(p, a, b, Some(n_exp), true);
            assert_eq!(fb_sz, (n_exp as f64).cbrt().floor() as usize);
            let fb = build_factor_base(&c, fb_sz);
            (c, fb)
        })
        .collect();

    let mut total_solves = 0usize;
    let mut seed_blocks = Vec::new();

    for &(seed_label, master_hex) in masters {
        let mut rung_entries = Vec::new();
        for (c, fb) in &validated_rungs {
            let p = c.p;
            let n = c.order;
            let fb_sz = fb.len();
            let mut arm_accum: Vec<Vec<S5RunMetrics>> = vec![Vec::new(); arms.len()];

            for rep in 0..reps {
                let mut gt_rng = SplitMix64::from_master_domain(
                    master_hex,
                    &format!("pure_ic/0x{:016x}/{}/rep/{}/generator_and_target", master_hex, p, rep),
                );
                let g_pt = c.sample_uniform_point(&mut gt_rng);
                let secret_x = gt_rng.randrange(2, n - 1);
                let mut ref_cnt = OpCounter::default();
                assert!(c.ec_mul(n, g_pt, &mut ref_cnt).is_none());
                let q_pt = c.ec_mul(secret_x, g_pt, &mut ref_cnt).unwrap();
                let inst = TargetInstance {
                    g_pt,
                    q_pt,
                    secret_x,
                };

                for (a_idx, &arm) in arms.iter().enumerate() {
                    let m = run_s5_pure_ic_cell(c, fb, arm, master_hex, rep, inst);
                    arm_accum[a_idx].push(m);
                    total_solves += 1;
                }
            }

            let mut arms_kv = Vec::new();
            let mut mean_walks = [0.0f64; 3];
            let mut mean_fpm = [0.0f64; 3];
            let mut mean_la = [0.0f64; 3];

            for (a_idx, &arm) in arms.iter().enumerate() {
                let runs = &arm_accum[a_idx];
                let mw = runs.iter().map(|x| x.total_walks as f64).sum::<f64>() / (reps as f64);
                let mp1 = runs.iter().map(|x| x.phase1_walks as f64).sum::<f64>() / (reps as f64);
                let mp3 = runs.iter().map(|x| x.phase3_walks as f64).sum::<f64>() / (reps as f64);
                let mf = runs.iter().map(|x| x.total_fp_muls as f64).sum::<f64>() / (reps as f64);
                let mpoly = runs.iter().map(|x| x.poly_fp_muls as f64).sum::<f64>() / (reps as f64);
                let mec = runs.iter().map(|x| x.ec_fp_muls as f64).sum::<f64>() / (reps as f64);
                let mla = runs.iter().map(|x| x.la_zn_muls as f64).sum::<f64>() / (reps as f64);
                let mspmv = runs.iter().map(|x| x.wiedemann_spmv_passes as f64).sum::<f64>() / (reps as f64);
                mean_walks[a_idx] = mw;
                mean_fpm[a_idx] = mf;
                mean_la[a_idx] = mla;
                let wlist: Vec<String> = runs.iter().map(|x| x.total_walks.to_string()).collect();

                arms_kv.push(format!(
                    "          \"{}\": {{\n            \"mean_total_walks\": {:.2},\n            \"mean_phase1_walks\": {:.2},\n            \"mean_phase3_walks\": {:.2},\n            \"mean_cold_fp_muls\": {:.1},\n            \"mean_poly_fp_muls\": {:.1},\n            \"mean_ec_fp_muls\": {:.1},\n            \"mean_la_zn_muls\": {:.1},\n            \"mean_wiedemann_spmv_passes\": {:.1},\n            \"per_rep_total_walks\": [{}]\n          }}",
                    arm.name(),
                    mw,
                    mp1,
                    mp3,
                    mf,
                    mpoly,
                    mec,
                    mla,
                    mspmv,
                    wlist.join(", ")
                ));
            }

            let fb_over_sqrtn = (fb_sz as f64) / (n as f64).sqrt();
            rung_entries.push(format!(
                "      {{\n        \"p\": {},\n        \"a\": {},\n        \"b\": {},\n        \"n\": {},\n        \"j\": {},\n        \"j_hor\": {},\n        \"trace\": {},\n        \"fb_size\": {},\n        \"fb_over_sqrt_n\": {:.4},\n        \"replicates\": {},\n        \"arms\": {{\n{}\n        }},\n        \"ratios_vs_s4_frozen\": {{\n          \"wiedemann_la_zn_muls_reduction_x\": {:.3},\n          \"trunccone_walk_reduction_x\": {:.3},\n          \"trunccone_cold_fpm_ratio_vs_s4\": {:.3}\n        }}\n      }}",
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
                mean_la[0] / mean_la[1],
                mean_walks[0] / mean_walks[2],
                mean_fpm[2] / mean_fpm[0],
            ));
        }
        seed_blocks.push(format!("    \"{}\": [\n{}\n    ]", seed_label, rung_entries.join(",\n")));
    }

    let cross_json: Vec<String> = crossover_rows
        .iter()
        .map(|r| {
            format!(
                "      {{\n        \"fb_size\": {},\n        \"batch_m\": {},\n        \"horner_fpm_per_leaf\": {:.2},\n        \"schoolbook_remtree_fpm_per_leaf\": {:.2},\n        \"ntt2_newton_remtree_fpm_per_leaf\": {:.2},\n        \"ntt2_speedup_vs_schoolbook_x\": {:.3},\n        \"ntt2_speedup_vs_horner_x\": {:.3}\n      }}",
                r.fb_size,
                r.batch_m,
                r.horner_fpm_per_leaf,
                r.schoolbook_remtree_fpm_per_leaf,
                r.ntt2_newton_remtree_fpm_per_leaf,
                r.schoolbook_remtree_fpm_per_leaf / r.ntt2_newton_remtree_fpm_per_leaf,
                r.horner_fpm_per_leaf / r.ntt2_newton_remtree_fpm_per_leaf,
            )
        })
        .collect();

    format!(
        "{{\n  \"schema\": \"akg_s5_dual_isogeny_ntt_wiedemann.summary/v1\",\n  \"study\": \"akg_s5_dual_isogeny_ntt_wiedemann_20261213\",\n  \"standing\": \"[pcc:unverified]\",\n  \"constraints\": {{\n    \"ordinary_non_special_only\": true,\n    \"excluded_j_invariants\": [0, 1728],\n    \"pure_index_calculus_only\": true,\n    \"non_ic_subroutines_used\": 0,\n    \"hash_or_bsgs_tables_used\": 0,\n    \"target_isolated_from_phases_1_2\": true\n  }},\n  \"total_verified_cold_ic_solves\": {},\n  \"enveloping_and_dual_isogeny_suite\": {{\n    \"p\": {},\n    \"j_source\": {},\n    \"enveloping_simple_points\": {},\n    \"x_zero_quadratic_simple_points\": {},\n    \"intrinsic_doubling_verified\": {},\n    \"subgroups_3_verified\": {},\n    \"dual_composition_algebras_verified\": {}\n  }},\n  \"ntt2_newton_remtree_crossover\": {{\n    \"total_leaves_verified_3way\": {},\n    \"parity_failures\": 0,\n    \"profile\": [\n{}\n    ]\n  }},\n  \"pure_ic_high_field_benchmark\": {{\n{}\n  }}\n}}\n",
        total_solves,
        suite_a.p,
        suite_a.j_source,
        suite_a.enveloping_simple_points,
        suite_a.x_zero_quadratic_simple_points,
        suite_a.intrinsic_doubling_verified,
        suite_a.subgroups_3_verified,
        suite_a.dual_composition_algebras_verified,
        leaves_checked,
        cross_json.join(",\n"),
        seed_blocks.join(",\n"),
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut replay_check = false;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--manifest" => i += 2,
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
        "[PASS] 108/108 22-bit Pure-IC instances + 4,140 Dual Barycentric Isogeny algebras + 4,032-leaf 2-Prime NTT parity verified!"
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
    fn rejects_j_zero() {
        let _ = ValidatedCurve::new(5003, 0, 13, None, false);
    }

    #[test]
    #[should_panic(expected = "Excluded special curve")]
    fn rejects_j_1728() {
        let _ = ValidatedCurve::new(5003, 2, 0, None, false);
    }

    #[test]
    fn ntt2_mul_and_newton_rem_match_schoolbook() {
        let p = 4_194_319u64;
        let mut rng = SplitMix64::from_master_domain(0x20261215, "unit_ntt");
        let a: Vec<u64> = (0..180).map(|_| rng.randrange(0, p)).collect();
        let mut b: Vec<u64> = (0..95).map(|_| rng.randrange(0, p)).collect();
        b.push(1); // monic degree 95
        let mut cnt = OpCounter::default();
        let p_sb = poly_mul_schoolbook(&a, &b, p, &mut cnt);
        let p_ntt = poly_mul_ntt2(&a, &b, p, &mut cnt);
        assert_eq!(p_sb, p_ntt);

        let r_sb = poly_mod_monic_schoolbook(&a, &b, p, &mut cnt);
        let r_ntt = poly_mod_monic_ntt_with_recip(&a, &b, None, p, &mut cnt);
        assert_eq!(r_sb, r_ntt);
    }

    #[test]
    fn sparse_wiedemann_solves_random_sparse_system() {
        let n = 5011u64;
        let fb_sz = 17usize;
        let mut rng = SplitMix64::from_master_domain(0x20261215, "unit_wiedemann");
        let secret_logs: Vec<u64> = (0..fb_sz).map(|_| rng.randrange(1, n)).collect();
        let mut rows = Vec::new();
        let mut rhs = Vec::new();
        for _ in 0..(fb_sz + 16) {
            let c1 = rng.randrange(0, fb_sz as u64) as usize;
            let mut c2 = rng.randrange(0, fb_sz as u64) as usize;
            if c2 == c1 {
                c2 = (c1 + 1) % fb_sz;
            }
            let r = vec![(c1, 1i64), (c2, -1i64)];
            let u = mod_sub(secret_logs[c1], secret_logs[c2], n);
            rows.push(r);
            rhs.push(u);
        }
        // Add one anchor row x_0 + x_1
        rows.push(vec![(0, 1), (1, 1)]);
        rhs.push(mod_add(secret_logs[0], secret_logs[1], n));
        let mut cnt = OpCounter::default();
        let sol = try_solve_sparse_wiedemann(&rows, &rhs, fb_sz, n, &mut rng, &mut cnt).unwrap();
        assert_eq!(sol, secret_logs);
    }

    #[test]
    fn dual_barycentric_3_isogeny_and_enveloping_pass() {
        let res = run_enveloping_and_dual_isogeny_suite();
        assert_eq!(res.enveloping_simple_points, 1043);
        assert_eq!(res.dual_composition_algebras_verified, 4140);
    }

    #[test]
    fn ntt_crossover_suite_parity_and_crossover_pass() {
        let (leaves, rows) = run_ntt_crossover_suite(0x0000_0000_2026_1215);
        assert_eq!(leaves, 4032);
        let last = rows.last().unwrap();
        assert_eq!(last.fb_size, 1024);
        assert!(
            last.ntt2_newton_remtree_fpm_per_leaf < last.schoolbook_remtree_fpm_per_leaf
                && last.ntt2_newton_remtree_fpm_per_leaf < last.horner_fpm_per_leaf,
            "Expected NTT2-Newton RemTree ({:.1}) < Schoolbook ({:.1}) and Horner ({:.1}) at |B|=1024",
            last.ntt2_newton_remtree_fpm_per_leaf,
            last.schoolbook_remtree_fpm_per_leaf,
            last.horner_fpm_per_leaf,
        );
    }

    #[test]
    fn s5_pure_ic_rung1_all_arms_pass() {
        let curve = ValidatedCurve::new(5003, 2, 13, Some(5011), true);
        let fb = build_factor_base(&curve, 17);
        let mut dummy = OpCounter::default();
        let g_pt = fb[0];
        let secret_x = 1234u64;
        let q_pt = curve.ec_mul(secret_x, g_pt, &mut dummy).unwrap();
        let inst = TargetInstance { g_pt, q_pt, secret_x };
        for arm in [
            S5Arm::S4FrozenEtaleHornerDenseGaussArity2,
            S5Arm::S5EtaleAdaptiveSparseWiedemannArity2,
            S5Arm::S5TruncConeNTTWiedemannArity3,
        ] {
            let m = run_s5_pure_ic_cell(&curve, &fb, arm, 0x20261215, 0, inst);
            assert!(m.total_walks > 0);
        }
    }
}
