//! Genus-4 general ordinary non-special hyperelliptic curve `C_4 : y^2 = f_9(x)` (`deg f_9 = 9`,
//! monic, asymmetric, non-isotrivial, `Aut(C_4) = {+-1}`), mandatory curve & cubic `j`-invariant
//! admission guards, and Mumford Jacobian `Jac(C_4)(F_p)` arithmetic (Cantor + `W = 32` batched).

use crate::field::{mod_pow_u128_uncounted, Fp, OpCounter, Rng64};
use crate::poly::Poly;

pub const GENUS: usize = 4;

/// Structured rejection reasons enforced programmatically on all candidate curves and subgroups.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CurveAdmissionError {
    NonMonicOrBadCoeff,
    SingularNonSquarefree,
    IsotrivialOrSpecialSymmetry(&'static str),
    SpecialCubicJInvariant0,
    SpecialCubicJInvariant1728,
    SingularDepressedCubic,
    NonOrdinaryHasseWittRank(usize),
    AnomalousOrder,
    LowEmbeddingDegree(u32),
}

/// Validate a depressed cubic `h(x) = x^3 + a x + b` over `F_p` (used in Recillas-Smith `Phi_4`
/// and elliptic cover checks), asserting:
/// - `4 a^3 + 27 b^2 != 0 (mod p)` (non-singular)
/// - `a != 0 (mod p)` (`j != 0`)
/// - `b != 0 (mod p)` (`j != 1728`)
/// - `j(E_h) = 1728 * 4 a^3 / (4 a^3 + 27 b^2) != 0, 1728 (mod p)`.
///
/// Returns the certified `j`-invariant `j_val in F_p \ {0, 1728 % p}`.
pub fn validate_nonspecial_depressed_cubic(
    p: u64,
    a: u64,
    b: u64,
) -> Result<u64, CurveAdmissionError> {
    let fp = Fp::new(p);
    let mut ops = OpCounter::default();
    let a = a % p;
    let b = b % p;
    let a3 = fp.mul(fp.sqr(a, &mut ops), a, &mut ops);
    let four_a3 = fp.dbl(fp.dbl(a3, &mut ops), &mut ops);
    let b2 = fp.sqr(b, &mut ops);
    let b2_3 = fp.add(fp.dbl(b2, &mut ops), b2, &mut ops);
    let b2_9 = fp.add(fp.dbl(b2_3, &mut ops), b2_3, &mut ops);
    let twentyseven_b2 = fp.add(fp.dbl(b2_9, &mut ops), b2_9, &mut ops);
    let denom = fp.add(four_a3, twentyseven_b2, &mut ops);

    if denom == 0 {
        return Err(CurveAdmissionError::SingularDepressedCubic);
    }
    if a == 0 {
        return Err(CurveAdmissionError::SpecialCubicJInvariant0);
    }
    if b == 0 {
        return Err(CurveAdmissionError::SpecialCubicJInvariant1728);
    }
    let j1728 = 1728 % p;
    let num = fp.mul(j1728, four_a3, &mut ops);
    let j_val = fp.mul(num, fp.inv(denom, &mut ops), &mut ops);
    if j_val == 0 {
        return Err(CurveAdmissionError::SpecialCubicJInvariant0);
    }
    if j_val == j1728 {
        return Err(CurveAdmissionError::SpecialCubicJInvariant1728);
    }
    Ok(j_val)
}

/// Compute the `4 x 4` Hasse-Witt / Cartier-Manin matrix `M_{i,j} = [x^{i*p - j}] f_9(x)^{(p-1)/2} mod p`
/// (`1 <= i, j <= 4`), returning `(M, det(M) mod p, rank(M), det(I_4 - T M) mod p)`.
pub fn hasse_witt_matrix_and_lpoly_mod_p(
    p: u64,
    coeffs: &[u64; 10],
) -> ([[u64; 4]; 4], u64, usize, [u64; 5]) {
    let exp = (p - 1) / 2;
    let poly_mul = |a: &[u64], b: &[u64]| -> Vec<u64> {
        let mut out = vec![0u128; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            let ai128 = u128::from(ai);
            for (j, &bj) in b.iter().enumerate() {
                out[i + j] += ai128 * u128::from(bj);
            }
        }
        let p128 = u128::from(p);
        out.into_iter().map(|v| (v % p128) as u64).collect()
    };

    let mut res = vec![1u64];
    let mut base = coeffs.to_vec();
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            res = poly_mul(&res, &base);
        }
        e >>= 1;
        if e > 0 {
            base = poly_mul(&base, &base);
        }
    }

    let mut m = [[0u64; 4]; 4];
    for i in 1..=4usize {
        for j in 1..=4usize {
            let idx = i * (p as usize) - j;
            m[i - 1][j - 1] = res.get(idx).copied().unwrap_or(0);
        }
    }

    // Compute rank(M) over F_p by Gaussian elimination:
    let fp = Fp::new(p);
    let mut ops = OpCounter::default();
    let mut ge = m;
    let mut rank = 0usize;
    for col in 0..4 {
        if let Some(piv) = (rank..4).find(|&r| ge[r][col] != 0) {
            ge.swap(rank, piv);
            let inv_p = fp.inv(ge[rank][col], &mut ops);
            for slot in ge[rank].iter_mut().skip(col) {
                *slot = fp.mul(*slot, inv_p, &mut ops);
            }
            for r in 0..4 {
                if r != rank && ge[r][col] != 0 {
                    let fac = ge[r][col];
                    for c in col..4 {
                        let sub = fp.mul(fac, ge[rank][c], &mut ops);
                        ge[r][c] = fp.sub(ge[r][c], sub, &mut ops);
                    }
                }
            }
            rank += 1;
        }
    }

    const PERMS: [([usize; 4], i8); 24] = [
        ([0, 1, 2, 3], 1),
        ([0, 1, 3, 2], -1),
        ([0, 2, 1, 3], -1),
        ([0, 2, 3, 1], 1),
        ([0, 3, 1, 2], 1),
        ([0, 3, 2, 1], -1),
        ([1, 0, 2, 3], -1),
        ([1, 0, 3, 2], 1),
        ([1, 2, 0, 3], 1),
        ([1, 2, 3, 0], -1),
        ([1, 3, 0, 2], -1),
        ([1, 3, 2, 0], 1),
        ([2, 0, 1, 3], 1),
        ([2, 0, 3, 1], -1),
        ([2, 1, 0, 3], -1),
        ([2, 1, 3, 0], 1),
        ([2, 3, 0, 1], 1),
        ([2, 3, 1, 0], -1),
        ([3, 0, 1, 2], -1),
        ([3, 0, 2, 1], 1),
        ([3, 1, 0, 2], 1),
        ([3, 1, 2, 0], -1),
        ([3, 2, 0, 1], -1),
        ([3, 2, 1, 0], 1),
    ];

    let mut det_poly = [0u64; 5];
    for &(perm, sgn) in &PERMS {
        let mut term = [0u64; 5];
        term[0] = 1;
        for (deg, &col) in perm.iter().enumerate() {
            let c0 = if deg == col { 1u64 } else { 0u64 };
            let c1 = (p - m[deg][col]) % p;
            let mut next = [0u64; 5];
            for k in 0..=deg {
                next[k] = (next[k] + term[k] * c0) % p;
                next[k + 1] = (next[k + 1] + term[k] * c1) % p;
            }
            term = next;
        }
        for k in 0..=4 {
            if sgn > 0 {
                det_poly[k] = (det_poly[k] + term[k]) % p;
            } else {
                det_poly[k] = (det_poly[k] + p - term[k]) % p;
            }
        }
    }
    // Note coeff of T^4 in det(I_4 - T M) is det(-M) = det(M) mod p!
    let det_m = det_poly[4];
    (m, det_m, rank, det_poly)
}

/// Validate subgroup order `#J` and prime subgroup `r | #J` against anomalous and low-embedding-degree families.
pub fn validate_subgroup_order_nonspecial(
    p: u64,
    jacobian_order: u128,
    r: u128,
) -> Result<(), CurveAdmissionError> {
    let p128 = u128::from(p);
    if jacobian_order == p128.pow(4) || r == p128 || r.is_multiple_of(p128) {
        return Err(CurveAdmissionError::AnomalousOrder);
    }
    for k in 1..=12u32 {
        if mod_pow_u128_uncounted(p128, u128::from(k), r) == 1 {
            return Err(CurveAdmissionError::LowEmbeddingDegree(k));
        }
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Div4 {
    pub deg: u8,
    pub u: [u64; GENUS],
    pub v: [u64; GENUS],
}

impl Div4 {
    pub const IDENTITY: Div4 = Div4 {
        deg: 0,
        u: [0; GENUS],
        v: [0; GENUS],
    };

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.deg == 0
    }
}

/// Strictly ordinary, asymmetric, non-special Genus-4 hyperelliptic curve `C_4 : y^2 = f_9(x)` over `F_p`.
#[derive(Clone, Debug)]
pub struct Curve4 {
    pub fp: Fp,
    pub f: Poly,
    pub hasse_witt_det: u64,
    pub lpoly_mod_p: [u64; 5],
}

impl Curve4 {
    /// Construct and programmatically validate a general ordinary non-special Genus-4 curve:
    /// - rejects non-monic, out-of-range, or singular (`gcd(f, f') != 1`) `f_9(x)`
    /// - rejects isotrivial `y^2 = x^9 + a`, semi-isotrivial `y^2 = x^9 + a x`, odd-only (`x -> -x` bielliptic),
    ///   and sparse symmetric families (requires >= 4 non-zero interior coefficients with mixed parity!)
    /// - asserts `det(M_p) != 0 mod p` (Hasse-Witt / Cartier-Manin rank `== 4 == g`, strictly ordinary!).
    pub fn new_general_ordinary(p: u64, coeffs: &[u64; 10]) -> Result<Self, CurveAdmissionError> {
        if coeffs[9] != 1 || coeffs.iter().any(|&c| c >= p) {
            return Err(CurveAdmissionError::NonMonicOrBadCoeff);
        }
        // Reject y^2 = x^9 + a and y^2 = x^9 + a x:
        if coeffs[1..9].iter().all(|&c| c == 0) {
            return Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(
                "isotrivial y^2 = x^9 + a excluded",
            ));
        }
        if coeffs[2..9].iter().all(|&c| c == 0) {
            return Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(
                "semi-isotrivial y^2 = x^9 + a x + b excluded",
            ));
        }
        // Reject x -> -x odd-polynomial symmetry (c0 == c2 == c4 == c6 == c8 == 0):
        let has_even_deg =
            coeffs[0] != 0 || coeffs[2] != 0 || coeffs[4] != 0 || coeffs[6] != 0 || coeffs[8] != 0;
        let has_odd_interior = coeffs[1] != 0 || coeffs[3] != 0 || coeffs[5] != 0 || coeffs[7] != 0;
        let nonzero_interior = coeffs[1..9].iter().filter(|&&c| c != 0).count();
        if !has_even_deg || !has_odd_interior || nonzero_interior < 4 {
            return Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(
                "special or sparse symmetric nonic excluded",
            ));
        }
        // Also check shifted depressed form x -> x - f_8/9 does not collapse to (x - s)^9 + a or (x - s)^9 + a(x - s)!
        let fp = Fp::new(p);
        let mut ops = OpCounter::default();
        let f = Poly::from_slice(coeffs);
        if !p.is_multiple_of(3) {
            let inv9 = fp.sqr(fp.inv3, &mut ops);
            let shift = fp.neg(fp.mul(coeffs[8], inv9, &mut ops), &mut ops);
            let f_dep = f.compose(&Poly::from_slice(&[shift, 1]), &fp, &mut ops);
            if f_dep.c[2..9].iter().all(|&c| c == 0) {
                return Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(
                    "shifted isotrivial (x - s)^9 + a(x - s) + b excluded",
                ));
            }
        }

        let df = f.deriv(&fp, &mut ops);
        if df.is_zero() || f.gcd_monic(&df, &fp, &mut ops).deg() != 0 {
            return Err(CurveAdmissionError::SingularNonSquarefree);
        }

        let (_, det_m, rank_m, lpoly_mod_p) = hasse_witt_matrix_and_lpoly_mod_p(p, coeffs);
        if rank_m != GENUS || det_m == 0 {
            return Err(CurveAdmissionError::NonOrdinaryHasseWittRank(rank_m));
        }

        Ok(Self {
            fp,
            f,
            hasse_witt_det: det_m,
            lpoly_mod_p,
        })
    }

    #[inline]
    pub fn p(&self) -> u64 {
        self.fp.p
    }

    pub fn unpack(&self, d: &Div4) -> (Poly, Poly) {
        let deg = d.deg as usize;
        let mut u = Poly::ZERO;
        let mut v = Poly::ZERO;
        for i in 0..deg {
            u.c[i] = d.u[i];
            v.c[i] = d.v[i];
        }
        u.c[deg] = 1;
        u.n = deg + 1;
        v.n = deg;
        v.trim();
        (u, v)
    }

    pub fn pack(&self, u: &Poly, v: &Poly) -> Div4 {
        debug_assert!(u.lead() == 1 && u.deg() <= GENUS);
        debug_assert!(v.is_zero() || v.deg() < u.deg());
        let deg = u.deg();
        let mut d = Div4 {
            deg: deg as u8,
            u: [0; GENUS],
            v: [0; GENUS],
        };
        d.u[..deg].copy_from_slice(&u.c[..deg]);
        let vn = v.n.min(deg);
        d.v[..vn].copy_from_slice(&v.c[..vn]);
        d
    }

    pub fn is_valid_divisor(&self, d: &Div4, ops: &mut OpCounter) -> bool {
        let deg = d.deg as usize;
        if deg > GENUS {
            return false;
        }
        let p = self.fp.p;
        if d.u.iter().chain(d.v.iter()).any(|&c| c >= p) {
            return false;
        }
        if d.u[deg..].iter().chain(d.v[deg..].iter()).any(|&c| c != 0) {
            return false;
        }
        if deg == 0 {
            return true;
        }
        let (u, v) = self.unpack(d);
        let v2 = v.sqr(&self.fp, ops);
        self.f
            .sub(&v2, &self.fp, ops)
            .rem(&u, &self.fp, ops)
            .is_zero()
    }

    pub fn point_divisor(&self, x: u64, y: u64, ops: &mut OpCounter) -> Option<Div4> {
        let p = self.fp.p;
        if x >= p || y >= p {
            return None;
        }
        if self.fp.sqr(y, ops) != self.f.eval(x, &self.fp, ops) {
            return None;
        }
        let mut d = Div4::IDENTITY;
        d.deg = 1;
        d.u[0] = self.fp.neg(x, ops);
        d.v[0] = y;
        Some(d)
    }

    #[inline]
    pub fn neg(&self, d: &Div4, ops: &mut OpCounter) -> Div4 {
        let mut out = *d;
        for i in 0..(d.deg as usize) {
            out.v[i] = self.fp.neg(d.v[i], ops);
        }
        out
    }

    pub fn add(&self, a: &Div4, b: &Div4, ops: &mut OpCounter) -> Div4 {
        if a.is_identity() {
            return *b;
        }
        if b.is_identity() {
            return *a;
        }
        if a == b {
            return self.double(a, ops);
        }
        let fp = &self.fp;
        let (u1, v1) = self.unpack(a);
        let (u2, v2) = self.unpack(b);
        let (d1, e1, e2) = u1.xgcd(&u2, fp, ops);
        let (u, v) = if d1.deg() == 0 {
            let u = u1.mul(&u2, fp, ops);
            let dv = v2.sub(&v1, fp, ops);
            let h = e1.mul(&dv, fp, ops).rem(&u2, fp, ops);
            let t = u1.mul(&h, fp, ops);
            (u, v1.add(&t, fp, ops))
        } else {
            let vsum = v1.add(&v2, fp, ops);
            let (d, c1, c2) = d1.xgcd(&vsum, fp, ops);
            let s1 = c1.mul(&e1, fp, ops);
            let s2 = c1.mul(&e2, fp, ops);
            let d_sq = d.sqr(fp, ops);
            let u = u1.mul(&u2, fp, ops).div_exact(&d_sq, fp, ops);
            let t1 = s1.mul(&u1, fp, ops).mul(&v2, fp, ops);
            let t2 = s2.mul(&u2, fp, ops).mul(&v1, fp, ops);
            let v1v2_f = v1.mul(&v2, fp, ops).add(&self.f, fp, ops);
            let t3 = c2.mul(&v1v2_f, fp, ops);
            let num = t1.add(&t2, fp, ops).add(&t3, fp, ops);
            let vq = num.div_exact(&d, fp, ops);
            (u, vq.rem(&u, fp, ops))
        };
        self.reduce(u, v, ops)
    }

    pub fn double(&self, a: &Div4, ops: &mut OpCounter) -> Div4 {
        if a.is_identity() {
            return Div4::IDENTITY;
        }
        let fp = &self.fp;
        let (u1, v1) = self.unpack(a);
        let two_v1 = v1.add(&v1, fp, ops);
        let (d, h1, h3) = u1.xgcd(&two_v1, fp, ops);
        let (u, v) = if d.deg() == 0 {
            let u = u1.sqr(fp, ops);
            let v1_sq = v1.sqr(fp, ops);
            let q = self.f.sub(&v1_sq, fp, ops).div_exact(&u1, fp, ops);
            let k = h3.mul(&q, fp, ops).rem(&u1, fp, ops);
            (u, v1.add(&u1.mul(&k, fp, ops), fp, ops))
        } else {
            let u = u1.div_exact(&d, fp, ops).sqr(fp, ops);
            let s1 = h1.mul(&u1, fp, ops).mul(&v1, fp, ops);
            let v1_sq_f = v1.sqr(fp, ops).add(&self.f, fp, ops);
            let num = s1.add(&h3.mul(&v1_sq_f, fp, ops), fp, ops);
            let vq = num.div_exact(&d, fp, ops);
            (u, vq.rem(&u, fp, ops))
        };
        self.reduce(u, v, ops)
    }

    pub fn reduce(&self, mut u: Poly, mut v: Poly, ops: &mut OpCounter) -> Div4 {
        let fp = &self.fp;
        while u.deg() > GENUS {
            let v2 = v.sqr(fp, ops);
            let q = self.f.sub(&v2, fp, ops).div_exact(&u, fp, ops);
            let un = q.make_monic(fp, ops);
            v = v.neg(fp, ops).rem(&un, fp, ops);
            u = un;
        }
        let u = u.make_monic(fp, ops);
        self.pack(&u, &v)
    }

    /// `W`-lane simultaneous batched-inversion Cantor addition (`6` batch inversions shared across `W` lanes).
    pub fn add_batch_lanes(
        &self,
        lanes: &[Div4],
        steps: &[Div4],
        out: &mut [Div4],
        ops: &mut OpCounter,
    ) {
        let w = lanes.len();
        assert_eq!(steps.len(), w);
        assert_eq!(out.len(), w);
        if w == 0 {
            return;
        }
        let fp = &self.fp;
        let mut active = vec![true; w];
        let mut u1s = vec![Poly::ZERO; w];
        let mut v1s = vec![Poly::ZERO; w];
        let mut u2s = vec![Poly::ZERO; w];
        let mut v2s = vec![Poly::ZERO; w];
        let mut r2s = vec![Poly::ZERO; w];

        for i in 0..w {
            if lanes[i].deg != 4 || steps[i].deg != 4 || lanes[i].u == steps[i].u {
                active[i] = false;
                continue;
            }
            let (u1, v1) = self.unpack(&lanes[i]);
            let (u2, v2) = self.unpack(&steps[i]);
            let r2 = u1.sub(&u2, fp, ops);
            if r2.n != 4 {
                active[i] = false;
                continue;
            }
            u1s[i] = u1;
            v1s[i] = v1;
            u2s[i] = u2;
            v2s[i] = v2;
            r2s[i] = r2;
        }

        let batch_inv_active =
            |active: &[bool], leads: &[u64], invs: &mut [u64], ops: &mut OpCounter| {
                let mut idx = Vec::with_capacity(w);
                let mut vals = Vec::with_capacity(w);
                for i in 0..w {
                    if active[i] {
                        idx.push(i);
                        vals.push(leads[i]);
                    }
                }
                if !vals.is_empty() {
                    let mut tmp = vec![0u64; vals.len()];
                    fp.batch_inv(&vals, &mut tmp, ops);
                    for (k, &lane_idx) in idx.iter().enumerate() {
                        invs[lane_idx] = tmp[k];
                    }
                }
            };

        let mut leads = vec![0u64; w];
        let mut invs = vec![0u64; w];
        for i in 0..w {
            if active[i] {
                leads[i] = r2s[i].lead();
            }
        }
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut tr2s = vec![Poly::ZERO; w];
        let mut ts2s = vec![Poly::ZERO; w];
        let mut r3s = vec![Poly::ZERO; w];
        let mut s3s = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let inv_l2 = invs[i];
            let mut tr2 = r2s[i];
            for cj in tr2.c.iter_mut().take(3) {
                *cj = fp.mul(*cj, inv_l2, ops);
            }
            tr2.c[3] = 1;
            let ts2 = Poly::constant(inv_l2);
            let (q2, r3) = u2s[i].divrem(&tr2, fp, ops);
            if r3.n != 3 {
                active[i] = false;
                continue;
            }
            tr2s[i] = tr2;
            ts2s[i] = ts2;
            r3s[i] = r3;
            s3s[i] = q2.mul(&ts2, fp, ops).neg(fp, ops);
        }

        for i in 0..w {
            if active[i] {
                leads[i] = r3s[i].lead();
            }
        }
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut tr3s = vec![Poly::ZERO; w];
        let mut ts3s = vec![Poly::ZERO; w];
        let mut r4s = vec![Poly::ZERO; w];
        let mut s4s = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let inv_l3 = invs[i];
            let mut tr3 = r3s[i];
            for cj in tr3.c.iter_mut().take(2) {
                *cj = fp.mul(*cj, inv_l3, ops);
            }
            tr3.c[2] = 1;
            let ts3 = s3s[i].scale(inv_l3, fp, ops);
            let (q3, r4) = tr2s[i].divrem(&tr3, fp, ops);
            if r4.n != 2 {
                active[i] = false;
                continue;
            }
            let q3_ts3 = q3.mul(&ts3, fp, ops);
            tr3s[i] = tr3;
            ts3s[i] = ts3;
            r4s[i] = r4;
            s4s[i] = ts2s[i].sub(&q3_ts3, fp, ops);
        }

        for i in 0..w {
            if active[i] {
                leads[i] = r4s[i].lead();
            }
        }
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut s5s = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let inv_l4 = invs[i];
            let mut tr4 = r4s[i];
            tr4.c[0] = fp.mul(tr4.c[0], inv_l4, ops);
            tr4.c[1] = 1;
            let ts4 = s4s[i].scale(inv_l4, fp, ops);
            let (q4, r5) = tr3s[i].divrem(&tr4, fp, ops);
            if r5.n != 1 {
                active[i] = false;
                continue;
            }
            leads[i] = r5.c[0];
            let q4_ts4 = q4.mul(&ts4, fp, ops);
            s5s[i] = ts3s[i].sub(&q4_ts4, fp, ops);
        }

        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut u_red1 = vec![Poly::ZERO; w];
        let mut v_comp_vec = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let e1 = s5s[i].scale(invs[i], fp, ops);
            let u_comp = u1s[i].mul(&u2s[i], fp, ops);
            let dv = v2s[i].sub(&v1s[i], fp, ops);
            let h = e1.mul(&dv, fp, ops).rem(&u2s[i], fp, ops);
            let v_comp = v1s[i].add(&u1s[i].mul(&h, fp, ops), fp, ops);
            let v2_sq = v_comp.sqr(fp, ops);
            let q1 = self.f.sub(&v2_sq, fp, ops).div_exact(&u_comp, fp, ops);
            if q1.is_zero() || q1.deg() <= GENUS {
                active[i] = false;
                continue;
            }
            leads[i] = q1.lead();
            u_red1[i] = q1;
            v_comp_vec[i] = v_comp;
        }

        let mut done_fast = vec![false; w];
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut u_red2 = vec![Poly::ZERO; w];
        let mut v_red1_vec = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let mut un1 = u_red1[i];
            let d1 = un1.deg();
            for cj in un1.c.iter_mut().take(d1) {
                *cj = fp.mul(*cj, invs[i], ops);
            }
            un1.c[d1] = 1;
            let vn1 = v_comp_vec[i].neg(fp, ops).rem(&un1, fp, ops);
            if d1 <= GENUS {
                out[i] = self.pack(&un1, &vn1);
                done_fast[i] = true;
                active[i] = false;
                continue;
            }
            let vn1_sq = vn1.sqr(fp, ops);
            let q2 = self.f.sub(&vn1_sq, fp, ops).div_exact(&un1, fp, ops);
            if q2.is_zero() || q2.deg() > GENUS {
                active[i] = false;
                continue;
            }
            leads[i] = q2.lead();
            u_red2[i] = q2;
            v_red1_vec[i] = vn1;
        }

        batch_inv_active(&active, &leads, &mut invs, ops);
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let mut un2 = u_red2[i];
            let d2 = un2.deg();
            for cj in un2.c.iter_mut().take(d2) {
                *cj = fp.mul(*cj, invs[i], ops);
            }
            un2.c[d2] = 1;
            let vn2 = v_red1_vec[i].neg(fp, ops).rem(&un2, fp, ops);
            out[i] = self.pack(&un2, &vn2);
            done_fast[i] = true;
        }

        for i in 0..w {
            if !done_fast[i] {
                out[i] = self.add(&lanes[i], &steps[i], ops);
            }
        }
    }

    pub fn scalar_mul(&self, d: &Div4, k: u128, ops: &mut OpCounter) -> Div4 {
        if k == 0 || d.is_identity() {
            return Div4::IDENTITY;
        }
        let mut acc = Div4::IDENTITY;
        let bits = 128 - k.leading_zeros();
        for bit in (0..bits).rev() {
            if !acc.is_identity() {
                acc = self.double(&acc, ops);
            }
            if (k >> bit) & 1 == 1 {
                acc = self.add(&acc, d, ops);
            }
        }
        acc
    }

    pub fn scalar_mul_rtl(&self, d: &Div4, mut k: u128, ops: &mut OpCounter) -> Div4 {
        if k == 0 || d.is_identity() {
            return Div4::IDENTITY;
        }
        let mut acc = Div4::IDENTITY;
        let mut base = *d;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(&base, ops);
            }
        }
        acc
    }

    pub fn random_divisor(&self, sqrt_tab: &[u32], rng: &mut Rng64, ops: &mut OpCounter) -> Div4 {
        let p = self.fp.p;
        let mut acc = Div4::IDENTITY;
        let mut count = 0;
        while count < GENUS + 2 {
            let x = rng.gen_range_u64(p);
            let y2 = self.f.eval(x, &self.fp, ops);
            let sq = sqrt_tab[y2 as usize];
            if sq == u32::MAX {
                continue;
            }
            let s = u64::from(sq);
            let y = if rng.next_u64() & 1 == 1 {
                self.fp.neg(s, ops)
            } else {
                s
            };
            let pt = self.point_divisor(x, y, ops).expect("valid affine point");
            acc = self.add(&acc, &pt, ops);
            count += 1;
        }
        acc
    }
}
