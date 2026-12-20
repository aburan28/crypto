//! Elliptic nets of rank one or two over any [`Field`].
//!
//! `W_v` follows the normalization of Section 3 of the preprint: `W_0 = 0`,
//! `W_{-v} = -W_v`, `W_{e_i} = W_{e_1 + e_2} = 1`, `W_{2 e_i} = Z_i`, and
//! `W_v = 0` exactly when `sum_i v_i R_i = O`.  Index vectors of L1 norm at
//! most four use the confluent determinant (3.2); larger ones use the Ward
//! halving recursion of Section 4.3, memoized.
//!
//! [`Net::line`] adds an evaluator for an affine family `k w + a` of index
//! vectors.  Ward's cyclic identity (3.7) on the triple `(k w + a, w, 2 w)`
//! gives, with `W_{-x} = -W_x`,
//!
//! ```text
//! W_{(k+2)w+a} W_{(k-2)w+a} W_w^2
//!   = W_{(k+1)w+a} W_{(k-1)w+a} W_{2w}^2 + W_{3w} W_{-w} W_{k w+a}^2 ,
//! ```
//!
//! which advances the family by two steps with a fixed number of field
//! operations per point once four seeds are known.  For `w = 1` and `a = 0`
//! it is the classical elliptic-divisibility-sequence recurrence
//! `W_{k+2} W_{k-2} = W_{k+1} W_{k-1} W_2^2 - W_3 W_1 W_k^2`.

use std::collections::HashMap;
use std::hash::{BuildHasher, Hasher};

use super::curve::{Curve, Point};
use super::field::Field;

/// Index vector; a rank-1 net ignores the second entry.
pub type Index = [i64; 2];

/// Hasher for the net cache.  The keys are short index vectors, so SipHash's
/// cryptographic mixing is pure overhead (it was ~34% of the fast-path
/// profile); this multiplicative mixer only has to spread keys evenly, never
/// to resist attack.  Hash quality affects lookup speed only: [`HashMap`]
/// stays correct for any hash function.
#[derive(Clone, Copy, Default)]
struct IndexHasher(u64);

impl IndexHasher {
    const K1: u64 = 0x9E37_79B9_7F4A_7C15; // golden ratio
    const K2: u64 = 0xC2B2_AE3D_27D4_EB4F;
}

impl Hasher for IndexHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut chunks = bytes.chunks_exact(8);
        for chunk in &mut chunks {
            let mut word = [0u8; 8];
            word.copy_from_slice(chunk);
            self.0 = (self.0 ^ u64::from_le_bytes(word)).wrapping_mul(Self::K1);
            self.0 = self.0.rotate_left(29).wrapping_add(Self::K2);
        }
        let rem = chunks.remainder();
        if !rem.is_empty() {
            let mut word = [0u8; 8];
            word[..rem.len()].copy_from_slice(rem);
            self.0 = (self.0 ^ u64::from_le_bytes(word)).wrapping_mul(Self::K1);
        }
    }

    #[inline]
    fn finish(&self) -> u64 {
        // splitmix64 finalizer: push the low-entropy multiply bits upward.
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

#[derive(Clone, Copy, Default)]
struct IndexHash;

impl BuildHasher for IndexHash {
    type Hasher = IndexHasher;
    #[inline]
    fn build_hasher(&self) -> IndexHasher {
        IndexHasher::default()
    }
}

/// The first standard basis vector `e` of Sections 3 and 4.
pub const E1: Index = [1, 0];
/// The second standard basis vector.
pub const E2: Index = [0, 1];

#[inline]
pub fn iadd(a: Index, b: Index) -> Index {
    [a[0] + b[0], a[1] + b[1]]
}
#[inline]
pub fn isub(a: Index, b: Index) -> Index {
    [a[0] - b[0], a[1] - b[1]]
}
#[inline]
pub fn iscale(k: i64, a: Index) -> Index {
    [k * a[0], k * a[1]]
}
#[inline]
fn l1(v: Index) -> u64 {
    v[0].unsigned_abs() + v[1].unsigned_abs()
}

/// Rank-1 or rank-2 elliptic net of a curve and admissible base points.
pub struct Net<F: Field> {
    pub curve: Curve<F>,
    pub bases: Vec<(F, F)>,
    cache: HashMap<Index, F, IndexHash>,
    /// Number of confluent-determinant evaluations performed so far; a cost
    /// ledger entry, not a result.
    pub base_evals: u64,
}

impl<F: Field> Net<F> {
    /// `None` unless there are one or two base points, each affine with
    /// `Z != 0`, with distinct abscissae, and with `R_1 + R_2 != O`.
    pub fn new(curve: Curve<F>, bases: Vec<(F, F)>) -> Option<Self> {
        if bases.is_empty() || bases.len() > 2 {
            return None;
        }
        for (x, y) in &bases {
            if !curve.on_curve(&Some((x.clone(), y.clone()))) || curve.zval(x, y).is_zero() {
                return None;
            }
        }
        if bases.len() == 2 {
            let (p, q) = (&bases[0], &bases[1]);
            if p.0 == q.0 || curve.add(&Some(p.clone()), &Some(q.clone())).is_none() {
                return None;
            }
        }
        Some(Self {
            curve,
            bases,
            cache: HashMap::default(),
            base_evals: 0,
        })
    }

    pub fn rank(&self) -> usize {
        self.bases.len()
    }

    fn zero(&self) -> F {
        self.curve.a1.zero()
    }
    fn one(&self) -> F {
        self.curve.a1.one()
    }

    /// The group point `R_v = sum_i v_i R_i`.
    pub fn point(&self, v: Index) -> Point<F> {
        let mut acc: Point<F> = None;
        for (i, base) in self.bases.iter().enumerate() {
            acc = self
                .curve
                .add(&acc, &self.curve.mul(v[i], &Some(base.clone())));
        }
        acc
    }

    /// `W_v` for any index vector.
    pub fn w(&mut self, v: Index) -> F {
        if v == [0, 0] {
            return self.zero();
        }
        if let Some(x) = self.cache.get(&v) {
            return x.clone();
        }
        let val = if l1(v) <= 4 {
            self.w_base(v)
        } else {
            // Halving: b is v modulo 2, or 2 e_1 when v is even.
            let odd = v[0] & 1 != 0 || v[1] & 1 != 0;
            let b: Index = if odd { [v[0] & 1, v[1] & 1] } else { [2, 0] };
            let wb = self.w(b);
            let u: Index = [(v[0] + b[0]) / 2, (v[1] + b[1]) / 2];
            let t: Index = [(v[0] - b[0]) / 2, (v[1] - b[1]) / 2];
            // W_v W_b = W_{u+e} W_{u-e} W_t^2 - W_{t+e} W_{t-e} W_u^2.
            let wu = self.w(u);
            let wt = self.w(t);
            let term1 = self
                .w(iadd(u, E1))
                .mul(&self.w(isub(u, E1)))
                .mul(&wt.square());
            let term2 = self
                .w(iadd(t, E1))
                .mul(&self.w(isub(t, E1)))
                .mul(&wu.square());
            term1.sub(&term2).div(&wb)
        };
        self.cache.insert(v, val.clone());
        val
    }

    /// The confluent determinant (3.2) for `0 < |v|_1 <= 4`.
    fn w_base(&mut self, v: Index) -> F {
        self.base_evals += 1;
        let rank = self.rank();
        let mut u = 0usize;
        let mut m = [0usize; 2];
        let mut eps = [0i64; 2];
        for i in 0..rank {
            if v[i] != 0 {
                m[i] = v[i].unsigned_abs() as usize;
                eps[i] = if v[i] > 0 { 1 } else { -1 };
                u += m[i];
            }
        }
        let mut factor = self.one();
        let mut rows: Vec<Vec<F>> = Vec::with_capacity(u);
        for i in 0..rank {
            if m[i] == 0 {
                continue;
            }
            let (x, y) = self.bases[i].clone();
            let z = self.curve.zval(&x, &y);
            let h = m[i] * (m[i] - 1) / 2;
            if h % 2 == 1 {
                factor = factor.neg(); // (-1)^{sum h_i}
            }
            let tail: usize = (i + 1..rank).map(|j| m[i] * m[j]).sum();
            if eps[i] == -1 && (m[i] * u + tail) % 2 == 1 {
                factor = factor.neg(); // eps_i^{m_i u + sum_{j>i} m_i m_j}
            }
            let neg_eps_z = if eps[i] == 1 { z.neg() } else { z.clone() };
            factor = factor.mul(&neg_eps_z.pow(h as u64)); // (-eps_i Z_i)^{h_i}
            for j in (i + 1)..rank {
                if v[i] * v[j] > 0 {
                    let diff = self.bases[j].0.sub(&x); // x_j - x_i
                    factor = factor.mul(
                        &diff
                            .inv()
                            .expect("distinct abscissae")
                            .pow((m[i] * m[j]) as u64),
                    );
                }
            }
            // Ordinate expansion eta(w) = sum b_h w^h at eps_i R_i.
            let neg_y = match self.curve.neg(&Some((x.clone(), y.clone()))) {
                Some((_, ny)) => ny,
                None => unreachable!("affine point"),
            };
            let mut b = vec![if eps[i] == 1 { y.clone() } else { neg_y }];
            let denom = if eps[i] == 1 { z.clone() } else { z.neg() }; // eps_i Z_i
            let inv_denom = denom.inv().expect("Z_i nonzero");
            for d in 1..m[i] {
                let nd = self.curve.rhs_shift_coeff(&x, d);
                let mut conv = self.curve.a1.mul(&b[d - 1]);
                for j in 1..d {
                    conv = conv.add(&b[j].mul(&b[d - j]));
                }
                b.push(nd.sub(&conv).mul(&inv_denom));
            }
            for d in 0..m[i] {
                let mut row = Vec::with_capacity(u);
                row.push(if d == 0 { self.one() } else { self.zero() });
                for j in 2..=u {
                    let val = if j % 2 == 0 {
                        mono(&x, j / 2, d)
                    } else {
                        let mut s = self.zero();
                        for (l, bl) in b.iter().enumerate().take(d + 1) {
                            s = s.add(&bl.mul(&mono(&x, (j - 3) / 2, d - l)));
                        }
                        s
                    };
                    row.push(val);
                }
                rows.push(row);
            }
        }
        factor.mul(&determinant(rows))
    }

    /// `W_{m w + a}` for `m0 <= m <= m1`, in order.
    ///
    /// Four seeds and the three constants `W_w, W_{2w}, W_{3w}` come from
    /// [`Net::w`]; then for `k >= m0 + 2`,
    ///
    /// ```text
    /// W_{(k+2)w+a} = ( W_{(k+1)w+a} W_{(k-1)w+a} W_{2w}^2
    ///                  + W_{3w} W_{-w} W_{k w+a}^2 ) / ( W_{(k-2)w+a} W_w^2 ),
    /// ```
    ///
    /// which is (3.7) on the triple `(k w + a, w, 2 w)`.  A zero denominator
    /// (a zero of the net four places back, or a vanishing `W_w`) falls back
    /// to [`Net::w`] for that single point, so zeros are exact.
    pub fn line(&mut self, w: Index, a: Index, m0: i64, m1: i64) -> Vec<F> {
        let count = (m1 - m0 + 1).max(0) as usize;
        let mut out: Vec<F> = Vec::with_capacity(count);
        if count == 0 {
            return out;
        }
        let at = |m: i64| -> Index { iadd(a, iscale(m, w)) };
        let w1 = self.w(w);
        let w2 = self.w(iscale(2, w));
        if w1.is_zero() || w2.is_zero() {
            for m in m0..=m1 {
                out.push(self.w(at(m)));
            }
            return out;
        }
        let w3 = self.w(iscale(3, w));
        let w1sq = w1.square();
        let w2sq = w2.square();
        let cross = w3.mul(&w1).neg(); // W_{3w} W_{-w} = -W_{3w} W_w
        for m in m0..=(m0 + 3).min(m1) {
            out.push(self.w(at(m)));
        }
        for k in (m0 + 2)..=(m1 - 2) {
            let idx = (k - m0) as usize;
            let num = out[idx + 1]
                .mul(&out[idx - 1])
                .mul(&w2sq)
                .add(&cross.mul(&out[idx].square()));
            let den = out[idx - 2].mul(&w1sq);
            let val = if den.is_zero() {
                self.w(at(k + 2))
            } else {
                num.div(&den)
            };
            out.push(val);
        }
        debug_assert_eq!(out.len(), count);
        out
    }
}

/// `[t^d] (x + t)^n`, as `binomial(n, d) x^{n-d}`.
fn mono<F: Field>(x: &F, n: usize, d: usize) -> F {
    if d > n {
        return x.zero();
    }
    let mut c = 1u64;
    for i in 0..d as u64 {
        c = c * (n as u64 - i) / (i + 1);
    }
    x.pow((n - d) as u64).mul_i64(c as i64)
}

fn determinant<F: Field>(mut a: Vec<Vec<F>>) -> F {
    let n = a.len();
    let mut det = a[0][0].one();
    for i in 0..n {
        let piv = (i..n).find(|&r| !a[r][i].is_zero());
        let Some(piv) = piv else {
            return a[0][0].zero();
        };
        if piv != i {
            a.swap(i, piv);
            det = det.neg();
        }
        det = det.mul(&a[i][i]);
        let inv = a[i][i].inv().expect("nonzero pivot");
        for r in (i + 1)..n {
            let f = a[r][i].mul(&inv);
            if f.is_zero() {
                continue;
            }
            for c in (i + 1)..n {
                a[r][c] = a[r][c].sub(&f.mul(&a[i][c]));
            }
        }
    }
    det
}
