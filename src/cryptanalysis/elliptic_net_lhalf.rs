//! Exact toy implementation of the elliptic-net gate and Sections 3--4 search
//! from K. Zhang, "Elliptic Curve Discrete Logarithms in L[1/2] Time"
//! (Hexagon 2612.02490v1, December 2026).
//!
//! The module is an exact small-field port of the upstream finite-check
//! machinery plus the extension tests in
//! `research/elliptic_net_lhalf_20261216/`.  It supports arbitrary smooth
//! long Weierstrass curves over small prime fields (characteristics 2 and 3
//! included), rank-1 and rank-2 elliptic nets, the regularized quotient
//! `C_{b,v}`, the support gate `Omega(v)`, sphere isolation and witness
//! extraction.  It intentionally does not implement the theta/Gaussian-sum
//! acceleration; that is a proof layer, not a finite toy.

use std::collections::HashMap;

// Submodules live in `elliptic_net_lhalf/`.  The explicit paths let the file
// also compile on its own (`rustc --edition 2021 --test` on this file), where
// it is the crate root.
#[path = "elliptic_net_lhalf/curve.rs"]
pub mod curve;
#[cfg(test)]
#[path = "elliptic_net_lhalf/fast_tests.rs"]
mod fast_tests;
#[path = "elliptic_net_lhalf/field.rs"]
pub mod field;
#[path = "elliptic_net_lhalf/net.rs"]
pub mod net;
#[path = "elliptic_net_lhalf/search.rs"]
pub mod search;
#[path = "elliptic_net_lhalf/summation.rs"]
pub mod summation;

#[inline]
fn addm(x: u64, y: u64, p: u64) -> u64 {
    ((x % p) + (y % p)) % p
}
#[inline]
fn subm(x: u64, y: u64, p: u64) -> u64 {
    ((x % p) + p - (y % p)) % p
}
#[inline]
fn mulm(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}
pub fn powm(mut x: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
    x %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, x, p);
        }
        x = mulm(x, x, p);
        e >>= 1;
    }
    r
}
#[inline]
fn invm(x: u64, p: u64) -> u64 {
    debug_assert!(!x.is_multiple_of(p), "inverse of zero");
    powm(x, p.saturating_sub(2), p)
}

/// Generalized long Weierstrass curve `y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6`
/// over a small prime field `F_p`.
#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a1: u64,
    pub a2: u64,
    pub a3: u64,
    pub a4: u64,
    pub a6: u64,
}

pub type Pt = Option<(u64, u64)>;

impl Curve {
    pub fn new(p: u64, coeffs: [u64; 5]) -> Option<Self> {
        let [a1, a2, a3, a4, a6] = coeffs.map(|x| x % p);
        let b2 = addm(mulm(a1, a1, p), mulm(4 % p, a2, p), p);
        let b4 = addm(mulm(2 % p, a4, p), mulm(a1, a3, p), p);
        let b6 = addm(mulm(a3, a3, p), mulm(4 % p, a6, p), p);
        let t1 = mulm(mulm(a1, a1, p), a6, p);
        let t2 = mulm(mulm(a1, a3, p), a4, p);
        let t3 = mulm(mulm(4 % p, a2, p), a6, p);
        let t4 = mulm(mulm(a2, mulm(a3, a3, p), p), 1, p);
        let t5 = mulm(a4, a4, p);
        let b8 = subm(addm(subm(addm(t1, t3, p), t2, p), t4, p), t5, p);
        // -b2^2 b8 - 8 b4^3 - 27 b6^2 + 9 b2 b4 b6.
        let disc = subm(
            subm(
                subm(0, mulm(mulm(b2, b2, p), b8, p), p),
                mulm(8 % p, mulm(b4, mulm(b4, b4, p), p), p),
                p,
            ),
            subm(
                mulm(27 % p, mulm(b6, b6, p), p),
                mulm(9 % p, mulm(mulm(b2, b4, p), b6, p), p),
                p,
            ),
            p,
        );
        if disc == 0 {
            None
        } else {
            Some(Self {
                p,
                a1,
                a2,
                a3,
                a4,
                a6,
            })
        }
    }

    pub fn coeffs(&self) -> [u64; 5] {
        [self.a1, self.a2, self.a3, self.a4, self.a6]
    }
    pub fn ell(&self, x: u64) -> u64 {
        addm(mulm(self.a1, x, self.p), self.a3, self.p)
    }
    pub fn nn(&self, x: u64) -> u64 {
        addm(
            addm(
                addm(
                    powm(x, 3, self.p),
                    mulm(self.a2, mulm(x, x, self.p), self.p),
                    self.p,
                ),
                mulm(self.a4, x, self.p),
                self.p,
            ),
            self.a6,
            self.p,
        )
    }
    pub fn zfun(&self, x: u64, y: u64) -> u64 {
        addm(mulm(2 % self.p, y, self.p), self.ell(x), self.p)
    }
    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let lhs = addm(mulm(y, y, self.p), mulm(self.ell(x), y, self.p), self.p);
                lhs == self.nn(x)
            }
        }
    }
    pub fn neg(&self, pt: Pt) -> Pt {
        pt.map(|(x, y)| (x, subm(0, addm(y, self.ell(x), self.p), self.p)))
    }
    pub fn add(&self, pp: Pt, qq: Pt) -> Pt {
        let (px, py) = match pp {
            Some(q) => q,
            None => return qq,
        };
        let (qx, qy) = match qq {
            Some(q) => q,
            None => return pp,
        };
        let p = self.p;
        let lambda = if px == qx {
            if pp == self.neg(qq) {
                return None;
            }
            let num = subm(
                addm(
                    addm(
                        mulm(3 % p, mulm(px, px, p), p),
                        mulm(mulm(2 % p, self.a2, p), px, p),
                        p,
                    ),
                    self.a4,
                    p,
                ),
                mulm(self.a1, py, p),
                p,
            );
            mulm(num, invm(self.zfun(px, py), p), p)
        } else {
            mulm(subm(qy, py, p), invm(subm(qx, px, p), p), p)
        };
        let r = subm(
            subm(
                subm(
                    addm(mulm(lambda, lambda, p), mulm(self.a1, lambda, p), p),
                    0,
                    p,
                ),
                self.a2,
                p,
            ),
            addm(px, qx, p),
            p,
        );
        let yraw = addm(mulm(lambda, subm(r, px, p), p), py, p);
        self.neg(Some((r, yraw)))
    }
    pub fn mul(&self, mut n: i64, pt: Pt) -> Pt {
        if n < 0 {
            return self.mul(-n, self.neg(pt));
        }
        let mut r = None;
        let mut b = pt;
        while n > 0 {
            if n & 1 == 1 {
                r = self.add(r, b);
            }
            b = self.add(b, b);
            n >>= 1;
        }
        r
    }
    pub fn affine_points(&self) -> Vec<(u64, u64)> {
        let mut pts = Vec::new();
        for x in 0..self.p {
            for y in 0..self.p {
                if self.on_curve(Some((x, y))) {
                    pts.push((x, y));
                }
            }
        }
        pts
    }
    pub fn order(&self) -> u64 {
        1 + self.affine_points().len() as u64
    }
}

fn binom(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut r = 1u128;
    for i in 0..k {
        r = r * (n - i) as u128 / (i + 1) as u128;
    }
    r as u64
}

fn det_mod(mut a: Vec<Vec<u64>>, p: u64) -> u64 {
    let n = a.len();
    let mut d = 1u64;
    for i in 0..n {
        let mut piv = None;
        for j in i..n {
            if !a[j][i].is_multiple_of(p) {
                piv = Some(j);
                break;
            }
        }
        let Some(j) = piv else {
            return 0;
        };
        if i != j {
            a.swap(i, j);
            d = subm(0, d, p);
        }
        let pivv = a[i][i] % p;
        d = mulm(d, pivv, p);
        let iv = invm(pivv, p);
        for r in (i + 1)..n {
            let u = mulm(a[r][i] % p, iv, p);
            if u != 0 {
                for c in (i + 1)..n {
                    a[r][c] = subm(a[r][c] % p, mulm(u, a[i][c] % p, p), p);
                }
            }
        }
    }
    d
}

/// Rank 1 or 2 elliptic net with a confluent-determinant base case for small
/// index vectors and the paper's Ward-identity halving recurrence above it.
pub struct FastNet<'a> {
    pub curve: &'a Curve,
    pub bases: Vec<(u64, u64)>,
    pub coeffs: [u64; 5],
    cache: HashMap<Vec<i64>, u64>,
    base_cache: HashMap<Vec<i64>, u64>,
}

impl<'a> FastNet<'a> {
    pub fn new(curve: &'a Curve, bases: &[(u64, u64)]) -> Self {
        assert!(!bases.is_empty() && bases.len() <= 2, "rank 1 or 2 only");
        assert!(bases
            .iter()
            .all(|q| curve.on_curve(Some(*q)) && curve.zfun(q.0, q.1) != 0));
        for i in 0..bases.len() {
            for j in (i + 1)..bases.len() {
                assert_ne!(bases[i].0, bases[j].0, "distinct x coordinates required");
            }
        }
        Self {
            curve,
            bases: bases.to_vec(),
            coeffs: curve.coeffs(),
            cache: HashMap::new(),
            base_cache: HashMap::new(),
        }
    }

    pub fn point(&self, v: &[i64]) -> Pt {
        let mut acc: Pt = None;
        for (j, &c) in v.iter().enumerate() {
            acc = self.curve.add(acc, self.curve.mul(c, Some(self.bases[j])));
        }
        acc
    }

    fn mono(&self, x: u64, n: usize, d: usize, p: u64) -> u64 {
        if d > n {
            0
        } else {
            mulm(binom(n, d), powm(x, (n - d) as u64, p), p)
        }
    }

    /// Confluent determinant for an index vector of L1 norm at most 4.
    fn w_base(&mut self, v: &[i64]) -> u64 {
        if let Some(&w) = self.base_cache.get(v) {
            return w;
        }
        let u: usize = v.iter().map(|a| a.unsigned_abs() as usize).sum();
        if u == 0 {
            return 0;
        }
        let p = self.curve.p;
        let cc = self.coeffs;
        let [a1, a2, _a3, _a4, _a6] = cc;
        let mut z = 1u64;
        let mut mmat: Vec<Vec<u64>> = Vec::new();
        for i in 0..v.len() {
            let vi = v[i];
            if vi == 0 {
                continue;
            }
            let (x, y) = self.bases[i];
            let m = vi.unsigned_abs() as usize;
            let eps: i64 = if vi > 0 { 1 } else { -1 };
            let h = m * (m - 1) / 2;
            z = mulm(z, if h.is_multiple_of(2) { 1 } else { p - 1 }, p);
            let sumtail: usize = v
                .iter()
                .skip(i + 1)
                .map(|a| m * a.unsigned_abs() as usize)
                .sum();
            let exp_sign = m * u + sumtail;
            if eps == -1 && exp_sign % 2 == 1 {
                z = mulm(z, p - 1, p);
            }
            let neg_eps_z = if eps == 1 {
                subm(0, self.curve.zfun(x, y), p)
            } else {
                self.curve.zfun(x, y)
            };
            z = mulm(z, powm(neg_eps_z, h as u64, p), p);
            for j in (i + 1)..v.len() {
                if v[j] * vi > 0 {
                    let xj = self.bases[j].0;
                    let diff = subm(xj, x, p);
                    let inv_diff = invm(diff, p);
                    let exponent = m * v[j].unsigned_abs() as usize;
                    z = mulm(z, powm(inv_diff, exponent as u64, p), p);
                }
            }
            let mut b = vec![if eps == 1 {
                y
            } else {
                self.curve.neg(Some((x, y))).unwrap().1
            }];
            let zz = self.curve.zfun(x, y);
            let denom = if eps == 1 { zz } else { subm(0, zz, p) };
            let inv_denom = invm(denom, p);
            for d in 1..m {
                let nd = match d {
                    1 => addm(
                        addm(
                            mulm(3 % p, mulm(x, x, p), p),
                            mulm(mulm(2 % p, a2, p), x, p),
                            p,
                        ),
                        self.curve.a4,
                        p,
                    ),
                    2 => addm(mulm(3 % p, x, p), a2, p),
                    3 => 1 % p,
                    _ => 0,
                };
                let mut conv = mulm(a1, *b.last().unwrap(), p);
                for j in 1..d {
                    conv = addm(conv, mulm(b[j], b[d - j], p), p);
                }
                let val = mulm(subm(nd, conv, p), inv_denom, p);
                b.push(val);
            }
            for d in 0..m {
                let mut row = Vec::with_capacity(u);
                row.push(if d == 0 { 1 % p } else { 0 });
                for j in 2..=u {
                    let val = if j % 2 == 0 {
                        self.mono(x, j / 2, d, p)
                    } else {
                        let mut s = 0u64;
                        for l in 0..=d {
                            let ml = if l < b.len() { b[l] } else { 0 };
                            s = addm(s, mulm(ml, self.mono(x, (j - 3) / 2, d - l, p), p), p);
                        }
                        s
                    };
                    row.push(val % p);
                }
                mmat.push(row);
            }
        }
        let det = det_mod(mmat, p);
        let val = mulm(det, z, p) % p;
        self.base_cache.insert(v.to_vec(), val);
        val
    }

    pub fn w(&mut self, v: &[i64]) -> u64 {
        if let Some(&w) = self.cache.get(v) {
            return w;
        }
        let p = self.curve.p;
        let norm: u64 = v.iter().map(|a| a.unsigned_abs()).sum();
        let val = if norm == 0 {
            0
        } else if norm <= 4 {
            self.w_base(v)
        } else {
            let b: Vec<i64> = if v.iter().any(|a| a.rem_euclid(2) == 1) {
                v.iter().map(|a| a.rem_euclid(2)).collect()
            } else {
                let mut bb = vec![0i64; v.len()];
                bb[0] = 2;
                bb
            };
            let wb = self.w_base(&b);
            assert!(
                !wb.is_multiple_of(p),
                "W_b vanished for admissible halving vector"
            );
            let u: Vec<i64> = v.iter().zip(&b).map(|(a, c)| (a + c) / 2).collect();
            let wvec: Vec<i64> = v.iter().zip(&b).map(|(a, c)| (a - c) / 2).collect();
            let mut up = u.clone();
            let mut um = u.clone();
            let mut wp = wvec.clone();
            let mut wm = wvec.clone();
            up[0] += 1;
            um[0] -= 1;
            wp[0] += 1;
            wm[0] -= 1;
            let t1 = mulm(
                mulm(self.w(&up), self.w(&um), p),
                powm(self.w(&wvec), 2, p),
                p,
            );
            let t2 = mulm(mulm(self.w(&wp), self.w(&wm), p), powm(self.w(&u), 2, p), p);
            mulm(subm(t1, t2, p), invm(wb, p), p)
        };
        self.cache.insert(v.to_vec(), val);
        val
    }

    pub fn x_regular(&mut self, v: &[i64]) -> u64 {
        let p = self.curve.p;
        let mut vp = v.to_vec();
        vp[0] += 1;
        let mut vm = v.to_vec();
        vm[0] -= 1;
        let lhs = mulm(self.bases[0].0 % p, powm(self.w(v), 2, p), p);
        subm(lhs, mulm(self.w(&vp), self.w(&vm), p), p)
    }

    pub fn e(&self) -> Vec<i64> {
        let mut e = vec![0i64; self.bases.len()];
        e[0] = 1;
        e
    }

    /// Regularized quotient `C_{b,v}` for odd positive `b`.
    pub fn c_quot(&mut self, b: i64, v: &[i64]) -> u64 {
        assert!(b > 0 && b % 2 == 1);
        let p = self.curve.p;
        let wv = self.w(v);
        if wv != 0 {
            let bv: Vec<i64> = v.iter().map(|a| a * b).collect();
            mulm(self.w(&bv), invm(wv, p), p)
        } else {
            let lb = (b as u64 * b as u64 - 1) / 2;
            let xv = self.x_regular(v);
            mulm((b as u64) % p, powm(xv, lb, p), p)
        }
    }
}

fn addv(u: &[i64], v: &[i64]) -> Vec<i64> {
    u.iter().zip(v).map(|(a, b)| a + b).collect()
}
fn scalev(m: i64, v: &[i64]) -> Vec<i64> {
    v.iter().map(|a| a * m).collect()
}

/// Build the paper's positive-odd base-`B` chain `0=A_0<...<A_t=M`.
pub fn build_chain(m: u64, b_radix: u64, g: usize) -> Vec<u64> {
    assert!(m > 0 && m % 2 == 1);
    assert!(b_radix >= 3 && b_radix % 2 == 1);
    let y = b_radix.pow(g as u32);
    let mut digits = Vec::new();
    let mut mm = m;
    while mm > 0 {
        digits.push(mm % y);
        mm /= y;
    }
    let mut place = 1u64;
    let mut terms = Vec::new();
    for mut d in digits {
        while d > 0 {
            if d % 2 == 0 {
                terms.push((1u64, place));
                d -= 1;
            } else {
                terms.push((d, place));
                d = 0;
            }
        }
        place *= y;
    }
    let mut endpoints = vec![0u64];
    for (c, pl) in terms {
        endpoints.push(endpoints.last().unwrap() + c * pl);
    }
    assert_eq!(*endpoints.last().unwrap(), m);
    endpoints
}

/// Exact support gate `Omega(v)` from (3.9), rank 1 or 2.
pub struct WeightOracle<'a> {
    pub net: FastNet<'a>,
    pub endpoints: Vec<u64>,
    pub rank: usize,
}

impl<'a> WeightOracle<'a> {
    pub fn new(curve: &'a Curve, bases: &[(u64, u64)], endpoints: Vec<u64>, rank: usize) -> Self {
        assert_eq!(bases.len(), rank);
        Self {
            net: FastNet::new(curve, bases),
            endpoints,
            rank,
        }
    }
    pub fn vec_i(&self, i: i64) -> Vec<i64> {
        if self.rank == 1 {
            vec![i]
        } else {
            vec![i, -1]
        }
    }
    pub fn omega(&mut self, v: &[i64]) -> u64 {
        let p = self.net.curve.p;
        let a = self.endpoints.clone();
        let e = self.net.e();
        let mut total = 0u64;
        for j in 0..a.len() - 1 {
            let b = (a[j + 1] - a[j]) as i64;
            let mut term = self.net.c_quot(b, v);
            let idx = addv(&scalev((a[j + 1] + a[j]) as i64, v), &scalev(2, &e));
            term = mulm(term, self.net.w(&idx), p);
            for h in 0..a.len() {
                if h != j && h != j + 1 {
                    let idx2 = addv(&scalev(a[h] as i64, v), &e);
                    term = mulm(term, powm(self.net.w(&idx2), 2, p), p);
                }
            }
            total = addm(total, term, p);
        }
        total
    }
    pub fn omega_i(&mut self, i: i64) -> u64 {
        let v = self.vec_i(i);
        self.omega(&v)
    }
    pub fn sphere_sum(&mut self, c: i64, k: usize, j: u64, b_radix: u64) -> u64 {
        if k == 0 {
            return if j == 0 { self.omega_i(c) } else { 0 };
        }
        let p = self.net.curve.p;
        let r = (j as f64).sqrt().floor() as i64;
        let place = b_radix.pow((k - 1) as u32) as i64;
        let mut total = 0u64;
        for x in -r..=r {
            let xx = (x * x) as u64;
            if xx > j {
                continue;
            }
            let term = self.sphere_sum(c + x * place, k - 1, j - xx, b_radix);
            total = addm(total, term, p);
        }
        total
    }
    pub fn extract_witness(
        &mut self,
        c: i64,
        k: usize,
        j: u64,
        b_radix: u64,
    ) -> Option<(i64, Vec<i64>)> {
        if self.net.curve.p == 0 {
            return None;
        }
        if k == 0 {
            if j == 0 && self.omega_i(c) != 0 {
                return Some((c, vec![]));
            }
            return None;
        }
        let r = (j as f64).sqrt().floor() as i64;
        let place = b_radix.pow((k - 1) as u32) as i64;
        for x in -r..=r {
            let xx = (x * x) as u64;
            if xx > j {
                continue;
            }
            let c2 = c + x * place;
            let s = self.sphere_sum(c2, k - 1, j - xx, b_radix);
            if s != 0 {
                if let Some((i, mut lower)) = self.extract_witness(c2, k - 1, j - xx, b_radix) {
                    lower.push(x);
                    return Some((i, lower));
                }
            }
        }
        None
    }
}

pub fn balanced_digits(b_radix: u64, k: usize, mut t: i64) -> Option<Vec<i64>> {
    let h = ((b_radix - 1) / 2) as i64;
    let mut out = Vec::with_capacity(k);
    let b = b_radix as i64;
    for _ in 0..k {
        let mut x = (t + h).rem_euclid(b) - h;
        out.push(x);
        t = (t - x) / b;
        let _ = &mut x;
    }
    if t == 0 {
        Some(out)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn example_3_3_f13_rank1_chain() {
        let cv = Curve::new(13, [0, 0, 0, 1, 1]).unwrap();
        let p = (4u64, 2u64);
        assert!(cv.on_curve(Some(p)));
        let mut orc = WeightOracle::new(&cv, &[p], vec![0, 1, 4, 9], 1);
        let got: Vec<u64> = [0i64, 1, 8, 9].iter().map(|&i| orc.omega_i(i)).collect();
        assert_eq!(got, vec![10, 0, 0, 4]);
    }

    #[test]
    fn rank1_support_char2_and_char3() {
        let c2 = Curve::new(2, [0, 0, 1, 0, 0]).unwrap();
        let p2 = (0u64, 0u64);
        assert!(c2.mul(3, Some(p2)).is_none());
        let mut o2 = WeightOracle::new(&c2, &[p2], vec![0, 3], 1);
        for i in 0..3 {
            assert_eq!(
                o2.omega_i(i) != 0,
                c2.mul(i, Some(p2)).is_none(),
                "F2 i={i}"
            );
        }
        let c3 = Curve::new(3, [0, 0, 0, 2, 1]).unwrap();
        let p3 = (0u64, 1u64);
        assert!(c3.mul(7, Some(p3)).is_none());
        let mut o3 = WeightOracle::new(&c3, &[p3], vec![0, 1, 4, 7], 1);
        for i in 0..7 {
            assert_eq!(
                o3.omega_i(i) != 0,
                c3.mul(i, Some(p3)).is_none(),
                "F3 i={i}"
            );
        }
    }

    #[test]
    fn rank2_gate_support_order9_and_nonmember() {
        // F13 y^2=x^3+x+1, P=(4,2) order 9; all k=2..7.
        let c13 = Curve::new(13, [0, 0, 0, 1, 1]).unwrap();
        let p13 = (4u64, 2u64);
        assert!(c13.mul(9, Some(p13)).is_none());
        for k in 2..8i64 {
            let q = c13.mul(k, Some(p13)).unwrap();
            if q.0 == p13.0 {
                continue;
            }
            let mut o = WeightOracle::new(&c13, &[p13, q], vec![0, 1, 4, 9], 2);
            for i in -2..12i64 {
                assert_eq!(
                    o.omega_i(i) != 0,
                    c13.mul(i, Some(p13)) == Some(q),
                    "F13 k={k} i={i}"
                );
            }
        }
        // F17 nonmember: P order 3, Q order 5, M=15 annihilates both.
        let c17 = Curve::new(17, [0, 0, 0, 1, 5]).unwrap();
        let p17 = (3u64, 1u64);
        let q17 = (5u64, 4u64);
        assert!(c17.mul(3, Some(p17)).is_none());
        assert!(c17.mul(5, Some(q17)).is_none());
        let mut o = WeightOracle::new(&c17, &[p17, q17], vec![0, 1, 4, 9, 14, 15], 2);
        for i in 0..12i64 {
            assert_eq!(o.omega_i(i), 0, "nonmember F17 i={i}");
        }
    }

    #[test]
    fn sphere_log_search_f47_order49() {
        let c47 = Curve::new(47, [0, 0, 0, 1, 8]).unwrap();
        let p47 = (0u64, 14u64);
        assert!(c47.mul(49, Some(p47)).is_none());
        let mut o = WeightOracle::new(
            &c47,
            &[p47, c47.mul(2, Some(p47)).unwrap()],
            build_chain(49, 3, 1),
            2,
        );
        // toy parameters a=2, B=3, g=1 => k0=1, J in [0,2]
        let centers = [0i64, 3, 6];
        let mut found = None;
        for &c in &centers {
            for j in 0..=2u64 {
                let s = o.sphere_sum(c, 1, j, 3);
                if s != 0 {
                    let w = o.extract_witness(c, 1, j, 3).unwrap();
                    found = Some(w.0.rem_euclid(49));
                }
            }
        }
        assert_eq!(found, Some(2));
    }
}
