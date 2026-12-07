//! Rank checks for the fixed-bipartition proof.
//!
//! Run with: `cargo run --release --bin rank-check`
//!
//! Point model: rows are the factor-base points P1; columns are
//! (P2, P3) with P3 over the whole group; entry 1 iff P3 = P1 + P2.
//! X-only model: rows are the small-x factor-base abscissae; columns are
//! (x2, x3) with x3 over F_p; entry 1 iff S3(x1,x2,x3)=0 (equivalently
//! x3 = x(P1+P2) for a lift).
//!
//! Each column has at most one 1, so the rank equals the number of nonzero
//! rows; the binary recomputes it from the matrix as a control.

use hashed_ecdl_tensor::BigUint;
use num_traits::{One, Zero};
use std::collections::HashMap;

type Point = Option<(BigUint, BigUint)>;

struct Field {
    p: BigUint,
    a: BigUint,
    b: BigUint,
}

impl Field {
    fn new(p: u32, a: u32, b: u32) -> Self {
        Self {
            p: BigUint::from(p),
            a: BigUint::from(a),
            b: BigUint::from(b),
        }
    }
    fn inv(&self, x: &BigUint) -> BigUint {
        x.modpow(&(&self.p - BigUint::from(2u32)), &self.p)
    }
    fn rhs(&self, x: &BigUint) -> BigUint {
        (x.modpow(&BigUint::from(3u32), &self.p) + &self.a * x + &self.b) % &self.p
    }
    fn sqrt(&self, n: &BigUint) -> Option<BigUint> {
        if n.is_zero() {
            return Some(BigUint::zero());
        }
        let legendre = n.modpow(&((&self.p - BigUint::one()) / 2u32), &self.p);
        if legendre != BigUint::one() {
            return None;
        }
        // p = 3 mod 4: n^((p+1)/4)
        if &self.p % 4u32 == BigUint::from(3u32) {
            let e = (&self.p + BigUint::one()) / 4u32;
            return Some(n.modpow(&e, &self.p));
        }
        // Tonelli-Shanks.
        let mut q = &self.p - BigUint::one();
        let mut s = 0u32;
        while &q % 2u32 == BigUint::zero() {
            q /= 2u32;
            s += 1;
        }
        let mut z = BigUint::from(2u32);
        while z.modpow(&((&self.p - BigUint::one()) / 2u32), &self.p) != &self.p - BigUint::one()
        {
            z += BigUint::one();
        }
        let mut m = s;
        let mut c = z.modpow(&q, &self.p);
        let mut t = n.modpow(&q, &self.p);
        let mut r = n.modpow(&((&q + BigUint::one()) / 2u32), &self.p);
        while t != BigUint::one() {
            let mut i = 0u32;
            let mut t2 = t.clone();
            while t2 != BigUint::one() {
                t2 = (&t2 * &t2) % &self.p;
                i += 1;
            }
            let mut b = c.clone();
            for _ in 0..(m - i - 1) {
                b = (&b * &b) % &self.p;
            }
            r = (&r * &b) % &self.p;
            c = (&b * &b) % &self.p;
            t = (&t * &c) % &self.p;
            m = i;
        }
        Some(r)
    }
    fn add(&self, left: &Point, right: &Point) -> Point {
        match (left, right) {
            (None, _) => right.clone(),
            (_, None) => left.clone(),
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 && ((y1 + y2) % &self.p).is_zero() {
                    return None;
                }
                let slope = if left == right {
                    let num = (BigUint::from(3u32) * x1 * x1 + &self.a) % &self.p;
                    let den = (BigUint::from(2u32) * y1) % &self.p;
                    (num * self.inv(&den)) % &self.p
                } else {
                    let num = (y2 + &self.p - y1) % &self.p;
                    let den = (x2 + &self.p - x1) % &self.p;
                    (num * self.inv(&den)) % &self.p
                };
                let x3 = (slope.modpow(&BigUint::from(2u32), &self.p) + &self.p - x1 + &self.p - x2)
                    % &self.p;
                let y3 = (slope * ((x1 + &self.p - &x3) % &self.p)) % &self.p;
                let y3 = (y3 + &self.p - y1) % &self.p;
                Some((x3, y3))
            }
        }
    }
    fn lift(&self, x: u32) -> Vec<Point> {
        let xb = BigUint::from(x);
        let rhs = self.rhs(&xb);
        if rhs.is_zero() {
            return vec![Some((xb, BigUint::zero()))];
        }
        match self.sqrt(&rhs) {
            None => vec![],
            Some(y) => {
                let neg = (&self.p - &y) % &self.p;
                vec![Some((xb.clone(), y)), Some((xb, neg))]
            }
        }
    }
    fn group(&self) -> Vec<Point> {
        let mut out = vec![None];
        let mut x = BigUint::zero();
        while x < self.p {
            let mut lifted = self.lift(
                x.to_u32_digits()
                    .first()
                    .copied()
                    .unwrap_or(0),
            );
            // `lift` takes u32; for the toy primes x fits.
            out.append(&mut lifted);
            x += BigUint::one();
        }
        out
    }
    fn factor_base_points(&self, low: u32) -> Vec<Point> {
        let mut out = vec![];
        for x in 0..(1u32 << low) {
            out.extend(self.lift(x));
        }
        out
    }
    fn factor_base_xs(&self, low: u32) -> Vec<u32> {
        let mut out = vec![];
        for x in 0..(1u32 << low) {
            if !self.lift(x).is_empty() {
                out.push(x);
            }
        }
        out
    }
}

fn bitset(cols: usize) -> Vec<u64> {
    vec![0u64; (cols + 63) / 64]
}

fn set_bit(row: &mut [u64], col: usize) {
    row[col / 64] |= 1u64 << (col % 64);
}

fn rank(rows: &[Vec<u64>]) -> usize {
    let mut basis: HashMap<usize, Vec<u64>> = HashMap::new();
    let mut r = 0;
    for row in rows {
        let mut work = row.clone();
        loop {
            let piv = work
                .iter()
                .enumerate()
                .rev()
                .find(|(_, w)| **w != 0)
                .map(|(i, w)| i * 64 + (63 - w.leading_zeros() as usize));
            let Some(piv) = piv else { break };
            if let Some(base) = basis.get(&piv) {
                for (w, b) in work.iter_mut().zip(base.iter()) {
                    *w ^= b;
                }
            } else {
                basis.insert(piv, work);
                r += 1;
                break;
            }
        }
    }
    r
}

fn check_point(p: u32, a: u32, b: u32, low: u32) {
    let f = Field::new(p, a, b);
    let fb = f.factor_base_points(low);
    let group = f.group();
    let index: HashMap<(BigUint, BigUint), usize> = group
        .iter()
        .enumerate()
        .filter_map(|(i, pt)| match pt {
            Some((x, y)) => Some(((x.clone(), y.clone()), i)),
            None => None,
        })
        .collect();
    let cols = fb.len() * group.len();
    let mut rows = vec![bitset(cols); fb.len()];
    for (i, p1) in fb.iter().enumerate() {
        for (j, p2) in fb.iter().enumerate() {
            let sum = f.add(p1, p2);
            let k = match &sum {
                None => 0,
                Some((x, y)) => *index.get(&(x.clone(), y.clone())).unwrap(),
            };
            set_bit(&mut rows[i], j * group.len() + k);
        }
    }
    println!(
        "point b={} p={} fb={} group={} rank={}/{}",
        low * 2,
        p,
        fb.len(),
        group.len(),
        rank(&rows),
        fb.len()
    );
}

fn check_xonly(p: u32, a: u32, b: u32, low: u32) {
    let f = Field::new(p, a, b);
    let xs = f.factor_base_xs(low);
    let points: Vec<Point> = xs
        .iter()
        .map(|x| {
            let lifted = f.lift(*x);
            lifted[0].clone()
        })
        .collect();
    let cols = xs.len() * p as usize;
    let mut rows = vec![bitset(cols); xs.len()];
    for (i, p1) in points.iter().enumerate() {
        for (j, p2) in points.iter().enumerate() {
            let sum = f.add(p1, p2);
            if let Some((x3, _)) = sum {
                let k = x3.to_u32_digits().first().copied().unwrap_or(0) as usize;
                set_bit(&mut rows[i], j * p as usize + k);
            }
        }
    }
    println!(
        "xonly b={} p={} fb={} rank={}/{}",
        low * 2,
        p,
        xs.len(),
        rank(&rows),
        xs.len()
    );
}

fn main() {
    check_point(223, 138, 1, 4);
    check_point(2371, 194, 612, 6);
    check_xonly(223, 138, 1, 4);
    check_xonly(1021, 1, 1, 5);
    check_xonly(2371, 194, 612, 6);
}
