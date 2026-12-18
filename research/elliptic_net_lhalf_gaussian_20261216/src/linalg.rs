//! Exact dense rational matrices, row-major and square.

use crate::rat::{dot, Rat};

#[derive(Clone, Debug, PartialEq)]
pub struct Mat {
    pub r: usize,
    pub a: Vec<Rat>,
}

impl Mat {
    pub fn zeros(r: usize) -> Mat {
        Mat {
            r,
            a: vec![Rat::zero(); r * r],
        }
    }

    pub fn identity(r: usize) -> Mat {
        let mut m = Mat::zeros(r);
        for i in 0..r {
            m.set(i, i, Rat::one());
        }
        m
    }

    pub fn from_rows(rows: &[&[Rat]]) -> Mat {
        let r = rows.len();
        assert!(
            rows.iter().all(|row| row.len() == r),
            "from_rows: not square"
        );
        Mat {
            r,
            a: rows.iter().flat_map(|row| row.iter().copied()).collect(),
        }
    }

    pub fn diagonal(d: &[Rat]) -> Mat {
        let mut m = Mat::zeros(d.len());
        for (i, v) in d.iter().enumerate() {
            m.set(i, i, *v);
        }
        m
    }

    pub fn get(&self, i: usize, j: usize) -> Rat {
        self.a[i * self.r + j]
    }

    pub fn set(&mut self, i: usize, j: usize, v: Rat) {
        self.a[i * self.r + j] = v;
    }

    pub fn tr(&self) -> Mat {
        let mut m = Mat::zeros(self.r);
        for i in 0..self.r {
            for j in 0..self.r {
                m.set(j, i, self.get(i, j));
            }
        }
        m
    }

    pub fn is_symmetric(&self) -> bool {
        (0..self.r).all(|i| (0..self.r).all(|j| self.get(i, j) == self.get(j, i)))
    }

    pub fn mul(&self, o: &Mat) -> Mat {
        assert_eq!(self.r, o.r, "mul: size");
        let n = self.r;
        let mut m = Mat::zeros(n);
        for i in 0..n {
            for j in 0..n {
                let mut acc = Rat::zero();
                for k in 0..n {
                    acc = acc.add(self.get(i, k).mul(o.get(k, j)));
                }
                m.set(i, j, acc);
            }
        }
        m
    }

    pub fn mul_vec(&self, v: &[Rat]) -> Vec<Rat> {
        assert_eq!(self.r, v.len(), "mul_vec: size");
        (0..self.r)
            .map(|i| dot(&self.a[i * self.r..(i + 1) * self.r], v))
            .collect()
    }

    pub fn trace(&self) -> Rat {
        let mut acc = Rat::zero();
        for i in 0..self.r {
            acc = acc.add(self.get(i, i));
        }
        acc
    }

    /// `x^t M x`.
    pub fn quad(&self, x: &[Rat]) -> Rat {
        dot(x, &self.mul_vec(x))
    }

    /// Largest absolute entry.
    pub fn max_abs(&self) -> Rat {
        self.a.iter().map(|v| v.abs()).max().unwrap_or(Rat::zero())
    }

    /// The infinity norm: the largest absolute row sum.
    pub fn max_row_sum(&self) -> Rat {
        (0..self.r)
            .map(|i| {
                self.a[i * self.r..(i + 1) * self.r]
                    .iter()
                    .fold(Rat::zero(), |acc, v| acc.add(v.abs()))
            })
            .max()
            .unwrap_or(Rat::zero())
    }

    /// Determinant by exact Gaussian elimination.
    pub fn det(&self) -> Rat {
        let n = self.r;
        if n == 0 {
            return Rat::one();
        }
        let mut m = self.clone();
        let mut d = Rat::one();
        for k in 0..n {
            let p = (k..n).find(|&i| !m.get(i, k).is_zero());
            let p = match p {
                Some(p) => p,
                None => return Rat::zero(),
            };
            if p != k {
                for j in 0..n {
                    let (x, y) = (m.get(k, j), m.get(p, j));
                    m.set(k, j, y);
                    m.set(p, j, x);
                }
                d = d.neg();
            }
            let piv = m.get(k, k);
            d = d.mul(piv);
            for i in k + 1..n {
                let f = m.get(i, k).div(piv);
                for j in k..n {
                    let v = m.get(i, j).sub(f.mul(m.get(k, j)));
                    m.set(i, j, v);
                }
            }
        }
        d
    }

    /// Inverse by Gauss-Jordan elimination; `None` when singular.
    pub fn inv(&self) -> Option<Mat> {
        let n = self.r;
        let mut m = self.clone();
        let mut inv = Mat::identity(n);
        for k in 0..n {
            let p = (k..n).find(|&i| !m.get(i, k).is_zero())?;
            if p != k {
                for j in 0..n {
                    let (x, y) = (m.get(k, j), m.get(p, j));
                    m.set(k, j, y);
                    m.set(p, j, x);
                    let (x, y) = (inv.get(k, j), inv.get(p, j));
                    inv.set(k, j, y);
                    inv.set(p, j, x);
                }
            }
            let piv = m.get(k, k);
            for j in 0..n {
                let v = m.get(k, j).div(piv);
                m.set(k, j, v);
                let v = inv.get(k, j).div(piv);
                inv.set(k, j, v);
            }
            for i in 0..n {
                if i == k {
                    continue;
                }
                let f = m.get(i, k);
                if f.is_zero() {
                    continue;
                }
                for j in 0..n {
                    let v = m.get(i, j).sub(f.mul(m.get(k, j)));
                    m.set(i, j, v);
                    let v = inv.get(i, j).sub(f.mul(inv.get(k, j)));
                    inv.set(i, j, v);
                }
            }
        }
        Some(inv)
    }

    /// A matrix from a grid of equally shaped blocks.
    pub fn blocks(rows: Vec<Vec<&Mat>>) -> Mat {
        let br = rows.len();
        let bc = rows[0].len();
        let n = rows[0][0].r;
        assert!(rows.iter().all(|r| r.len() == bc), "blocks: ragged");
        assert!(
            rows.iter().all(|r| r.iter().all(|b| b.r == n)),
            "blocks: unequal block size"
        );
        let mut m = Mat::zeros(br * n);
        for (bi, row) in rows.iter().enumerate() {
            for (bj, b) in row.iter().enumerate() {
                for i in 0..n {
                    for j in 0..n {
                        m.set(bi * n + i, bj * n + j, b.get(i, j));
                    }
                }
            }
        }
        m
    }

    /// Every entry multiplied by `s`.
    pub fn scale(&self, s: Rat) -> Mat {
        Mat {
            r: self.r,
            a: self.a.iter().map(|v| v.mul(s)).collect(),
        }
    }

    pub fn neg(&self) -> Mat {
        self.scale(Rat::int(-1))
    }

    /// `diag(a, b)`.
    pub fn block_diag(a: &Mat, b: &Mat) -> Mat {
        let n = a.r + b.r;
        let mut m = Mat::zeros(n);
        for i in 0..a.r {
            for j in 0..a.r {
                m.set(i, j, a.get(i, j));
            }
        }
        for i in 0..b.r {
            for j in 0..b.r {
                m.set(a.r + i, a.r + j, b.get(i, j));
            }
        }
        m
    }

    /// Entries as `f64`, for estimates only.
    pub fn to_f64(&self) -> Vec<Vec<f64>> {
        (0..self.r)
            .map(|i| (0..self.r).map(|j| self.get(i, j).to_f64()).collect())
            .collect()
    }

    /// Positive definiteness by exact Sylvester criterion: all leading
    /// principal minors positive.
    pub fn is_positive_definite(&self) -> bool {
        for k in 1..=self.r {
            let mut lead = Mat::zeros(k);
            for i in 0..k {
                for j in 0..k {
                    lead.set(i, j, self.get(i, j));
                }
            }
            if lead.det() <= Rat::zero() {
                return false;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mat_inverse_and_det() {
        let m = Mat::from_rows(&[
            &[Rat::new(2, 1), Rat::new(1, 3)],
            &[Rat::new(1, 3), Rat::new(5, 7)],
        ]);
        assert!(m.is_symmetric() && m.is_positive_definite());
        let inv = m.inv().expect("invertible");
        assert_eq!(m.mul(&inv), Mat::identity(2));
        assert_eq!(m.det(), Rat::new(2 * 5, 7).sub(Rat::new(1, 9)));
        assert_eq!(
            Mat::from_rows(&[&[Rat::int(1), Rat::int(2)], &[Rat::int(2), Rat::int(4)]]).inv(),
            None
        );
    }

    #[test]
    fn mat_blocks() {
        let i = Mat::identity(1);
        let z = Mat::zeros(1);
        let m = Mat::blocks(vec![vec![&i, &z], vec![&z, &i]]);
        assert_eq!(m, Mat::identity(2));
        assert_eq!(m.quad(&[Rat::int(3), Rat::int(4)]), Rat::int(25));
        let a = Mat::from_rows(&[&[Rat::int(2)]]);
        let bb = Mat::from_rows(&[&[Rat::new(1, 3)]]);
        let bd = Mat::block_diag(&a, &bb);
        assert_eq!(bd.get(1, 1), Rat::new(1, 3));
        assert_eq!(bd.get(0, 1), Rat::zero());
        assert_eq!(bd.scale(Rat::int(3)).neg(), bd.scale(Rat::int(-3)));
        // Maximum absolute row sum is used for the exponent h in the quadratic phase.
        let inv = bd.inv().unwrap();
        assert_eq!(inv.get(1, 1), Rat::int(3));
    }
}
