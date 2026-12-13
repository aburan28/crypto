use crate::field::Field;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub f: Field,
    /// Coefficients in increasing degree order.
    pub c: Vec<u64>,
}

impl Poly {
    pub fn new(f: Field, mut c: Vec<u64>) -> Self {
        trim(&mut c);
        Self { f, c }
    }

    pub fn zero(f: Field) -> Self {
        Self::new(f, vec![])
    }

    pub fn one(f: Field) -> Self {
        Self::new(f, vec![1])
    }

    pub fn degree(&self) -> Option<usize> {
        self.c.len().checked_sub(1)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut out = 0;
        for &a in self.c.iter().rev() {
            out = self.f.add(self.f.mul(out, x), a);
        }
        out
    }

    pub fn derivative(&self) -> Self {
        let mut out = Vec::new();
        for (i, &a) in self.c.iter().enumerate().skip(1) {
            out.push(self.f.mul(i as u64, a));
        }
        Self::new(self.f, out)
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0; n];
        for i in 0..n {
            out[i] = self.f.add(
                self.c.get(i).copied().unwrap_or(0),
                other.c.get(i).copied().unwrap_or(0),
            );
        }
        Self::new(self.f, out)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0; n];
        for i in 0..n {
            out[i] = self.f.sub(
                self.c.get(i).copied().unwrap_or(0),
                other.c.get(i).copied().unwrap_or(0),
            );
        }
        Self::new(self.f, out)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.c.is_empty() || other.c.is_empty() {
            return Self::zero(self.f);
        }
        let mut out = vec![0; self.c.len() + other.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            for (j, &b) in other.c.iter().enumerate() {
                out[i + j] = self.f.add(out[i + j], self.f.mul(a, b));
            }
        }
        Self::new(self.f, out)
    }

    pub fn scale(&self, a: u64) -> Self {
        Self::new(self.f, self.c.iter().map(|&x| self.f.mul(a, x)).collect())
    }

    pub fn divmod(&self, divisor: &Self) -> Result<(Self, Self), String> {
        if divisor.c.is_empty() {
            return Err("polynomial division by zero".into());
        }
        let mut q = vec![0; self.c.len()];
        let mut r = self.c.clone();
        let dd = divisor.degree().unwrap();
        while !r.is_empty() && r.len() - 1 >= dd {
            let shift = r.len() - 1 - dd;
            let coeff = self.f.div(r[r.len() - 1], divisor.c[dd])?;
            q[shift] = coeff;
            for j in 0..=dd {
                r[shift + j] = self.f.sub(r[shift + j], self.f.mul(coeff, divisor.c[j]));
            }
            trim(&mut r);
        }
        Ok((Self::new(self.f, q), Self::new(self.f, r)))
    }

    pub fn gcd(&self, other: &Self) -> Result<Self, String> {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.c.is_empty() {
            let (_, r) = a.divmod(&b)?;
            a = b;
            b = r;
        }
        if a.c.is_empty() {
            return Ok(a);
        }
        let inv = self.f.inv(a.c[a.c.len() - 1])?;
        Ok(a.scale(inv))
    }

    pub fn roots(&self) -> Vec<u64> {
        let mut out = Vec::new();
        for x in 0..self.f.p {
            if self.eval(x) == 0 {
                out.push(x);
            }
        }
        out
    }

    pub fn interpolate(f: Field, xs: &[u64], ys: &[u64]) -> Result<Self, String> {
        if xs.len() != ys.len() || xs.is_empty() {
            return Err("interpolation needs equally many nonempty x/y values".into());
        }
        for i in 0..xs.len() {
            for j in 0..i {
                if xs[i] == xs[j] {
                    return Err("interpolation x values are not distinct".into());
                }
            }
        }
        let mut out = Self::zero(f);
        for i in 0..xs.len() {
            let mut basis = Self::one(f);
            let mut denom = 1;
            for j in 0..xs.len() {
                if i == j {
                    continue;
                }
                basis = basis.mul(&Self::new(f, vec![f.neg(xs[j]), 1]));
                denom = f.mul(denom, f.sub(xs[i], xs[j]));
            }
            out = out.add(&basis.scale(f.div(ys[i], denom)?));
        }
        Ok(out)
    }
}

pub fn trim(c: &mut Vec<u64>) {
    while c.last() == Some(&0) {
        c.pop();
    }
}
