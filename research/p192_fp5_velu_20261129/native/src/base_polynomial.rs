//! Standard odd-kernel Vélu–Kohel evaluation using base-field Taylor jets.
//! Variable-time research code. Construction takes an already checked Velu map.
use super::*;

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct BaseCounts {
    pub add: u64,
    pub mul: u64,
    pub inv: u64,
}
impl BaseCounts {
    pub fn json(self) -> Value {
        json!({"base_add_sub":self.add,"base_mul_including_constant_scales":self.mul,
            "base_inv_opaque_modpow":self.inv})
    }
}

pub struct BasePolynomial {
    p: BigUint,
    a: BigUint,
    b: BigUint,
    target_a: BigUint,
    target_b: BigUint,
    d: Vec<BigUint>, // constant coefficient first; monic
    sum_roots: BigUint,
    degree: BigUint,
    counts: Cell<BaseCounts>,
}
impl BasePolynomial {
    pub fn from_velu(map: &Velu<'_>) -> Result<Self, String> {
        let f = map.curve.f;
        if map.terms.is_empty() || map.terms.len() * 2 != map.kernel.len() {
            return Err("inconsistent odd kernel dimensions".into());
        }
        let mut d = vec![f.one()];
        let mut sum = Field::zero();
        for (i, term) in map.terms.iter().enumerate() {
            if map.terms[..i].iter().any(|t| t.u == term.u) {
                return Err("repeated kernel abscissa".into());
            }
            let mut next = vec![Field::zero(); d.len() + 1];
            for (j, c) in d.iter().enumerate() {
                next[j] = f.sub(&next[j], &f.mul(c, &term.u));
                next[j + 1] = f.add(&next[j + 1], c);
            }
            d = next;
            sum = f.add(&sum, &term.u);
        }
        if !d.iter().all(Field::is_base)
            || !Field::is_base(&sum)
            || ![&map.curve.a, &map.curve.b, &map.target_a, &map.target_b]
                .into_iter()
                .all(Field::is_base)
        {
            return Err("kernel polynomial or model does not descend to Fp".into());
        }
        assert_eq!(d.last(), Some(&f.one()));
        assert_eq!(f.neg(&d[d.len() - 2]), sum);
        Ok(Self {
            p: f.p.clone(),
            a: map.curve.a[0].clone(),
            b: map.curve.b[0].clone(),
            target_a: map.target_a[0].clone(),
            target_b: map.target_b[0].clone(),
            d: d.into_iter().map(|c| c[0].clone()).collect(),
            sum_roots: sum[0].clone(),
            degree: BigUint::from(map.kernel.len() + 1),
            counts: Cell::default(),
        })
    }
    pub fn coefficients(&self) -> &[BigUint] {
        &self.d
    }
    pub fn counts(&self) -> BaseCounts {
        self.counts.get()
    }
    pub fn reset_counts(&self) {
        self.counts.set(BaseCounts::default());
    }
    fn add(&self, a: &BigUint, b: &BigUint) -> BigUint {
        let mut c = self.counts.get();
        c.add += 1;
        self.counts.set(c);
        (a + b) % &self.p
    }
    fn sub(&self, a: &BigUint, b: &BigUint) -> BigUint {
        let mut c = self.counts.get();
        c.add += 1;
        self.counts.set(c);
        (a + &self.p - b) % &self.p
    }
    fn mul(&self, a: &BigUint, b: &BigUint) -> BigUint {
        let mut c = self.counts.get();
        c.mul += 1;
        self.counts.set(c);
        a * b % &self.p
    }
    fn scale(&self, a: &BigUint, n: u32) -> BigUint {
        self.mul(a, &n.into())
    }
    fn inv(&self, a: &BigUint) -> BigUint {
        assert!(!a.is_zero());
        let mut c = self.counts.get();
        c.inv += 1;
        self.counts.set(c);
        a.modpow(&(&self.p - 2u32), &self.p)
    }
    fn rhs(&self, x: &BigUint) -> BigUint {
        self.add(&self.mul(&self.add(&self.mul(x, x), &self.a), x), &self.b)
    }
    // jet[k] is the coefficient of h^k in D(x+h), avoiding factorial divisions.
    fn jets(&self, x: &BigUint) -> [BigUint; 4] {
        let mut j = [
            BigUint::one(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
        ];
        for c in self.d[..self.d.len() - 1].iter().rev() {
            for k in (1..4).rev() {
                j[k] = self.add(&self.mul(&j[k], x), &j[k - 1]);
            }
            j[0] = self.add(&self.mul(&j[0], x), c);
        }
        j
    }
    pub fn evaluate(&self, input: &Point) -> Result<Point, String> {
        let Some((xx, yy)) = input else {
            return Ok(None);
        };
        if !Field::is_base(xx) || !Field::is_base(yy) || xx[0] >= self.p || yy[0] >= self.p {
            return Err("requires canonical base-field coordinates".into());
        }
        let (x, y) = (&xx[0], &yy[0]);
        let fx = self.rhs(x);
        if self.mul(y, y) != fx {
            return Err("point off source curve".into());
        }
        let j = self.jets(x);
        if j[0].is_zero() {
            return Ok(None);
        }
        let di = self.inv(&j[0]);
        let l = self.mul(&j[1], &di);
        let j2d = self.mul(&j[2], &di);
        let j3d = self.mul(&j[3], &di);
        let l2 = self.mul(&l, &l);
        let s2 = self.sub(&l2, &self.scale(&j2d, 2));
        let s3 = self.add(
            &self.sub(&self.mul(&l2, &l), &self.scale(&self.mul(&l, &j2d), 3)),
            &self.scale(&j3d, 3),
        );
        let fp = self.add(&self.scale(&self.mul(x, x), 3), &self.a);
        let fpp = self.scale(x, 6);
        let out_x = self.add(
            &self.sub(
                &self.sub(&self.mul(&self.degree, x), &self.scale(&self.sum_roots, 2)),
                &self.scale(&self.mul(&fp, &l), 2),
            ),
            &self.scale(&self.mul(&fx, &s2), 4),
        );
        let derivative = self.sub(
            &self.add(
                &self.sub(
                    &(&self.degree % &self.p),
                    &self.scale(&self.mul(&fpp, &l), 2),
                ),
                &self.scale(&self.mul(&fp, &s2), 6),
            ),
            &self.scale(&self.mul(&fx, &s3), 8),
        );
        let out_y = self.mul(y, &derivative);
        let base = |a: BigUint| {
            let mut out = Field::zero();
            out[0] = a;
            out
        };
        Ok(Some((base(out_x), base(out_y))))
    }

    fn padd(&self, a: &[BigUint], b: &[BigUint]) -> Vec<BigUint> {
        let mut out = vec![BigUint::zero(); a.len().max(b.len())];
        for (i, c) in a.iter().enumerate() {
            out[i] = c.clone();
        }
        for (i, c) in b.iter().enumerate() {
            out[i] = self.add(&out[i], c);
        }
        trim(&mut out);
        out
    }
    fn psub(&self, a: &[BigUint], b: &[BigUint]) -> Vec<BigUint> {
        let neg: Vec<_> = b.iter().map(|c| self.sub(&BigUint::zero(), c)).collect();
        self.padd(a, &neg)
    }
    fn pmul(&self, a: &[BigUint], b: &[BigUint]) -> Vec<BigUint> {
        if a.is_empty() || b.is_empty() {
            return vec![];
        }
        let mut out = vec![BigUint::zero(); a.len() + b.len() - 1];
        for (i, c) in a.iter().enumerate() {
            for (j, d) in b.iter().enumerate() {
                out[i + j] = self.add(&out[i + j], &self.mul(c, d));
            }
        }
        trim(&mut out);
        out
    }
    fn pscale(&self, a: &[BigUint], s: &BigUint) -> Vec<BigUint> {
        let mut out = a.iter().map(|c| self.mul(c, s)).collect();
        trim(&mut out);
        out
    }
    fn derivative(&self, a: &[BigUint]) -> Vec<BigUint> {
        let mut out = a
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, c)| self.mul(c, &i.into()))
            .collect();
        trim(&mut out);
        out
    }
    fn numerators(&self) -> (Vec<BigUint>, Vec<BigUint>) {
        let d = &self.d;
        let dp = self.derivative(d);
        let dpp = self.derivative(&dp);
        let d2 = self.pmul(d, d);
        let f = vec![self.b.clone(), self.a.clone(), 0u32.into(), 1u32.into()];
        let fp = self.derivative(&f);
        let linear = vec![
            self.sub(&0u32.into(), &self.scale(&self.sum_roots, 2)),
            &self.degree % &self.p,
        ];
        let n = self.padd(
            &self.psub(
                &self.pmul(&linear, &d2),
                &self.pscale(&self.pmul(&fp, &self.pmul(&dp, d)), &2u32.into()),
            ),
            &self.pscale(
                &self.pmul(&f, &self.psub(&self.pmul(&dp, &dp), &self.pmul(&dpp, d))),
                &4u32.into(),
            ),
        );
        let m = self.psub(
            &self.pmul(&self.derivative(&n), d),
            &self.pscale(&self.pmul(&n, &dp), &2u32.into()),
        );
        (n, m)
    }
    fn identity_residual(&self, n: &[BigUint], m: &[BigUint]) -> Vec<BigUint> {
        let d2 = self.pmul(&self.d, &self.d);
        let d4 = self.pmul(&d2, &d2);
        let d6 = self.pmul(&d4, &d2);
        let f = vec![self.b.clone(), self.a.clone(), 0u32.into(), 1u32.into()];
        self.psub(
            &self.psub(
                &self.psub(
                    &self.pmul(&f, &self.pmul(m, m)),
                    &self.pmul(&self.pmul(n, n), n),
                ),
                &self.pscale(&self.pmul(n, &d4), &self.target_a),
            ),
            &self.pscale(&d6, &self.target_b),
        )
    }
    /// Exact coefficient identity f M² = N³ + a' N D⁴ + b' D⁶, R=N/D².
    /// This checks the curve equation; normalization is separately checked by fixtures.
    pub fn rational_certificate(&self) -> Value {
        let (n, m) = self.numerators();
        let residual = self.identity_residual(&n, &m);
        let mut bad = m.clone();
        bad[0] = self.add(&bad[0], &1u32.into());
        let mutation_rejected = !self.identity_residual(&n, &bad).is_empty();
        json!({"identity_zero":residual.is_empty(),"residual_coefficients":residual.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "mutated_y_numerator_rejected":mutation_rejected,"kernel_degree":self.d.len()-1,"x_numerator_degree":n.len()-1,
            "y_numerator_degree":m.len()-1,"x_denominator":"D^2","y_denominator":"D^3",
            "D":self.d.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "N":n.iter().map(ToString::to_string).collect::<Vec<_>>(),"M":m.iter().map(ToString::to_string).collect::<Vec<_>>()})
    }
}
