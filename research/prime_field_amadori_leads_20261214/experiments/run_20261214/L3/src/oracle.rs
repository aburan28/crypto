use crate::curve::{Curve, Ledger, Pt};
use crate::json::J;

#[derive(Clone, Debug)]
pub struct Fx {
    pub id: &'static str,
    pub curve: Curve,
    pub r: u64,
    pub g: Pt,
    pub q: Pt,
    pub d_pub: Option<u64>,
    pub d_eval: u64,
    pub a_seed: usize,
}

pub fn pow_mod(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    r
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

/// Independent affine oracle: Fermat inversion, LSB-first scalar multiplication, separate code path from curve.rs.
pub struct Oracle {
    pub c: Curve,
}

impl Oracle {
    pub fn new(c: Curve) -> Self {
        Oracle { c }
    }

    fn inv(&self, a: u64, l: &mut Ledger) -> u64 {
        l.field_inv += 1;
        pow_mod(a, self.c.p - 2, self.c.p)
    }

    pub fn add(&self, lhs: Pt, rhs: Pt, l: &mut Ledger) -> Pt {
        let p = self.c.p;
        let a = self.c.a;
        l.group_add += 1;
        match (lhs, rhs) {
            (Pt::O, q) => q,
            (q, Pt::O) => q,
            (Pt::A(x1, y1), Pt::A(x2, y2)) => {
                if x1 == x2 && (y1 + y2) % p == 0 {
                    return Pt::O;
                }
                let lam = if x1 == x2 && y1 == y2 {
                    let num = (3 * x1 * x1 + a) % p;
                    let den = (2 * y1) % p;
                    num * self.inv(den, l) % p
                } else {
                    ((y2 + p - y1) % p) * self.inv((x2 + p - x1) % p, l) % p
                };
                let x3 = (lam * lam % p + 2 * p - x1 - x2) % p;
                let y3 = (lam * ((x1 + p - x3) % p) % p + p - y1) % p;
                Pt::A(x3, y3)
            }
        }
    }

    pub fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::O => Pt::O,
            Pt::A(x, y) => Pt::A(x, (self.c.p - y) % self.c.p),
        }
    }

    pub fn mul(&self, pt: Pt, k: u64, l: &mut Ledger) -> Pt {
        let mut res = Pt::O;
        let mut base = pt;
        let mut k = k;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base, l);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, l);
            }
        }
        res
    }

    /// Sum of signed terms; sign -1 means negate the point.
    pub fn signed_sum(&self, terms: &[(Pt, i8)], l: &mut Ledger) -> Pt {
        let mut acc = Pt::O;
        for &(pt, sg) in terms {
            let t = if sg < 0 { self.neg(pt) } else { pt };
            acc = self.add(acc, t, l);
        }
        acc
    }

    pub fn enumerate(&self) -> Vec<Pt> {
        let mut out = vec![Pt::O];
        for x in 0..self.c.p {
            for y in 0..self.c.p {
                let pt = Pt::A(x, y);
                if self.c.on_curve(pt) {
                    out.push(pt);
                }
            }
        }
        out
    }
}

/// Fixture gate: primality, nonsingularity, membership, exact group order and target discrete log (evaluator-side).
pub fn check_fixture(fx: &Fx) -> Result<(J, u64), String> {
    let c = fx.curve;
    let o = Oracle::new(c);
    let mut l = Ledger::default();
    let mut errs: Vec<String> = Vec::new();
    if !is_prime(c.p) {
        errs.push("p not prime".into());
    }
    if !is_prime(fx.r) {
        errs.push("r not prime".into());
    }
    if (4 * pow_mod(c.a, 3, c.p) + 27 * pow_mod(c.b, 2, c.p)) % c.p == 0 {
        errs.push("singular curve".into());
    }
    if !c.on_curve(fx.g) || fx.g == Pt::O {
        errs.push("G not on curve".into());
    }
    if !c.on_curve(fx.q) || fx.q == Pt::O {
        errs.push("Q not on curve".into());
    }
    let count = o.enumerate().len() as u64;
    if count != fx.r {
        errs.push(format!("#E={} != r={}", count, fx.r));
    }
    if o.mul(fx.g, fx.r, &mut l) != Pt::O {
        errs.push("[r]G != O".into());
    }
    let mut found: Vec<u64> = Vec::new();
    for k in 0..fx.r {
        if o.mul(fx.g, k, &mut l) == fx.q {
            found.push(k);
        }
    }
    if found.len() != 1 {
        errs.push(format!("target log count {}", found.len()));
    }
    let d = found.first().copied().unwrap_or(0);
    if let Some(dp) = fx.d_pub {
        if d != dp {
            errs.push(format!("public log {} != computed {}", dp, d));
        }
    }
    if !errs.is_empty() {
        return Err(format!("fixture {} failed: {}", fx.id, errs.join("; ")));
    }
    Ok((
        J::obj(vec![
            ("fixture_id", J::s(fx.id)),
            ("p", J::U(c.p)),
            ("a", J::U(c.a)),
            ("b", J::U(c.b)),
            ("r", J::U(fx.r)),
            ("group_order_counted", J::U(count)),
            ("G_log_Q_evaluator_only", J::U(d)),
            ("public_log_checked", J::B(fx.d_pub.is_some())),
            ("status", J::s("pass")),
        ]),
        d,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sha_free_pow() {
        assert_eq!(pow_mod(2, 10, 1000), 24);
        assert!(is_prime(1013));
    }
}
