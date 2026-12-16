use crate::json::J;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    O,
    A(u64, u64),
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ledger {
    pub field_add: u64,
    pub field_mul: u64,
    pub field_inv: u64,
    pub group_add: u64,
    pub group_double: u64,
    pub hash_probe: u64,
    pub label_op: u64,
    pub rank_op: u64,
    pub rng_draw: u64,
}

impl Ledger {
    pub fn absorb(&mut self, o: &Ledger) {
        self.field_add += o.field_add;
        self.field_mul += o.field_mul;
        self.field_inv += o.field_inv;
        self.group_add += o.group_add;
        self.group_double += o.group_double;
        self.hash_probe += o.hash_probe;
        self.label_op += o.label_op;
        self.rank_op += o.rank_op;
        self.rng_draw += o.rng_draw;
    }

    /// Literal W_work of the protocol: field_adds + field_muls + field_invs + group_adds + hash_probes + rank_ops.
    /// group_adds = affine group additions + doublings; field counts include the field work inside those group ops.
    pub fn w_literal(&self) -> u64 {
        self.field_add
            + self.field_mul
            + self.field_inv
            + self.group_add
            + self.group_double
            + self.hash_probe
            + self.rank_op
    }

    /// Full charged ledger: literal W plus label arithmetic and PRNG draws.
    pub fn w_full(&self) -> u64 {
        self.w_literal() + self.label_op + self.rng_draw
    }

    /// Sensitivity variant without group-op counters (avoids double counting nested field work).
    pub fn w_field(&self) -> u64 {
        self.field_add + self.field_mul + self.field_inv + self.hash_probe + self.rank_op
    }

    pub fn json(&self) -> J {
        J::obj(vec![
            ("field_add", J::U(self.field_add)),
            ("field_mul", J::U(self.field_mul)),
            ("field_inv", J::U(self.field_inv)),
            ("group_add", J::U(self.group_add)),
            ("group_double", J::U(self.group_double)),
            ("hash_probe", J::U(self.hash_probe)),
            ("label_op", J::U(self.label_op)),
            ("rank_op", J::U(self.rank_op)),
            ("rng_draw", J::U(self.rng_draw)),
            ("w_literal", J::U(self.w_literal())),
            ("w_full", J::U(self.w_full())),
            ("w_field", J::U(self.w_field())),
        ])
    }
}

/// Inverse of a modulo prime m via extended Euclid. Caller guarantees a % m != 0.
pub fn inv_mod(a: u64, m: u64) -> u64 {
    let mut old_r = (a % m) as i128;
    let mut r = m as i128;
    let mut old_s: i128 = 1;
    let mut s: i128 = 0;
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let ns = old_s - q * s;
        old_s = s;
        s = ns;
    }
    assert_eq!(old_r, 1, "non-invertible element");
    let m128 = m as i128;
    (((old_s % m128) + m128) % m128) as u64
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::O => true,
            Pt::A(x, y) => {
                let p = self.p;
                (y * y) % p == (x * x % p * x % p + self.a * x % p + self.b) % p
            }
        }
    }

    pub fn neg(&self, pt: Pt, l: &mut Ledger) -> Pt {
        match pt {
            Pt::O => Pt::O,
            Pt::A(x, y) => {
                l.field_add += 1;
                Pt::A(x, (self.p - y) % self.p)
            }
        }
    }

    fn inv(&self, a: u64, l: &mut Ledger) -> u64 {
        l.field_inv += 1;
        inv_mod(a, self.p)
    }

    pub fn add(&self, lhs: Pt, rhs: Pt, l: &mut Ledger) -> Pt {
        let p = self.p;
        match (lhs, rhs) {
            (Pt::O, q) | (q, Pt::O) => {
                l.group_add += 1;
                q
            }
            (Pt::A(x1, y1), Pt::A(x2, y2)) => {
                if x1 == x2 {
                    l.field_add += 1;
                    if (y1 + y2) % p == 0 {
                        l.group_add += 1;
                        return Pt::O;
                    }
                    return self.double(lhs, l);
                }
                l.group_add += 1;
                let dx = (x2 + p - x1) % p;
                let dy = (y2 + p - y1) % p;
                l.field_add += 2;
                let lam = dy * self.inv(dx, l) % p;
                let x3 = (lam * lam % p + 2 * p - x1 - x2) % p;
                l.field_mul += 3;
                l.field_add += 2;
                let y3 = (lam * ((x1 + p - x3) % p) % p + p - y1) % p;
                l.field_add += 2;
                Pt::A(x3, y3)
            }
        }
    }

    fn double(&self, pt: Pt, l: &mut Ledger) -> Pt {
        let p = self.p;
        let (x, y) = match pt {
            Pt::O => return Pt::O,
            Pt::A(x, y) => (x, y),
        };
        l.group_double += 1;
        if y == 0 {
            return Pt::O;
        }
        let xx = x * x % p;
        l.field_mul += 1;
        l.field_add += 3;
        let num = (3 * xx + self.a) % p;
        l.field_add += 1;
        let den = 2 * y % p;
        let lam = num * self.inv(den, l) % p;
        l.field_mul += 1;
        l.field_add += 2;
        let x3 = (lam * lam % p + 2 * p - (2 * x) % p) % p;
        l.field_mul += 1;
        l.field_add += 2;
        let y3 = (lam * ((x + p - x3) % p) % p + p - y) % p;
        l.field_mul += 1;
        Pt::A(x3, y3)
    }

    /// Double-and-add, MSB first.
    pub fn mul(&self, pt: Pt, k: u64, l: &mut Ledger) -> Pt {
        let mut acc = Pt::O;
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.add(acc, acc, l);
            if (k >> i) & 1 == 1 {
                acc = self.add(acc, pt, l);
            }
        }
        acc
    }
}
