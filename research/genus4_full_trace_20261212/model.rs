//! Fixed F11 specialization of #7936. Check the map as a function, not by sampling.
use crate::{elliptic::*, field::*, jacobian::*, poly::*};
pub const W: K = Field(2);
pub const OTHER: K = Field(9);
pub const PRIOR: Pair = (Field(12413), Field(9848));
pub fn packed_poly(data: &[u32]) -> Poly {
    assert!(data.iter().all(|&i| i < SIZE));
    Poly::new(data.iter().copied().map(Field).collect())
}
pub struct Model {
    pub r: Poly,
    pub h: Poly,
    pub e: Poly,
    pub n: Poly,
    pub j: Poly,
    pub m: Poly,
    pub l: Poly,
    pub correction: Class,
}
impl Model {
    pub fn new() -> Self {
        let r = packed_poly(&[5, 4, 0, 1, 10, 10, 3, 9, 0, 5, 6]);
        let h = change_chart(&r, W);
        let e = packed_poly(&[4394, 5976, 11894, 1]);
        let n = packed_poly(&[12272, 2643, 3837, 11079, 6212]);
        let j = packed_poly(&[8701, 7396, 11077, 9899, 13453]);
        let m = packed_poly(&[11551, 9649, 12185]);
        let l = packed_poly(&[6, 8710, 9, 3831, 4, 3831, 9, 2647]);
        let correction = move_point((OTHER, Z), W, &h);
        let model = Self {
            r,
            h,
            e,
            n,
            j,
            m,
            l,
            correction,
        };
        assert!(model.map_valid());
        assert!(model.r.squarefree() && model.e.squarefree());
        assert_eq!(model.r.eval(W), Z);
        assert_eq!(model.r.eval(OTHER), Z);
        let t = model.j.exact(&poly(&[f(4), Z, -O])).monic();
        assert_eq!(t, poly(&[t.coeff(1) * f(2).inv(), O]).pow(2));
        assert!(t.coprime(&model.r));
        assert_ne!(model.correction, Class::zero());
        assert_eq!(model.correction.times(2, &model.h), Class::zero());
        model
    }
    pub fn map_valid(&self) -> bool {
        self.n.degree() == 4
            && self.j.degree() == 4
            && self.n.coprime(&self.j)
            && self.m.coprime(&self.l)
            && self.r.mul(&self.m.pow(2)).mul(&self.j.pow(3))
                == self.e.homogeneous(&self.n, &self.j).mul(&self.l.pow(2))
    }
    // The seed search for the dual skips poles of either formula.
    pub fn ordinary_image(&self, (v, y): Pair) -> Option<Pair> {
        assert_eq!(self.r.eval(v), y.sq());
        let (j, l) = (self.j.eval(v), self.l.eval(v));
        if j == Z || l == Z {
            return None;
        }
        let x = self.n.eval(v) * j.inv();
        let b = y * self.m.eval(v) * l.inv();
        assert_eq!(b.sq(), self.e.eval(x));
        Some((x, b))
    }
    pub fn count_check(&self) {
        let c = self.r.base();
        let ns = [
            count::<1>(&c),
            count::<2>(&c),
            count::<3>(&c),
            count::<4>(&c),
        ];
        assert_eq!(ns, [12, 122, 1332, 15146]);
        let trace = i64::from(SIZE) + 1 - i64::from(ns[3]);
        assert_eq!(trace % 4, 0);
        assert_eq!(i64::from(SIZE) + 1 - trace / 4, ORDER as i64);
        println!("C counts={ns:?} E(K) and J(F11) size={ORDER}");
    }
}
