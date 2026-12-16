//! Two genus-two quotients with a common quartic and a split conic.
use crate::{field::*, poly::*};
pub const MODEL: [u32; 11] = [5, 13, 15, 5, 4, 8, 7, 10, 10, 1, 1];
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Map {
    pub e: Poly, // y^2=e(x)
    pub x: Poly,
    pub den: Poly, // x(v)
    pub m: Poly,
    pub div: Poly, // y/Y
}
impl Map {
    pub fn conjugate(&self) -> Self {
        Self {
            e: self.e.sigma(),
            x: self.x.sigma(),
            den: self.den.sigma(),
            m: self.m.sigma(),
            div: self.div.sigma(),
        }
    }
    pub fn valid(&self, r: &Poly) -> bool {
        self.e.degree() == 3
            && self.e.squarefree()
            && self.e.lead() == O
            && self.x.degree().max(self.den.degree()) == 4
            && self.x.coprime(&self.den)
            && self.m.coprime(&self.div)
            && r.mul(&self.m.pow(2)).mul(&self.den.pow(3))
                == self.e.homogeneous(&self.x, &self.den).mul(&self.div.pow(2))
    }
    pub fn project(&self, (v, y): (K, K)) -> (K, K) {
        let x = self.x.eval(v) * self.den.eval(v).inv();
        let z = y * self.m.eval(v) * self.div.eval(v).inv();
        assert_eq!(z.sq(), self.e.eval(x));
        (x, z)
    }
}
pub struct Witness {
    pub rhs: Poly,
    pub d: Poly,
    pub maps: Vec<Map>,
    pub alpha: [K; 4],
}
fn root(x: K, g: K) -> K {
    let mut y = O;
    for _ in 0..(SIZE - 1) / 2 {
        if y.sq() == x {
            return y;
        }
        y = y * g
    }
    panic!("expected a nonzero square")
}
pub fn derive() -> Witness {
    let g = generator::<4>();
    let half = f(2).inv();
    let s = g.pow((SIZE - 1) / 3);
    let eta = g.pow(P * P + 1);
    let delta = eta - eta.sigma();
    let c = O + s;
    let xi = f(3) * c * (s - O).inv();
    let a2 = delta.sq() * xi.inv();
    let b2 = a2.sigma();
    let a = root(a2, g);
    let h = -delta * half;
    assert_eq!(s.sq() + s + O, Z);
    assert_eq!(delta.sigma(), -delta);
    assert_eq!(b2, -a2);
    assert_eq!(a.sigma().sigma(), -a);
    let alpha = std::array::from_fn(|i| (h + a).pow(P.pow(i as u32)));
    let elliptic = |i: usize| {
        (0..4)
            .filter(|&j| j != i)
            .fold(Poly::one(), |r, j| r.mul(&poly(&[-alpha[j], O])))
    };
    // F(u) is obtained by centering the first genus-two quartic at delta.
    let line = poly(&[delta, c]);
    let quartic = line
        .pow(2)
        .sub(&line.scale(f(2) * delta))
        .add(&poly(&[a2]))
        .pow(2)
        .sub(&line.pow(2).scale(f(4) * b2))
        .scale(c.pow(4).inv());
    assert_eq!(quartic.sigma(), quartic);
    assert!(quartic.squarefree());
    let r = -delta * c.inv();
    let lambda = a2 * half * c.pow(5);
    assert_ne!(r, r.sigma());
    assert_ne!(quartic.eval(r), Z);
    let n = lambda * lambda.sigma();
    let mid = (r + r.sigma()) * half;
    let rho = root(-n * (r - r.sigma()).sq() * half.sq(), g);
    let d = poly(&[n, Z, -O]);
    let u = d.scale(mid).add(&poly(&[Z, f(2) * rho]));
    let z = poly(&[rho * n, Z, rho]);
    let linear = u.sub(&d.scale(r)).scale(lambda);
    assert_eq!(linear.mul(&linear.sigma()), z.pow(2));
    let q = linear.add(&linear.sigma()).add(&z.scale(f(2)));
    let kappa = q.lead();
    let l = poly(&[q.coeff(1) * half * kappa.inv(), O]);
    assert_eq!(q, l.pow(2).scale(kappa));
    let rhs = quartic.homogeneous(&u, &d).mul(&d).scale(kappa);
    assert_eq!(rhs.base(), MODEL);
    assert!(rhs.squarefree());
    // t=T/d.  Y_a/Y = (linear + z)/(kappa d^3 L).
    let t = d.scale(delta).add(&u.scale(c));
    let den = t.mul(&d).scale(f(2));
    let x = den.scale(h).add(&t.pow(2)).add(&d.pow(2).scale(a2));
    let m = linear.add(&z).mul(&d.add(&t.scale(a.inv())));
    let div = d.pow(2).mul(&l).mul(&t.pow(2)).scale(f(2) * kappa);
    let gcd = m.xgcd(&div).0;
    let mut map = Map {
        e: elliptic(0),
        x,
        den,
        m: m.exact(&gcd),
        div: div.exact(&gcd),
    };
    let mut maps = vec![];
    let mut js = vec![];
    for i in 0..4 {
        assert!(!alpha[..i].contains(&alpha[i]));
        assert_eq!(map.e, elliptic(i));
        assert!(map.valid(&rhs));
        let [p, b, w] = [1, 2, 3].map(|j| alpha[(i + j) % 4]);
        let ratio = (w - p) * (b - p).inv();
        let j = f(256) * (ratio.sq() - ratio + O).pow(3) * (ratio * (O - ratio)).sq().inv();
        assert!(!js.contains(&j));
        js.push(j);
        maps.push(map.clone());
        map = map.conjugate();
    }
    assert_eq!(map, maps[0]);
    println!(
        "generator={} s={} D={} c={} a={} lambda={} r={}",
        g.0, s.0, delta.0, c.0, a.0, lambda.0, r.0
    );
    println!(
        "alpha={:?} j={:?}",
        alpha.map(|x| x.0),
        js.iter().map(|x| x.0).collect::<Vec<_>>()
    );
    println!(
        "F={:?} n={} rho={} U={:?} d={:?} kappa={} L={:?}",
        quartic.base(),
        n.base(),
        rho.base(),
        u.base(),
        d.base(),
        kappa.base(),
        l.base()
    );
    println!("R={:?}", rhs.base());
    for (name, p) in [
        ("E0", &map.e),
        ("X numerator", &map.x),
        ("X denominator", &map.den),
        ("y/Y numerator", &map.m),
        ("y/Y denominator", &map.div),
    ] {
        println!("{name}={:?}", p.0.iter().map(|a| a.0).collect::<Vec<_>>())
    }
    Witness {
        rhs,
        d,
        maps,
        alpha,
    }
}
