//! Direct trace on all regular individual fibres. The second calculation
//! compares with the degree-16 CRT representative from #7936 where defined.
use std::collections::BTreeMap;
#[cfg(test)]
#[path = "controls.rs"]
mod controls;
use crate::{elliptic::*, field::*, jacobian::*, model::*, poly::*};
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fibre {
    pub a: Poly,
    pub b: Poly,
}
impl Fibre {
    fn sigma(&self) -> Self {
        Self {
            a: self.a.sigma(),
            b: self.b.sigma(),
        }
    }
    fn join(&self, r: &Self) -> Self {
        let shift = r.b.sub(&self.b).quotient_mod(&self.a, &r.a);
        let a = self.a.mul(&r.a);
        let b = self.b.add(&self.a.mul(&shift));
        assert_eq!(b.rem(&self.a), self.b);
        assert_eq!(b.rem(&r.a), r.b);
        Self { a, b }
    }
    fn positive(&self, m: &Model) -> Class {
        assert_eq!(m.r.sub(&self.b.pow(2)).rem(&self.a), Poly::zero());
        from_residue(&self.a, &self.b, W, &m.h)
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Route {
    Origin,
    Moved {
        degree: usize,
        repeated: bool,
        zero: bool,
        pole: bool,
    },
    Direct {
        overlap: bool,
        cross_pole: bool,
        split: bool,
        same: bool,
        opposite: bool,
    },
}
impl Route {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Origin => "origin",
            Self::Moved { .. } => "moved",
            Self::Direct { overlap: true, .. } => "overlap",
            Self::Direct {
                cross_pole: true, ..
            } => "cross-pole",
            Self::Direct { .. } => "disjoint",
        }
    }
    pub fn ordinary(&self) -> bool {
        matches!(
            self,
            Self::Direct {
                overlap: false,
                cross_pole: false,
                ..
            }
        )
    }
}
pub struct Entry {
    pub route: Route,
    pub value: Option<Class>,
    pub shifts: Vec<Pair>,
}
impl Entry {
    pub fn image(&self) -> &Class {
        self.value.as_ref().unwrap()
    }
}
pub type Forward = BTreeMap<Point, Entry>;

fn individual(m: &Model, p: Pair) -> Result<Fibre, Route> {
    let (x, y) = p;
    assert_eq!(m.e.eval(x), y.sq());
    let eq = m.n.sub(&m.j.scale(x));
    let degree = eq.degree();
    let repeated = !eq.squarefree();
    let zero = !eq.coprime(&m.m);
    let pole = !eq.coprime(&m.l) || !eq.coprime(&m.j);
    if degree != 4 || repeated || zero || pole {
        return Err(Route::Moved {
            degree,
            repeated,
            zero,
            pole,
        });
    }
    let a = eq.monic();
    let b = m.l.scale(y).quotient_mod(&m.m, &a);
    assert_eq!(b.mul(&m.m).sub(&m.l.scale(y)).rem(&a), Poly::zero());
    Ok(Fibre { a, b })
}
fn sum_conjugates(m: &Model, positive: Class) -> Class {
    // Relative to 4W, subtracting the origin fibre adds [W'-W].
    let d = positive.add(&m.correction, &m.h);
    let pair = d.add(&d.sigma(), &m.h);
    let sum = pair.add(&pair.sigma().sigma(), &m.h);
    assert_eq!(sum.sigma(), sum);
    sum
}

// Independent check of the moved values using the exceptional divisors.
fn special(m: &Model, p: Pair) -> Class {
    let (x, y) = p;
    let eq = m.n.sub(&m.j.scale(x)).monic();
    let positive = if y == Z {
        // X-x has twice the elliptic zero P. Simple branch roots give
        // Weierstrass points. A doubled nonbranch root gives a whole pair.
        assert_eq!(eq.degree(), 4);
        let branch = eq.xgcd(&m.r).0;
        let pairs = eq.exact(&branch);
        assert!(pairs.coprime(&m.r));
        let repeated = pairs.xgcd(&derivative(&pairs)).0;
        assert_eq!(pairs, repeated.pow(2));
        from_residue(&branch, &Poly::zero(), W, &m.h)
    } else {
        // y!=0 makes X-x a local uniformizer at P. Invert the
        // ordinate factor modulo the full polynomial, with multiplicity.
        assert!(eq.coprime(&m.l) && eq.coprime(&m.j) && eq.coprime(&m.r));
        let b = m.l.scale(y).quotient_mod(&m.m, &eq);
        let fibre = Fibre { a: eq, b };
        let finite = fibre.positive(m);
        if fibre.a.degree() == 4 {
            assert!(!fibre.a.squarefree());
            finite
        } else {
            // One point at infinity in the v chart is finite at x'=0.
            assert_eq!(fibre.a.degree(), 3);
            assert_eq!(m.m.degree() + 5, m.l.degree());
            assert_eq!(m.n.lead(), x * m.j.lead());
            let c = y * m.l.lead() * m.m.lead().inv();
            assert_eq!(c.sq(), m.r.lead());
            finite.add(&Class::point(Z, c), &m.h)
        }
    };
    sum_conjugates(m, positive)
}
fn trace(m: &Model, f: &Fibre) -> (Class, Route) {
    let g = f.sigma();
    let k = g.sigma();
    let overlap = !f.a.coprime(&g.a) || !f.a.coprime(&k.a);
    let cross_pole = [&g, &k, &k.sigma()]
        .into_iter()
        .any(|s| !s.a.coprime(&m.j) || !s.a.coprime(&m.l));

    let sum = sum_conjugates(m, f.positive(m));
    if !overlap {
        let half = f.join(&g);
        let all = half.join(&half.sigma().sigma());
        assert_eq!(all.a.degree(), 16);
        assert_eq!(all.sigma(), all);
        // The four two-torsion corrections add to zero.
        assert_eq!(sum, all.positive(m));
    }
    let split = f.a.split_over_k();
    // For shared abscissas distinguish equal from opposite sheets.
    // At a Weierstrass point both tests hold.
    let (mut same, mut opposite) = (false, false);
    if overlap {
        for other in [&g, &k] {
            let shared = f.a.xgcd(&other.a).0;
            same |= !shared.coprime(&f.b.sub(&other.b));
            opposite |= !shared.coprime(&f.b.add(&other.b));
        }
        assert!(same || opposite);
    }
    (
        sum,
        Route::Direct {
            overlap,
            cross_pole,
            split,
            same,
            opposite,
        },
    )
}
pub fn compare_prior(m: &Model) {
    let f = individual(m, PRIOR).unwrap();
    assert_eq!(f.a.packed(), [5, 6968, 8866, 9973, 1]);
    assert_eq!(f.b.packed(), [1464, 8640, 3238, 10868]);
    let (actual, r) = trace(m, &f);
    assert!(r.ordinary());
    let old = Fibre {
        a: packed_poly(&[0, 4, 1, 6, 1]),
        b: packed_poly(&[4, 9, 10, 9]),
    };
    assert_eq!(actual, old.positive(m));
    assert_eq!(actual.word(), "[10, 8, 5, 9, 1]/[7, 1, 2, 2]");
    let g = f.sigma();
    let half = f.join(&g);
    let all = half.join(&half.sigma().sigma());
    assert_eq!(
        all.a.base(),
        [9, 9, 10, 2, 3, 4, 10, 8, 2, 9, 2, 2, 1, 9, 8, 7, 1]
    );
    assert_eq!(
        all.b.base(),
        [10, 9, 5, 4, 5, 5, 8, 3, 2, 0, 0, 9, 4, 8, 9, 10]
    );
    assert_eq!(actual.times(71, &m.h), Class::zero());
    assert_eq!(times(&m.e, PRIOR, 71), None);
    assert_eq!(times(&m.e, PRIOR, 4), Some((Field(2099), Field(2901))));
}

fn move_twice(m: &Model, table: &Forward, p: Point) -> (Class, Vec<Pair>) {
    let mut result = None;
    let mut shifts = vec![];
    for (&t, r) in table {
        if !r.route.ordinary() {
            continue;
        }
        let t = t.unwrap();
        if shifts.iter().any(|&(x, _)| x == t.0) {
            continue;
        }
        let other = &table[&add(&m.e, p, Some(t))];
        if !other.route.ordinary() {
            continue;
        }
        let class = other.image().add(&r.image().negative(), &m.h);
        if let Some(ref old) = result {
            assert_eq!(old, &class)
        }
        result = Some(class);
        shifts.push(t);
        if shifts.len() == 2 {
            break;
        }
    }
    assert_eq!(shifts.len(), 2);
    (result.unwrap(), shifts)
}

pub fn evaluate(m: &Model, points: &[Point]) -> Forward {
    let mut table = Forward::new();
    for &p in points {
        let (value, route) = match p {
            None => (Some(Class::zero()), Route::Origin),
            Some(p) => match individual(m, p) {
                Err(reason) => (None, reason),
                Ok(f) => {
                    let (sum, r) = trace(m, &f);
                    (Some(sum), r)
                }
            },
        };
        assert!(table
            .insert(
                p,
                Entry {
                    value,
                    route,
                    shifts: vec![]
                }
            )
            .is_none());
    }
    assert_eq!(table.len(), ORDER);
    // Only use direct, disjoint, pole-free rows as auxiliaries. No recursion.
    for &p in points {
        if !table[&p].route.ordinary() {
            let (j, shifts) = move_twice(m, &table, p);
            let entry = table.get_mut(&p).unwrap();
            if let Some(old) = &entry.value {
                assert_eq!(*old, j)
            } else {
                assert_eq!(j, special(m, p.unwrap()))
            }
            entry.value = Some(j);
            entry.shifts = shifts
        }
    }
    table
}
