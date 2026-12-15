//! Fixed genus four examples over F11 and F41, build with --cfg p11 or p41.
mod carrier;
mod elliptic;
mod equivalence;
mod field;
mod jacobian;
mod poly;
mod push;
mod residue;
mod trace;
use field::*;
use trace::*;

fn main() {
    println!("q={P} branch={BRANCH} modulus=[1,0,0,{QUARTIC},1]");
    let w = carrier::derive();
    assert!((2..=ELL.isqrt()).all(|d| !ELL.is_multiple_of(d)));
    let order = elliptic::order(&w.maps[0].e);
    assert_eq!(order, ORDER);
    assert_eq!(order % ELL, 0);
    let t = i64::from(SIZE) + 1 - i64::from(order);
    let c = w.rhs.base();
    let ns = [
        count::<1>(&c),
        count::<2>(&c),
        count::<3>(&c),
        count::<4>(&c),
    ];
    assert_eq!(&ns[..3], &[P + 1, P * P + 1, P * P * P + 1]);
    assert_eq!(i64::from(ns[3]), i64::from(SIZE) + 1 - 4 * t);
    println!(
        "elliptic order={order} trace={t} cofactor={} ell={ELL} counts={ns:?}",
        order / ELL
    );
    let pair = origins(&w);
    let ex = select(&w, pair[0]);
    ex.pull[0].print("pullback");
    ex.joined.print("trace positive");
    ex.small.print("compact");
    println!(
        "base degrees before={:?} after={:?}",
        ex.joined.base_degrees(),
        ex.small.base_degrees()
    );
    check_classes(&w, &ex, pair);
    check_projection(&w, &ex);
    let cert = equivalence::certificate(&w.rhs, &ex.joined, &ex.small);
    println!("function a={:?} b={:?}", cert.a.base(), cert.b.base());
    println!("inverse of four={}", inv4());
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{elliptic::*, equivalence::*, jacobian::*, poly::*, push::*, residue::*};
    fn fixture() -> (carrier::Witness, Example, [K; 2]) {
        let w = carrier::derive();
        let roots = origins(&w);
        let ex = select(&w, roots[0]);
        (w, ex, roots)
    }
    #[test]
    fn field_and_maps() {
        let z = Field::<4>(P);
        assert_eq!(z.pow(4) + f(QUARTIC as u32) * z.pow(3) + O, Z);
        let w = carrier::derive();
        let mut m = w.maps[0].clone();
        assert!(!m.valid(&w.rhs.add(&Poly::one())));
        m.m = m.m.add(&Poly::one());
        assert!(!m.valid(&w.rhs));
        assert!(!w.rhs.mul(&w.d).squarefree());
    }
    #[test]
    fn support_over_two_fields() {
        let (_, ex, _) = fixture();
        let a = &ex.pull[0];
        assert_eq!(a.rational_count(), if P == 11 { 0 } else { 2 });
        let expected = if P == 11 { vec![2, 2] } else { vec![1, 1, 2] };
        assert_eq!(
            factors(&a.a).iter().map(Poly::degree).collect::<Vec<_>>(),
            expected
        );
        assert_eq!(
            ex.joined.base_degrees(),
            if P == 11 { vec![8, 8] } else { vec![4, 4, 8] }
        );
        assert_eq!(
            ex.small.base_degrees(),
            if P == 11 { vec![1, 1, 2] } else { vec![4] }
        );
        assert!(a.join(a).is_none());
        let short = a.join(&ex.pull[1]).unwrap().join(&ex.pull[2]).unwrap();
        assert_ne!(short.sigma(), short);
    }
    #[test]
    fn wrong_origin_leaves_two_torsion() {
        let (w, ex, [p, q]) = fixture();
        let h = change_chart(&w.rhs, p);
        let d = &ex.pull[0];
        let wrong = from_residue(&d.a, &d.b, p, &h);
        let rem = wrong.times(ELL, &h);
        assert_ne!(rem, Class::zero());
        assert_eq!(rem, move_point((q, Z), p, &h));
        assert_eq!(rem.times(2, &h), Class::zero())
    }
    #[test]
    fn negative_sheet_gives_negative_projection() {
        let (w, ex, _) = fixture();
        let (x, y) = ex.point;
        let m = &w.maps[0];
        let d = pullback(m, (x, -y), &w.rhs).unwrap();
        assert_eq!(d.a, ex.pull[0].a);
        assert_eq!(d.b, ex.pull[0].b.scale(-O));
        let actual = project(m, &d, &factors(&d.a));
        assert_eq!(actual, times(&m.e, (x, -y), 4));
        assert_ne!(actual, times(&m.e, (x, y), 4));
    }
    #[test]
    fn reject_wrong_function_or_sheet() {
        let (w, ex, _) = fixture();
        let mut proof = certificate(&w.rhs, &ex.joined, &ex.small);
        let mut small = ex.small.clone();
        small.b = small.b.scale(-O);
        assert!(small.valid(&w.rhs));
        assert!(!proof.valid(&w.rhs, &ex.joined, &small));
        proof.a = proof.a.add(&Poly::one());
        assert!(!proof.valid(&w.rhs, &ex.joined, &ex.small));
    }
    #[test]
    fn split_regression() {
        // Use an independently constructed split fibre of the first map
        // as a control for the factorization and projection code.
        let w = carrier::derive();
        let m = &w.maps[0];
        let mut least = vec![None; SIZE as usize];
        for y in K::all() {
            least[y.sq().0 as usize].get_or_insert(y);
        }
        for x in K::all().take(256) {
            let Some(y) = least[m.e.eval(x).0 as usize] else {
                continue;
            };
            let Some(d) = pullback(m, (x, y), &w.rhs) else {
                continue;
            };
            if d.rational_count() != 4 {
                continue;
            }
            let parts = factors(&d.a);
            assert_eq!(parts.len(), 4);
            let mut sum = None;
            for g in &parts {
                let v = -g.coeff(0);
                let u = m.x.eval(v) * m.den.eval(v).inv();
                let z = d.b.eval(v) * m.m.eval(v) * m.div.eval(v).inv();
                assert_eq!((u, z), (x, y));
                sum = add(&m.e, sum, Some((u, z)));
            }
            assert_eq!(project(m, &d, &parts), sum);
            return;
        }
        panic!("missing split control")
    }
}
