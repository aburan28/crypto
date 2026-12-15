//! A single, deterministic genus-four divisor replay over F17.
mod carrier;
mod compact;
mod elliptic;
mod field;
mod jacobian;
mod poly;
mod trace;
use carrier::*;
use field::*;
use trace::*;

fn main() {
    let w = derive();
    assert!([SIZE - 1, SIZE, SIZE + 1]
        .iter()
        .all(|n| !n.is_multiple_of(ELL)));
    println!(
        "PGL2 factors mod ell={:?}",
        [SIZE - 1, SIZE, SIZE + 1].map(|n| n % ELL)
    );
    let e = &w.maps[0].e;
    let n = elliptic::order(e);
    assert_eq!(n, 4 * ELL);
    assert!((2..=ELL.isqrt()).all(|i| !ELL.is_multiple_of(i)));
    assert_eq!(elliptic::times(e, SOURCE, ELL), None);
    // The ordinary X coordinate descends translations by the split 2-torsion.
    for &r in &w.alpha[1..] {
        let derivative = w.alpha[1..]
            .iter()
            .filter(|&&b| b != r)
            .fold(O, |a, &b| a * (r - b));
        assert_ne!(derivative, Z);
        let sum = elliptic::add(e, Some(SOURCE), Some((r, Z))).unwrap();
        assert_eq!(sum.0, r + derivative * (SOURCE.0 - r).inv());
    }
    let back = elliptic::times(e, SOURCE, 4).unwrap();
    let inv4 = (3 * ELL + 1) / 4;
    assert_eq!(elliptic::times(e, back, inv4), Some(SOURCE));
    println!("retraction scalar={inv4}");
    let c = w.rhs.base();
    let ns = [
        count::<1>(&c),
        count::<2>(&c),
        count::<3>(&c),
        count::<4>(&c),
    ];
    assert_eq!(ns, [18, 290, 4914, 83786]);
    let t = i64::from(SIZE) + 1 - i64::from(n);
    assert_eq!(i64::from(ns[3]), i64::from(SIZE) + 1 - 4 * t);
    println!("counts={ns:?} E0(K)={n} t={t}");
    let points = trace(&w);
    verify_class(&w, &points)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{jacobian::*, poly::*};

    #[test]
    fn field_and_modulus() {
        let z = Field::<4>(17);
        assert_eq!(z.pow(4) + f(3) * z.pow(3) + O, Z);
        for x in K::all() {
            assert_eq!(x.pow(SIZE), x);
            if x != Z {
                assert_eq!(x * x.inv(), O)
            }
        }
    }
    #[test]
    fn reject_modified_map_or_curve() {
        let w = derive();
        let mut m = w.maps[0].clone();
        assert!(!m.valid(&w.rhs.add(&Poly::one())));
        m.m = m.m.add(&Poly::one());
        assert!(!m.valid(&w.rhs));
        assert!(!w.rhs.mul(&w.d).squarefree())
    }
    #[test]
    fn incomplete_trace_fails_descent() {
        let w = derive();
        let points = trace(&w);
        let (a, _) = interpolate(&points[..12], &w.rhs);
        assert_ne!(a.sigma(), a);
        let (x, y) = points[0];
        assert_ne!(w.maps[0].project((x, -y)), SOURCE)
    }
    #[test]
    fn wrong_origin_leaves_two_torsion() {
        let w = derive();
        let points = trace(&w);
        let [p, q] = origins(&w);
        let h = change_chart(&w.rhs, p);
        let wrong = points[..4]
            .iter()
            .fold(Class::zero(), |a, &b| a.add(&move_point(b, p, &h), &h));
        let rem = wrong.times(ELL, &h);
        assert_ne!(rem, Class::zero());
        assert_eq!(rem, move_point((q, Z), p, &h));
        assert_eq!(rem.times(2, &h), Class::zero())
    }
    #[test]
    fn compact_image_and_its_negative() {
        let w = derive();
        let a = poly(&[f(16), f(6), f(3), O]);
        let b = poly(&[O, f(10), f(2)]);
        let m = &w.maps[0];
        assert_eq!(w.rhs.sub(&b.pow(2)).rem(&a), Poly::zero());
        let (x, y) = compact::project(m, &a, &b).unwrap();
        assert_eq!((x.0, y.0), (77125, 47202));
        let mut neg = m.clone();
        neg.m = neg.m.scale(-O);
        assert!(neg.valid(&w.rhs));
        assert_eq!(compact::project(&neg, &a, &b), Some((x, -y)));
    }
}
