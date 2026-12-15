use crate::{action::*, field::*, jacobian::*, model::*, scan::*, torsion::*};
use std::sync::OnceLock;

fn sample() -> &'static (Model, Product, Scan) {
    static SAMPLE: OnceLock<(Model, Product, Scan)> = OnceLock::new();
    SAMPLE.get_or_init(|| {
        tower();
        let m = Model::new();
        let a = Product::new(&m);
        let s = Scan::new(&m, &a);
        (m, a, s)
    })
}

#[test]
fn dropping_quartic_conjugation_gives_false_degree_four() {
    let (_, a, s) = sample();
    let x = G[0];
    let f4 = (0..4).fold(x, |v, _| a.frob(v));
    let naive = (0..4).fold(x, |v, _| v.rotate_left(4));
    assert_eq!(naive, x);
    assert_ne!(f4, naive);
    assert_eq!(s.id(f4), 0);
    assert_eq!(plus(f4, x), plus(0x8888, twice(x)));
}
#[test]
fn falsely_restricting_to_the_quartic_loses_a_basis_point() {
    let (_, a, _) = sample();
    let p = a.coordinates[0][1].unwrap();
    assert_ne!((p.0.pow(SIZE), p.1.pow(SIZE)), p);
    assert_ne!(p.0 .0 / SIZE, 0);
}
#[test]
fn losing_origin_pair_changes_the_single_pullback() {
    let (m, a, _) = sample();
    let wrong = a.images[0][1].add(&m.correction, &m.h);
    assert_ne!(wrong, a.images[0][1]);
    assert_eq!(wrong.times(2, &m.h), a.images[0][2]);
}
#[test]
fn one_changed_digit_takes_a_point_out_of_the_kernel() {
    let (m, a, s) = sample();
    let x = G[0];
    let y = plus(x, 1);
    assert_eq!(s.id(x), 0);
    assert_ne!(s.id(y), 0);
    assert_ne!(a.trace(m, y), Class::zero());
}
#[test]
fn untwisted_dual_has_wrong_pairing() {
    let x = 1;
    let h = 1;
    let new = dual(h);
    assert_eq!(value(x, h), 1);
    assert_eq!(value(forward(x), new), 3);
    assert_ne!(value(x, h), value(forward(x), new));
}
#[test]
fn treating_the_four_factors_as_identically_oriented_fails() {
    let (_, a, _) = sample();
    let (p, q) = (1, 4);
    let plain = |x, y| {
        let mut n = 0i32;
        for i in 0..4 {
            let (u, v) = (digit(x, i) as i32, digit(y, i) as i32);
            n += (u % 4) * (v / 4) - (v % 4) * (u / 4);
        }
        n.rem_euclid(4)
    };
    assert_ne!(plain(a.frob(p), a.frob(q)), 3 * plain(p, q) % 4);
}
#[test]
fn one_incorrect_character_coordinate_breaks_the_lift() {
    let x = G[0];
    assert_eq!(character(x), 0);
    let wrong = character(plus(x, 1));
    assert_ne!(wrong, 0);
    assert!((0..=255).any(|i| value(i, wrong) != 0));
}
#[test]
fn an_order_preserving_but_wrong_frobenius_image_is_detected() {
    let (_, _, s) = sample();
    let d = &s.classes[1];
    let y = s.f[1];
    assert_eq!(s.dual_order(y), 4);
    assert_eq!(s.dual_order(1), 4);
    assert_ne!(d.sigma(), *d);
    assert_eq!(d.sigma(), s.classes[y]);
}
