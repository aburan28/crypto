use crate::{classification::properties, module::*, records::from_lift};

#[test]
fn matching_orders_do_not_make_identity_equivariant() {
    let id = Map(BASIS);
    assert!((0..=255u8).all(|x| id.apply(x) == x));
    assert!(!id.valid());
    assert_ne!(source(1), target(1));
}
#[test]
fn mixing_the_moduli_changes_addition() {
    assert_eq!(add(3, 1), 0);
    assert_ne!(add(3, 1), 3 + 1);
    assert_eq!(add(64, 64), 0);
    assert_ne!(add(64, 64), 128);
    for x in 0..=255u8 {
        for y in 0..=255u8 {
            let mut a = digits(x);
            for (v, t) in a.iter_mut().zip(digits(y)) {
                *v += t
            }
            assert_eq!(pack(a), add(x, y));
        }
    }
}
#[test]
fn dropping_the_even_term_gives_a_wrong_inverse() {
    let y = phi(128);
    let [p, q, r, s, t] = digits(y);
    let wrong = pack([r + 2 * q + 2 * t, q, p + q, t, s + q]);
    assert_ne!(wrong, 128);
    assert_eq!(inverse(y), 128);
}
#[test]
fn wrong_image_for_second_generator_fails_relation() {
    let Map([v, _, _, w, _]) = Map(BASIS.map(phi));
    let altered = w ^ 128;
    assert!(order(altered) <= 2);
    assert!(!Map::candidate(v, altered).valid());
}
#[test]
fn an_even_third_coordinate_collapses_a_nonzero_point() {
    let m = parameter(pack([0, 0, 2, 0, 0]), 0, 1);
    assert!(m.valid());
    assert_eq!(m.apply(32), m.apply(0)); // 32 is twice the third generator.
    assert_ne!(m.apply(1), 0);
}
#[test]
fn skew_does_not_imply_zero_diagonal() {
    let m = parameter(2, 0, 0);
    assert!(m.valid());
    let b = m.matrix();
    let [_, skew, alt] = properties(&b);
    assert!(skew && !alt);
    assert_eq!(b[0][0], 2);
}
#[test]
fn omitting_the_twist_gives_the_wrong_exponent() {
    let (x, y) = (1, 4);
    assert_eq!(pairing(x, phi(y)), 3);
    assert_eq!(pairing(source(x), phi(source(y))), 1);
}
#[test]
fn wrong_lift_can_change_the_pairing() {
    let x = 0x1157;
    assert_eq!(from_lift(x, 0), 0);
    assert_ne!(from_lift(x, 1), 0);
}
