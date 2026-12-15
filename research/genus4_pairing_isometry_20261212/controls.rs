use crate::{classes::*, group::*, matrix::*};

#[test]
fn odd_upper_right_does_not_respect_orders() {
    let mut bad = ID;
    bad[1][4] = 1;
    assert!(!automorphism(&bad));
    bad[1][4] = 2;
    assert!(automorphism(&bad));
}
#[test]
fn invertibility_requires_both_blocks() {
    let mut t = ID;
    t[2][2] = 2;
    assert!(!automorphism(&t));
    t = ID;
    t[4] = t[3];
    assert!(!automorphism(&t));
}
#[test]
fn the_full_group_is_too_large_in_degree_four() {
    let mut t = ID;
    t.swap(0, 2);
    assert!(automorphism(&t));
    assert!(!commutes(&t));
    assert!(generators(false).iter().any(|s| !commutes(&s.apply(&ID))));
}
#[test]
fn diagonal_has_no_quartic_descent_in_these_coordinates() {
    assert_eq!(pull(&SWAP, &F4), SWAP);
    assert_ne!(pull(&DIAG, &F4), DIAG);
    assert_eq!(pull(&DIAG, &compose(&F4, &F4)), DIAG);
}
#[test]
fn total_signs_lose_the_quartic_distinction() {
    let a = representative(Class::Pair(0, 1), true);
    let b = representative(Class::Pair(1, 0), true);
    assert_ne!(classify(&a, true), classify(&b, true));
    assert_eq!(classify(&a, false), classify(&b, false));
}
#[test]
fn order_two_shift_can_flip_a_norm() {
    let s = Step {
        src: 3,
        dst: 0,
        factor: 1,
    };
    let moved = s.congruence(&DIAG);
    assert_eq!(moved[0][0], 3);
    assert_eq!(classify(&moved, false), Class::Nonalternating);
    let p = representative(Class::Total(0), false);
    assert_eq!(s.congruence(&p)[0][0], 1);
}
#[test]
fn generator_update_must_keep_the_quadratic_term() {
    let s = Step {
        src: 0,
        dst: 1,
        factor: 1,
    };
    let p = s.congruence(&DIAG);
    assert_eq!(p[1][1], 2);
    assert_ne!(p[1][1], (DIAG[1][1] + 2 * DIAG[0][1]) % 4);
}
#[test]
fn pulling_in_the_wrong_direction_breaks_the_certificate() {
    let t = [
        [3, 1, 1, 2, 0],
        [0, 1, 1, 0, 0],
        [1, 3, 0, 0, 0],
        [1, 1, 1, 1, 0],
        [0, 0, 0, 0, 1],
    ];
    assert_eq!(pull(&DIAG, &t), SWAP);
    assert_ne!(pull(&SWAP, &t), DIAG);
    assert_eq!(pull(&SWAP, &inverse(&t)), DIAG);
    assert!(!commutes(&t));
}
#[test]
fn degenerate_neighbor_stays_outside_the_census() {
    let mut p = SWAP;
    p[4][4] = 0;
    assert!(symmetric(&p));
    assert!(!perfect(&p));
    assert_eq!(pull(&p, &F4), p);
}
#[test]
fn centralizer_has_the_expected_binary_shape() {
    let mut all = 0;
    let mut lower = 0;
    for bits in 0..512 {
        let mut t = ID;
        for (i, row) in t[..3].iter_mut().enumerate() {
            for (j, x) in row[..3].iter_mut().enumerate() {
                *x = ((bits >> (3 * i + j)) & 1) as u8;
            }
        }
        if automorphism(&t) {
            all += 1;
            let shape = t[0] == ID[0] && t[1][1] == 1 && t[1][2] == 0 && t[2][2] == 1;
            assert_eq!(commutes(&t), shape);
            lower += usize::from(shape);
        }
    }
    assert_eq!((all, lower), (168, 8));
}
