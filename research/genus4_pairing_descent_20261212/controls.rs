use crate::forms::*;
use crate::tables::exponent;

fn columns(d: usize) -> Matrix {
    BASIS.map(|x| unpack(power(x, trace, d)))
}

#[test]
fn ignoring_the_twist_loses_a_rational_symmetric_form() {
    let m = previous(pack([1, 0, 2, 0, 0]), 0, 0);
    assert!(fixed(&m, &columns(1), 3));
    assert!(!fixed(&m, &columns(1), 1));
}
#[test]
fn quartic_witness_does_not_descend_to_degree_two() {
    let x = 1;
    let y = power(x, trace, 2);
    assert_eq!(value(&WITNESS, x, x), 0);
    assert_eq!(value(&WITNESS, y, y), 2);
    assert_ne!(identify(y), power(identify(x), dual, 2));
    assert!(!fixed(&WITNESS, &columns(2), 1));
}
#[test]
fn multiplying_instead_of_swapping_breaks_perfection() {
    let mut m = WITNESS;
    m[0][2] = 2;
    m[2][0] = 2;
    assert!(fixed(&m, &columns(4), 1));
    assert!(!perfect(&m));
    assert!(radical_point(&m).is_some());
}
#[test]
fn skew_does_not_mean_alternating() {
    let m = decode(1, true);
    assert_eq!(m[0][0], 2);
    assert!(!zero_diagonal(&m));
    assert_eq!(value(&m, 1, 1), 2);
}
#[test]
fn diagonal_identification_requires_degree_eight() {
    let m = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i != j {
                0
            } else if i < 3 {
                1
            } else {
                2
            }
        })
    });
    assert!(perfect(&m));
    assert!(radical_point(&m).is_none());
    assert!(!fixed(&m, &columns(4), 1));
    assert!(fixed(&m, &columns(8), 1));
}
#[test]
fn nonsingular_upper_block_alone_is_insufficient() {
    let mut m = WITNESS;
    m[4][4] = 0;
    assert!(!perfect(&m));
    assert_eq!(radical_point(&m), Some(128));
}
#[test]
fn odd_mixed_entry_would_depend_on_the_lift() {
    let mut row = [0, 0, 0, 1, 0];
    let same_representative = [0, 0, 0, 2, 0];
    assert_eq!(pack(same_representative), 0);
    assert_ne!(dot(row, same_representative), dot(row, unpack(0)));
    row[3] = 2;
    assert_eq!(dot(row, same_representative), dot(row, unpack(0)));
}
#[test]
fn adjacent_lift_determinants_have_opposite_sign() {
    assert_eq!(exponent(1, 4), 1);
    assert_eq!(exponent(16, 64), 3);
    assert_eq!(exponent(17, 68), 0);
}
#[test]
fn degree_one_entries_are_canonical_residues() {
    for x in 0..=255 {
        assert!(previous(x, 1, 1).into_iter().flatten().all(|z| z < 4));
    }
}
