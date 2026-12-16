use crate::{fields::*, forms::*, groups::*};
fn sub(g: &[u8]) -> Sub {
    span(g).try_into().unwrap()
}

#[test]
fn elementary_hyperplane_must_contain_all_doubles() {
    assert!(prediction(&sub(&[2, 8, 64, 128])).is_none());
    assert!(prediction(&sub(&[2, 8, 32, 128])).is_some());
}
#[test]
fn two_independent_order_four_points_are_excluded() {
    let l = sub(&[1, 16]);
    assert_eq!(rank(&l), 2);
    assert!(prediction(&l).is_none());
}
#[test]
fn one_order_four_direction_is_not_sufficient() {
    assert!(prediction(&sub(&[1, 64, 128])).is_none());
}
#[test]
fn the_period_of_a_set_can_be_smaller_than_any_splitting_period() {
    let (g, _) = tables();
    let l = sub(&[16, 8, 128]);
    assert_eq!(g.periods(&l), (1, 2));
    assert_ne!(trace(16), 16);
    assert_eq!(prediction(&l).unwrap().quartic, 8192);
}
#[test]
fn a_quartic_form_need_not_give_a_quartic_pair() {
    let (g, _) = tables();
    let l = sub(&[1, 8, 64]);
    let set = g.periods(&l).0;
    assert_eq!(set, 8);
    check_witness(&l, 0x080110, true);
    let n = count(&valid(), &generators(&l));
    assert_eq!((n.n4, n.n8), (2048, 8192));
    assert_eq!(n.simultaneous(set), [0, 8192]);
}
#[test]
fn a_quartic_subgroup_need_not_have_a_quartic_form() {
    let (g, _) = tables();
    let l = sub(&[1, 32, 64]);
    assert_eq!(g.periods(&l), (4, 8));
    assert_eq!(prediction(&l).unwrap().quartic, 0);
    check_witness(&l, 0x084004, false);
}
#[test]
fn moving_is_not_splitting() {
    let l = sub(&[1, 8, 64]);
    let mut a = l;
    for _ in 0..4 {
        a = a.map(trace);
    }
    assert!(!a.iter().all(|v| l.contains(v)));
}
#[test]
fn fourth_power_condition_matters_even_for_perfect_forms() {
    let m = decode(0x144101);
    assert!(perfect(&m));
    assert!(!quartic(&m));
    assert_ne!(value(&m, 1, 16), value(&m, 33, 16));
}
#[test]
fn restriction_is_compared_entry_by_entry() {
    // Equal restrictions do not sum to zero if an entry is odd.
    let v = [1, 4, 16, 64];
    assert_ne!(
        restriction(&decode(1), &v, false),
        restriction(&decode(1), &v, true)
    );
    for code in [0, 1, 1023, 1024, 0x080110, 0x144101, 0x1fffff] {
        for gens in [v, [3, 7, 32, 192], [16, 8, 64, 0]] {
            let low = restriction(&decode(code & 1023), &gens, false);
            let high = restriction(&decode(code & !1023), &gens, true);
            assert_eq!(low == high, restriction(&decode(code), &gens, false) == 0);
        }
    }
}
#[test]
fn matrix_test_agrees_with_direct_orthogonality() {
    let l = sub(&[16, 8, 128]);
    let forms = valid();
    let n = count(&forms, &generators(&l));
    let mut direct = [0, 0];
    for i in 0..1 << 21 {
        let m = decode(i);
        if perfect(&m)
            && [16, 8, 128]
                .iter()
                .all(|&x| [16, 8, 128].iter().all(|&y| value(&m, x, y) == 0))
        {
            direct[0] += u32::from(quartic(&m));
            direct[1] += 1;
        }
    }
    assert_eq!(direct, [n.n4, n.n8]);
}
#[test]
fn generation_uses_mixed_addition() {
    assert_eq!(add(1, 1), 2);
    assert_eq!(add(3, 1), 0);
    assert_eq!(add(64, 64), 0);
    for x in 0..=255 {
        for y in 0..=255 {
            assert_eq!(
                add(x, y),
                pack(std::array::from_fn(|i| unpack(x)[i] + unpack(y)[i]))
            );
        }
    }
}
