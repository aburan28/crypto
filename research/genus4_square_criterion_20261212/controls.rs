use super::*;
use ambient::plus;
use construct::{anchor, norm};
use operator::rank;
use std::sync::OnceLock;
fn data() -> &'static Data {
    static POINTS: OnceLock<Data> = OnceLock::new();
    POINTS.get_or_init(Data::load)
}
fn case(id: &str) -> (Row, Action, Space, Basis) {
    let row = rows(data()).find(|r| r.name == id).unwrap();
    let p = row.chart.action(&data().tr, 2).unwrap();
    let space = Space::new(row.chart.q.len(), &p);
    let basis = Basis::new(&space);
    (row, p, space, basis)
}

#[test]
fn fixed_pairs_are_needed_even_after_the_twisted_test() {
    let (_, p, s, b) = case("E002");
    let d = 0x08008000;
    assert_eq!(rank(d, 4), 2);
    assert_eq!(alpha(d, 4, &p), d);
    let t = s.test(d);
    assert_eq!(t.twisted, None);
    assert_eq!(t.pair, Some((2, 8)));
    assert_eq!(b.preimage(d), None);
}
#[test]
fn invariance_even_rank_and_fixed_pairs_are_insufficient() {
    let (_, p, s, b) = case("E001");
    let d = 0x20a;
    let t = s.test(d);
    assert_eq!(rank(d, 4), 2);
    assert_eq!(alpha(d, 4, &p), d);
    assert_eq!(t.pair, None);
    assert_eq!(t.twisted, Some(1));
    assert_eq!(b.preimage(d), None);
}
#[test]
fn the_correction_and_displacement_can_give_opposite_answers() {
    let (_, _, s, _) = case("E001");
    assert!(!s.test(0x20a).hit());
    assert!(s.test(plus(0x20a, 2)).hit());
    assert!(s.test(0).hit());
    assert!(!s.test(2).hit());
}
#[test]
fn identity_action_allows_only_zero() {
    let (_, _, s, b) = case("M267");
    assert_eq!(b.swaps, 0);
    assert_eq!(s.test(0x88).twisted, None);
    assert_eq!(s.test(0x88).pair, Some((1, 2)));
    assert_eq!(
        all_forms(3)
            .into_iter()
            .filter(|&d| s.test(d).hit())
            .collect::<Vec<_>>(),
        [0]
    );
}
#[test]
fn mixed_carry_is_an_actual_displacement() {
    let (_, p, s, b) = case("M267");
    let k = anchor(2, 2, &s, &b, &p);
    assert_eq!(k, 1);
    assert_eq!(k ^ alpha(k, 3, &p), 0);
    assert_eq!(norm(k, 3, &p), 2);
}
#[test]
fn a_binary_vector_is_not_a_mixed_quotient_nibble() {
    assert_eq!(lift(3, 2), 4);
    assert_eq!(reduce(3, 2), 0);
    for x in 0..8 {
        assert_eq!(reduce(3, lift(3, x)), x);
        assert_eq!(reduce(3, lift(3, x) ^ 2), x);
    }
}
#[test]
fn check_the_constructed_root_in_both_tables() {
    let (row, p, s, b) = case("E001");
    let k0 = anchor(0x20020, 2, &s, &b, &p);
    let k = plus(k0, b.preimage(0x208).unwrap());
    assert_eq!(k, 0x82228);
    assert_eq!(norm(k, 4, &p), 0x20a);
    let ids = witness::check(data(), &row, cross::decode(4, 0x8124), 0x88110, k, 2);
    assert!(ids.ends_with("7533 8c26 4646 0a02 aaaa\t00d7 00a5 0089 00fb 008c"));
}
#[test]
fn constructed_root_and_least_word_can_differ() {
    let (_, _, _, b) = case("E001");
    let reps = b.representatives(0x82228);
    assert_eq!(reps.len(), 4);
    assert_eq!(reps[0], 0x82020);
    assert!(!reps.contains(&0x82228));
}
#[test]
fn dropping_one_paired_entry_breaks_the_norm() {
    let (_, p, _, b) = case("E001");
    let s = b.preimage(0x208).unwrap();
    assert_eq!(norm(s, 4, &p), 0x208);
    assert_ne!(norm(s ^ entry(4, 2, 2), 4, &p), 0x208);
}
#[test]
fn non_involutions_are_rejected() {
    let (_, mut p, _, _) = case("E001");
    p.q[1] = 0;
    assert!(std::panic::catch_unwind(|| Space::new(4, &p)).is_err());
}
#[test]
fn rank_four_requires_two_swaps_here() {
    let (_, _, s, b) = case("E001");
    let d = 0x2082080;
    assert!(s.test(d).hit());
    assert_eq!(rank(d, 4), 4);
    assert!(b.preimage(d).is_some());
    let (_, _, s, _) = case("E002");
    assert!(all_forms(4)
        .into_iter()
        .filter(|&x| s.test(x).hit())
        .all(|x| rank(x, 4) < 4));
}
