use super::*;
use std::sync::OnceLock;
const E: u32 = 0x088110;
fn data() -> &'static Data {
    static TABLES: OnceLock<Data> = OnceLock::new();
    TABLES.get_or_init(Data::load)
}
fn row(id: &str) -> Row {
    rows(data()).find(|r| r.name == id).unwrap()
}
fn target(b: u32, t: u32) -> Target {
    Target::new(
        data(),
        &row("E001"),
        &ambient::decode(b),
        cross::decode(4, 0x8124),
        t,
    )
}
fn category(b: u32, t: u32) -> Kind {
    let op = target(b, t);
    let form = ambient::decode(b);
    classify(op.size, halves(&form, op.v), halves(&form, V0))
}
#[test]
fn correction_vs_operator() {
    assert_eq!(target(E, 0).size, 2);
    assert_eq!(target(E, 2).size, 1);
    assert_eq!(rank(0, 4), 0);
    assert_eq!(rank(target(E, 0).k, 4), 1);
}
#[test]
fn identical_image_size_fails_both_ways() {
    for t in [0, 0x80000002, 0x802, 0x200002] {
        assert_eq!(target(E, t).size, 2);
    }
    assert_eq!(category(E, 0), Kind::Isometric);
    assert_eq!(category(E, 0x80000002), Kind::Outside);
    assert_eq!(category(E, 0x802), Kind::Odd);
    assert_eq!(category(E, 0x200002), Kind::AutOnly);
}
#[test]
fn not_every_direction_is_a_double() {
    let v = target(E, 0x80000002).v;
    assert_eq!(data().tr.names(&[v]), "020a");
    assert_eq!(halves(&ambient::decode(E), v), 0);
    assert!(linear_witness(&linear_changes(), &ambient::decode(E), v).is_none());
}
#[test]
fn being_a_double_alone_is_insufficient() {
    let t = target(E, 0x802);
    assert_eq!(t.v, twice(4));
    assert_ne!(t.tr[4], 4);
    assert_eq!(t.tr[t.tr[4] as usize], 4);
    assert!(linear_witness(&linear_changes(), &ambient::decode(E), t.v).is_none());
}
#[test]
fn same_operator_different_pairing() {
    assert_eq!(target(E, 0x200002).tr, target(E + 2, 0x200002).tr);
    assert_eq!(category(E, 0x200002), Kind::AutOnly);
    assert_eq!(category(E + 2, 0x200002), Kind::Isometric);
}
#[test]
fn a_group_conjugator_need_not_preserve_the_form() {
    let form = ambient::decode(E);
    let op = target(E, 0x200002);
    let g = [16, 4, 1, 64, 128];
    verify(data(), &row("E001"), &form, g, &op.tr, &op.du, false);
    assert!(!ambient::preserves(&form, &g, 1));
    assert!(!reflections(&form, &row("E001").chart).contains_key(&op.v));
}
#[test]
fn reflection_has_the_required_conjugation_direction() {
    let form = ambient::decode(E + 2);
    let op = target(E + 2, 0x200002);
    let r = row("E001");
    let g = reflections(&form, &r.chart)[&op.v];
    verify(data(), &r, &form, g, &op.tr, &op.du, true);
    assert_eq!(twice(g[2]), op.v);
    assert_eq!(data().du.names(&data().mapped(&[op.v])), "0028");
}
#[test]
fn taking_just_one_half_can_misclassify() {
    let b = ambient::decode(0x0c8110);
    assert_ne!(ambient::value(&b, 1, 1), ambient::value(&b, 16, 16));
    assert_eq!(halves(&b, twice(1)), 5);
    assert_eq!(halves(&b, V0), 5);
    assert!(reflections(&b, &row("E002").chart).contains_key(&twice(1)));
}
#[test]
fn a_fixed_rootless_target_is_not_an_attained_square() {
    let c = row("E001").chart;
    let p = c.action(&data().tr, 2).unwrap();
    let k = target(E, 0x802).k;
    for x in 0..16 {
        for y in 0..16 {
            assert_eq!(
                cross::value(k, 4, x, y),
                cross::value(k, 4, p.q[x as usize], p.q[y as usize])
            );
        }
    }
    assert!(!vanishes(k, 4, &p));
    assert!(vanishes(target(E, 0x20a).k, 4, &p));
    assert_eq!(target(E, 0x20a).size, 4);
}
#[test]
fn mixed_case_has_only_one_even_doubled_direction() {
    let b = ambient::decode(0x080110);
    let c = row("M267").chart;
    let dirs: Vec<_> = c
        .members
        .into_iter()
        .filter(|&v| v != 0 && halves(&b, v) & 5 != 0)
        .collect();
    assert_eq!(dirs, [V0]);
    assert_eq!(reflections(&b, &c).len(), 1);
}
#[test]
fn a_corrupted_dual_image_is_detected() {
    let b = ambient::decode(E);
    let mut op = target(E, 0);
    op.du[9] ^= 1;
    assert!(std::panic::catch_unwind(|| verify(
        data(),
        &row("E001"),
        &b,
        BASIS,
        &op.tr,
        &op.du,
        true
    ))
    .is_err());
}
