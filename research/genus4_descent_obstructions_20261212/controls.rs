use super::*;
fn sample(id: &str, d: usize) -> (Data, Row, System) {
    let data = Data::load();
    let row = rows(&data).find(|r| r.name == id).unwrap();
    let f = row.chart.action(&data.tr, d).unwrap();
    let s = System::new(Key::new(row.chart.l.len(), d, &f));
    (data, row, s)
}
#[test]
fn fixed_label_is_not_a_fixed_lift() {
    let (data, r, s) = sample("E001", 2);
    let b = 0x088110;
    let image = transform(b, &BASIS.map(|x| power(&data.tr.f, x, 6)), 1);
    assert_ne!(image, b);
    let defect = difference(on_section(image, &r.chart), on_section(b, &r.chart));
    assert_eq!(s.by_defect[&defect].obstruction, 0x20020);
    assert_eq!(s.by_defect[&defect].conjugate, 0);
}
#[test]
fn nonfixed_label_is_outside_the_obstruction_group() {
    let (data, r, s) = sample("E001", 2);
    let b = 0x080110;
    let image = transform(b, &BASIS.map(|x| power(&data.tr.f, x, 6)), 1);
    let defect = difference(on_section(image, &r.chart), on_section(b, &r.chart));
    assert!(!s.by_defect.contains_key(&defect));
}
#[test]
fn a_different_defect_can_be_the_same_obstruction() {
    let (_, _, s) = sample("M265", 2);
    assert_eq!(s.br, BTreeSet::from([0, 0x88]));
    assert_eq!(s.by_defect[&2].obstruction, s.by_defect[&0x8a].obstruction);
    assert_ne!(s.by_defect[&2].obstruction, 0);
}
#[test]
fn representatives_need_their_own_group_action() {
    let (_, _, a) = sample("M265", 2);
    let (_, _, b) = sample("M267", 2);
    assert_eq!(a.by_defect[&0x8a].obstruction, 2);
    assert_eq!(b.by_defect[&0x8a].obstruction, 0x8a);
}
#[test]
fn stabilizer_and_full_group_give_different_conjugacies() {
    let (_, _, s) = sample("M265", 2);
    assert_eq!((s.bs.len(), s.bh.len()), (4, 16));
    let k = *s
        .bh
        .iter()
        .find(|&&x| sym(x, 3) == 0 && !s.bs.contains(&x))
        .unwrap();
    let a = &s.by_defect[&2];
    assert!(a.valid.contains(&ambient::plus(a.reps[0], k)));
    assert!(!s.bs.contains(&k));
}
#[test]
fn mixed_quartic_power_condition_excludes_odd_long_entries() {
    let (data, r, s) = sample("M267", 4);
    // Artificial target, outside the defects on the fixed classes.
    assert_eq!(s.by_defect[&2].before, 64);
    assert!(s.by_defect[&2].valid.is_empty());
    let h = witness::hom(&r.chart, cross::decode(3, 0x225), 1);
    let op = witness::operator(&r.chart, &data.tr, 4, &h);
    assert!(BASIS.iter().any(|&x| power(&op, x, 2) != x));
}
#[test]
fn correct_degree_uses_the_power_relation_not_exact_order() {
    let (data, r, s) = sample("E001", 4);
    let k = 8;
    let m = cross::decode(4, 0x8241);
    let h = witness::hom(&r.chart, m, k);
    let op = witness::operator(&r.chart, &data.tr, 4, &h);
    assert!((0..=255u8).all(|x| op[x as usize] == x));
    assert!(s.by_defect[&0x208].valid.contains(&k));
    assert!(!s.bh.contains(&k));
}
#[test]
fn zero_obstruction_does_not_make_every_solution_trivial() {
    let (_, _, s) = sample("E001", 4);
    let a = &s.by_defect[&0];
    assert_eq!((a.valid.len(), a.conjugate), (1024, 1));
    assert!(a.reps.contains(&2) && !s.bh.contains(&2));
}
#[test]
fn trivial_correction_fails_on_quartic_obstruction() {
    let (data, r, s) = sample("E001", 4);
    let op = witness::operator(&r.chart, &data.tr, 4, &[0; 4]);
    assert!(!ambient::preserves(
        &ambient::decode(0x080401),
        &BASIS.map(|x| op[x as usize]),
        1
    ));
    assert!(!s.by_defect[&0x208].valid.contains(&0));
}
#[test]
fn the_multiplier_must_be_the_actual_even_power() {
    let (data, r, _) = sample("M267", 2);
    let b = 0x080910;
    let m = cross::decode(3, 0x225);
    let h = witness::hom(&r.chart, m, 9);
    let op = witness::operator(&r.chart, &data.tr, 2, &h);
    let images = BASIS.map(|x| op[x as usize]);
    assert!(ambient::preserves(&ambient::decode(b), &images, 1));
    assert!(!ambient::preserves(&ambient::decode(b), &images, 3));
}
#[test]
fn twisting_the_quotient_action_matters() {
    let (_, _, s) = sample("E001", 2);
    assert!(s.br.iter().any(|&v| v != 0));
    let (_, _, t) = sample("E001", 4);
    assert_eq!(t.br.len(), 1);
    assert_eq!(s.by_defect[&0x20020].reps.len(), 64);
    assert_eq!(t.by_defect[&0x20020].reps.len(), 1024);
}
