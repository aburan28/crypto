use super::*;
use crate::{
    ambient::plus,
    points_check::Targets,
    restriction::{test_row, Map},
};
use std::sync::OnceLock;

struct Sample {
    data: Data,
    row: Row,
    src: System,
    dst: System,
}
impl Sample {
    fn new(id: &str) -> Self {
        let data = Data::load();
        let row = rows(&data).find(|r| r.name == id).unwrap();
        let n = row.chart.q.len();
        let sys = |d| System::new(Key::new(n, d, &row.chart.action(&data.tr, d).unwrap()));
        let (src, dst) = (sys(2), sys(4));
        Self {
            data,
            row,
            src,
            dst,
        }
    }
    fn case(&self) -> Case<'_> {
        let (code, label, b, defect) = match self.row.name {
            "E001" => (0x8124, 4, 0x088110, 0x20020),
            "M267" => (0x0221, 0, 0x080110, 2),
            _ => unreachable!(),
        };
        let m = cross::decode(self.src.key.n, code);
        assert_eq!(
            ambient::restriction(&ambient::decode(b), &self.row.chart),
            (0, m)
        );
        Case {
            data: &self.data,
            row: &self.row,
            quadratic: &self.src,
            quartic: &self.dst,
            code,
            m,
            label,
            b,
            defect,
        }
    }
}
fn elementary() -> Case<'static> {
    static E: OnceLock<Sample> = OnceLock::new();
    E.get_or_init(|| Sample::new("E001")).case()
}
fn mixed() -> Case<'static> {
    static M: OnceLock<Sample> = OnceLock::new();
    M.get_or_init(|| Sample::new("M267")).case()
}
fn map(c: &Case) -> Map {
    Map::new(c.quadratic, c.quartic, c.defect)
}

#[test]
fn original_fourth_power_is_a_valid_target_but_has_no_root() {
    let c = elementary();
    assert!(c.quartic.by_defect[&0].valid.contains(&0));
    assert!(!map(&c).attained(0));
    assert_eq!(Targets::new(&c).identity, 2);
}
#[test]
fn invariance_and_first_row_together_are_insufficient() {
    let c = elementary();
    let t = 0x802;
    assert!(c.quartic.by_defect[&0].reps.contains(&t));
    assert_eq!(c.quadratic.key.alpha(t), t);
    assert_eq!(test_row(c.quadratic.key, t), 2);
    assert!(map(&c).roots(t).is_empty());
}
#[test]
fn moving_target_is_missed() {
    let c = elementary();
    let t = 0x82000;
    assert!(c.quartic.by_defect[&0].reps.contains(&t));
    assert_ne!(c.quadratic.key.alpha(t), t);
    assert!(!map(&c).attained(t));
}
#[test]
fn dropping_the_affine_offset_reverses_membership() {
    let m = map(&elementary());
    assert!(m.boundary.contains(&0x208));
    assert!(!m.attained(0x208));
    assert!(m.attained(0x20a));
}
#[test]
fn squaring_is_not_doubling() {
    let c = elementary();
    let k = 0x20;
    let (t, d) = Targets::new(&c).check(&c, k);
    assert_eq!((t, d), (2, 2));
    assert_ne!(plus(k, k), t);
}
#[test]
fn mixed_long_entry_needs_a_carry() {
    let c = mixed();
    let k = 1;
    let a = c.quadratic.key.alpha(k);
    assert_eq!(k ^ a, 0);
    assert_eq!(plus(k, a), 2);
    assert_eq!(Targets::new(&c).check(&c, k), (2, 2));
}
#[test]
fn identity_roots_can_have_different_orders() {
    let c = mixed();
    let p = Targets::new(&c);
    assert_eq!(p.check(&c, 0x888b), (2, 1));
    assert_eq!(p.check(&c, 1), (2, 2));
    assert_eq!(map(&c).roots(2).len(), 64);
}
#[test]
fn fourth_order_root_keeps_the_original_point_ids() {
    let c = elementary();
    assert_eq!(Targets::new(&c).check(&c, 0x82020), (0x20a, 4));
    let ids = witness::check(c.data, c.row, c.m, c.b, 0x82020, 2);
    assert!(ids.ends_with("7d3b 04ae 4646 0a02 aaaa\t008d 0087 0089 00fb 008c"));
}
#[test]
fn orbit_size_and_fiber_size_are_distinct() {
    let c = elementary();
    let m = map(&c);
    assert_eq!((m.boundary.len(), m.roots(2).len()), (16, 4));
    assert_eq!(m.roots(2), [0x20, 0x22, 0x820, 0x822]);
    assert!(m.boundary.contains(&0x208));
    assert!(!m.roots(2).contains(&0x228));
    assert!(c.quadratic.by_defect[&c.defect].valid.contains(&0x228));
}
#[test]
fn full_shear_changes_the_lift_but_preserves_the_image() {
    let c = elementary();
    let moved = Map::new(c.quadratic, c.quartic, 0x20228);
    let m = map(&c);
    assert_eq!(m.offset, moved.offset);
    assert_eq!(m.boundary, moved.boundary);
    assert_ne!(m.roots(2), moved.roots(2));
}
#[test]
fn wrong_multiplier_fails_on_a_valid_square() {
    let c = elementary();
    let h = witness::hom(&c.row.chart, c.m, 0x20a);
    let op = witness::operator(&c.row.chart, &c.data.tr, 4, &h);
    let images = BASIS.map(|x| op[x as usize]);
    let b = ambient::decode(c.b);
    assert!(ambient::preserves(&b, &images, 1));
    assert!(!ambient::preserves(&b, &images, 3));
}
