use super::*;
fn get(name: &str) -> (Data, Row) {
    let data = Data::load();
    let r = rows(&data).find(|r| r.name == name).unwrap();
    (data, r)
}
#[test]
fn full_symmetrization_sizes() {
    for (n, m, s) in [(3, 16, 64), (4, 64, 1024)] {
        let u = Shears::new(n);
        assert_eq!((u.orbit(), u.stabilizer), (m, s));
    }
}
#[test]
fn a_short_diagonal_cannot_be_removed() {
    for n in [3, 4] {
        let s = Shears::new(n);
        let a = 2 << (2 * (n + 1));
        assert_eq!(label(a, n), 2);
        assert!(!s.shifts.contains_key(&a));
    }
}
#[test]
fn long_diagonal_changes_by_two_but_not_by_one() {
    let s = Shears::new(3);
    assert_eq!(sym(1, 3), 2);
    assert_eq!(label(2, 3), 0);
    assert!(s.shifts.contains_key(&2));
    assert!(!s.shifts.contains_key(&1));
    assert_eq!(label(1, 3), 1);
}
#[test]
fn subtraction_is_lane_wise() {
    for x in 0..=255u32 {
        for y in 0..=255u32 {
            let a = x * 0x01010101;
            let b = y * 0x01010101;
            assert_eq!(ambient::plus(difference(a, b), b), a);
        }
    }
    assert_ne!(difference(0, 1), 0u32.wrapping_sub(1));
}
#[test]
fn missing_twist_exits_the_fiber() {
    let (data, r) = get("M267");
    let c = &r.chart;
    let inv = BASIS.map(|x| power(&data.tr.f, x, 7));
    let conjugate = |t| ambient::restriction(&ambient::decode(transform(0x080910, &inv, t)), c);
    assert_eq!(conjugate(3), (0, cross::decode(3, 0x225)));
    assert_ne!(conjugate(1), conjugate(3));
}
#[test]
fn fixed_class_with_a_moving_representative() {
    for (id, m, b, d, y, h) in [
        ("M267", 0x225, 0x080910, 2, 0x08091a, vec![16, 0, 0]),
        ("E001", 0x8124, 0x088110, 2, 0x088130, vec![2, 0, 0, 0]),
        ("E001", 0x8241, 0x080401, 4, 0x080409, vec![32, 0, 0, 0]),
    ] {
        let (data, r) = get(id);
        let n = r.chart.l.len();
        let t = BASIS.map(|x| power(&data.tr.f, x, 8 - d));
        assert_eq!(transform(b, &t, 1), y);
        assert_ne!(b, y);
        let cross = cross::decode(n, m);
        let s = Shears::new(n);
        assert_eq!(s.witness(&r.chart, cross, b, y), h);
        // Every ordered pair of points, on both kernels via phi.
        let mut inv = [0; 256];
        for x in 0..=255u8 {
            inv[data.phi[x as usize] as usize] = x;
        }
        let f = |x: u8| inv[power(&data.du.f, data.phi[x as usize], 8 - d) as usize];
        let t = |x: u8| add(x, combine(&h, r.chart.qi[x as usize]));
        let form = ambient::decode(b);
        for x in 0..=255u8 {
            for z in 0..=255u8 {
                assert_eq!(
                    ambient::value(&form, f(x), f(z)),
                    ambient::value(&form, t(x), t(z))
                );
            }
        }
    }
}
#[test]
fn classes_in_one_fiber_can_have_different_fields() {
    let (data, r) = get("E001");
    let f = BASIS.map(|x| power(&data.tr.f, x, 6));
    let change = |k| {
        label(
            difference(
                on_section(transform(k, &f, 1), &r.chart),
                on_section(k, &r.chart),
            ),
            4,
        )
    };
    assert_eq!((change(0x080110), change(0x088110)), (1, 0));
    assert_eq!(fixed::count(&r.chart, &data.tr, 2, 0x080110), 4);
    assert_eq!(fixed::count(&r.chart, &data.tr, 2, 0x088110), 4);
}
#[test]
fn a_base_pairing_does_not_ensure_a_fixed_class() {
    let (d, r) = get("M267");
    let acts = actions(&r, &d);
    assert_eq!(base(3, cross::decode(3, 0x225), &acts), 1);
    assert_eq!(
        D.map(|k| fixed::count(&r.chart, &d.tr, k, 0x080910)),
        [0, 8, 8, 8]
    );
}
#[test]
fn subgroup_stability_is_necessary() {
    let (d, r) = get("M001");
    assert!(ambient::preserves(
        &ambient::decode(0x080110),
        &BASIS.map(|x| power(&d.tr.f, x, 4)),
        1
    ));
    assert_eq!(base(3, cross::decode(3, 0x221), &actions(&r, &d)), 8);
}
#[test]
fn quotient_section_changes_do_not_change_difference_labels() {
    let (_, r) = get("E001");
    let c = &r.chart;
    let q =
        c.q.iter()
            .enumerate()
            .map(|(i, &x)| add(x, c.l[i]))
            .collect();
    let other = Chart::new(c.l.clone(), Some(q));
    let tag = |a: &Chart| {
        label(
            difference(on_section(0x088110, a), on_section(0x080110, a)),
            4,
        )
    };
    assert_eq!(tag(c), 4);
    assert_eq!(tag(&other), 4);
}
#[test]
fn nontrivial_quotient_correction_can_stabilize() {
    // Nonzero symmetric off-diagonal twice-bits symmetrize to zero.
    let k = (2 << 2) | (2 << 6);
    assert_eq!(sym(k, 3), 0);
    assert_ne!(sym(2 << 2, 3), 0);
}
