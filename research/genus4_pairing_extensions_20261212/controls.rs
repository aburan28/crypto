use super::*;

fn get(id: &str) -> (Data, Row) {
    let data = Data::load();
    let r = rows(&data).find(|x| x.name == id).unwrap();
    (data, r)
}
#[test]
fn base_twist_changes_the_answer() {
    let (d, r) = get("M267");
    let mut f = r.chart.action(&d.tr, 1).unwrap();
    for code in [0x225, 0x265] {
        let m = cross::decode(3, code);
        f.twist = 3;
        assert!(cross::perfect(m, 3) && cross::equivariant(m, 3, &f));
        f.twist = 1;
        assert!(!cross::equivariant(m, 3, &f));
    }
}
#[test]
fn single_entry_obstruction() {
    let (_, r) = get("M267");
    let (good, bad) = (cross::decode(3, 0x225), cross::decode(3, 0x265));
    assert_eq!(cross::obstruction(good, &r.chart), None);
    assert_eq!(cross::obstruction(bad, &r.chart), Some((4, 8)));
    assert_eq!(cross::value(bad, 3, 4, 8), 2);
    assert_eq!(cross::value(bad, 3, 0, 4), 0);
}
#[test]
fn perfectness_is_a_separate_requirement() {
    let (d, r) = get("E001");
    assert!(cross::equivariant(0, 4, &r.chart.action(&d.tr, 1).unwrap()));
    assert_eq!(cross::obstruction(0, &r.chart), None);
    assert!(!cross::perfect(0, 4));
    assert!(!ambient::perfect(&ambient::decode(0)));
}
#[test]
fn extending_in_degree_eight_does_not_imply_quartic_descent() {
    let (d, r) = get("E001");
    let f = r.chart.action(&d.tr, 4).unwrap();
    for (code, lift, quartic) in [(0x8241, 0x80401, false), (0x8124, 0x80110, true)] {
        let m = cross::decode(4, code);
        assert!(cross::perfect(m, 4) && cross::equivariant(m, 4, &f));
        assert_eq!(cross::obstruction(m, &r.chart), None);
        assert_eq!(cross::quartic(m, &r.chart), quartic);
        let b = ambient::decode(lift);
        assert_eq!(ambient::restriction(&b, &r.chart), (0, m));
        assert_eq!(
            ambient::preserves(&b, &BASIS.map(|x| power(&d.tr.f, x, 4)), 1),
            quartic
        );
    }
}
#[test]
fn quartic_witness_without_stable_subgroup() {
    let (d, r) = get("M001");
    let b = ambient::decode(0x80110);
    assert!(ambient::preserves(
        &b,
        &BASIS.map(|x| power(&d.tr.f, x, 4)),
        1
    ));
    assert_eq!(
        ambient::restriction(&b, &r.chart),
        (0, cross::decode(3, 0x221))
    );
    assert!(r.chart.action(&d.tr, 4).is_none());
}
#[test]
fn stable_with_no_equivariant_perfect_cross_form() {
    let (d, r) = get("M007");
    let f = r.chart.action(&d.tr, 4).unwrap();
    assert!(cross::candidates(3)
        .iter()
        .all(|&(_, m)| !cross::equivariant(m, 3, &f)));
    assert_eq!(rank::Lattice::new(3).counts(&r.chart, &f), [0; 3]);
}
#[test]
fn ambiguity_of_a_quotient_representative() {
    for id in ["E001", "M267", "M097"] {
        let (d, r) = get(id);
        let c = &r.chart;
        let alt = Chart::new(
            c.l.clone(),
            Some(c.q.iter().map(|&p| add(p, c.l[0])).collect()),
        );
        assert_eq!(alt.qi, c.qi);
        for degree in DEGREES {
            assert_eq!(
                alt.action(&d.tr, degree).map(|a| a.q),
                c.action(&d.tr, degree).map(|a| a.q)
            );
        }
        for (_, m) in cross::candidates(c.l.len()) {
            assert_eq!(cross::obstruction(m, c), cross::obstruction(m, &alt));
        }
    }
}
#[test]
fn nibble_and_byte_carries() {
    for x in 0..=255u8 {
        for y in 0..=255u8 {
            let z = unpack(add(x, y));
            for (i, &actual) in z.iter().enumerate() {
                assert_eq!(
                    actual,
                    (unpack(x)[i] + unpack(y)[i]) % (if i < 3 { 4 } else { 2 })
                );
            }
        }
    }
    assert_eq!(ambient::plus(0x55555555, 0x55555555), 0xaaaaaaaa);
    assert_eq!(ambient::plus(u32::MAX, 0x55555555), 0);
}
#[test]
fn direct_restriction_agrees_with_packed_addition() {
    for id in ["E001", "M267", "M001"] {
        let (_, r) = get(id);
        for i in [0, 1, 1023, 1024, 0x80910, 0x80401, 0x1fffff] {
            let part = |x| ambient::restriction(&ambient::decode(x), &r.chart);
            let (a, b) = part(i & 1023);
            let (u, v) = part(i & !1023);
            assert_eq!(part(i), (ambient::plus(a, u), ambient::plus(b, v)));
        }
    }
}
#[test]
fn check_all_points_and_all_cosets_for_original_examples() {
    for (id, code, lift, degree) in [
        ("M267", 0x225, 0x80910, 4),
        ("M097", 0x221, 0x80401, 8),
        ("E001", 0x8241, 0x80401, 8),
        ("E001", 0x8124, 0x80110, 4),
    ] {
        let (d, r) = get(id);
        let c = &r.chart;
        let m = cross::decode(c.l.len(), code);
        let b = ambient::decode(lift);
        let mut perp = Vec::new();
        for x in 0..=255u8 {
            let mut in_perp = true;
            for (i, &l) in c.members.iter().enumerate() {
                let e = ambient::value(&b, l, x);
                assert_eq!(e, cross::value(m, c.l.len(), i as u8, c.qi[x as usize]));
                in_perp &= e == 0;
            }
            if in_perp {
                perp.push(x);
            }
            for y in 0..=255u8 {
                let f = |z| power(&d.tr.f, z, degree);
                assert_eq!(ambient::value(&b, x, y), ambient::value(&b, f(x), f(y)));
            }
        }
        let mut expected = c.members;
        expected.sort_unstable();
        assert_eq!(perp, expected);
    }
}
#[test]
fn rank_count_on_split_actions() {
    for (id, expected) in [
        ("M267", [192, 64, 64]),
        ("E001", [20160, 224, 32]),
        ("M097", [192, 64, 0]),
    ] {
        let (d, r) = get(id);
        let f = r.chart.action(&d.tr, 8).unwrap();
        assert_eq!(
            rank::Lattice::new(r.chart.l.len()).counts(&r.chart, &f),
            expected
        );
    }
}
