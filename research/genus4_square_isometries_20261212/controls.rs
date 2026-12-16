use super::*;
use group::*;
use operator::{rank, Target};
use std::sync::OnceLock;

fn example(id: &str, f: impl FnOnce(&Case, &Group)) {
    with_label(id, if id == "M265" { 0 } else { 4 }, f)
}
fn with_label(id: &str, label: u8, f: impl FnOnce(&Case, &Group)) {
    static DATA: OnceLock<Data> = OnceLock::new();
    static ELEMENTARY: OnceLock<Vec<Auto>> = OnceLock::new();
    static MIXED: OnceLock<Vec<Auto>> = OnceLock::new();
    let data = DATA.get_or_init(Data::load);
    let row = rows(data).find(|a| a.name == id).unwrap();
    let n = row.chart.q.len();
    let autos = if n == 4 { &ELEMENTARY } else { &MIXED }.get_or_init(|| automorphisms(n));
    let p = row.chart.action(&data.tr, 2).unwrap();
    let space = Space::new(n, &p);
    let basis = Basis::new(&space);
    let (code, b, defect) = if n == 4 {
        (
            0x8124,
            if label == 5 { 0x088112 } else { 0x088110 },
            0x20020,
        )
    } else {
        (0x0221, 0x080110, 2)
    };
    let c = Case {
        row: &row,
        data,
        matrix: cross::decode(n, code),
        id: id.to_string(),
        b,
        form: ambient::decode(b),
        p: &p,
        space: &space,
        basis: &basis,
        defect,
    };
    assert_eq!(ambient::restriction(&c.form, &row.chart), (0, c.matrix));
    f(&c, &Group::new(&c, autos));
}
fn linear(cols: &[u8]) -> Map {
    let mut v = [0; 16];
    for (x, y) in v[..1 << cols.len()].iter_mut().enumerate() {
        for (i, &a) in cols.iter().enumerate() {
            if x >> i & 1 == 1 {
                *y ^= a;
            }
        }
    }
    v
}
fn hits(c: &Case, h: &Group, t: u32) -> std::collections::BTreeSet<u32> {
    h.maps
        .iter()
        .map(|a| pull(t, &a.v, c.space.n))
        .filter(|x| c.space.test(x ^ 2).hit())
        .collect()
}
const SRC: u32 = 0x0808a802;
const DST: u32 = 0x08008802;
#[test]
fn parity_and_polarization_can_accept_a_forbidden_swap() {
    example("E001", |c, h| {
        let a = linear(&[4, 2, 1, 8]);
        let q = |x: u8| h.norms[x as usize];
        let polar = |x, y| (q(x ^ y) + 8 - q(x) - q(y)) % 4;
        for x in 0..16 {
            assert_eq!(q(x) % 2, q(a[x as usize]) % 2);
            for y in 0..16 {
                assert_eq!(polar(x, y), polar(a[x as usize], a[y as usize]));
            }
        }
        assert_eq!((q(1), q(4)), (0, 2));
        assert!(!allowed(&h.norms, &a, 4));
        assert_eq!(pull(0x82002, &a, 4), 0x20a);
        assert!(c.space.test(0x208).hit());
        assert!(hits(c, h, 0x82002).is_empty());
    });
}
#[test]
fn mixed_long_parity_is_needed() {
    example("M265", |_, h| {
        let v = linear(&[3, 2, 4]);
        for x in (0..8).step_by(2) {
            assert_eq!(v[x] as usize, x);
        }
        assert!(!allowed(&h.norms, &v, 3));
    });
}
#[test]
fn mixed_short_subspace_is_characteristic() {
    example("M265", |_, h| {
        let v = linear(&[4, 2, 1]);
        for (i, &x) in v[..8].iter().enumerate() {
            assert_eq!(h.norms[x as usize] % 2, h.norms[i] % 2);
        }
        assert!(!allowed(&h.norms, &v, 3));
        assert!(!automorphisms(3).iter().any(|a| a.v == v));
    });
}
#[test]
fn binary_reduction_has_a_kernel() {
    example("M265", |_, h| {
        assert_eq!((h.order_q, h.maps.len(), h.central), (32, 4, 4));
    });
}
#[test]
fn rank_two_has_all_three_outcomes() {
    example("E001", |c, h| {
        for t in [DST, SRC, 0x208] {
            assert_eq!(rank(t ^ 2, 4), 2);
        }
        assert!(c.space.test(DST ^ 2).hit());
        assert!(!c.space.test(SRC ^ 2).hit());
        assert_eq!(hits(c, h, SRC), [DST, 0x08008a0a].into());
        assert!(hits(c, h, 0x208).is_empty());
    });
}
#[test]
fn centralizer_cannot_reach_the_square() {
    example("E001", |c, h| {
        assert_eq!((h.maps.len(), h.central), (16, 8));
        assert!(h
            .maps
            .iter()
            .filter(|a| a.central)
            .all(|a| !c.space.test(pull(SRC, &a.v, 4) ^ 2).hit()));
        assert!(h
            .maps
            .iter()
            .any(|a| !a.central && pull(SRC, &a.v, 4) == DST));
    });
}
#[test]
fn original_fourth_power_is_not_the_identity() {
    example("E001", |c, h| {
        assert!(hits(c, h, 0).is_empty());
        assert_eq!(hits(c, h, 2), [2].into());
    });
}
#[test]
fn movement_acts_on_displacement() {
    with_label("E001", 5, |_, h| {
        assert!(h.maps.iter().all(|a| pull(2, &a.v, 4) == 2));
        assert_eq!(
            h.maps
                .iter()
                .map(|a| pull(0, &a.v, 4))
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            3
        );
    });
}
#[test]
fn moving_both_arguments_preserves_failure() {
    example("E001", |c, _| {
        let a = linear(&[1, 2, 12, 8]);
        assert_eq!(pull(SRC, &a, 4), DST);
        let mut p = c.space.p.clone();
        for x in 0..16 {
            p[a[x] as usize] = a[c.space.p[x] as usize];
        }
        let fixed = (0..16).filter(|&x| p[x as usize] == x).collect();
        assert!(!Space { n: 4, p, fixed }.test(DST ^ 2).hit());
        assert!(c.space.test(DST ^ 2).hit());
    });
}
#[test]
fn point_conjugator_and_bad_substitute() {
    example("E001", |c, h| {
        let g = &h
            .maps
            .iter()
            .find(|a| a.v == linear(&[1, 2, 12, 8]))
            .unwrap()
            .g;
        let src = Target::new(c.data, c.row, &c.form, c.matrix, SRC);
        let dst = Target::new(c.data, c.row, &c.form, c.matrix, DST);
        assert!(orbits::conjugates(g, &src.tr, &dst.tr));
        assert!(!orbits::conjugates(&identity(), &src.tr, &dst.tr));
        assert_eq!(
            c.data.tr.names(&BASIS.map(|x| g[x as usize])),
            "1157 0426 e4e4 20a0 aaaa"
        );
        assert_eq!(c.data.tr.names(&[g[src.tr[4] as usize]]), "0e24");
        construct::verify(c, 0x88008820, DST, &dst);
    });
}
#[test]
fn an_invertible_map_need_not_preserve_the_pairing() {
    example("E001", |c, _| {
        let bad = identity().map(|x| (x & 0xcc) | ((x & 3) << 4) | ((x & 0x30) >> 4));
        inverse(&bad);
        assert!(!ambient::preserves(
            &c.form,
            &BASIS.map(|x| bad[x as usize]),
            1
        ));
    });
}
