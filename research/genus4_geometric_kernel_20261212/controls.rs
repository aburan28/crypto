use super::*;

#[test]
fn lean_constants_match_the_derived_columns() {
    let g = Geometry::new(&Model::new());
    let source = include_str!("Kernel.lean");
    for (name, cols) in [
        ("pull", g.pull),
        ("push", g.push),
        ("fa", columns(sigma_a)),
        ("fb", g.sigma),
    ] {
        let prefix = format!("def {name} : List Nat := [");
        let row = source
            .lines()
            .find_map(|s| s.strip_prefix(&prefix))
            .unwrap();
        let values = row
            .strip_suffix(']')
            .unwrap()
            .split(", ")
            .map(|s| {
                if let Some(h) = s.strip_prefix("0x") {
                    u8::from_str_radix(h, 16).unwrap()
                } else {
                    s.parse().unwrap()
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(values, cols);
    }
}

#[test]
fn origin_is_needed_for_the_three_term_relation() {
    let g = Geometry::new(&Model::new());
    for [o, p, q, r] in g.fibres {
        assert_ne!(class(p ^ q ^ r), 0);
        assert_eq!(class(p ^ q ^ r ^ o), 0);
    }
}
#[test]
fn transpose_is_not_the_adjoint_in_these_bases() {
    let g = Geometry::new(&Model::new());
    let transpose = columns(|y| {
        g.pull.iter().enumerate().fold(0, |a, (i, &c)| {
            a | ((((c & y).count_ones() & 1) as u8) << i)
        })
    });
    assert_ne!(transpose, g.push);
    assert!((0..8)
        .any(|i| (0..8).any(|j| pairing_a(1 << i, transpose[j]) != pairing_b(g.pull[i], 1 << j))));
}
#[test]
fn shift_in_wrong_direction_fails_equivariance() {
    let g = Geometry::new(&Model::new());
    let x = 1u8;
    assert_ne!(
        apply(&g.sigma, apply(&g.pull, x)),
        apply(&g.pull, x.rotate_right(2))
    );
}
#[test]
fn one_wrong_branch_image_breaks_adjoint_identity() {
    let g = Geometry::new(&Model::new());
    let mut wrong = g.push;
    wrong[0] ^= 1;
    assert_ne!(pairing_b(g.pull[1], 1), pairing_a(2, wrong[0]));
}
#[test]
fn changed_numerator_breaks_curve_equation() {
    let mut m = Model::new();
    m.n = m.n.add(&crate::poly::Poly::one());
    assert!(!m.map_valid());
}
#[test]
fn zero_mod_two_and_degree_alone_would_allow_a_different_type() {
    // 4^2 * 2^4 also has order 256 and exponent four, but the wrong
    // number of elements killed by two.
    let g = Geometry::new(&Model::new());
    assert_eq!(4usize.pow(2) * 2usize.pow(4), 256);
    assert_ne!(
        (0..=255).filter(|&x| apply(&g.pull, x) == 0).count(),
        1usize << 6
    );
}
#[test]
fn one_sided_torsion_information_is_insufficient() {
    // On Z/8 x Z/2, T=[4] and U=id have both composites [4].
    // T kills all two-torsion *and* an order-four point. U fails
    // the other two-torsion condition used by noOrderFour.
    let t = |(x, _): (u8, bool)| ((4 * x) % 8, false);
    let u = |p| p;
    for i in 0..8 {
        for j in [false, true] {
            let p = (i, j);
            assert_eq!(t(u(p)), u(t(p)));
            assert_eq!(t(u(p)), (i * 4 % 8, false));
            if i % 4 == 0 {
                assert_eq!(t(p), (0, false));
            }
        }
    }
    assert_eq!(t((2, false)), (0, false));
    assert_ne!(u((4, false)), (0, false));
}
