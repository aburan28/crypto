//! The kernel against the identities of the upstream
//! `experiments/ec-dlog-sqrt12/check_gaussian.py` and against brute force.
//!
//! Tolerances: the sums are `f64`; identities that the upstream checks to
//! `1e-65` are checked here to `1e-9`, and the measured residuals are
//! printed by the ignored `ledger` test.

#![allow(clippy::needless_range_loop)]

use elliptic_net_lhalf_gaussian::prelude::*;

const TOL: f64 = 1e-9;

fn r(n: i128, d: i128) -> Rat {
    Rat::new(n, d)
}

fn schemes() -> [Scheme; 2] {
    [Scheme::Zhang2026, Scheme::Kiltz2026]
}

/// The instance of `doubling()` and `gram()` in check_gaussian.py, rank one.
fn upstream_lattice(c: Rat, xi: Rat) -> Lattice {
    Lattice::new(
        Mat::from_rows(&[&[r(4, 3)]]),
        Mat::from_rows(&[&[r(13, 17)]]),
        vec![c],
        vec![xi],
    )
    .unwrap()
}

/// `A = 5/7`, `a = 1/3`, `Q(z) = (2/9) z^2 - (3/10) z + 1/8`.
fn upstream_quad() -> (Mat, Vec<Rat>, Quad) {
    (
        Mat::from_rows(&[&[r(5, 7)]]),
        vec![r(1, 3)],
        Quad::new(Mat::from_rows(&[&[r(2, 9)]]), vec![r(-3, 10)], r(1, 8)).unwrap(),
    )
}

#[test]
fn half_translate_doubling_identity() {
    // 2 instances x 3 values of tau x 4 cosets = 24 pairs.
    let mut pairs = 0;
    for (c, xi) in [(r(2, 3), r(3, 8)), (r(4, 9), r(-4, 9))] {
        let l = upstream_lattice(c, xi);
        for j in 0u32..3 {
            for h in 0..2 {
                for a in 0..2 {
                    let tau = 2f64.powi(j as i32);
                    let (m, z) = tables_direct(&l, h, a, j, 12).unwrap();
                    let mut left = 0.0;
                    let mut right = C::ZERO;
                    for b in 0..2 {
                        let delta = l
                            .minimum(h, a ^ b)
                            .unwrap()
                            .add(l.minimum(0, b).unwrap())
                            .sub(l.minimum(h, a).unwrap());
                        assert!(delta >= Rat::zero(), "the weights are at most one");
                        let w = gauss(2.0 * tau * delta.to_f64());
                        let (m1, z1) = tables_direct(&l, h, a ^ b, j + 1, 12).unwrap();
                        let (m2, z2) = tables_direct(&l, 0, b, j + 1, 12).unwrap();
                        left += w * m1 * m2;
                        right = right.add(z1.mul(z2).scale(w));
                    }
                    assert!(
                        (left - m * m).abs() < TOL,
                        "real doubling: {left} vs {}",
                        m * m
                    );
                    assert!(right.sub(z.scale(m)).abs() < TOL, "complex doubling");
                    pairs += 1;
                }
            }
        }
    }
    assert_eq!(pairs, 24);
}

#[test]
fn lattice_sum_matches_direct_sums() {
    for scheme in schemes() {
        // The two upstream instances.
        for (c, xi) in [(r(2, 3), r(3, 8)), (r(4, 9), r(-4, 9))] {
            let l = upstream_lattice(c, xi);
            let (v, _) = lattice_sum(&l, 40, scheme).unwrap();
            let d = lattice_sum_direct(&l, 12);
            assert!(v.sub(d).abs() < TOL, "{scheme:?}: {v:?} vs {d:?}");
            assert!(
                params(&l, 40, scheme).unwrap().exact,
                "the constants are computed exactly on this instance"
            );
        }
        // Ranks two and three, general data, through the generic enumeration.
        let l2 = Lattice::new(
            Mat::from_rows(&[&[r(4, 3), r(1, 5)], &[Rat::zero(), r(3, 2)]]),
            Mat::from_rows(&[&[r(13, 17), r(-1, 4)], &[r(-1, 4), r(6, 5)]]),
            vec![r(2, 3), r(-1, 7)],
            vec![r(3, 8), r(5, 11)],
        )
        .unwrap();
        let (v, _) = lattice_sum(&l2, 30, scheme).unwrap();
        let d = lattice_sum_direct(&l2, 8);
        assert!(v.sub(d).abs() < TOL, "{scheme:?} rank 2: {v:?} vs {d:?}");
        let l3 = Lattice::new(
            Mat::from_rows(&[
                &[r(4, 3), Rat::zero(), r(1, 5)],
                &[Rat::zero(), r(3, 2), r(-1, 3)],
                &[Rat::zero(), Rat::zero(), r(5, 4)],
            ]),
            Mat::from_rows(&[
                &[r(13, 17), r(-1, 4), Rat::zero()],
                &[r(-1, 4), r(6, 5), r(1, 6)],
                &[Rat::zero(), r(1, 6), r(9, 8)],
            ]),
            vec![r(2, 3), r(-1, 7), r(1, 2)],
            vec![r(3, 8), r(5, 11), r(-2, 9)],
        )
        .unwrap();
        let (v, _) = lattice_sum(&l3, 30, scheme).unwrap();
        let d = lattice_sum_direct(&l3, 6);
        assert!(v.sub(d).abs() < TOL, "{scheme:?} rank 3: {v:?} vs {d:?}");
        // Rank zero.
        let l0 = Lattice::new(Mat::zeros(0), Mat::zeros(0), vec![], vec![]).unwrap();
        let (v, _) = lattice_sum(&l0, 40, scheme).unwrap();
        assert_eq!(v, C::ONE);
    }
}

#[test]
fn poisson_form_coset_matches_direct_sum() {
    // The first Poisson coset of the upstream quadratic instance: B = 10/7,
    // D = 8/9, a' = 1/3, g = -3/5, no phase.
    for scheme in schemes() {
        let l = Lattice::poisson(
            Mat::from_rows(&[&[r(10, 7)]]),
            Mat::from_rows(&[&[r(8, 9)]]),
            vec![r(-1, 3)],
            vec![r(3, 5)],
            vec![Rat::zero(), Rat::zero()],
        )
        .unwrap();
        let (v, _) = lattice_sum(&l, 20, scheme).unwrap();
        let d = lattice_sum_direct(&l, 10);
        assert!(v.sub(d).abs() < TOL, "{scheme:?}: {v:?} vs {d:?}");
        // A dense one: B = 2 * 4^12 * 5/7. The primal coordinate w1 + s1 = -1/6
        // is nearest, and the dual coordinate is then w2 + 11/10 + 4/27, nearest
        // at w2 = -1, where it equals 67/270.
        let b = Mat::from_rows(&[&[r(5, 7).mul(Rat::int(2)).mul(Rat::int(4).pow(12))]]);
        let d = Mat::from_rows(&[&[r(8, 9)]]);
        let cl = closest_blocks(&b, &d, &[r(-1, 6)], &[r(11, 10)]).unwrap();
        let want = b
            .quad(&[r(-1, 6)])
            .add(b.inv().unwrap().quad(&[r(67, 270)]));
        assert_eq!(cl.d, want);
        assert_eq!(cl.pts.len(), 1);
        assert!(cl.examined < 100, "{} candidates", cl.examined);
        let l = Lattice::poisson(
            b,
            d,
            vec![r(-1, 6)],
            vec![r(11, 10)],
            vec![r(1, 2), r(-3, 5)],
        )
        .unwrap();
        assert!(
            closest(&l.f, &l.c, &l.g).is_err(),
            "the generic box must refuse this coset"
        );
        let (v, rep) = lattice_sum(&l, 20, scheme).unwrap();
        let dd = lattice_sum_direct(&l, 4);
        // Every term is below the smallest positive double: both are zero.
        assert_eq!((v, dd), (C::ZERO, C::ZERO));
        assert!(
            rep.closest_examined < 2_000,
            "{} candidates",
            rep.closest_examined
        );
    }
}

#[test]
fn gram_after_poisson_and_parent_from_one_column() {
    for scheme in schemes() {
        for p in [12u32, 20] {
            let (a, center, q) = upstream_quad();
            let (g, _) = gram_matrix(&a, &center, &q, 20, scheme).unwrap();
            for e in 0..2 {
                for eta in 0..2 {
                    let ce = child_direct(&a, &center, &q, &[e as i128], 18);
                    let ch = child_direct(&a, &center, &q, &[eta as i128], 18);
                    let want = ce.mul(ch.conj());
                    assert!(
                        g[e][eta].sub(want).abs() < TOL,
                        "{scheme:?} p={p} Gram[{e}][{eta}]: {:?} vs {:?}",
                        g[e][eta],
                        want
                    );
                }
            }
            let (v, rep) = theta(&a, &center, &q, p, scheme).unwrap();
            let d = theta_direct(&a, &center, &q, 18);
            // The doubling identity is quadratic in the complex table, so a
            // relative perturbation of Z doubles each level. f64 then bounds
            // the accuracy near 1e-9 at depth ten; see `error_growth_of_the_doubling`.
            let res = v.sub(d).abs();
            println!("{scheme:?} p={p}: residual {res:.3e}");
            assert!(res < 1e-7, "{scheme:?} p={p}: {v:?} vs {d:?}");
            assert_eq!(rep.h, 1, "7/5 <= 2");
            assert!(rep.depth >= 8 && rep.depth <= 16, "depth {}", rep.depth);
            assert_eq!(
                rep.zero_returns, 0,
                "no child of this instance is negligible"
            );
        }
    }
}

#[test]
fn result_does_not_depend_on_the_inner_levels() {
    // The inner sums' J depends on t; the exact sum does not.
    let (a, center, q) = upstream_quad();
    let d = theta_direct(&a, &center, &q, 18);
    let mut values: Vec<C> = Vec::new();
    for t in [4u32, 500, 20_000, 800_000] {
        let (v, _) = theta_with_t(&a, &center, &q, 12, Scheme::Zhang2026, t).unwrap();
        values.push(v);
    }
    let mut spread = 0.0f64;
    for v in &values[1..] {
        spread = spread.max(v.sub(values[0]).abs());
    }
    println!(
        "spread over t: {spread:.3e}; distance to direct {:.3e}",
        values[0].sub(d).abs()
    );
    assert!(
        spread < 1e-12,
        "the inner sums' J moves the result by {spread}"
    );
}

#[test]
fn two_variables() {
    let a = Mat::from_rows(&[&[r(2, 3), r(2, 9)], &[r(2, 9), r(2, 3)]]);
    let center = vec![r(1, 3), r(1, 5)];
    let q = Quad::new(
        Mat::from_rows(&[&[r(1, 5), r(1, 7)], &[r(1, 7), r(1, 4)]]),
        vec![r(-3, 10), r(1, 6)],
        r(1, 8),
    )
    .unwrap();
    for scheme in schemes() {
        let (g, _) = gram_matrix(&a, &center, &q, 20, scheme).unwrap();
        for e in 0..4 {
            for eta in 0..4 {
                let ce = child_direct(&a, &center, &q, &[e as i128 & 1, (e >> 1) as i128], 10);
                let ch = child_direct(&a, &center, &q, &[eta as i128 & 1, (eta >> 1) as i128], 10);
                let want = ce.mul(ch.conj());
                assert!(
                    g[e][eta].sub(want).abs() < TOL,
                    "{scheme:?} Gram[{e}][{eta}]: {:?} vs {:?}",
                    g[e][eta],
                    want
                );
            }
        }
        let (v, rep) = theta(&a, &center, &q, 12, scheme).unwrap();
        let d = theta_direct(&a, &center, &q, 10);
        let res = v.sub(d).abs();
        println!("{scheme:?} two variables: residual {res:.3e}");
        assert!(res < 1e-7, "{scheme:?}: {v:?} vs {d:?}");
        assert_eq!(rep.h, 2, "the largest row sum of A0^-1 is 9/4");
        assert!(rep.depth >= 9 && rep.depth <= 16, "depth {}", rep.depth);
    }
}

#[test]
fn limits_are_reported_not_misreported() {
    // A center with a nine-digit prime denominator: along the recursion the
    // exact rationals leave the 128-bit range. The kernel must return an
    // error that names the limit, never a wrong number. (A center far from
    // every integer along the path would instead underflow f64; that is the
    // other named error, "f64 cannot carry it".)
    let (a, _, q) = upstream_quad();
    for (center, needle) in [
        (vec![Rat::new(1, 1_000_000_007)], "128-bit"),
        (vec![Rat::new(1, 1_000_000_019)], "128-bit"),
    ] {
        match theta(&a, &center, &q, 12, Scheme::Zhang2026) {
            Err(e) => {
                let m = e.to_string();
                assert!(m.contains(needle), "{m}");
            }
            Ok((v, _)) => {
                // If the arithmetic did fit, the value must be right.
                let d = theta_direct(&a, &center, &q, 18);
                assert!(v.sub(d).abs() < 1e-7, "{v:?} vs {d:?}");
            }
        }
    }
}

#[test]
#[ignore = "prints the counted work; run with --ignored --nocapture"]
fn ledger() {
    for scheme in schemes() {
        let (c, xi) = (r(4, 9), r(-4, 9));
        let l = upstream_lattice(c, xi);
        let (v, rep) = lattice_sum(&l, 40, scheme).unwrap();
        println!("{scheme:?} linear rank 1: value {v:?}");
        println!(
            "  u={} v={} J={} p0={} exact={} levels={} cosets={} minimizers={:?}",
            rep.u, rep.v, rep.j, rep.p0, rep.params_rank, rep.levels, rep.cosets, rep.minimizers
        );
        println!(
            "  closest candidates {} doubling steps {} exp {} phase {}",
            rep.closest_examined, rep.doubling_steps, rep.exp_evals, rep.phase_evals
        );
        let (a, center, q) = upstream_quad();
        let (v, rep) = theta(&a, &center, &q, 12, scheme).unwrap();
        let d = theta_direct(&a, &center, &q, 18);
        println!(
            "{scheme:?} quadratic s=1: value {v:?} residual {:.3e}",
            v.sub(d).abs()
        );
        println!(
            "  h={} depth={} levels={} zero_returns={}",
            rep.h, rep.depth, rep.levels, rep.zero_returns
        );
        println!("  linear-phase calls' cosets={} closest candidates={} doubling steps={} exp={} phase={}", rep.lattice.cosets, rep.lattice.closest_examined, rep.lattice.doubling_steps, rep.lattice.exp_evals, rep.lattice.phase_evals);
    }
}
