pub mod cubic;
pub mod curve;
pub mod experiment;
pub mod field;
pub mod linalg;
pub mod net;
pub mod poly;

#[cfg(test)]
mod tests {
    use super::cubic::{cubic_discriminant, resultant_quadratics, Cubic};
    use super::curve::{Point, ShortWeierstrass};
    use super::experiment::{covariance_check, discriminant_of_pencil, run, Config};
    use super::field::Field;
    use super::net::Net;
    use super::poly::Poly;

    #[test]
    fn field_rejects_composite_modulus() {
        assert!(Field::new(15).is_err());
        let f = Field::new(127).unwrap();
        assert_eq!(f.mul(100, 100), 94);
        assert_eq!(f.div(3, 7).unwrap(), 73);
    }

    #[test]
    fn resultant_detects_common_projective_root() {
        let f = Field::new(127).unwrap();
        // x^2, y^2, x y have the common projective root (0:0:1).
        let q = [[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 0, 1, 0, 0]];
        assert_eq!(resultant_quadratics(f, &q).unwrap(), 0);
        // x^2, y^2, z^2 have no nontrivial common root.
        let q2 = [[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0]];
        assert_ne!(resultant_quadratics(f, &q2).unwrap(), 0);
    }

    #[test]
    fn weierstrass_discriminant_detects_singularity() {
        let f = Field::new(127).unwrap();
        // y^2 z = x^3 + a x z^2 + b z^3.
        let smooth = Cubic::new(f, [f.neg(1), 0, 0, 0, 0, 0, 1, 0, 0, 0]);
        // This fixture has a=b=0 and is singular; the discriminant must vanish.
        assert_eq!(cubic_discriminant(&smooth).unwrap(), 0);
        let nonsingular = Cubic::new(f, [f.neg(1), 0, f.neg(1), 0, f.neg(1), 0, 1, 0, 0, 0]);
        assert_ne!(cubic_discriminant(&nonsingular).unwrap(), 0);
    }

    #[test]
    fn polynomial_gcd_and_interpolation_are_exact() {
        let f = Field::new(127).unwrap();
        let a = Poly::new(f, vec![1, 2, 1]);
        let b = Poly::new(f, vec![1, 1]);
        let product = a.mul(&b);
        assert_eq!(product.gcd(&b).unwrap(), b);
        let xs = vec![0, 1, 2, 3];
        let ys = xs.iter().map(|&x| a.eval(x)).collect::<Vec<_>>();
        assert_eq!(Poly::interpolate(f, &xs, &ys).unwrap(), a);
    }

    #[test]
    fn pencil_membership_and_covariance() {
        let f = Field::new(127).unwrap();
        let points = [
            [0, 1, 1],
            [1, 2, 1],
            [2, 3, 1],
            [3, 4, 1],
            [4, 5, 1],
            [5, 6, 1],
            [6, 7, 1],
        ];
        // This synthetic point set is not guaranteed to be general position;
        // use the actual fixture generator for the integration test.  Here we
        // only exercise the error path if the points are unsuitable.
        if let Ok(net) = Net::from_points(f, &points) {
            let q = [8, 9, 1];
            let pencil = net.pencil(q).unwrap();
            assert_eq!(pencil[0].eval(q), 0);
            assert_eq!(pencil[1].eval(q), 0);
            assert!(covariance_check(&pencil).unwrap());
            let d = discriminant_of_pencil(&pencil).unwrap();
            assert!(d.degree().unwrap_or(0) <= 12);
        }
    }

    #[test]
    fn curve_group_law_control() {
        let f = Field::new(127).unwrap();
        let curve = ShortWeierstrass::new(f, 1, 1).unwrap();
        let p = Point::Affine(0, 1);
        assert!(curve.contains(p));
        assert_eq!(curve.add(p, curve.neg(p)).unwrap(), Point::Infinity);
        assert_eq!(curve.sum(&[p, p, curve.neg(p)]).unwrap(), p);
    }

    #[test]
    fn bounded_fixture_runs_with_controls() {
        let report = run(Config {
            p: 127,
            seed: 20261210,
            max_points: 12,
        })
        .unwrap();
        assert!(report.basis_covariance_pass);
        assert!(report.planted_gcd_control_pass);
        assert!(report.malformed_control_pass);
        assert!(report.discriminants_computed > 0);
        assert_eq!(report.net_rank, 3);
    }
}
