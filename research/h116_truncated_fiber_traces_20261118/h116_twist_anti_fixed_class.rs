#![allow(dead_code)]

mod frozen {
    #![allow(dead_code)]
    include!("h116_producer.rs");

    pub mod twist_anti_fixed {
        use super::*;
        use std::cmp::Ordering;
        use std::collections::BTreeMap;
        use std::fs::File;
        use std::io::{BufWriter, Write};

        const FEATURES: usize = 8;
        const TARGETS: usize = 1520;
        const REPLICATES: usize = 4096;
        const TRACE_PAIRS: [(usize, usize); 4] = [(0, 2), (1, 3), (4, 6), (5, 7)];

        #[derive(Clone, Copy, Debug, Eq, PartialEq)]
        struct BranchData {
            q0: u64,
            q1: u64,
            discriminant: u64,
            smooth: bool,
        }

        #[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
        enum BasePoint {
            Infinity,
            Affine(u64, u64),
        }

        #[derive(Clone, Debug)]
        struct Target {
            slug: String,
            parity: u8,
            class_bits: [i8; FEATURES],
        }

        #[derive(Clone, Copy, Debug)]
        struct Rule {
            feature: usize,
            polarity: u8,
            coverage: usize,
            matches: usize,
            statistic: (u128, u128),
        }

        #[derive(Clone, Debug)]
        struct ModelData {
            trace: i64,
            point_count: usize,
            two_torsion_count: usize,
            four_torsion_count: usize,
            half_count: usize,
            quarter_count: usize,
            child_fixed_counts: Vec<usize>,
            all_fiber_points_quadratic: bool,
            twist_nonsquare: u64,
            twist_a: u64,
            twist_b: u64,
            twist_trace: i64,
            twist_point_count: usize,
            twist_two_torsion_count: usize,
            twist_four_torsion_count: usize,
            twist_sign_checks: usize,
        }

        fn residue(value: i128, p: u64) -> u64 {
            value.rem_euclid(i128::from(p)) as u64
        }

        fn statistic(matches: usize, coverage: usize) -> (u128, u128) {
            let excess = 2_i128 * matches as i128 - coverage as i128;
            if excess <= 0 || coverage == 0 {
                (0, 1)
            } else {
                ((excess as u128).pow(2), coverage as u128)
            }
        }

        fn compare_ratio(left: (u128, u128), right: (u128, u128)) -> Ordering {
            (left.0 * right.1).cmp(&(right.0 * left.1))
        }

        fn splitmix64(state: &mut u64) -> u64 {
            *state = state.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = *state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^ (z >> 31)
        }

        fn shuffle<T>(values: &mut [T], state: &mut u64) {
            for index in (1..values.len()).rev() {
                let swap = (splitmix64(state) % (index as u64 + 1)) as usize;
                values.swap(index, swap);
            }
        }

        fn add_point(
            left: BasePoint,
            right: BasePoint,
            a: u64,
            b: u64,
            p: u64,
        ) -> Result<BasePoint, String> {
            match (left, right) {
                (BasePoint::Infinity, point) | (point, BasePoint::Infinity) => Ok(point),
                (BasePoint::Affine(x1, y1), BasePoint::Affine(x2, y2)) => {
                    if x1 == x2 && (y1 + y2) % p == 0 {
                        return Ok(BasePoint::Infinity);
                    }
                    let slope = if x1 == x2 {
                        let numerator = residue(
                            3 * i128::from(x1).pow(2)
                                + 2 * i128::from(a) * i128::from(x1)
                                + i128::from(b),
                            p,
                        );
                        let denominator = residue(2 * i128::from(y1), p);
                        mul_mod_u64(numerator, pow_mod_u64(denominator, p - 2, p), p)
                    } else {
                        let numerator = residue(i128::from(y2) - i128::from(y1), p);
                        let denominator = residue(i128::from(x2) - i128::from(x1), p);
                        mul_mod_u64(numerator, pow_mod_u64(denominator, p - 2, p), p)
                    };
                    let x3 = residue(
                        i128::from(slope).pow(2) - i128::from(a) - i128::from(x1) - i128::from(x2),
                        p,
                    );
                    let y3 = residue(
                        i128::from(slope) * (i128::from(x1) - i128::from(x3)) - i128::from(y1),
                        p,
                    );
                    Ok(BasePoint::Affine(x3, y3))
                }
            }
        }

        fn scalar_point(
            mut scalar: u64,
            mut point: BasePoint,
            a: u64,
            b: u64,
            p: u64,
        ) -> Result<BasePoint, String> {
            let mut result = BasePoint::Infinity;
            while scalar != 0 {
                if scalar & 1 == 1 {
                    result = add_point(result, point, a, b, p)?;
                }
                scalar >>= 1;
                if scalar != 0 {
                    point = add_point(point, point, a, b, p)?;
                }
            }
            Ok(result)
        }

        fn square_roots(p: u64) -> Vec<Vec<u64>> {
            let mut roots = vec![Vec::new(); p as usize];
            for y in 0..p {
                roots[mul_mod_u64(y, y, p) as usize].push(y);
            }
            roots
        }

        fn quadratic_character(value: u64, p: u64) -> i64 {
            if value == 0 {
                0
            } else if pow_mod_u64(value, (p - 1) / 2, p) == 1 {
                1
            } else {
                -1
            }
        }

        fn least_nonsquare(p: u64) -> Result<u64, String> {
            (2..p)
                .find(|&candidate| quadratic_character(candidate, p) == -1)
                .ok_or_else(|| "prime field has no canonical nonsquare".to_string())
        }

        // Write F_(p^2)=F_p[s]/(s^2-d), where d is the canonical nonsquare.
        // The inverse twist map sends a rational point (x',y') on E^d to
        // (x'/d, (y'/d^2)s) on E.  Frobenius fixes the x-coordinate and sends
        // s to -s, so this representation checks pi(Q)=-Q without sharing the
        // verifier's general quadratic-field implementation.
        fn twist_inverse_sign_check(point: BasePoint, a: u64, b: u64, d: u64, p: u64) -> bool {
            match point {
                BasePoint::Infinity => true,
                BasePoint::Affine(twist_x, twist_y) => {
                    let inverse_d = pow_mod_u64(d, p - 2, p);
                    let x = mul_mod_u64(twist_x, inverse_d, p);
                    let inverse_d2 = mul_mod_u64(inverse_d, inverse_d, p);
                    let y_s_coefficient = mul_mod_u64(twist_y, inverse_d2, p);
                    let lhs = mul_mod_u64(mul_mod_u64(y_s_coefficient, y_s_coefficient, p), d, p);
                    let rhs = residue(
                        i128::from(x).pow(3)
                            + i128::from(a) * i128::from(x).pow(2)
                            + i128::from(b) * i128::from(x),
                        p,
                    );
                    let forward_x = mul_mod_u64(d, x, p);
                    let forward_y = mul_mod_u64(mul_mod_u64(d, d, p), y_s_coefficient, p);
                    lhs == rhs && forward_x == twist_x && forward_y == twist_y
                }
            }
        }

        fn character_sum_point_count(a: u64, b: u64, p: u64) -> usize {
            let mut count = 1_i64;
            for x in 0..p {
                let rhs = residue(
                    i128::from(x).pow(3)
                        + i128::from(a) * i128::from(x).pow(2)
                        + i128::from(b) * i128::from(x),
                    p,
                );
                count += 1 + quadratic_character(rhs, p);
            }
            count as usize
        }

        // For y^2=x^3+a*x^2+b*x, the quotient psi_4/psi_2 is
        // 2*x^6+4*a*x^5+10*b*x^4-10*b^2*x^2-4*a*b^2*x-2*b^3.
        // Its rational roots with square, nonzero right-hand side give the
        // exact-order-four points; the rational two-torsion is counted
        // separately.  This is independent of repeated group addition.
        fn division_polynomial_four_torsion_count(a: u64, b: u64, p: u64) -> usize {
            let mut two_torsion = 1_usize;
            let mut exact_four = 0_usize;
            for x in 0..p {
                let rhs = residue(
                    i128::from(x).pow(3)
                        + i128::from(a) * i128::from(x).pow(2)
                        + i128::from(b) * i128::from(x),
                    p,
                );
                two_torsion += usize::from(rhs == 0);
                let q4 = residue(
                    2 * i128::from(x).pow(6)
                        + 4 * i128::from(a) * i128::from(x).pow(5)
                        + 10 * i128::from(b) * i128::from(x).pow(4)
                        - 10 * i128::from(b).pow(2) * i128::from(x).pow(2)
                        - 4 * i128::from(a) * i128::from(b).pow(2) * i128::from(x)
                        - 2 * i128::from(b).pow(3),
                    p,
                );
                if q4 == 0 && quadratic_character(rhs, p) == 1 {
                    exact_four += 2;
                }
            }
            two_torsion + exact_four
        }

        fn enumerate_points(a: u64, b: u64, p: u64, roots: &[Vec<u64>]) -> Vec<BasePoint> {
            let mut points = vec![BasePoint::Infinity];
            for x in 0..p {
                let rhs = residue(
                    i128::from(x).pow(3)
                        + i128::from(a) * i128::from(x).pow(2)
                        + i128::from(b) * i128::from(x),
                    p,
                );
                points.extend(roots[rhs as usize].iter().map(|&y| BasePoint::Affine(x, y)));
            }
            points
        }

        fn poly_trim(poly: &mut Vec<u64>) {
            while poly.len() > 1 && poly.last() == Some(&0) {
                poly.pop();
            }
        }

        fn poly_add(left: &[u64], right: &[u64], p: u64) -> Vec<u64> {
            let mut result = vec![0_u64; left.len().max(right.len())];
            for (index, slot) in result.iter_mut().enumerate() {
                *slot = (left.get(index).copied().unwrap_or(0)
                    + right.get(index).copied().unwrap_or(0))
                    % p;
            }
            poly_trim(&mut result);
            result
        }

        fn poly_sub(left: &[u64], right: &[u64], p: u64) -> Vec<u64> {
            let mut result = vec![0_u64; left.len().max(right.len())];
            for (index, slot) in result.iter_mut().enumerate() {
                *slot = residue(
                    i128::from(left.get(index).copied().unwrap_or(0))
                        - i128::from(right.get(index).copied().unwrap_or(0)),
                    p,
                );
            }
            poly_trim(&mut result);
            result
        }

        fn poly_scale(poly: &[u64], scalar: u64, p: u64) -> Vec<u64> {
            let mut result: Vec<u64> = poly
                .iter()
                .map(|&coefficient| mul_mod_u64(coefficient, scalar, p))
                .collect();
            poly_trim(&mut result);
            result
        }

        fn poly_mul(left: &[u64], right: &[u64], p: u64) -> Vec<u64> {
            let mut result = vec![0_u64; left.len() + right.len() - 1];
            for (i, &a) in left.iter().enumerate() {
                for (j, &b) in right.iter().enumerate() {
                    result[i + j] = (result[i + j] + mul_mod_u64(a, b, p)) % p;
                }
            }
            poly_trim(&mut result);
            result
        }

        fn poly_mod(
            mut numerator: Vec<u64>,
            denominator: &[u64],
            p: u64,
        ) -> Result<Vec<u64>, String> {
            if denominator == [0] {
                return Err("polynomial division by zero".to_string());
            }
            poly_trim(&mut numerator);
            let degree = denominator.len() - 1;
            let inverse_lead = pow_mod_u64(denominator[degree], p - 2, p);
            while numerator.len() >= denominator.len() && numerator != [0] {
                let shift = numerator.len() - denominator.len();
                let coefficient = mul_mod_u64(*numerator.last().unwrap_or(&0), inverse_lead, p);
                for (index, &term) in denominator.iter().enumerate() {
                    let target = shift + index;
                    numerator[target] = residue(
                        i128::from(numerator[target])
                            - i128::from(mul_mod_u64(coefficient, term, p)),
                        p,
                    );
                }
                poly_trim(&mut numerator);
            }
            Ok(numerator)
        }

        fn poly_mul_mod(
            left: &[u64],
            right: &[u64],
            modulus: &[u64],
            p: u64,
        ) -> Result<Vec<u64>, String> {
            poly_mod(poly_mul(left, right, p), modulus, p)
        }

        fn poly_pow_mod(
            mut base: Vec<u64>,
            mut exponent: u64,
            modulus: &[u64],
            p: u64,
        ) -> Result<Vec<u64>, String> {
            let mut result = vec![1_u64];
            base = poly_mod(base, modulus, p)?;
            while exponent != 0 {
                if exponent & 1 == 1 {
                    result = poly_mul_mod(&result, &base, modulus, p)?;
                }
                exponent >>= 1;
                if exponent != 0 {
                    base = poly_mul_mod(&base, &base, modulus, p)?;
                }
            }
            Ok(result)
        }

        fn poly_gcd(mut left: Vec<u64>, mut right: Vec<u64>, p: u64) -> Result<Vec<u64>, String> {
            poly_trim(&mut left);
            poly_trim(&mut right);
            while right != [0] {
                let remainder = poly_mod(left, &right, p)?;
                left = right;
                right = remainder;
            }
            let lead = *left.last().ok_or("empty polynomial gcd")?;
            Ok(poly_scale(&left, pow_mod_u64(lead, p - 2, p), p))
        }

        fn poly_derivative(poly: &[u64], p: u64) -> Vec<u64> {
            if poly.len() <= 1 {
                return vec![0];
            }
            let mut result = Vec::with_capacity(poly.len() - 1);
            for (index, &coefficient) in poly.iter().enumerate().skip(1) {
                result.push(mul_mod_u64(coefficient, index as u64 % p, p));
            }
            poly_trim(&mut result);
            result
        }

        fn lift_polynomial(a: u64, b: u64, p: u64) -> Result<(Vec<u64>, Vec<u64>), String> {
            let x = vec![0_u64, 1];
            let x2 = poly_mul(&x, &x, p);
            let quadratic = poly_add(&poly_add(&x2, &poly_scale(&x, a, p), p), &[b], p);
            let rhs = poly_mul(&x, &quadratic, p);
            let x2_minus_b = poly_sub(&x2, &[b], p);
            let numerator = poly_mul(&x2_minus_b, &x2_minus_b, p);
            let denominator = poly_scale(&rhs, 4 % p, p);
            let lift = poly_sub(
                &poly_mul(&numerator, &numerator, p),
                &poly_scale(&poly_mul(&denominator, &denominator, p), b, p),
                p,
            );
            if lift.len() != 9 || *lift.last().unwrap_or(&0) != 1 {
                return Err("lift polynomial degree/monicity control failed".to_string());
            }
            if poly_gcd(lift.clone(), poly_derivative(&lift, p), p)? != [1]
                || poly_gcd(lift.clone(), rhs.clone(), p)? != [1]
            {
                return Err("lift polynomial squarefree/torsion control failed".to_string());
            }
            Ok((lift, rhs))
        }

        fn all_fiber_points_quadratic(a: u64, b: u64, p: u64) -> Result<bool, String> {
            let (lift, rhs) = lift_polynomial(a, b, p)?;
            let x = vec![0_u64, 1];
            let p2 = p.checked_mul(p).ok_or("quadratic field size overflow")?;
            if poly_pow_mod(x.clone(), p2, &lift, p)? != x {
                return Ok(false);
            }
            Ok(poly_pow_mod(rhs, (p2 - 1) / 2, &lift, p)? == [1])
        }

        fn model_data(a: u64, b: u64, p: u64, roots: &[Vec<u64>]) -> Result<ModelData, String> {
            let discriminant = residue(i128::from(a).pow(2) - 4 * i128::from(b), p);
            if b == 0 || discriminant == 0 {
                return Err("singular marked model".to_string());
            }
            let points = enumerate_points(a, b, p, roots);
            let target = BasePoint::Affine(0, 0);
            let mut two_torsion_count = 0_usize;
            let mut four_torsion_count = 0_usize;
            let mut halves = Vec::new();
            let mut quarters = Vec::new();
            for &point in &points {
                let doubled = scalar_point(2, point, a, b, p)?;
                let quadrupled = scalar_point(2, doubled, a, b, p)?;
                two_torsion_count += usize::from(doubled == BasePoint::Infinity);
                four_torsion_count += usize::from(quadrupled == BasePoint::Infinity);
                if doubled == target {
                    halves.push(point);
                }
                if quadrupled == target {
                    quarters.push(point);
                }
            }
            let mut child_fixed_counts = Vec::new();
            for &parent in &halves {
                child_fixed_counts.push(
                    points
                        .iter()
                        .filter(|&&point| scalar_point(2, point, a, b, p) == Ok(parent))
                        .count(),
                );
            }
            child_fixed_counts.sort_unstable();
            let point_count = points.len();
            if character_sum_point_count(a, b, p) != point_count {
                return Err("square-root table/character-sum point-count mismatch".to_string());
            }
            if division_polynomial_four_torsion_count(a, b, p) != four_torsion_count {
                return Err("group-law/division-polynomial E[4] mismatch".to_string());
            }
            let trace = p as i64 + 1 - point_count as i64;
            let twist_nonsquare = least_nonsquare(p)?;
            let twist_a = mul_mod_u64(twist_nonsquare, a, p);
            let twist_b = mul_mod_u64(mul_mod_u64(twist_nonsquare, twist_nonsquare, p), b, p);
            let twist_points = enumerate_points(twist_a, twist_b, p, roots);
            let mut twist_two_torsion_count = 0_usize;
            let mut twist_four_torsion_count = 0_usize;
            let mut twist_sign_checks = 0_usize;
            for &point in &twist_points {
                let doubled = scalar_point(2, point, twist_a, twist_b, p)?;
                let quadrupled = scalar_point(2, doubled, twist_a, twist_b, p)?;
                twist_two_torsion_count += usize::from(doubled == BasePoint::Infinity);
                if quadrupled == BasePoint::Infinity {
                    twist_four_torsion_count += 1;
                    twist_sign_checks +=
                        usize::from(twist_inverse_sign_check(point, a, b, twist_nonsquare, p));
                }
            }
            let twist_point_count = twist_points.len();
            let twist_trace = p as i64 + 1 - twist_point_count as i64;
            if character_sum_point_count(twist_a, twist_b, p) != twist_point_count
                || division_polynomial_four_torsion_count(twist_a, twist_b, p)
                    != twist_four_torsion_count
            {
                return Err("twist group-law/independent count mismatch".to_string());
            }
            if point_count + twist_point_count != 2 * (p as usize + 1)
                || trace + twist_trace != 0
                || twist_two_torsion_count != two_torsion_count
                || twist_sign_checks != twist_four_torsion_count
            {
                return Err("quadratic-twist trace/torsion/sign control failed".to_string());
            }
            Ok(ModelData {
                trace,
                point_count,
                two_torsion_count,
                four_torsion_count,
                half_count: halves.len(),
                quarter_count: quarters.len(),
                child_fixed_counts,
                all_fiber_points_quadratic: all_fiber_points_quadratic(a, b, p)?,
                twist_nonsquare,
                twist_a,
                twist_b,
                twist_trace,
                twist_point_count,
                twist_two_torsion_count,
                twist_four_torsion_count,
                twist_sign_checks,
            })
        }

        fn branch_data(
            spec: CurveSpec,
            field: &Field,
            point: Point,
            chirality: i64,
        ) -> Result<BranchData, String> {
            let (x, y) = point_base_coordinates(field, point)?;
            let p = spec.p;
            let level = residue(i128::from(x) + i128::from(chirality) * i128::from(y), p);
            let q0 = residue(
                i128::from(spec.a) + 2 * i128::from(level) + i128::from(x).pow(2) - i128::from(x),
                p,
            );
            let q1 = residue(i128::from(x) - 1, p);
            let separation = residue(
                i128::from(x).pow(2) + i128::from(q1) * i128::from(x) + i128::from(q0),
                p,
            );
            let discriminant = residue(i128::from(q1).pow(2) - 4 * i128::from(q0), p);
            let closed = residue(
                -3 * i128::from(x).pow(2) - 6 * i128::from(x) + 1
                    - 4 * i128::from(spec.a)
                    - 8 * i128::from(chirality) * i128::from(y),
                p,
            );
            if discriminant != closed {
                return Err("branch discriminant control failed".to_string());
            }
            Ok(BranchData {
                q0,
                q1,
                discriminant,
                smooth: separation != 0 && discriminant != 0,
            })
        }

        fn quadratic_resultant(left: BranchData, right: BranchData, p: u64) -> u64 {
            residue(
                (i128::from(right.q0) - i128::from(left.q0)).pow(2)
                    + (i128::from(left.q1) - i128::from(right.q1))
                        * (i128::from(left.q1) * i128::from(right.q0)
                            - i128::from(left.q0) * i128::from(right.q1)),
                p,
            )
        }

        fn branch_pair_quartic(left: BranchData, right: BranchData, p: u64) -> [u64; 5] {
            [
                mul_mod_u64(left.q0, right.q0, p),
                residue(
                    i128::from(left.q1) * i128::from(right.q0)
                        + i128::from(right.q1) * i128::from(left.q0),
                    p,
                ),
                residue(
                    i128::from(left.q0)
                        + i128::from(right.q0)
                        + i128::from(left.q1) * i128::from(right.q1),
                    p,
                ),
                residue(i128::from(left.q1) + i128::from(right.q1), p),
                1,
            ]
        }

        fn binary_quartic_invariants(quartic: [u64; 5], p: u64) -> (u64, u64) {
            let e = i128::from(quartic[0]);
            let d = i128::from(quartic[1]);
            let c = i128::from(quartic[2]);
            let b = i128::from(quartic[3]);
            let a = i128::from(quartic[4]);
            (
                residue(12 * a * e - 3 * b * d + c * c, p),
                residue(
                    72 * a * c * e + 9 * b * c * d
                        - 27 * a * d * d
                        - 27 * b * b * e
                        - 2 * c * c * c,
                    p,
                ),
            )
        }

        fn marked_coefficients(
            left: BranchData,
            right: BranchData,
            p: u64,
        ) -> Result<[u64; 4], String> {
            let resultant = quadratic_resultant(left, right, p);
            if !left.smooth || !right.smooth || resultant == 0 {
                return Err("marked model requires a smooth quartic".to_string());
            }
            let (invariant_i, invariant_j) =
                binary_quartic_invariants(branch_pair_quartic(left, right, p), p);
            let marked_root = residue(
                3 * i128::from(left.q1) * i128::from(right.q1)
                    - 6 * i128::from(left.q0)
                    - 6 * i128::from(right.q0),
                p,
            );
            if residue(
                i128::from(marked_root).pow(3)
                    - 27 * i128::from(invariant_i) * i128::from(marked_root)
                    - 27 * i128::from(invariant_j),
                p,
            ) != 0
            {
                return Err("marked resolvent-root control failed".to_string());
            }
            let a = residue(3 * i128::from(marked_root), p);
            let b = residue(
                3 * i128::from(marked_root).pow(2) - 27 * i128::from(invariant_i),
                p,
            );
            let dual_a = residue(-2 * i128::from(a), p);
            let dual_b = residue(i128::from(a).pow(2) - 4 * i128::from(b), p);
            if b != mul_mod_u64(81 % p, resultant, p)
                || dual_b
                    != mul_mod_u64(
                        81 % p,
                        mul_mod_u64(left.discriminant, right.discriminant, p),
                        p,
                    )
            {
                return Err("marked coefficient identity failed".to_string());
            }
            Ok([a, b, dual_a, dual_b])
        }

        fn candidate_class(data: &ModelData, p: u64) -> Result<Option<u8>, String> {
            let candidate_signature = data.all_fiber_points_quadratic
                && data.half_count == 0
                && data.quarter_count == 0
                && data.child_fixed_counts.is_empty();
            if !candidate_signature || p % 4 != 1 || data.trace.rem_euclid(4) != 2 {
                return Ok(None);
            }
            if data.two_torsion_count != 4 || data.four_torsion_count != 4 {
                return Err(
                    "candidate signature lacks frozen ordinary E[2]/E[4] counts".to_string()
                );
            }
            match data.twist_four_torsion_count {
                8 => Ok(Some(28)),
                16 => Ok(Some(32)),
                count => Err(format!(
                    "conditioned collision has unexpected twist E[4] count {count}"
                )),
            }
        }

        fn predecessor_class(data: &ModelData, p: u64) -> Result<Option<u8>, String> {
            let predecessor_signature = data.all_fiber_points_quadratic
                && data.half_count == 4
                && data.quarter_count == 0
                && data.child_fixed_counts == [0, 0, 0, 0];
            if !predecessor_signature || p % 4 != 1 || data.trace.rem_euclid(4) != 2 {
                return Ok(None);
            }
            if data.two_torsion_count != 4 {
                return Err("predecessor signature lacks full rational E[2]".to_string());
            }
            match data.four_torsion_count {
                16 => Ok(Some(16)),
                8 => Ok(Some(25)),
                count => Err(format!(
                    "predecessor collision has unexpected E[4] count {count}"
                )),
            }
        }

        fn first_pair_class(data: &ModelData, p: u64) -> Result<Option<u8>, String> {
            let first_signature = data.all_fiber_points_quadratic
                && data.half_count == 4
                && data.quarter_count == 8
                && data.child_fixed_counts == [0, 0, 4, 4]
                && data.four_torsion_count == 8;
            if !first_signature {
                return Ok(None);
            }
            match (p % 4, data.trace.rem_euclid(4)) {
                (3, 0) => Ok(Some(17)),
                (1, 2) => Ok(Some(22)),
                pair => Err(format!(
                    "first-pair determinant/trace control failed: {pair:?}"
                )),
            }
        }

        fn prediction(target: &Target, feature: usize, polarity: u8, control: bool) -> Option<u8> {
            let bit = target.class_bits[feature];
            if bit < 0 {
                None
            } else if control {
                Some(polarity)
            } else {
                Some((bit as u8) ^ polarity)
            }
        }

        fn score_rule(
            targets: &[Target],
            labels: &[u8],
            feature: usize,
            polarity: u8,
            control: bool,
        ) -> Rule {
            let mut coverage = 0_usize;
            let mut matches = 0_usize;
            for (target, &label) in targets.iter().zip(labels) {
                if let Some(bit) = prediction(target, feature, polarity, control) {
                    coverage += 1;
                    matches += usize::from(bit == label);
                }
            }
            Rule {
                feature,
                polarity,
                coverage,
                matches,
                statistic: statistic(matches, coverage),
            }
        }

        fn select_rule(targets: &[Target], labels: &[u8], control: bool) -> Rule {
            let mut rules = Vec::new();
            for feature in 0..FEATURES {
                for polarity in 0..=1 {
                    rules.push(score_rule(targets, labels, feature, polarity, control));
                }
            }
            *rules
                .iter()
                .max_by(|left, right| {
                    compare_ratio(left.statistic, right.statistic)
                        .then_with(|| left.coverage.cmp(&right.coverage))
                        .then_with(|| right.feature.cmp(&left.feature))
                        .then_with(|| right.polarity.cmp(&left.polarity))
                })
                .expect("sixteen rules")
        }

        fn affine_fixture(matrix: [[u8; 2]; 2], translation: [u8; 2]) -> (usize, Vec<usize>) {
            let mut fixed = 0_usize;
            let mut permutation = [0_usize; 16];
            for x in 0..4_u8 {
                for y in 0..4_u8 {
                    let index = usize::from(4 * x + y);
                    let image = [
                        (matrix[0][0] * x + matrix[0][1] * y + translation[0]) % 4,
                        (matrix[1][0] * x + matrix[1][1] * y + translation[1]) % 4,
                    ];
                    fixed += usize::from(image == [x, y]);
                    permutation[index] = usize::from(4 * image[0] + image[1]);
                }
            }
            let mut seen = [false; 16];
            let mut cycles = Vec::new();
            for start in 0..16 {
                if seen[start] {
                    continue;
                }
                let mut current = start;
                let mut length = 0_usize;
                while !seen[current] {
                    seen[current] = true;
                    length += 1;
                    current = permutation[current];
                }
                cycles.push(length);
            }
            cycles.sort_unstable();
            (fixed, cycles)
        }

        fn anti_fixed_count(matrix: [[u8; 2]; 2]) -> usize {
            let mut count = 0_usize;
            for x in 0..4_u8 {
                for y in 0..4_u8 {
                    let image = [
                        (matrix[0][0] * x + matrix[0][1] * y) % 4,
                        (matrix[1][0] * x + matrix[1][1] * y) % 4,
                    ];
                    count += usize::from(image == [(4 - x) % 4, (4 - y) % 4]);
                }
            }
            count
        }

        pub fn selftest() -> Result<(), String> {
            let (fixed28, cycles28) = affine_fixture([[1, 2], [2, 1]], [1, 1]);
            let (fixed32, cycles32) = affine_fixture([[3, 0], [0, 3]], [0, 1]);
            if fixed28 != 0 || fixed32 != 0 || cycles28 != vec![2; 8] || cycles32 != vec![2; 8] {
                return Err("class-28/32 affine fixture failed".to_string());
            }
            if anti_fixed_count([[1, 2], [2, 1]]) != 8 || anti_fixed_count([[3, 0], [0, 3]]) != 16 {
                return Err("class-28/32 anti-fixed-subgroup fixture failed".to_string());
            }
            let roots = square_roots(5);
            let data = model_data(1, 1, 5, &roots)?;
            if data.point_count != 8 || data.trace != -2 {
                return Err("small marked-model fixture failed".to_string());
            }
            for p in [5_u64, 7, 11, 13] {
                let roots = square_roots(p);
                for a in 0..p {
                    for b in 1..p {
                        if residue(i128::from(a).pow(2) - 4 * i128::from(b), p) == 0 {
                            continue;
                        }
                        let points = enumerate_points(a, b, p, &roots);
                        let direct = points
                            .iter()
                            .filter(|&&point| {
                                scalar_point(4, point, a, b, p) == Ok(BasePoint::Infinity)
                            })
                            .count();
                        if character_sum_point_count(a, b, p) != points.len()
                            || division_polynomial_four_torsion_count(a, b, p) != direct
                        {
                            return Err(format!(
                                "small point-count/E[4] cross-check failed p={p} a={a} b={b} points={} chars={} direct={direct} div={}",
                                points.len(),
                                character_sum_point_count(a, b, p),
                                division_polynomial_four_torsion_count(a, b, p)
                            ));
                        }
                    }
                }
            }
            println!(
                "h116 twist anti-fixed finite-field selftest: pass anti-fixed=8,16 cycles=2x8"
            );
            Ok(())
        }

        pub fn run(output_path: &Path, ledger_path: &Path) -> Result<(), String> {
            let mut targets = Vec::new();
            let mut rows = BTreeMap::<String, Vec<usize>>::new();
            let mut ledger =
                BufWriter::new(File::create(ledger_path).map_err(|error| error.to_string())?);
            writeln!(
                ledger,
                "schema=h116-twist-anti-fixed-model-ledger/v1\nslug\tscalar\tfeature\tp\ta\tb\ttrace\tpoints\te2\te4\thalves\tquarters\tchildren\tall_quadratic\td\ttwist_a\ttwist_b\ttwist_trace\ttwist_points\ttwist_e2\ttwist_e4\ttwist_sign_checks\tcandidate_class\tpredecessor_class\tfirst_pair_class"
            )
            .map_err(|error| error.to_string())?;
            let mut admitted_models = 0_usize;
            let mut point_enumerations = 0_usize;
            let mut twist_point_enumerations = 0_usize;
            let mut class28_count = 0_usize;
            let mut class32_count = 0_usize;
            let mut class16_count = 0_usize;
            let mut class25_count = 0_usize;
            let mut class17_count = 0_usize;
            let mut class22_count = 0_usize;
            let mut signature_checks = 0_usize;
            let mut e4_checks = 0_usize;
            let mut twist_e4_checks = 0_usize;
            let mut twist_sign_checks = 0_usize;

            for spec in CURVES {
                let field = Field::new(spec.p, 1, &[0, 1])?;
                let curve = Curve {
                    field: &field,
                    a: field.from_base(spec.a),
                    b: field.from_base(spec.b),
                };
                let generator = first_base_point(&curve, spec.p)?;
                if curve.scalar_mul(spec.order, generator)? != Point::Infinity {
                    return Err("generator/order control failed".to_string());
                }
                let roots = square_roots(spec.p);
                for scalar in 1..spec.order {
                    let target_point = curve.scalar_mul(scalar, generator)?;
                    let mut branches = [None; 8];
                    for multiplier in 1..=4_u64 {
                        let point = curve.scalar_mul(multiplier, target_point)?;
                        for (chirality_index, chirality) in [1_i64, -1].into_iter().enumerate() {
                            let feature = 2 * (multiplier as usize - 1) + chirality_index;
                            branches[feature] = Some(branch_data(spec, &field, point, chirality)?);
                        }
                    }
                    let mut class_bits = [-1_i8; FEATURES];
                    for (pair_index, &(left_index, right_index)) in TRACE_PAIRS.iter().enumerate() {
                        let left = branches[left_index].ok_or("missing left branch")?;
                        let right = branches[right_index].ok_or("missing right branch")?;
                        if !left.smooth
                            || !right.smooth
                            || quadratic_resultant(left, right, spec.p) == 0
                        {
                            continue;
                        }
                        let coefficients = marked_coefficients(left, right, spec.p)?;
                        for side in 0..2 {
                            let feature = 2 * pair_index + side;
                            let data = model_data(
                                coefficients[2 * side],
                                coefficients[2 * side + 1],
                                spec.p,
                                &roots,
                            )?;
                            admitted_models += 1;
                            point_enumerations += data.point_count;
                            twist_point_enumerations += data.twist_point_count;
                            signature_checks += 1;
                            e4_checks += 1;
                            twist_e4_checks += 1;
                            twist_sign_checks += data.twist_sign_checks;
                            let candidate = candidate_class(&data, spec.p)?;
                            let predecessor = predecessor_class(&data, spec.p)?;
                            let first_pair = first_pair_class(&data, spec.p)?;
                            if let Some(class_id) = candidate {
                                class_bits[feature] = if class_id == 28 { 0 } else { 1 };
                                class28_count += usize::from(class_id == 28);
                                class32_count += usize::from(class_id == 32);
                            }
                            if let Some(class_id) = predecessor {
                                class16_count += usize::from(class_id == 16);
                                class25_count += usize::from(class_id == 25);
                            }
                            if let Some(class_id) = first_pair {
                                class17_count += usize::from(class_id == 17);
                                class22_count += usize::from(class_id == 22);
                            }
                            let children = data
                                .child_fixed_counts
                                .iter()
                                .map(usize::to_string)
                                .collect::<Vec<_>>()
                                .join(",");
                            writeln!(
                                ledger,
                                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                                spec.slug,
                                scalar,
                                feature,
                                spec.p,
                                coefficients[2 * side],
                                coefficients[2 * side + 1],
                                data.trace,
                                data.point_count,
                                data.two_torsion_count,
                                data.four_torsion_count,
                                data.half_count,
                                data.quarter_count,
                                children,
                                u8::from(data.all_fiber_points_quadratic),
                                data.twist_nonsquare,
                                data.twist_a,
                                data.twist_b,
                                data.twist_trace,
                                data.twist_point_count,
                                data.twist_two_torsion_count,
                                data.twist_four_torsion_count,
                                data.twist_sign_checks,
                                candidate.unwrap_or(0),
                                predecessor.unwrap_or(0),
                                first_pair.unwrap_or(0),
                            )
                            .map_err(|error| error.to_string())?;
                        }
                    }
                    let index = targets.len();
                    targets.push(Target {
                        slug: spec.slug.to_string(),
                        parity: (scalar % 2) as u8,
                        class_bits,
                    });
                    rows.entry(spec.slug.to_string()).or_default().push(index);
                }
            }
            if targets.len() != TARGETS || rows.len() != 5 {
                return Err("target census failed".to_string());
            }
            ledger.flush().map_err(|error| error.to_string())?;
            let labels: Vec<u8> = targets.iter().map(|target| target.parity).collect();
            let selected = select_rule(&targets, &labels, false);
            let control = select_rule(&targets, &labels, true);
            let exact_rules = (0..FEATURES)
                .flat_map(|feature| (0..=1).map(move |polarity| (feature, polarity)))
                .filter(|&(feature, polarity)| {
                    let rule = score_rule(&targets, &labels, feature, polarity, false);
                    rule.coverage == TARGETS && rule.matches == TARGETS
                })
                .count();
            let covered_exact_rules = (0..FEATURES)
                .flat_map(|feature| (0..=1).map(move |polarity| (feature, polarity)))
                .filter(|&(feature, polarity)| {
                    let rule = score_rule(&targets, &labels, feature, polarity, false);
                    rule.coverage > 0 && rule.matches == rule.coverage
                })
                .count();

            let mut candidate_exceedances = 0_usize;
            let mut control_exceedances = 0_usize;
            for replicate in 0..REPLICATES {
                let mut shuffled = vec![0_u8; TARGETS];
                for (slug, indices) in &rows {
                    let mut values: Vec<u8> = indices.iter().map(|&index| labels[index]).collect();
                    let mut state = 0x116_005_u64
                        ^ (replicate as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15)
                        ^ slug.bytes().map(u64::from).sum::<u64>();
                    shuffle(&mut values, &mut state);
                    for (&index, value) in indices.iter().zip(values) {
                        shuffled[index] = value;
                    }
                }
                let shuffled_candidate = select_rule(&targets, &shuffled, false);
                let shuffled_control = select_rule(&targets, &shuffled, true);
                candidate_exceedances += usize::from(
                    compare_ratio(shuffled_candidate.statistic, selected.statistic)
                        != Ordering::Less,
                );
                control_exceedances += usize::from(
                    compare_ratio(shuffled_control.statistic, control.statistic) != Ordering::Less,
                );
            }

            let mut feature_rows = Vec::new();
            for feature in 0..FEATURES {
                let rule0 = score_rule(&targets, &labels, feature, 0, false);
                let rule1 = score_rule(&targets, &labels, feature, 1, false);
                feature_rows.push(format!(
                    "{{\"feature\":{feature},\"coverage\":{},\"matches_p0\":{},\"matches_p1\":{}}}",
                    rule0.coverage, rule0.matches, rule1.matches
                ));
            }
            let mut per_curve = Vec::new();
            for (slug, indices) in &rows {
                let mut coverage = 0_usize;
                let mut matches = 0_usize;
                for &index in indices {
                    if let Some(bit) =
                        prediction(&targets[index], selected.feature, selected.polarity, false)
                    {
                        coverage += 1;
                        matches += usize::from(bit == labels[index]);
                    }
                }
                per_curve.push(format!(
                    "{{\"slug\":\"{slug}\",\"targets\":{},\"coverage\":{coverage},\"matches\":{matches}}}",
                    indices.len()
                ));
            }

            let candidate_p = (candidate_exceedances + 1) as f64 / (REPLICATES + 1) as f64;
            let control_p = (control_exceedances + 1) as f64 / (REPLICATES + 1) as f64;
            let json = format!(
                concat!(
                    "{{\n  \"schema\":\"h116-twist-anti-fixed-class/v1\",\n",
                    "  \"protocol_id\":\"H116-CHIRAL-FROBENIUS-TWIST-ANTI-FIXED-005\",\n",
                    "  \"targets\":{},\n  \"curves\":5,\n  \"ordered_features\":8,\n",
                    "  \"admitted_models\":{},\n  \"point_enumerations\":{},\n  \"twist_point_enumerations\":{},\n",
                    "  \"signature_checks\":{},\n  \"e4_fixed_subgroup_checks\":{},\n  \"twist_e4_checks\":{},\n  \"twist_sign_checks\":{},\n",
                    "  \"class_counts\":{{\"28\":{},\"32\":{},\"16\":{},\"25\":{},\"17\":{},\"22\":{}}},\n",
                    "  \"selected\":{{\"feature\":{},\"polarity\":{},\"coverage\":{},\"matches\":{},\"statistic_numerator\":{},\"statistic_denominator\":{},\"exact_rules\":{},\"covered_exact_rules\":{},\"shuffle_exceedances\":{},\"familywise_empirical_p\":{:.12}}},\n",
                    "  \"signature_control\":{{\"feature\":{},\"polarity\":{},\"coverage\":{},\"matches\":{},\"statistic_numerator\":{},\"statistic_denominator\":{},\"shuffle_exceedances\":{},\"familywise_empirical_p\":{:.12}}},\n",
                    "  \"features\":[{}],\n  \"per_curve\":[{}]\n}}\n"
                ),
                TARGETS,
                admitted_models,
                point_enumerations,
                twist_point_enumerations,
                signature_checks,
                e4_checks,
                twist_e4_checks,
                twist_sign_checks,
                class28_count,
                class32_count,
                class16_count,
                class25_count,
                class17_count,
                class22_count,
                selected.feature,
                selected.polarity,
                selected.coverage,
                selected.matches,
                selected.statistic.0,
                selected.statistic.1,
                exact_rules,
                covered_exact_rules,
                candidate_exceedances,
                candidate_p,
                control.feature,
                control.polarity,
                control.coverage,
                control.matches,
                control.statistic.0,
                control.statistic.1,
                control_exceedances,
                control_p,
                feature_rows.join(","),
                per_curve.join(",")
            );
            let mut file = File::create(output_path).map_err(|error| error.to_string())?;
            file.write_all(json.as_bytes())
                .map_err(|error| error.to_string())?;
            println!(
                "h116 twist anti-fixed finite-field: feature={} polarity={} coverage={} matches={}",
                selected.feature, selected.polarity, selected.coverage, selected.matches
            );
            Ok(())
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--selftest" => frozen::twist_anti_fixed::selftest(),
        [_, flag, output, ledger] if flag == "--run" => frozen::twist_anti_fixed::run(
            std::path::Path::new(output),
            std::path::Path::new(ledger),
        ),
        _ => Err(
            "usage: h116_twist_anti_fixed_finite_field --selftest | --run OUTPUT.json LEDGER.tsv"
                .to_string(),
        ),
    };
    if let Err(error) = result {
        eprintln!("h116 twist anti-fixed finite-field error: {error}");
        std::process::exit(1);
    }
}
