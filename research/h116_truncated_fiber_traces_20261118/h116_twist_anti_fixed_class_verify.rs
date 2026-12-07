#![allow(dead_code)]

mod frozen {
    #![allow(dead_code)]
    include!("h116_producer.rs");

    pub mod twist_anti_fixed_verify {
        use super::*;
        use std::cmp::Ordering;
        use std::collections::BTreeMap;
        use std::fs;

        const FEATURES: usize = 8;
        const TARGETS: usize = 1520;
        const EXPECTED_MODELS: usize = 11984;
        const REPLICATES: usize = 4096;
        const PAIRS: [(usize, usize); 4] = [(0, 2), (1, 3), (4, 6), (5, 7)];

        #[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
        enum VPoint {
            Infinity,
            Affine(u64, u64),
        }

        #[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
        struct Q(u64, u64);

        struct QuadField {
            p: u64,
            m0: u64,
            m1: u64,
            root_counts: Vec<u8>,
        }

        #[derive(Clone, Debug)]
        struct LedgerRow {
            slug: String,
            scalar: u64,
            feature: usize,
            p: u64,
            a: u64,
            b: u64,
            trace: i64,
            points: usize,
            e2: usize,
            e4: usize,
            halves: usize,
            quarters: usize,
            children: Vec<usize>,
            all_quadratic: bool,
            d: u64,
            twist_a: u64,
            twist_b: u64,
            twist_trace: i64,
            twist_points: usize,
            twist_e2: usize,
            twist_e4: usize,
            twist_sign_checks: usize,
            candidate_class: u8,
            predecessor_class: u8,
            first_pair_class: u8,
        }

        #[derive(Clone, Debug)]
        struct Target {
            slug: String,
            parity: u8,
            bits: [i8; FEATURES],
        }

        #[derive(Clone, Copy)]
        struct VBranch {
            q0: u64,
            q1: u64,
            discriminant: u64,
            smooth: bool,
        }

        #[derive(Clone, Copy)]
        struct Rule {
            feature: usize,
            polarity: u8,
            coverage: usize,
            matches: usize,
            statistic: (u128, u128),
        }

        fn residue(value: i128, p: u64) -> u64 {
            value.rem_euclid(i128::from(p)) as u64
        }

        fn reconstruct_branch(
            spec: CurveSpec,
            field: &Field,
            point: Point,
            chirality: i64,
        ) -> Result<VBranch, String> {
            let (x, y) = point_base_coordinates(field, point)?;
            let p = spec.p;
            let level = residue(i128::from(x) + i128::from(chirality) * i128::from(y), p);
            let q0 = residue(
                i128::from(spec.a) + 2 * i128::from(level) + i128::from(x).pow(2) - i128::from(x),
                p,
            );
            let q1 = residue(i128::from(x) - 1, p);
            let discriminant = residue(i128::from(q1).pow(2) - 4 * i128::from(q0), p);
            let closed = residue(
                -3 * i128::from(x).pow(2) - 6 * i128::from(x) + 1
                    - 4 * i128::from(spec.a)
                    - 8 * i128::from(chirality) * i128::from(y),
                p,
            );
            if discriminant != closed {
                return Err("verifier branch discriminant mismatch".to_string());
            }
            let separation = residue(
                i128::from(x).pow(2) + i128::from(q1) * i128::from(x) + i128::from(q0),
                p,
            );
            Ok(VBranch {
                q0,
                q1,
                discriminant,
                smooth: separation != 0 && discriminant != 0,
            })
        }

        fn branch_resultant(left: VBranch, right: VBranch, p: u64) -> u64 {
            residue(
                (i128::from(right.q0) - i128::from(left.q0)).pow(2)
                    + (i128::from(left.q1) - i128::from(right.q1))
                        * (i128::from(left.q1) * i128::from(right.q0)
                            - i128::from(left.q0) * i128::from(right.q1)),
                p,
            )
        }

        fn reconstruct_coefficients(
            left: VBranch,
            right: VBranch,
            p: u64,
        ) -> Result<[u64; 4], String> {
            let resultant = branch_resultant(left, right, p);
            if !left.smooth || !right.smooth || resultant == 0 {
                return Err("verifier coefficient request for singular branch pair".to_string());
            }
            let quartic = [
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
            ];
            let e = i128::from(quartic[0]);
            let d = i128::from(quartic[1]);
            let c = i128::from(quartic[2]);
            let q = i128::from(quartic[3]);
            let invariant_i = residue(12 * e - 3 * q * d + c * c, p);
            let invariant_j = residue(
                72 * c * e + 9 * q * c * d - 27 * d * d - 27 * q * q * e - 2 * c * c * c,
                p,
            );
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
                return Err("verifier marked resolvent mismatch".to_string());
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
                return Err("verifier marked coefficient identity failed".to_string());
            }
            Ok([a, b, dual_a, dual_b])
        }

        fn expected_models() -> Result<BTreeMap<(String, u64, usize), (u64, u64, u64)>, String> {
            let mut expected = BTreeMap::new();
            for spec in CURVES {
                let field = Field::new(spec.p, 1, &[0, 1])?;
                let curve = Curve {
                    field: &field,
                    a: field.from_base(spec.a),
                    b: field.from_base(spec.b),
                };
                let generator = first_base_point(&curve, spec.p)?;
                if curve.scalar_mul(spec.order, generator)? != Point::Infinity {
                    return Err("verifier generator/order control failed".to_string());
                }
                for scalar in 1..spec.order {
                    let target = curve.scalar_mul(scalar, generator)?;
                    let mut branches = [None; 8];
                    for multiplier in 1..=4_u64 {
                        let point = curve.scalar_mul(multiplier, target)?;
                        for (chirality_index, chirality) in [1_i64, -1].into_iter().enumerate() {
                            let index = 2 * (multiplier as usize - 1) + chirality_index;
                            branches[index] =
                                Some(reconstruct_branch(spec, &field, point, chirality)?);
                        }
                    }
                    for (pair_index, &(left_index, right_index)) in PAIRS.iter().enumerate() {
                        let left = branches[left_index].ok_or("verifier missing left branch")?;
                        let right = branches[right_index].ok_or("verifier missing right branch")?;
                        if !left.smooth
                            || !right.smooth
                            || branch_resultant(left, right, spec.p) == 0
                        {
                            continue;
                        }
                        let coefficients = reconstruct_coefficients(left, right, spec.p)?;
                        for side in 0..2 {
                            let feature = 2 * pair_index + side;
                            let key = (spec.slug.to_string(), scalar, feature);
                            let value =
                                (spec.p, coefficients[2 * side], coefficients[2 * side + 1]);
                            if expected.insert(key, value).is_some() {
                                return Err("verifier duplicate expected model".to_string());
                            }
                        }
                    }
                }
            }
            if expected.len() != EXPECTED_MODELS {
                return Err(format!(
                    "verifier expected-model count {} != {EXPECTED_MODELS}",
                    expected.len()
                ));
            }
            Ok(expected)
        }

        fn add(left: VPoint, right: VPoint, a: u64, b: u64, p: u64) -> Result<VPoint, String> {
            match (left, right) {
                (VPoint::Infinity, point) | (point, VPoint::Infinity) => Ok(point),
                (VPoint::Affine(x1, y1), VPoint::Affine(x2, y2)) => {
                    if x1 == x2 && (y1 + y2) % p == 0 {
                        return Ok(VPoint::Infinity);
                    }
                    let slope = if x1 == x2 {
                        let top = residue(
                            3 * i128::from(x1).pow(2)
                                + 2 * i128::from(a) * i128::from(x1)
                                + i128::from(b),
                            p,
                        );
                        let bottom = residue(2 * i128::from(y1), p);
                        mul_mod_u64(top, pow_mod_u64(bottom, p - 2, p), p)
                    } else {
                        let top = residue(i128::from(y2) - i128::from(y1), p);
                        let bottom = residue(i128::from(x2) - i128::from(x1), p);
                        mul_mod_u64(top, pow_mod_u64(bottom, p - 2, p), p)
                    };
                    let x3 = residue(
                        i128::from(slope).pow(2) - i128::from(a) - i128::from(x1) - i128::from(x2),
                        p,
                    );
                    let y3 = residue(
                        i128::from(slope) * (i128::from(x1) - i128::from(x3)) - i128::from(y1),
                        p,
                    );
                    Ok(VPoint::Affine(x3, y3))
                }
            }
        }

        fn times(
            mut scalar: u64,
            mut point: VPoint,
            a: u64,
            b: u64,
            p: u64,
        ) -> Result<VPoint, String> {
            let mut result = VPoint::Infinity;
            while scalar != 0 {
                if scalar & 1 == 1 {
                    result = add(result, point, a, b, p)?;
                }
                scalar >>= 1;
                if scalar != 0 {
                    point = add(point, point, a, b, p)?;
                }
            }
            Ok(result)
        }

        fn base_points(a: u64, b: u64, p: u64) -> Vec<VPoint> {
            let mut roots = vec![Vec::new(); p as usize];
            for y in 0..p {
                roots[mul_mod_u64(y, y, p) as usize].push(y);
            }
            let mut points = vec![VPoint::Infinity];
            for x in 0..p {
                let rhs = residue(
                    i128::from(x).pow(3)
                        + i128::from(a) * i128::from(x).pow(2)
                        + i128::from(b) * i128::from(x),
                    p,
                );
                points.extend(roots[rhs as usize].iter().map(|&y| VPoint::Affine(x, y)));
            }
            points
        }

        fn legendre(value: u64, p: u64) -> i64 {
            match value {
                0 => 0,
                _ if pow_mod_u64(value, (p - 1) / 2, p) == 1 => 1,
                _ => -1,
            }
        }

        fn least_nonsquare(p: u64) -> Result<u64, String> {
            (2..p)
                .find(|&candidate| legendre(candidate, p) == -1)
                .ok_or_else(|| "verifier found no canonical nonsquare".to_string())
        }

        fn trace_count(a: u64, b: u64, p: u64) -> usize {
            (1_i64
                + (0..p)
                    .map(|x| {
                        let rhs = residue(
                            i128::from(x).pow(3)
                                + i128::from(a) * i128::from(x).pow(2)
                                + i128::from(b) * i128::from(x),
                            p,
                        );
                        1 + legendre(rhs, p)
                    })
                    .sum::<i64>()) as usize
        }

        fn psi_four_count(a: u64, b: u64, p: u64) -> usize {
            let mut total = 1_usize;
            for x in 0..p {
                let rhs = residue(
                    i128::from(x).pow(3)
                        + i128::from(a) * i128::from(x).pow(2)
                        + i128::from(b) * i128::from(x),
                    p,
                );
                total += usize::from(rhs == 0);
                let quotient = residue(
                    2 * i128::from(x).pow(6)
                        + 4 * i128::from(a) * i128::from(x).pow(5)
                        + 10 * i128::from(b) * i128::from(x).pow(4)
                        - 10 * i128::from(b).pow(2) * i128::from(x).pow(2)
                        - 4 * i128::from(a) * i128::from(b).pow(2) * i128::from(x)
                        - 2 * i128::from(b).pow(3),
                    p,
                );
                total += 2 * usize::from(quotient == 0 && legendre(rhs, p) == 1);
            }
            total
        }

        impl QuadField {
            fn new(p: u64) -> Result<Self, String> {
                let modulus = first_irreducible(p, 2)?;
                let mut field = Self {
                    p,
                    m0: modulus[0],
                    m1: modulus[1],
                    root_counts: vec![0; (p * p) as usize],
                };
                for index in 0..p * p {
                    let square = field.mul(field.from_index(index), field.from_index(index));
                    let square_index = field.to_index(square);
                    field.root_counts[square_index] = field.root_counts[square_index]
                        .checked_add(1)
                        .ok_or("quadratic root-count overflow")?;
                }
                if field
                    .root_counts
                    .iter()
                    .map(|&count| usize::from(count))
                    .sum::<usize>()
                    != (p * p) as usize
                {
                    return Err("quadratic square-root table control failed".to_string());
                }
                Ok(field)
            }

            fn from_index(&self, index: u64) -> Q {
                Q(index % self.p, index / self.p)
            }

            fn to_index(&self, value: Q) -> usize {
                (value.0 + self.p * value.1) as usize
            }

            fn base(&self, value: u64) -> Q {
                Q(value % self.p, 0)
            }

            fn add(&self, left: Q, right: Q) -> Q {
                Q((left.0 + right.0) % self.p, (left.1 + right.1) % self.p)
            }

            fn neg(&self, value: Q) -> Q {
                Q(
                    if value.0 == 0 { 0 } else { self.p - value.0 },
                    if value.1 == 0 { 0 } else { self.p - value.1 },
                )
            }

            fn sub(&self, left: Q, right: Q) -> Q {
                self.add(left, self.neg(right))
            }

            fn mul(&self, left: Q, right: Q) -> Q {
                let constant = residue(
                    i128::from(left.0) * i128::from(right.0)
                        - i128::from(self.m0) * i128::from(left.1) * i128::from(right.1),
                    self.p,
                );
                let linear = residue(
                    i128::from(left.0) * i128::from(right.1)
                        + i128::from(left.1) * i128::from(right.0)
                        - i128::from(self.m1) * i128::from(left.1) * i128::from(right.1),
                    self.p,
                );
                Q(constant, linear)
            }

            fn square(&self, value: Q) -> Q {
                self.mul(value, value)
            }

            fn pow(&self, mut base: Q, mut exponent: u64) -> Q {
                let mut result = self.base(1);
                while exponent != 0 {
                    if exponent & 1 == 1 {
                        result = self.mul(result, base);
                    }
                    exponent >>= 1;
                    if exponent != 0 {
                        base = self.square(base);
                    }
                }
                result
            }

            fn square_root(&self, value: Q) -> Option<Q> {
                (0..self.p * self.p)
                    .map(|index| self.from_index(index))
                    .find(|&candidate| self.square(candidate) == value)
            }

            fn fiber_points(&self, a: u64, b: u64) -> usize {
                let a = self.base(a);
                let b = self.base(b);
                let four = self.base(4);
                let mut count = 0_usize;
                for index in 0..self.p * self.p {
                    let x = self.from_index(index);
                    let x2 = self.square(x);
                    let rhs = self.mul(x, self.add(self.add(x2, self.mul(a, x)), b));
                    let x2_minus_b = self.sub(x2, b);
                    let numerator = self.square(x2_minus_b);
                    let denominator = self.mul(four, rhs);
                    let h = self.sub(
                        self.square(numerator),
                        self.mul(b, self.square(denominator)),
                    );
                    if h == Q::default() {
                        count += usize::from(self.root_counts[self.to_index(rhs)]);
                    }
                }
                count
            }
        }

        fn parse_usize(value: &str, name: &str) -> Result<usize, String> {
            value
                .parse()
                .map_err(|_| format!("invalid {name}: {value}"))
        }

        fn parse_u64(value: &str, name: &str) -> Result<u64, String> {
            value
                .parse()
                .map_err(|_| format!("invalid {name}: {value}"))
        }

        fn parse_i64(value: &str, name: &str) -> Result<i64, String> {
            value
                .parse()
                .map_err(|_| format!("invalid {name}: {value}"))
        }

        fn read_ledger(path: &Path) -> Result<Vec<LedgerRow>, String> {
            let text = fs::read_to_string(path).map_err(|error| error.to_string())?;
            let mut lines = text.lines();
            if lines.next() != Some("schema=h116-twist-anti-fixed-model-ledger/v1") {
                return Err("ledger schema mismatch".to_string());
            }
            if lines.next() != Some("slug\tscalar\tfeature\tp\ta\tb\ttrace\tpoints\te2\te4\thalves\tquarters\tchildren\tall_quadratic\td\ttwist_a\ttwist_b\ttwist_trace\ttwist_points\ttwist_e2\ttwist_e4\ttwist_sign_checks\tcandidate_class\tpredecessor_class\tfirst_pair_class") {
                return Err("ledger header mismatch".to_string());
            }
            let mut rows = Vec::new();
            for line in lines {
                let fields: Vec<&str> = line.split('\t').collect();
                if fields.len() != 25 {
                    return Err(format!("ledger row has {} fields", fields.len()));
                }
                let children = if fields[12].is_empty() {
                    Vec::new()
                } else {
                    fields[12]
                        .split(',')
                        .map(|value| parse_usize(value, "child count"))
                        .collect::<Result<Vec<_>, _>>()?
                };
                rows.push(LedgerRow {
                    slug: fields[0].to_string(),
                    scalar: parse_u64(fields[1], "scalar")?,
                    feature: parse_usize(fields[2], "feature")?,
                    p: parse_u64(fields[3], "prime")?,
                    a: parse_u64(fields[4], "a")?,
                    b: parse_u64(fields[5], "b")?,
                    trace: parse_i64(fields[6], "trace")?,
                    points: parse_usize(fields[7], "points")?,
                    e2: parse_usize(fields[8], "e2")?,
                    e4: parse_usize(fields[9], "e4")?,
                    halves: parse_usize(fields[10], "halves")?,
                    quarters: parse_usize(fields[11], "quarters")?,
                    children,
                    all_quadratic: fields[13] == "1",
                    d: parse_u64(fields[14], "nonsquare")?,
                    twist_a: parse_u64(fields[15], "twist a")?,
                    twist_b: parse_u64(fields[16], "twist b")?,
                    twist_trace: parse_i64(fields[17], "twist trace")?,
                    twist_points: parse_usize(fields[18], "twist points")?,
                    twist_e2: parse_usize(fields[19], "twist e2")?,
                    twist_e4: parse_usize(fields[20], "twist e4")?,
                    twist_sign_checks: parse_usize(fields[21], "twist sign checks")?,
                    candidate_class: fields[22].parse().map_err(|_| "invalid candidate class")?,
                    predecessor_class: fields[23]
                        .parse()
                        .map_err(|_| "invalid predecessor class")?,
                    first_pair_class: fields[24].parse().map_err(|_| "invalid first class")?,
                });
            }
            Ok(rows)
        }

        fn recompute_base(
            row: &LedgerRow,
        ) -> Result<
            (
                usize,
                i64,
                usize,
                usize,
                Vec<VPoint>,
                Vec<VPoint>,
                Vec<usize>,
            ),
            String,
        > {
            if row.b == 0 || residue(i128::from(row.a).pow(2) - 4 * i128::from(row.b), row.p) == 0 {
                return Err("ledger contains singular model".to_string());
            }
            let points = base_points(row.a, row.b, row.p);
            let target = VPoint::Affine(0, 0);
            let mut e2 = 0_usize;
            let mut e4 = 0_usize;
            let mut halves = Vec::new();
            let mut quarters = Vec::new();
            for &point in &points {
                let doubled = times(2, point, row.a, row.b, row.p)?;
                let quadrupled = times(2, doubled, row.a, row.b, row.p)?;
                e2 += usize::from(doubled == VPoint::Infinity);
                e4 += usize::from(quadrupled == VPoint::Infinity);
                if doubled == target {
                    halves.push(point);
                }
                if quadrupled == target {
                    quarters.push(point);
                }
            }
            let mut children = Vec::new();
            for &parent in &halves {
                let mut count = 0_usize;
                for &point in &points {
                    count += usize::from(times(2, point, row.a, row.b, row.p)? == parent);
                }
                children.push(count);
            }
            children.sort_unstable();
            if trace_count(row.a, row.b, row.p) != points.len() {
                return Err("verifier character-sum point-count mismatch".to_string());
            }
            if psi_four_count(row.a, row.b, row.p) != e4 {
                return Err("verifier division-polynomial E[4] mismatch".to_string());
            }
            let trace = row.p as i64 + 1 - points.len() as i64;
            Ok((points.len(), trace, e2, e4, halves, quarters, children))
        }

        fn twist_sign_check(
            field: &QuadField,
            row: &LedgerRow,
            point: VPoint,
            s: Q,
        ) -> Result<bool, String> {
            if point == VPoint::Infinity {
                return Ok(true);
            }
            let VPoint::Affine(twist_x, twist_y) = point else {
                unreachable!();
            };
            let inverse_d = pow_mod_u64(row.d, row.p - 2, row.p);
            let qx = field.base(mul_mod_u64(twist_x, inverse_d, row.p));
            let denominator = field.mul(field.base(row.d), s);
            let inverse_denominator = field.pow(
                denominator,
                row.p
                    .checked_mul(row.p)
                    .and_then(|order| order.checked_sub(2))
                    .ok_or("quadratic inverse exponent overflow")?,
            );
            let qy = field.mul(field.base(twist_y), inverse_denominator);
            let qx2 = field.square(qx);
            let rhs = field.mul(
                qx,
                field.add(
                    field.add(qx2, field.mul(field.base(row.a), qx)),
                    field.base(row.b),
                ),
            );
            let forward_x = field.mul(field.base(row.d), qx);
            let forward_y = field.mul(field.mul(field.base(row.d), s), qy);
            Ok(field.square(qy) == rhs
                && field.pow(qx, row.p) == qx
                && field.pow(qy, row.p) == field.neg(qy)
                && forward_x == field.base(twist_x)
                && forward_y == field.base(twist_y))
        }

        fn recompute_twist(
            row: &LedgerRow,
            field: &QuadField,
        ) -> Result<(usize, i64, usize, usize, usize), String> {
            let d = least_nonsquare(row.p)?;
            let twist_a = mul_mod_u64(d, row.a, row.p);
            let twist_b = mul_mod_u64(mul_mod_u64(d, d, row.p), row.b, row.p);
            if (row.d, row.twist_a, row.twist_b) != (d, twist_a, twist_b) {
                return Err("verifier canonical twist coefficients mismatch".to_string());
            }
            let points = base_points(twist_a, twist_b, row.p);
            let s = field
                .square_root(field.base(row.d))
                .ok_or("verifier could not construct twist square root")?;
            if field.pow(s, row.p) != field.neg(s) {
                return Err("canonical nonsquare does not have Frobenius sign -1".to_string());
            }
            let mut e2 = 0_usize;
            let mut e4 = 0_usize;
            let mut sign_checks = 0_usize;
            for &point in &points {
                let doubled = times(2, point, twist_a, twist_b, row.p)?;
                let quadrupled = times(2, doubled, twist_a, twist_b, row.p)?;
                e2 += usize::from(doubled == VPoint::Infinity);
                if quadrupled == VPoint::Infinity {
                    e4 += 1;
                    sign_checks += usize::from(twist_sign_check(field, row, point, s)?);
                }
            }
            if trace_count(twist_a, twist_b, row.p) != points.len()
                || psi_four_count(twist_a, twist_b, row.p) != e4
            {
                return Err("verifier twist point/E[4] controls mismatch".to_string());
            }
            let trace = row.p as i64 + 1 - points.len() as i64;
            if row.points + points.len() != 2 * (row.p as usize + 1)
                || row.trace + trace != 0
                || row.e2 != e2
                || sign_checks != e4
            {
                return Err("verifier twist trace/torsion/sign relation failed".to_string());
            }
            Ok((points.len(), trace, e2, e4, sign_checks))
        }

        fn class_from_row(row: &LedgerRow, all_quadratic: bool) -> Result<(u8, u8, u8), String> {
            let candidate_signature =
                all_quadratic && row.halves == 0 && row.quarters == 0 && row.children.is_empty();
            let candidate = if candidate_signature && row.p % 4 == 1 && row.trace.rem_euclid(4) == 2
            {
                if row.e2 != 4 || row.e4 != 4 {
                    return Err("candidate lacks frozen ordinary E[2]/E[4]".to_string());
                }
                match row.twist_e4 {
                    8 => 28,
                    16 => 32,
                    count => return Err(format!("unexpected candidate twist E[4] count {count}")),
                }
            } else {
                0
            };
            let predecessor_signature = all_quadratic
                && row.halves == 4
                && row.quarters == 0
                && row.children == [0, 0, 0, 0];
            let predecessor =
                if predecessor_signature && row.p % 4 == 1 && row.trace.rem_euclid(4) == 2 {
                    if row.e2 != 4 {
                        return Err("predecessor lacks full E[2]".to_string());
                    }
                    match row.e4 {
                        16 => 16,
                        8 => 25,
                        count => return Err(format!("unexpected predecessor E[4] count {count}")),
                    }
                } else {
                    0
                };
            let first_signature = all_quadratic
                && row.halves == 4
                && row.quarters == 8
                && row.children == [0, 0, 4, 4]
                && row.e4 == 8;
            let first = if first_signature {
                match (row.p % 4, row.trace.rem_euclid(4)) {
                    (3, 0) => 17,
                    (1, 2) => 22,
                    pair => return Err(format!("first-pair invariant mismatch {pair:?}")),
                }
            } else {
                0
            };
            Ok((candidate, predecessor, first))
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

        fn prediction(target: &Target, feature: usize, polarity: u8, control: bool) -> Option<u8> {
            let bit = target.bits[feature];
            if bit < 0 {
                None
            } else if control {
                Some(polarity)
            } else {
                Some((bit as u8) ^ polarity)
            }
        }

        fn score(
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

        fn select(targets: &[Target], labels: &[u8], control: bool) -> Rule {
            let mut rules = Vec::new();
            for feature in 0..FEATURES {
                for polarity in 0..=1 {
                    rules.push(score(targets, labels, feature, polarity, control));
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
                .expect("sixteen verifier rules")
        }

        fn targets_template() -> (
            Vec<Target>,
            BTreeMap<(String, u64), usize>,
            BTreeMap<String, Vec<usize>>,
        ) {
            let mut targets = Vec::new();
            let mut lookup = BTreeMap::new();
            let mut curves = BTreeMap::<String, Vec<usize>>::new();
            for spec in CURVES {
                for scalar in 1..spec.order {
                    let index = targets.len();
                    targets.push(Target {
                        slug: spec.slug.to_string(),
                        parity: (scalar % 2) as u8,
                        bits: [-1; FEATURES],
                    });
                    lookup.insert((spec.slug.to_string(), scalar), index);
                    curves.entry(spec.slug.to_string()).or_default().push(index);
                }
            }
            (targets, lookup, curves)
        }

        fn finite_fixture() -> Result<(), String> {
            let matrices = [
                ([[1_u8, 2], [2, 1]], 8_usize),
                ([[3_u8, 0], [0, 3]], 16_usize),
            ];
            for (matrix, expected) in matrices {
                let mut anti_fixed = 0_usize;
                for x in 0..4_u8 {
                    for y in 0..4_u8 {
                        let image = [
                            (matrix[0][0] * x + matrix[0][1] * y) % 4,
                            (matrix[1][0] * x + matrix[1][1] * y) % 4,
                        ];
                        anti_fixed += usize::from(image == [(4 - x) % 4, (4 - y) % 4]);
                    }
                }
                if anti_fixed != expected {
                    return Err("verifier anti-fixed-subgroup fixture failed".to_string());
                }
            }
            Ok(())
        }

        pub fn selftest() -> Result<(), String> {
            finite_fixture()?;
            if expected_models()?.len() != EXPECTED_MODELS {
                return Err("verifier expected-model fixture failed".to_string());
            }
            let field = QuadField::new(5)?;
            if field
                .root_counts
                .iter()
                .map(|&count| usize::from(count))
                .sum::<usize>()
                != 25
            {
                return Err("verifier quadratic-field fixture failed".to_string());
            }
            for p in [5_u64, 7, 11, 13] {
                for a in 0..p {
                    for b in 1..p {
                        if residue(i128::from(a).pow(2) - 4 * i128::from(b), p) == 0 {
                            continue;
                        }
                        let points = base_points(a, b, p);
                        let direct = points
                            .iter()
                            .filter(|&&point| times(4, point, a, b, p) == Ok(VPoint::Infinity))
                            .count();
                        if trace_count(a, b, p) != points.len() || psi_four_count(a, b, p) != direct
                        {
                            return Err(
                                "verifier small point-count/E[4] cross-check failed".to_string()
                            );
                        }
                    }
                }
            }
            println!(
                "h116 twist anti-fixed verifier selftest: pass models={EXPECTED_MODELS} direct-fp2 anti-fixed=8,16"
            );
            Ok(())
        }

        pub fn verify(result_path: &Path, ledger_path: &Path) -> Result<(), String> {
            let rows = read_ledger(ledger_path)?;
            if rows.len() != EXPECTED_MODELS {
                return Err(format!(
                    "ledger model count {} != {EXPECTED_MODELS}",
                    rows.len()
                ));
            }
            let (mut targets, lookup, curve_rows) = targets_template();
            if targets.len() != TARGETS {
                return Err("verifier target census failed".to_string());
            }
            let mut expected = expected_models()?;
            let mut quadratic_fields = BTreeMap::<u64, QuadField>::new();
            let mut fiber_cache = BTreeMap::<(u64, u64, u64), bool>::new();
            let mut point_enumerations = 0_usize;
            let mut twist_point_enumerations = 0_usize;
            let mut twist_sign_checks = 0_usize;
            let mut class28_count = 0_usize;
            let mut class32_count = 0_usize;
            let mut class16_count = 0_usize;
            let mut class25_count = 0_usize;
            let mut class17_count = 0_usize;
            let mut class22_count = 0_usize;

            for row in &rows {
                if row.feature >= FEATURES {
                    return Err("invalid ledger feature".to_string());
                }
                let key = (row.slug.clone(), row.scalar, row.feature);
                let model = expected
                    .remove(&key)
                    .ok_or("duplicate or unexpected ledger coordinate")?;
                if model != (row.p, row.a, row.b) {
                    return Err(format!(
                        "marked-model reconstruction mismatch {}:{}:{}",
                        row.slug, row.scalar, row.feature
                    ));
                }
                let (points, trace, e2, e4, halves, quarters, children) = recompute_base(row)?;
                if (
                    points,
                    trace,
                    e2,
                    e4,
                    halves.len(),
                    quarters.len(),
                    children.clone(),
                ) != (
                    row.points,
                    row.trace,
                    row.e2,
                    row.e4,
                    row.halves,
                    row.quarters,
                    row.children.clone(),
                ) {
                    return Err(format!(
                        "base recomputation mismatch {}:{}:{}",
                        row.slug, row.scalar, row.feature
                    ));
                }
                point_enumerations += points;
                if !quadratic_fields.contains_key(&row.p) {
                    quadratic_fields.insert(row.p, QuadField::new(row.p)?);
                }
                let twist = recompute_twist(
                    row,
                    quadratic_fields
                        .get(&row.p)
                        .ok_or("missing twist quadratic field")?,
                )?;
                if twist
                    != (
                        row.twist_points,
                        row.twist_trace,
                        row.twist_e2,
                        row.twist_e4,
                        row.twist_sign_checks,
                    )
                {
                    return Err(format!(
                        "twist recomputation mismatch {}:{}:{}",
                        row.slug, row.scalar, row.feature
                    ));
                }
                twist_point_enumerations += row.twist_points;
                twist_sign_checks += row.twist_sign_checks;
                let candidate_prefilter = row.halves == 0
                    && row.quarters == 0
                    && row.children.is_empty()
                    && row.p % 4 == 1
                    && row.trace.rem_euclid(4) == 2
                    && row.e2 == 4
                    && row.e4 == 4
                    && matches!(row.twist_e4, 8 | 16);
                let predecessor_prefilter = row.halves == 4
                    && row.quarters == 0
                    && row.children == [0, 0, 0, 0]
                    && row.p % 4 == 1
                    && row.trace.rem_euclid(4) == 2
                    && row.e2 == 4
                    && matches!(row.e4, 8 | 16);
                let first_prefilter = row.halves == 4
                    && row.quarters == 8
                    && row.children == [0, 0, 4, 4]
                    && row.e4 == 8;
                let all_quadratic = if row.all_quadratic
                    || candidate_prefilter
                    || predecessor_prefilter
                    || first_prefilter
                {
                    let cache_key = (row.p, row.a, row.b);
                    if !fiber_cache.contains_key(&cache_key) {
                        let value = quadratic_fields
                            .get(&row.p)
                            .ok_or("missing quadratic field")?
                            .fiber_points(row.a, row.b)
                            == 16;
                        fiber_cache.insert(cache_key, value);
                    }
                    *fiber_cache
                        .get(&cache_key)
                        .ok_or("missing fiber cache entry")?
                } else {
                    false
                };
                if all_quadratic != row.all_quadratic {
                    return Err(format!(
                        "direct Fp2 mismatch {}:{}:{}",
                        row.slug, row.scalar, row.feature
                    ));
                }
                let (candidate, predecessor, first) = class_from_row(row, all_quadratic)?;
                if candidate != row.candidate_class
                    || predecessor != row.predecessor_class
                    || first != row.first_pair_class
                {
                    return Err(format!(
                        "class mismatch {}:{}:{}",
                        row.slug, row.scalar, row.feature
                    ));
                }
                let target_index = *lookup
                    .get(&(row.slug.clone(), row.scalar))
                    .ok_or("ledger target outside cohort")?;
                if candidate != 0 {
                    targets[target_index].bits[row.feature] = if candidate == 28 { 0 } else { 1 };
                    class28_count += usize::from(candidate == 28);
                    class32_count += usize::from(candidate == 32);
                }
                class16_count += usize::from(predecessor == 16);
                class25_count += usize::from(predecessor == 25);
                class17_count += usize::from(first == 17);
                class22_count += usize::from(first == 22);
            }
            if !expected.is_empty() {
                return Err(format!(
                    "ledger omitted {} reconstructed models",
                    expected.len()
                ));
            }

            let labels: Vec<u8> = targets.iter().map(|target| target.parity).collect();
            let selected = select(&targets, &labels, false);
            let control = select(&targets, &labels, true);
            let exact_rules = (0..FEATURES)
                .flat_map(|feature| (0..=1).map(move |polarity| (feature, polarity)))
                .filter(|&(feature, polarity)| {
                    let rule = score(&targets, &labels, feature, polarity, false);
                    rule.coverage == TARGETS && rule.matches == TARGETS
                })
                .count();
            let covered_exact_rules = (0..FEATURES)
                .flat_map(|feature| (0..=1).map(move |polarity| (feature, polarity)))
                .filter(|&(feature, polarity)| {
                    let rule = score(&targets, &labels, feature, polarity, false);
                    rule.coverage > 0 && rule.matches == rule.coverage
                })
                .count();
            let mut candidate_exceedances = 0_usize;
            let mut control_exceedances = 0_usize;
            for replicate in 0..REPLICATES {
                let mut shuffled = vec![0_u8; TARGETS];
                for (slug, indices) in &curve_rows {
                    let mut values: Vec<u8> = indices.iter().map(|&index| labels[index]).collect();
                    let mut state = 0x116_005_u64
                        ^ (replicate as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15)
                        ^ slug.bytes().map(u64::from).sum::<u64>();
                    shuffle(&mut values, &mut state);
                    for (&index, value) in indices.iter().zip(values) {
                        shuffled[index] = value;
                    }
                }
                candidate_exceedances += usize::from(
                    compare_ratio(
                        select(&targets, &shuffled, false).statistic,
                        selected.statistic,
                    ) != Ordering::Less,
                );
                control_exceedances += usize::from(
                    compare_ratio(
                        select(&targets, &shuffled, true).statistic,
                        control.statistic,
                    ) != Ordering::Less,
                );
            }
            let mut feature_rows = Vec::new();
            for feature in 0..FEATURES {
                let rule0 = score(&targets, &labels, feature, 0, false);
                let rule1 = score(&targets, &labels, feature, 1, false);
                feature_rows.push(format!(
                    "{{\"feature\":{feature},\"coverage\":{},\"matches_p0\":{},\"matches_p1\":{}}}",
                    rule0.coverage, rule0.matches, rule1.matches
                ));
            }
            let mut per_curve = Vec::new();
            for (slug, indices) in &curve_rows {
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
            let expected = format!(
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
                rows.len(),
                point_enumerations,
                twist_point_enumerations,
                rows.len(),
                rows.len(),
                rows.len(),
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
            let actual = fs::read_to_string(result_path).map_err(|error| error.to_string())?;
            if actual != expected {
                return Err(
                    "complete result JSON differs from independent recomputation".to_string(),
                );
            }
            println!(
                "h116 twist anti-fixed independent verifier: pass rows={}",
                rows.len()
            );
            Ok(())
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--selftest" => frozen::twist_anti_fixed_verify::selftest(),
        [_, flag, result, ledger] if flag == "--verify" => frozen::twist_anti_fixed_verify::verify(
            std::path::Path::new(result),
            std::path::Path::new(ledger),
        ),
        _ => Err("usage: h116_twist_anti_fixed_finite_field_verify --selftest | --verify RESULT.json LEDGER.tsv".to_string()),
    };
    if let Err(error) = result {
        eprintln!("h116 twist anti-fixed verifier error: {error}");
        std::process::exit(1);
    }
}
