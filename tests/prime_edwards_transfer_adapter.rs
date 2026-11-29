//! Independent finite-field controls for the total projective Edwards adapter.
//!
//! The reference arithmetic in this file is deliberately word-sized and does
//! not call the production field, curve, or conversion helpers.  Exhaustive
//! checks over `p = 5, 7, 11` are implementation evidence; they are not a
//! proof of the global correspondence or evidence of cryptanalytic advantage.

use crypto_lib::prime_hyperelliptic::{
    PrimeEdwardsAdapterError, PrimeEdwardsAdapterP, PrimeEdwardsModelP,
    PrimeEdwardsProjectivePointP, PrimeMontgomeryAdapterError, PrimeMontgomeryPointP,
};
use num_bigint::BigUint;
use num_traits::ToPrimitive;
use std::collections::BTreeSet;

fn n(value: u64) -> BigUint {
    BigUint::from(value)
}

fn add(left: u64, right: u64, p: u64) -> u64 {
    ((left as u128 + right as u128) % p as u128) as u64
}

fn sub(left: u64, right: u64, p: u64) -> u64 {
    ((left as u128 + p as u128 - (right % p) as u128) % p as u128) as u64
}

fn neg(value: u64, p: u64) -> u64 {
    sub(0, value, p)
}

fn mul(left: u64, right: u64, p: u64) -> u64 {
    ((left as u128 * right as u128) % p as u128) as u64
}

fn square(value: u64, p: u64) -> u64 {
    mul(value, value, p)
}

fn pow(mut base: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul(result, base, p);
        }
        base = square(base, p);
        exponent >>= 1;
    }
    result
}

fn inv(value: u64, p: u64) -> u64 {
    assert_ne!(value, 0, "reference inverse of zero");
    (1..p)
        .find(|candidate| mul(value, *candidate, p) == 1)
        .expect("nonzero element of a small prime field is invertible")
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum RefModel {
    Twisted { a: u64, d: u64 },
    Scaled { c: u64, d: u64 },
}

#[derive(Clone, Copy, Debug)]
struct RefParameters {
    c: u64,
    a0: u64,
    d0: u64,
    montgomery_a: u64,
    montgomery_b: u64,
}

impl RefModel {
    fn production(self) -> PrimeEdwardsModelP {
        match self {
            Self::Twisted { a, d } => PrimeEdwardsModelP::Twisted { a: n(a), d: n(d) },
            Self::Scaled { c, d } => PrimeEdwardsModelP::Scaled { c: n(c), d: n(d) },
        }
    }

    fn parameters(self, p: u64) -> RefParameters {
        let (c, a0, d0) = match self {
            Self::Twisted { a, d } => (1, a, d),
            Self::Scaled { c, d } => (c, 1, mul(d, pow(c, 4, p), p)),
        };
        let denominator_inverse = inv(sub(a0, d0, p), p);
        RefParameters {
            c,
            a0,
            d0,
            montgomery_a: mul(mul(2, add(a0, d0, p), p), denominator_inverse, p),
            montgomery_b: mul(4 % p, denominator_inverse, p),
        }
    }
}

type RefP3 = [u64; 4];
type RefMontgomery = Option<(u64, u64)>;

fn production_point(point: RefP3) -> PrimeEdwardsProjectivePointP {
    PrimeEdwardsProjectivePointP {
        x: n(point[0]),
        y: n(point[1]),
        z: n(point[2]),
        t: n(point[3]),
    }
}

fn reference_point(point: &PrimeEdwardsProjectivePointP) -> RefP3 {
    [
        point.x.to_u64().unwrap(),
        point.y.to_u64().unwrap(),
        point.z.to_u64().unwrap(),
        point.t.to_u64().unwrap(),
    ]
}

fn production_montgomery(point: RefMontgomery) -> PrimeMontgomeryPointP {
    match point {
        None => PrimeMontgomeryPointP::Infinity,
        Some((x, y)) => PrimeMontgomeryPointP::Affine { x: n(x), y: n(y) },
    }
}

fn reference_montgomery(point: &PrimeMontgomeryPointP) -> RefMontgomery {
    match point {
        PrimeMontgomeryPointP::Infinity => None,
        PrimeMontgomeryPointP::Affine { x, y } => Some((x.to_u64().unwrap(), y.to_u64().unwrap())),
    }
}

fn canonicalize(point: RefP3, p: u64) -> RefP3 {
    let scale = if point[2] != 0 {
        inv(point[2], p)
    } else if point[0] != 0 {
        inv(point[0], p)
    } else {
        assert_ne!(point[1], 0, "all-zero P3 tuple");
        inv(point[1], p)
    };
    [
        mul(point[0], scale, p),
        mul(point[1], scale, p),
        mul(point[2], scale, p),
        mul(point[3], scale, p),
    ]
}

fn projectively_equal(left: RefP3, right: RefP3, p: u64) -> bool {
    (0..4).all(|i| (i + 1..4).all(|j| mul(left[i], right[j], p) == mul(left[j], right[i], p)))
}

fn on_edwards(point: RefP3, model: RefModel, p: u64) -> bool {
    if point == [0; 4] || point.iter().any(|coordinate| *coordinate >= p) {
        return false;
    }
    let [x, y, z, t] = point;
    if mul(x, y, p) != mul(z, t, p) {
        return false;
    }
    match model {
        RefModel::Twisted { a, d } => {
            add(mul(a, square(x, p), p), square(y, p), p)
                == add(square(z, p), mul(d, square(t, p), p), p)
        }
        RefModel::Scaled { c, d } => {
            add(square(x, p), square(y, p), p)
                == mul(
                    square(c, p),
                    add(square(z, p), mul(d, square(t, p), p), p),
                    p,
                )
        }
    }
}

fn enumerate_edwards(model: RefModel, p: u64) -> Vec<RefP3> {
    let mut points = BTreeSet::new();
    for x in 0..p {
        for y in 0..p {
            for t in 0..p {
                let point = [x, y, 1, t];
                if on_edwards(point, model, p) {
                    points.insert(point);
                }
            }
        }
    }
    for y in 0..p {
        for t in 0..p {
            let point = [1, y, 0, t];
            if on_edwards(point, model, p) {
                points.insert(point);
            }
        }
    }
    for t in 0..p {
        let point = [0, 1, 0, t];
        if on_edwards(point, model, p) {
            points.insert(point);
        }
    }
    points.into_iter().collect()
}

fn montgomery_rhs(x: u64, a: u64, p: u64) -> u64 {
    add(
        add(mul(square(x, p), x, p), mul(a, square(x, p), p), p),
        x,
        p,
    )
}

fn on_montgomery(point: RefMontgomery, parameters: RefParameters, p: u64) -> bool {
    match point {
        None => true,
        Some((x, y)) => {
            mul(parameters.montgomery_b, square(y, p), p)
                == montgomery_rhs(x, parameters.montgomery_a, p)
        }
    }
}

fn enumerate_montgomery(parameters: RefParameters, p: u64) -> Vec<RefMontgomery> {
    let mut points = vec![None];
    for x in 0..p {
        for y in 0..p {
            let point = Some((x, y));
            if on_montgomery(point, parameters, p) {
                points.push(point);
            }
        }
    }
    points
}

fn montgomery_from_projective(point: [u64; 3], p: u64) -> RefMontgomery {
    let [u, w, v] = point;
    assert_ne!(point, [0; 3], "reference map produced the zero triple");
    if v == 0 {
        assert_eq!(u, 0, "a smooth Montgomery infinity has U=0");
        assert_ne!(w, 0, "a smooth Montgomery infinity has W!=0");
        None
    } else {
        let inverse_v = inv(v, p);
        Some((mul(u, inverse_v, p), mul(w, inverse_v, p)))
    }
}

fn edwards_to_montgomery(point: RefP3, model: RefModel, p: u64) -> RefMontgomery {
    assert!(on_edwards(point, model, p));
    let parameters = model.parameters(p);
    let [x, y, z, t] = point;
    let c = parameters.c;
    let triple = if z == 0 && x == 0 {
        [neg(t, p), neg(mul(c, y, p), p), t]
    } else if z == 0 && y == 0 {
        [add(mul(c, x, p), t, p), 0, sub(mul(c, x, p), t, p)]
    } else if x == 0 && y == neg(mul(c, z, p), p) {
        [0, 0, 1]
    } else {
        [
            mul(x, add(mul(c, z, p), y, p), p),
            mul(mul(c, z, p), add(mul(c, z, p), y, p), p),
            mul(x, sub(mul(c, z, p), y, p), p),
        ]
    };
    let image = montgomery_from_projective(triple, p);
    assert!(on_montgomery(image, parameters, p));
    image
}

fn montgomery_to_edwards(point: RefMontgomery, model: RefModel, p: u64) -> RefP3 {
    let parameters = model.parameters(p);
    assert!(on_montgomery(point, parameters, p));
    let c = parameters.c;
    let point = match point {
        None => [0, c, 1, 0],
        Some((0, 0)) => [0, neg(c, p), 1, 0],
        Some((u, w)) => {
            let u_plus_one = add(u, 1, p);
            let u_minus_one = sub(u, 1, p);
            [
                mul(mul(c, u, p), u_plus_one, p),
                mul(mul(c, w, p), u_minus_one, p),
                mul(w, u_plus_one, p),
                mul(mul(square(c, p), u, p), u_minus_one, p),
            ]
        }
    };
    assert!(on_edwards(point, model, p));
    canonicalize(point, p)
}

fn montgomery_neg(point: RefMontgomery, p: u64) -> RefMontgomery {
    point.map(|(x, y)| (x, neg(y, p)))
}

fn montgomery_add(
    left: RefMontgomery,
    right: RefMontgomery,
    parameters: RefParameters,
    p: u64,
) -> RefMontgomery {
    let (x1, y1) = match left {
        Some(point) => point,
        None => return right,
    };
    let (x2, y2) = match right {
        Some(point) => point,
        None => return left,
    };
    if x1 == x2 && add(y1, y2, p) == 0 {
        return None;
    }
    let slope = if x1 == x2 {
        let numerator = add(
            add(
                mul(3 % p, square(x1, p), p),
                mul(2 % p, mul(parameters.montgomery_a, x1, p), p),
                p,
            ),
            1,
            p,
        );
        mul(
            numerator,
            inv(mul(2 % p, mul(parameters.montgomery_b, y1, p), p), p),
            p,
        )
    } else {
        mul(sub(y2, y1, p), inv(sub(x2, x1, p), p), p)
    };
    let x3 = sub(
        sub(
            sub(
                mul(parameters.montgomery_b, square(slope, p), p),
                parameters.montgomery_a,
                p,
            ),
            x1,
            p,
        ),
        x2,
        p,
    );
    let y3 = sub(mul(slope, sub(x1, x3, p), p), y1, p);
    let sum = Some((x3, y3));
    assert!(on_montgomery(sum, parameters, p));
    sum
}

fn montgomery_scalar_mul(
    point: RefMontgomery,
    mut scalar: u64,
    parameters: RefParameters,
    p: u64,
) -> RefMontgomery {
    let mut accumulator = None;
    let mut current = point;
    while scalar != 0 {
        if scalar & 1 == 1 {
            accumulator = montgomery_add(accumulator, current, parameters, p);
        }
        current = montgomery_add(current, current, parameters, p);
        scalar >>= 1;
    }
    accumulator
}

#[derive(Default, Debug, Eq, PartialEq)]
struct Census {
    models: usize,
    twisted_points: usize,
    scaled_points: usize,
    points: usize,
    ordered_pairs: usize,
    affine: usize,
    x_boundary: usize,
    y_boundary: usize,
    forward_infinity: usize,
    forward_two_torsion: usize,
    forward_generic: usize,
    inverse_identity: usize,
    inverse_two_torsion: usize,
    inverse_other_affine: usize,
}

fn models(p: u64) -> Vec<RefModel> {
    let mut models = Vec::new();
    for a in 1..p {
        for d in 1..p {
            if a != d {
                models.push(RefModel::Twisted { a, d });
            }
        }
    }
    for c in 1..p {
        for d in 1..p {
            if mul(d, pow(c, 4, p), p) != 1 {
                models.push(RefModel::Scaled { c, d });
            }
        }
    }
    models
}

#[test]
fn exhaustive_small_models_are_total_projective_group_isomorphisms() {
    let mut census = Census::default();
    for p in [5u64, 7, 11] {
        for model in models(p) {
            census.models += 1;
            let parameters = model.parameters(p);
            let adapter = PrimeEdwardsAdapterP::try_new(n(p), model.production()).unwrap();
            adapter.validate().unwrap();
            assert_eq!(adapter.scale().to_u64().unwrap(), parameters.c);
            assert_eq!(adapter.effective_a().to_u64().unwrap(), parameters.a0);
            assert_eq!(adapter.effective_d().to_u64().unwrap(), parameters.d0);
            assert_eq!(
                adapter
                    .montgomery_adapter()
                    .montgomery_a()
                    .to_u64()
                    .unwrap(),
                parameters.montgomery_a
            );
            assert_eq!(
                adapter
                    .montgomery_adapter()
                    .montgomery_b()
                    .to_u64()
                    .unwrap(),
                parameters.montgomery_b
            );

            let edwards_points = enumerate_edwards(model, p);
            let montgomery_points = enumerate_montgomery(parameters, p);
            assert_eq!(edwards_points.len(), montgomery_points.len());
            census.points += edwards_points.len();
            census.ordered_pairs += edwards_points.len() * edwards_points.len();
            match model {
                RefModel::Twisted { .. } => census.twisted_points += edwards_points.len(),
                RefModel::Scaled { .. } => census.scaled_points += edwards_points.len(),
            }

            let mut images = BTreeSet::new();
            for point in &edwards_points {
                if point[2] != 0 {
                    census.affine += 1;
                    if point[0] == 0 && point[1] == parameters.c {
                        census.inverse_identity += 1;
                    } else if point[0] == 0 && point[1] == neg(parameters.c, p) {
                        census.inverse_two_torsion += 1;
                    } else {
                        census.inverse_other_affine += 1;
                    }
                } else if point[0] == 0 {
                    census.x_boundary += 1;
                } else {
                    assert_eq!(point[1], 0);
                    census.y_boundary += 1;
                }

                let production = production_point(*point);
                adapter.validate_projective(&production).unwrap();
                assert_eq!(
                    reference_point(&adapter.canonicalize_projective(&production).unwrap()),
                    *point
                );
                let expected_image = edwards_to_montgomery(*point, model, p);
                let actual_image = adapter.edwards_to_montgomery(&production).unwrap();
                assert_eq!(reference_montgomery(&actual_image), expected_image);
                images.insert(expected_image);
                let round_trip = adapter.montgomery_to_edwards(&actual_image).unwrap();
                assert!(adapter
                    .projectively_equal(&production, &round_trip)
                    .unwrap());

                // Both public Edwards/short APIs independently enforce their
                // projective reverse composition. Exercise the affine short
                // representation and the homogeneous short representation on
                // every exceptional and ordinary Edwards point.
                let short_image = adapter.edwards_to_short(&production).unwrap();
                let short_round_trip = adapter.short_to_edwards(&short_image).unwrap();
                assert!(adapter
                    .projectively_equal(&production, &short_round_trip)
                    .unwrap());
                let short_projective = adapter.edwards_to_short_projective(&production).unwrap();
                let short_projective_round_trip = adapter
                    .short_projective_to_edwards(&short_projective)
                    .unwrap();
                assert!(adapter
                    .projectively_equal(&production, &short_projective_round_trip)
                    .unwrap());
            }
            assert_eq!(
                images,
                montgomery_points.iter().copied().collect::<BTreeSet<_>>()
            );

            for point in &montgomery_points {
                match point {
                    None => census.forward_infinity += 1,
                    Some((0, 0)) => census.forward_two_torsion += 1,
                    Some(_) => census.forward_generic += 1,
                }
                let expected_image = montgomery_to_edwards(*point, model, p);
                let actual_image = adapter
                    .montgomery_to_edwards(&production_montgomery(*point))
                    .unwrap();
                assert_eq!(
                    reference_point(&adapter.canonicalize_projective(&actual_image).unwrap()),
                    expected_image
                );
                assert_eq!(
                    reference_montgomery(&adapter.edwards_to_montgomery(&actual_image).unwrap()),
                    *point
                );
            }

            for left in &edwards_points {
                for right in &edwards_points {
                    let expected = montgomery_add(
                        edwards_to_montgomery(*left, model, p),
                        edwards_to_montgomery(*right, model, p),
                        parameters,
                        p,
                    );
                    let actual = adapter
                        .checked_target_add(&production_point(*left), &production_point(*right))
                        .unwrap();
                    assert_eq!(
                        reference_point(&adapter.canonicalize_projective(&actual).unwrap()),
                        montgomery_to_edwards(expected, model, p),
                        "p={p}, model={model:?}, left={left:?}, right={right:?}"
                    );
                }

                let expected_negation = montgomery_to_edwards(
                    montgomery_neg(edwards_to_montgomery(*left, model, p), p),
                    model,
                    p,
                );
                let actual_negation = adapter
                    .checked_target_neg(&production_point(*left))
                    .unwrap();
                assert_eq!(
                    reference_point(&adapter.canonicalize_projective(&actual_negation).unwrap()),
                    expected_negation
                );

                for scalar in 0..=2 * edwards_points.len() as u64 {
                    let expected = montgomery_to_edwards(
                        montgomery_scalar_mul(
                            edwards_to_montgomery(*left, model, p),
                            scalar,
                            parameters,
                            p,
                        ),
                        model,
                        p,
                    );
                    let actual = adapter
                        .checked_target_scalar_mul(&production_point(*left), &n(scalar))
                        .unwrap();
                    assert_eq!(
                        reference_point(&adapter.canonicalize_projective(&actual).unwrap()),
                        expected
                    );
                }
            }
        }
    }

    assert_eq!(
        census,
        Census {
            models: 264,
            twisted_points: 1_392,
            scaled_points: 1_400,
            points: 2_792,
            ordered_pairs: 33_120,
            affine: 2_324,
            x_boundary: 244,
            y_boundary: 224,
            forward_infinity: 264,
            forward_two_torsion: 264,
            forward_generic: 2_264,
            inverse_identity: 264,
            inverse_two_torsion: 264,
            inverse_other_affine: 1_796,
        }
    );
}

#[test]
fn all_nonzero_scalar_representatives_canonicalize_and_map_identically() {
    let mut representatives = 0usize;
    for p in [5u64, 7, 11] {
        for model in models(p) {
            let adapter = PrimeEdwardsAdapterP::try_new(n(p), model.production()).unwrap();
            for point in enumerate_edwards(model, p) {
                let canonical_image = adapter
                    .edwards_to_montgomery(&production_point(point))
                    .unwrap();
                for lambda in 1..p {
                    representatives += 1;
                    let scaled = point.map(|coordinate| mul(coordinate, lambda, p));
                    let production = production_point(scaled);
                    adapter.validate_projective(&production).unwrap();
                    assert_eq!(
                        reference_point(&adapter.canonicalize_projective(&production).unwrap()),
                        point
                    );
                    assert_eq!(
                        adapter.edwards_to_montgomery(&production).unwrap(),
                        canonical_image
                    );
                }
            }
        }
    }
    assert_eq!(representatives, 25_088);
}

fn first_tuple(p: u64, mut predicate: impl FnMut(RefP3) -> bool) -> RefP3 {
    for x in 0..p {
        for y in 0..p {
            for z in 0..p {
                for t in 0..p {
                    let point = [x, y, z, t];
                    if point != [0; 4] && predicate(point) {
                        return point;
                    }
                }
            }
        }
    }
    panic!("expected a small-field witness")
}

fn first_quadric(point: RefP3, model: RefModel, p: u64) -> bool {
    let [x, y, z, t] = point;
    match model {
        RefModel::Twisted { a, d } => {
            add(mul(a, square(x, p), p), square(y, p), p)
                == add(square(z, p), mul(d, square(t, p), p), p)
        }
        RefModel::Scaled { c, d } => {
            add(square(x, p), square(y, p), p)
                == mul(
                    square(c, p),
                    add(square(z, p), mul(d, square(t, p), p), p),
                    p,
                )
        }
    }
}

#[test]
fn malformed_models_points_and_model_confusion_fail_closed() {
    let valid_twisted = PrimeEdwardsModelP::Twisted { a: n(1), d: n(2) };
    for p in [2, 3] {
        assert_eq!(
            PrimeEdwardsAdapterP::try_new(n(p), valid_twisted.clone()),
            Err(PrimeEdwardsAdapterError::Montgomery(
                PrimeMontgomeryAdapterError::UnsupportedCharacteristic
            ))
        );
    }
    assert_eq!(
        PrimeEdwardsAdapterP::try_new(n(15), valid_twisted.clone()),
        Err(PrimeEdwardsAdapterError::Montgomery(
            PrimeMontgomeryAdapterError::ModulusNotPrime
        ))
    );
    let unsupported = BigUint::parse_bytes(b"3317044064679887385962123", 10).unwrap();
    assert!(matches!(
        PrimeEdwardsAdapterP::try_new(unsupported, valid_twisted.clone()),
        Err(PrimeEdwardsAdapterError::Montgomery(
            PrimeMontgomeryAdapterError::UnsupportedPrimalityProofRange { .. }
        ))
    ));

    for (model, coefficient) in [
        (PrimeEdwardsModelP::Twisted { a: n(7), d: n(2) }, "a"),
        (PrimeEdwardsModelP::Twisted { a: n(1), d: n(7) }, "d"),
        (PrimeEdwardsModelP::Scaled { c: n(7), d: n(1) }, "c"),
        (PrimeEdwardsModelP::Scaled { c: n(2), d: n(7) }, "d"),
    ] {
        assert_eq!(
            PrimeEdwardsAdapterP::try_new(n(7), model),
            Err(PrimeEdwardsAdapterError::NonCanonicalCoefficient { coefficient })
        );
    }
    for model in [
        PrimeEdwardsModelP::Twisted { a: n(0), d: n(2) },
        PrimeEdwardsModelP::Twisted { a: n(1), d: n(0) },
        PrimeEdwardsModelP::Twisted { a: n(2), d: n(2) },
        PrimeEdwardsModelP::Scaled { c: n(0), d: n(1) },
        PrimeEdwardsModelP::Scaled { c: n(2), d: n(0) },
        // 1 * 2^4 = 2 mod 7, so d=4 makes d*c^4=1.
        PrimeEdwardsModelP::Scaled { c: n(2), d: n(4) },
    ] {
        assert_eq!(
            PrimeEdwardsAdapterP::try_new(n(7), model),
            Err(PrimeEdwardsAdapterError::SingularEdwardsModel)
        );
    }

    let model = RefModel::Twisted { a: 1, d: 2 };
    let adapter = PrimeEdwardsAdapterP::try_new(n(7), model.production()).unwrap();
    assert_eq!(
        adapter.validate_projective(&production_point([0; 4])),
        Err(PrimeEdwardsAdapterError::InvalidProjectivePoint)
    );
    for (index, coordinate) in [(0, "X"), (1, "Y"), (2, "Z"), (3, "T")] {
        let mut point = [0, 1, 1, 0];
        point[index] = 7;
        assert_eq!(
            adapter.validate_projective(&production_point(point)),
            Err(PrimeEdwardsAdapterError::PointCoordinateOutOfRange { coordinate })
        );
    }

    let first_only = first_tuple(7, |point| {
        first_quadric(point, model, 7) && mul(point[0], point[1], 7) != mul(point[2], point[3], 7)
    });
    assert_eq!(
        adapter.validate_projective(&production_point(first_only)),
        Err(PrimeEdwardsAdapterError::PointNotOnEdwardsModel)
    );
    let graph_only = first_tuple(7, |point| {
        mul(point[0], point[1], 7) == mul(point[2], point[3], 7) && !first_quadric(point, model, 7)
    });
    assert_eq!(
        adapter.validate_projective(&production_point(graph_only)),
        Err(PrimeEdwardsAdapterError::PointNotOnEdwardsModel)
    );

    let affine = enumerate_edwards(model, 7)
        .into_iter()
        .find(|point| point[0] != 0 && point[2] == 1)
        .unwrap();
    let mut wrong_t = affine;
    wrong_t[3] = add(wrong_t[3], 1, 7);
    assert_eq!(
        adapter.validate_projective(&production_point(wrong_t)),
        Err(PrimeEdwardsAdapterError::PointNotOnEdwardsModel)
    );

    let scaled =
        PrimeEdwardsAdapterP::try_new(n(7), PrimeEdwardsModelP::Scaled { c: n(2), d: n(1) })
            .unwrap();
    assert_eq!(
        scaled.validate_projective(&production_point([0, 1, 1, 0])),
        Err(PrimeEdwardsAdapterError::PointNotOnEdwardsModel)
    );

    let x_boundary = enumerate_edwards(model, 7)
        .into_iter()
        .find(|point| point[2] == 0 && point[0] == 0)
        .unwrap();
    let y_boundary = enumerate_edwards(model, 7)
        .into_iter()
        .find(|point| point[2] == 0 && point[1] == 0)
        .unwrap();
    for point in [x_boundary, y_boundary] {
        assert_eq!(
            adapter.projective_to_affine(&production_point(point)),
            Err(PrimeEdwardsAdapterError::ProjectivePointNotAffine)
        );
    }
}

fn generic_inverse(point: RefP3, c: u64, p: u64) -> [u64; 3] {
    let [x, y, z, _t] = point;
    [
        mul(x, add(mul(c, z, p), y, p), p),
        mul(mul(c, z, p), add(mul(c, z, p), y, p), p),
        mul(x, sub(mul(c, z, p), y, p), p),
    ]
}

#[test]
fn known_false_formula_mutations_are_detected_on_frozen_exceptional_fixtures() {
    let p = 7;
    let twisted = RefModel::Twisted { a: 1, d: 2 };
    let scaled = RefModel::Scaled { c: 2, d: 1 };

    // Omitting either forward base-point branch sends the base point to the
    // all-zero P3 tuple instead of the identity or rational two-torsion.
    for montgomery in [None, Some((0, 0))] {
        let [u, w, v] = match montgomery {
            None => [0, 1, 0],
            Some((u, w)) => [u, w, 1],
        };
        let c = twisted.parameters(p).c;
        let generic = [
            mul(mul(c, u, p), add(u, v, p), p),
            mul(mul(c, w, p), sub(u, v, p), p),
            mul(w, add(u, v, p), p),
            mul(mul(square(c, p), u, p), sub(u, v, p), p),
        ];
        assert_eq!(generic, [0; 4]);
        assert_ne!(generic, montgomery_to_edwards(montgomery, twisted, p));
    }

    // The generic inverse has base points on both Z=0 components, so each
    // dedicated branch is necessary.
    let points = enumerate_edwards(twisted, p);
    let x_boundary = points
        .iter()
        .copied()
        .find(|point| point[2] == 0 && point[0] == 0)
        .unwrap();
    let y_boundary = points
        .iter()
        .copied()
        .find(|point| point[2] == 0 && point[1] == 0)
        .unwrap();
    assert_eq!(generic_inverse(x_boundary, 1, p), [0; 3]);
    assert_eq!(generic_inverse(y_boundary, 1, p), [0; 3]);
    assert!(edwards_to_montgomery(x_boundary, twisted, p).is_some());
    assert!(edwards_to_montgomery(y_boundary, twisted, p).is_some());

    // The scaled normalization needs d*c^4, not d*c^2.
    let correct = scaled.parameters(p);
    let wrong_d0 = mul(1, square(2, p), p);
    let wrong_inverse = inv(sub(1, wrong_d0, p), p);
    let wrong_a = mul(mul(2, add(1, wrong_d0, p), p), wrong_inverse, p);
    let wrong_b = mul(4, wrong_inverse, p);
    assert_ne!(
        (wrong_a, wrong_b),
        (correct.montgomery_a, correct.montgomery_b)
    );

    // The forward T coordinate has c^2, not c.  A generic point with
    // u*(u-1) != 0 exposes the mutation.
    let generic_montgomery = enumerate_montgomery(correct, p)
        .into_iter()
        .flatten()
        .find(|(u, _)| *u != 0 && *u != 1)
        .map(Some)
        .unwrap();
    let Some((u, _w)) = generic_montgomery else {
        unreachable!()
    };
    let correct_t = mul(mul(square(correct.c, p), u, p), sub(u, 1, p), p);
    let wrong_t = mul(mul(correct.c, u, p), sub(u, 1, p), p);
    assert_ne!(correct_t, wrong_t);

    // Swapping the two signs exchanges the identity and rational two-torsion.
    assert_ne!(
        montgomery_to_edwards(None, scaled, p),
        montgomery_to_edwards(Some((0, 0)), scaled, p)
    );

    // Raw-coordinate equality is not projective equality.
    let canonical = enumerate_edwards(scaled, p)[0];
    let scaled_representative = canonical.map(|coordinate| mul(2, coordinate, p));
    assert_ne!(canonical, scaled_representative);
    assert!(projectively_equal(canonical, scaled_representative, p));

    // Checking only the first quadric admits a point that violates XY=ZT.
    let first_only = first_tuple(p, |point| {
        first_quadric(point, twisted, p) && mul(point[0], point[1], p) != mul(point[2], point[3], p)
    });
    assert!(!on_edwards(first_only, twisted, p));
}
