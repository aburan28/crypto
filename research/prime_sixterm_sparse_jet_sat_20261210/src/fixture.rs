use crate::ir::{support_sum, QueryClass, SparseJetQuery, ARITY};
use prime31_selector_sat::{prime31_curve, AffinePoint, Curve, PRIME31_GENERATOR};

pub const NEGATIVE_TARGET_SCALAR: u64 = 20_261_210;

pub fn toy_curve(p: u64) -> Result<Curve, String> {
    let (a, b) = match p {
        31 => (28, 9),
        127 => (124, 40),
        _ => return Err("toy field must be F31 or F127".into()),
    };
    let curve = Curve {
        p,
        a,
        b,
        order: None,
    };
    curve.validate()?;
    Ok(curve)
}

pub fn all_affine_points(curve: &Curve) -> Result<Vec<AffinePoint>, String> {
    let mut points = Vec::new();
    for x in 0..curve.p {
        let Some(y) = curve.sqrt(curve.rhs(x)) else {
            continue;
        };
        let first = AffinePoint { x, y };
        if !curve.on_curve(first) {
            return Err("square-root routine produced an off-curve point".into());
        }
        points.push(first);
        let negative = curve.point_neg(Some(first)).unwrap();
        if negative != first {
            points.push(negative);
        }
    }
    Ok(points)
}

pub fn eligible_toy_queries(p: u64) -> Result<Vec<SparseJetQuery>, String> {
    let curve = toy_curve(p)?;
    let size = if p == 31 { 8 } else { 10 };
    let base = curve.canonical_base(size)?;
    let mut result = Vec::new();
    for residual in all_affine_points(&curve)? {
        let negative = curve.point_neg(Some(residual)).unwrap();
        if base.contains(&negative) {
            continue;
        }
        let query = SparseJetQuery {
            id: format!("toy-f{p}-b{size}-r{}-{}", residual.x, residual.y),
            curve,
            base: base.clone(),
            residual,
            class: QueryClass::TinyExhaustive,
        };
        query.validate()?;
        result.push(query);
    }
    Ok(result)
}

pub fn frozen_positive_support(size: usize) -> Result<[usize; ARITY], String> {
    match size {
        8 => Ok([0, 1, 2, 4, 5, 7]),
        12 => Ok([0, 2, 4, 6, 9, 11]),
        16 => Ok([1, 3, 6, 8, 12, 15]),
        20 => Ok([2, 5, 8, 11, 15, 19]),
        24 => Ok([1, 5, 9, 13, 18, 23]),
        31 => Ok([2, 7, 12, 17, 23, 30]),
        _ => Err("Prime31 size is not in the frozen ladder".into()),
    }
}

pub fn prime31_query(size: usize, class: QueryClass) -> Result<SparseJetQuery, String> {
    if ![8, 12, 16, 20, 24, 31].contains(&size) {
        return Err("Prime31 size is not in the frozen ladder".into());
    }
    if !matches!(class, QueryClass::Positive | QueryClass::PredictedMiss) {
        return Err("Prime31 fixture class must be positive or predicted-miss".into());
    }
    let curve = prime31_curve();
    let base = curve.canonical_base(31)?[..size].to_vec();
    let residual = match class {
        QueryClass::Positive => {
            let temporary = SparseJetQuery {
                id: "temporary-positive-constructor".into(),
                curve,
                base: base.clone(),
                residual: PRIME31_GENERATOR,
                class,
            };
            support_sum(&temporary, &frozen_positive_support(size)?)?
                .ok_or("frozen positive support sums to infinity")?
        }
        QueryClass::PredictedMiss => curve
            .scalar_mul(NEGATIVE_TARGET_SCALAR, PRIME31_GENERATOR)
            .ok_or("negative target scalar produced infinity")?,
        _ => unreachable!(),
    };
    let query = SparseJetQuery {
        id: format!(
            "prime31-b{size}-{}",
            match class {
                QueryClass::Positive => "positive",
                QueryClass::PredictedMiss => "predicted-miss",
                _ => unreachable!(),
            }
        ),
        curve,
        base,
        residual,
        class,
    };
    query.validate()?;
    Ok(query)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ir::direct_support_matches;

    #[test]
    fn frozen_prime31_queries_validate_and_positive_supports_replay() {
        for size in [8, 12, 16, 20, 24, 31] {
            for class in [QueryClass::Positive, QueryClass::PredictedMiss] {
                prime31_query(size, class).unwrap();
            }
            let positive = prime31_query(size, QueryClass::Positive).unwrap();
            assert!(
                direct_support_matches(&positive, &frozen_positive_support(size).unwrap()).unwrap()
            );
        }
    }
}
