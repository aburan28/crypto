use crate::ir::{PublicPoint, ReportTSpec};
use flate2::read::GzDecoder;
use prime31_selector_sat::{AffinePoint, Curve};
use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::Read;
use std::path::Path;

pub const F8191_CENSUS_DECOMPRESSED_SHA256: &str =
    "8aaa84d1abc6d8082348c9a62902377468d95e01661f1e0560af022b3d214cd1";

#[derive(Deserialize)]
struct Census {
    p: u64,
    base: Vec<AffinePoint>,
}

pub fn load_f8191_seed0_fixture(path: &Path) -> Result<ReportTSpec, String> {
    let file = File::open(path).map_err(|error| format!("open {}: {error}", path.display()))?;
    let mut decoder = GzDecoder::new(file);
    let mut bytes = Vec::new();
    decoder
        .read_to_end(&mut bytes)
        .map_err(|error| format!("decompress {}: {error}", path.display()))?;
    let digest = format!("{:x}", Sha256::digest(&bytes));
    if digest != F8191_CENSUS_DECOMPRESSED_SHA256 {
        return Err(format!(
            "decompressed census hashes to {digest}; expected {F8191_CENSUS_DECOMPRESSED_SHA256}"
        ));
    }
    let census: Census =
        serde_json::from_slice(&bytes).map_err(|error| format!("parse census JSON: {error}"))?;
    if census.p != 8191 || census.base.len() != 18 {
        return Err("unexpected F8191 census parameters".into());
    }
    let curve = Curve {
        p: census.p,
        a: census.p - 3,
        b: 40,
        order: Some(8024),
    };
    let mut chunks: [Vec<usize>; 8] = std::array::from_fn(|_| Vec::new());
    for position in 0..census.base.len() {
        chunks[position % 8].push((5 * position) % census.base.len());
    }
    let left = pair_entries(&curve, &census.base, &chunks[0], &chunks[2])?;
    let right = pair_entries(&curve, &census.base, &chunks[1], &chunks[3])?;
    if left.len() != 24 || right.len() != 24 {
        return Err("seed-0 pair-list lengths changed".into());
    }
    let spec = ReportTSpec {
        id: "f8191-e40-seed0-a02-b13-k512".into(),
        curve,
        dickson_degree: 512,
        left,
        right,
    };
    spec.validate()?;
    Ok(spec)
}

pub fn toy_control_spec(p: u64, size: usize) -> Result<ReportTSpec, String> {
    let (b, degree) = match p {
        31 => (9, 4),
        127 => (40, 8),
        _ => return Err("toy control field must be F31 or F127".into()),
    };
    if !(4..=8).contains(&size) || !size.is_power_of_two() {
        return Err("toy control size must be 4 or 8".into());
    }
    let curve = Curve {
        p,
        a: p - 3,
        b,
        order: None,
    };
    curve.validate()?;
    let mut points = Vec::new();
    for x in 0..p {
        for y in 0..p {
            let point = AffinePoint { x, y };
            if curve.on_curve(point) {
                points.push(point);
            }
        }
    }
    if points.len() < size * 2 {
        return Err("toy curve has too few affine points".into());
    }
    let left = points
        .iter()
        .take(size)
        .enumerate()
        .map(|(index, point)| PublicPoint {
            label: format!("L{index}"),
            point: *point,
        })
        .collect::<Vec<_>>();
    let mut right_points = vec![curve.point_neg(Some(left[0].point)).unwrap(), left[1].point];
    right_points.extend(points.into_iter().skip(size).take(size - 2));
    let right = right_points
        .into_iter()
        .enumerate()
        .map(|(index, point)| PublicPoint {
            label: format!("R{index}"),
            point,
        })
        .collect::<Vec<_>>();
    let spec = ReportTSpec {
        id: format!("toy-f{p}-n{size}-k{degree}"),
        curve,
        dickson_degree: degree,
        left,
        right,
    };
    spec.validate()?;
    Ok(spec)
}

fn pair_entries(
    curve: &Curve,
    base: &[AffinePoint],
    first: &[usize],
    second: &[usize],
) -> Result<Vec<PublicPoint>, String> {
    let mut result = Vec::new();
    for &i in first {
        for &j in second {
            for si in [-1_i8, 1] {
                for sj in [-1_i8, 1] {
                    let left = signed(curve, base[i], si);
                    let right = signed(curve, base[j], sj);
                    let point = curve
                        .point_add(Some(left), Some(right))
                        .ok_or("distinct-x fixture pair unexpectedly sums to identity")?;
                    result.push(PublicPoint {
                        label: format!("{i}:{si:+},{j}:{sj:+}"),
                        point,
                    });
                }
            }
        }
    }
    Ok(result)
}

fn signed(curve: &Curve, point: AffinePoint, sign: i8) -> AffinePoint {
    if sign == 1 {
        point
    } else {
        curve.point_neg(Some(point)).unwrap()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ir::{homogeneous_matches, truth_pairs};

    const CENSUS: &str = "../m61_dickson_m8_census_20261204/evidence/\
p8191_b32_20261204T0422Z_packed/packed/census.json.gz";

    #[test]
    fn committed_seed0_fixture_has_frozen_truth() {
        let spec = load_f8191_seed0_fixture(Path::new(CENSUS)).unwrap();
        let truth = truth_pairs(&spec).unwrap();
        assert_eq!(truth.len(), 50);
        for i in 0..spec.left.len() {
            for j in 0..spec.right.len() {
                assert_eq!(
                    homogeneous_matches(
                        &spec.curve,
                        spec.dickson_degree,
                        spec.left[i].point,
                        spec.right[j].point,
                    ),
                    truth.binary_search(&(i, j)).is_ok()
                );
            }
        }
    }
}
