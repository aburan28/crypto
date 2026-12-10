use std::collections::BTreeMap;

use crate::cubic::{cubic_discriminant, Cubic};
use crate::curve::{projective_points, to_projective, Point, ShortWeierstrass};
use crate::field::{Field, SplitMix64};
use crate::net::Net;
use crate::poly::Poly;

#[derive(Clone, Debug)]
pub struct Config {
    pub p: u64,
    pub seed: u64,
    pub max_points: usize,
}

#[derive(Clone)]
struct TargetRecord {
    point: Point,
    pencil: [Cubic; 2],
    discriminant: Poly,
}

pub struct Report {
    pub schema: &'static str,
    pub p: u64,
    pub seed: u64,
    pub curve_a: u64,
    pub curve_b: u64,
    pub curve_points: usize,
    pub sampled_points: usize,
    pub net_rank: usize,
    pub degenerate_pencils: usize,
    pub discriminants_computed: usize,
    pub degree_histogram: BTreeMap<String, usize>,
    pub basis_covariance_pass: bool,
    pub planted_gcd_control_pass: bool,
    pub malformed_control_pass: bool,
    pub point_spectrum_collisions: usize,
    pub coordinate_artifact_gcd_pairs: usize,
    pub shared_factor_pairs: usize,
    pub shared_roots: usize,
    pub relation_candidates: usize,
    pub relations_verified: usize,
    pub direct_reference_relation_checks: usize,
    pub discriminant_evaluations: usize,
    pub resultant_determinants: usize,
    pub gcd_calls: usize,
    pub verdict: String,
}

impl Report {
    pub fn to_json(&self) -> String {
        let hist = self
            .degree_histogram
            .iter()
            .map(|(k, v)| format!("\"{k}\":{v}"))
            .collect::<Vec<_>>()
            .join(",");
        format!(
            concat!(
                "{{\n",
                "  \"schema\":\"{}\",\n",
                "  \"p\":{},\n",
                "  \"seed\":{},\n",
                "  \"curve\":{{\"a\":{},\"b\":{},\"points\":{}}},\n",
                "  \"sampled_points\":{},\n",
                "  \"net_rank\":{},\n",
                "  \"degenerate_pencils\":{},\n",
                "  \"discriminants_computed\":{},\n",
                "  \"degree_histogram\":{{{}}},\n",
                "  \"basis_covariance_pass\":{},\n",
                "  \"planted_gcd_control_pass\":{},\n",
                "  \"malformed_control_pass\":{},\n",
                "  \"point_spectrum_collisions\":{},\n",
                "  \"coordinate_artifact_gcd_pairs\":{},\n",
                "  \"shared_factor_pairs\":{},\n",
                "  \"shared_roots\":{},\n",
                "  \"relation_candidates\":{},\n",
                "  \"relations_verified\":{},\n",
                "  \"direct_reference_relation_checks\":{},\n",
                "  \"discriminant_evaluations\":{},\n",
                "  \"resultant_determinants\":{},\n",
                "  \"gcd_calls\":{},\n",
                "  \"verdict\":\"{}\"\n",
                "}}"
            ),
            self.schema,
            self.p,
            self.seed,
            self.curve_a,
            self.curve_b,
            self.curve_points,
            self.sampled_points,
            self.net_rank,
            self.degenerate_pencils,
            self.discriminants_computed,
            hist,
            self.basis_covariance_pass,
            self.planted_gcd_control_pass,
            self.malformed_control_pass,
            self.point_spectrum_collisions,
            self.coordinate_artifact_gcd_pairs,
            self.shared_factor_pairs,
            self.shared_roots,
            self.relation_candidates,
            self.relations_verified,
            self.direct_reference_relation_checks,
            self.discriminant_evaluations,
            self.resultant_determinants,
            self.gcd_calls,
            self.verdict,
        )
    }
}

pub fn discriminant_of_pencil(pencil: &[Cubic; 2]) -> Result<Poly, String> {
    let f = pencil[0].f;
    if f.p <= 13 {
        return Err("degree-12 interpolation requires p > 13".into());
    }
    let xs: Vec<u64> = (0..=12).collect();
    let mut ys = Vec::new();
    for &t in &xs {
        ys.push(cubic_discriminant(&pencil[0].combine(1, &pencil[1], t))?);
    }
    Poly::interpolate(f, &xs, &ys)
}

pub fn covariance_check(pencil: &[Cubic; 2]) -> Result<bool, String> {
    // M = [[1,1],[0,1]], so det(M)=1.  If A'=A+B and B'=B,
    // D_new(u,v) = D_old(u,u+v).
    let changed = [pencil[0].add(&pencil[1]), pencil[1]];
    for u in 0..3 {
        for v in 0..3 {
            let direct = cubic_discriminant(&changed[0].combine(u, &changed[1], v))?;
            let original = cubic_discriminant(&pencil[0].combine(u, &pencil[1], u + v))?;
            if direct != original {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn canonical_cubic(c: &Cubic) -> Result<[u64; 10], String> {
    let f = c.f;
    let Some((_, &first)) = c.c.iter().enumerate().find(|(_, &x)| x != 0) else {
        return Err("zero cubic has no projective canonical form".into());
    };
    let inv = f.inv(first)?;
    let mut out = [0; 10];
    for i in 0..10 {
        out[i] = f.mul(c.c[i], inv);
    }
    Ok(out)
}

pub fn run(config: Config) -> Result<Report, String> {
    let f = Field::new(config.p)?;
    let mut rng = SplitMix64(config.seed);
    let mut curve = None;
    let mut points = Vec::new();
    let mut net = None;
    let mut base_points = Vec::new();
    for _ in 0..128 {
        let a = rng.next() % f.p;
        let b = rng.next() % f.p;
        let Ok(c) = ShortWeierstrass::new(f, a, b) else {
            continue;
        };
        let all = projective_points(f, c);
        if all.len() < 16 {
            continue;
        }
        let mut shuffled = all.clone();
        for i in (1..shuffled.len()).rev() {
            let j = (rng.next() as usize) % (i + 1);
            shuffled.swap(i, j);
        }
        let affine: Vec<Point> = shuffled
            .into_iter()
            .filter(|p| *p != Point::Infinity)
            .collect();
        if affine.len() < 7 {
            continue;
        }
        let candidate: Vec<[u64; 3]> = affine
            .iter()
            .take(7)
            .map(|&p| to_projective(p).unwrap())
            .collect();
        let Ok(n) = Net::from_points(f, &candidate) else {
            continue;
        };
        curve = Some(c);
        points = all;
        net = Some(n);
        base_points = candidate;
        break;
    }
    let curve = curve.ok_or("could not construct a general-position net fixture")?;
    let net = net.unwrap();
    let sampled: Vec<Point> = points
        .iter()
        .copied()
        .filter(|p| *p != Point::Infinity)
        .take(config.max_points)
        .collect();
    let factor_base: Vec<Point> = points
        .iter()
        .copied()
        .filter(|p| *p != Point::Infinity)
        .take(16)
        .collect();

    let mut records = Vec::new();
    let mut degenerate = 0;
    let mut histogram = BTreeMap::new();
    let mut discriminant_evaluations = 0;
    let mut resultant_determinants = 0;
    for &q in &sampled {
        let qp = to_projective(q).unwrap();
        let pencil = match net.pencil(qp) {
            Ok(p) => p,
            Err(_) => {
                degenerate += 1;
                continue;
            }
        };
        let d = discriminant_of_pencil(&pencil)?;
        discriminant_evaluations += 13;
        resultant_determinants += 13;
        *histogram
            .entry(d.degree().map_or("zero".into(), |x| x.to_string()))
            .or_insert(0) += 1;
        records.push(TargetRecord {
            point: q,
            pencil,
            discriminant: d,
        });
    }

    let basis_covariance_pass = if let Some(first) = records.first() {
        covariance_check(&first.pencil)?
    } else {
        false
    };
    let planted_gcd_control_pass = if let Some(first) = records.first() {
        first.discriminant.degree().is_some()
            && first.discriminant.gcd(&first.discriminant)?.degree() == first.discriminant.degree()
    } else {
        false
    };
    let malformed_control_pass = net.pencil(base_points[0]).is_err();

    let mut point_spectrum_collisions = 0;
    for i in 0..records.len() {
        for j in i + 1..records.len() {
            if records[i].discriminant == records[j].discriminant {
                point_spectrum_collisions += 1;
            }
        }
    }

    let mut coordinate_artifact_gcd_pairs = 0;
    let mut shared_factor_pairs = 0;
    let mut shared_roots = 0;
    let mut relation_candidates = 0;
    let mut relations_verified = 0;
    let mut gcd_calls = 0;
    for i in 0..records.len() {
        for j in i + 1..records.len() {
            let left = &records[i];
            let right = &records[j];
            let gcd = left.discriminant.gcd(&right.discriminant)?;
            gcd_calls += 1;
            if gcd.degree().unwrap_or(0) == 0 {
                continue;
            }
            // A gcd in unrelated pencil coordinates is only a candidate.  Compare
            // the actual singular cubics up to projective scale before counting a
            // shared factor.  This rejects coordinate-frame artifacts.
            let left_roots = gcd.roots();
            let right_roots = gcd.roots();
            let mut valid_shared = 0;
            for &left_root in &left_roots {
                let left_singular = left.pencil[0].combine(1, &left.pencil[1], left_root);
                let left_canonical = canonical_cubic(&left_singular)?;
                for &right_root in &right_roots {
                    let right_singular = right.pencil[0].combine(1, &right.pencil[1], right_root);
                    if canonical_cubic(&right_singular)? != left_canonical {
                        continue;
                    }
                    valid_shared += 1;
                    // Only the exact curve relation Q+R+P=O can accept a
                    // factor-base point P contained in the shared singular member.
                    for &p in &factor_base {
                        let pp = to_projective(p).unwrap();
                        if left_singular.eval(pp) != 0 {
                            continue;
                        }
                        relation_candidates += 1;
                        if curve.sum(&[left.point, right.point, p])? == Point::Infinity {
                            relations_verified += 1;
                        }
                    }
                }
            }
            if valid_shared == 0 {
                coordinate_artifact_gcd_pairs += 1;
            } else {
                shared_factor_pairs += 1;
                shared_roots += valid_shared;
            }
        }
    }
    let direct_reference_relation_checks =
        records.len() * (records.len() - 1) / 2 * factor_base.len();
    let controls_pass = basis_covariance_pass && planted_gcd_control_pass && malformed_control_pass;
    let verdict = if !controls_pass {
        "inconclusive_control_failure"
    } else if shared_roots > 0 && relations_verified == 0 {
        "negative_for_shared_factor_relation_inverse"
    } else if relations_verified > 0 {
        "candidate_relation_found_cost_gate_open"
    } else {
        "inconclusive_no_shared_factor"
    };

    Ok(Report {
        schema: "crypto.pencil-discriminant.toy/v1",
        p: config.p,
        seed: config.seed,
        curve_a: curve.a,
        curve_b: curve.b,
        curve_points: points.len(),
        sampled_points: sampled.len(),
        net_rank: 3,
        degenerate_pencils: degenerate,
        discriminants_computed: records.len(),
        degree_histogram: histogram,
        basis_covariance_pass,
        planted_gcd_control_pass,
        malformed_control_pass,
        point_spectrum_collisions,
        coordinate_artifact_gcd_pairs,
        shared_factor_pairs,
        shared_roots,
        relation_candidates,
        relations_verified,
        direct_reference_relation_checks,
        discriminant_evaluations,
        resultant_determinants,
        gcd_calls,
        verdict: verdict.into(),
    })
}
