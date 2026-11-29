//! Exact structured degree-five norm-label fiber audit for the n=83 cover.
//!
//! The primary mode exhausts all 126 nonidentity transported classes over the
//! n=9 fixture and all `(k0,k1)` with `k1 != 0`. Development mode is an
//! explicitly bounded correctness/performance probe and cannot produce the
//! registered primary verdict.

use clap::{Parser, ValueEnum};
use crypto_lib::binary_ecc::curve::{scalar_mul, BinaryCurve};
use crypto_lib::binary_ecc::{
    BinaryPoint, F2mElement, F2mPoly, IrreduciblePoly, MumfordDivisor, OrdinaryBinaryCover,
};
use crypto_lib::cryptanalysis::koblitz_index_calculus::find_irreducible_sparse;
use num_bigint::BigUint;
use num_traits::ToPrimitive;
use rayon::prelude::*;
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

const M: u32 = 9;
const Q: u16 = 512;
const R: u16 = 127;
const COFACTOR: u16 = 4;
const RANDOM_CONTROL_SEED: u64 = 0x8309_2026_1129_0501;

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Mode {
    Development,
    Primary,
}

#[derive(Parser, Debug)]
#[command(
    name = "n83-degree5-structured-fiber-audit",
    about = "Measure the actual n=9 degree-five projected norm-label map"
)]
struct Args {
    #[arg(long, value_enum, default_value_t = Mode::Development)]
    mode: Mode,

    /// First transported scalar. Development mode only.
    #[arg(long, default_value_t = 1)]
    class_start: u16,

    /// Number of transported classes. Development mode only.
    #[arg(long, default_value_t = 1)]
    class_count: u16,

    /// Number of nonzero k1 values, starting at one. Development mode only.
    #[arg(long, default_value_t = 16)]
    k1_count: u16,

    #[arg(long)]
    output: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq)]
struct PointKey {
    infinity: bool,
    x: u16,
    y: u16,
}

#[derive(Clone)]
struct Subgroup {
    curve: BinaryCurve,
    multiples: Vec<BinaryPoint>,
    log_by_key: HashMap<PointKey, u16>,
}

#[derive(Clone, Copy, Debug, Serialize)]
struct Witness {
    k0: u16,
    k1: u16,
    scan_index: u64,
}

#[derive(Clone, Debug, Serialize)]
struct FiberStatistics {
    total_candidates: u64,
    distinct_labels: usize,
    missing_labels: Vec<u16>,
    counts_by_degree_two_label: Vec<u64>,
    first_witness_by_degree_two_label: Vec<Option<Witness>>,
    occupied_k1_slices_by_label: Vec<usize>,
    maximum_points_in_one_k1_slice_by_label: Vec<u32>,
    occupied_quadratic_trace_slices_by_label: Vec<usize>,
    maximum_points_in_one_quadratic_trace_slice_by_label: Vec<u32>,
    distinct_quadratic_supports_by_label: Vec<usize>,
    maximum_points_on_one_quadratic_support_by_label: Vec<u32>,
    affine_line_labels: Vec<u16>,
    fiber_size_histogram: BTreeMap<u64, usize>,
}

#[derive(Clone, Debug, Serialize)]
struct ClassResult {
    scalar: u16,
    rhs_log: u16,
    candidates: u64,
    admitted_degree_five: u64,
    rejection_counts: BTreeMap<String, u64>,
    factorization_type_counts: BTreeMap<String, u64>,
    reconstruction_failures: u64,
    norm_sum_failures: u64,
    projected_sum_failures: u64,
    quadratic_norm_formula_checks: u64,
    quadratic_norm_formula_exceptional_d_zero: u64,
    quadratic_norm_formula_failures: u64,
    two_plus_three: FiberStatistics,
    matched_random_control: FiberStatistics,
    candidate_digest_sha256: String,
    elapsed_milliseconds: u128,
}

#[derive(Debug, Serialize)]
struct Certificate {
    schema: &'static str,
    status: &'static str,
    claim_scope: &'static str,
    mode: &'static str,
    protocol_registration: BTreeMap<&'static str, &'static str>,
    field_degree: u32,
    field_cardinality: u16,
    modulus_nonleading_terms: Vec<u32>,
    target_group_order: usize,
    subgroup_order: u16,
    cofactor: u16,
    unique_subgroup_multiples: usize,
    class_start: u16,
    class_count: u16,
    k1_count: u16,
    expected_primary_candidates: u64,
    actual_candidates: u64,
    classes: Vec<ClassResult>,
    aggregate_factorization_type_counts: BTreeMap<String, u64>,
    aggregate_two_plus_three_candidates: u64,
    aggregate_random_two_plus_three_candidates: u64,
    aggregate_class_digest_sha256: String,
    all_reconstruction_checks_pass: bool,
    all_norm_sum_checks_pass: bool,
    all_projected_sum_checks_pass: bool,
    all_quadratic_norm_formula_checks_pass: bool,
    exhaustive_primary_completed: bool,
    advancement_decision: &'static str,
    elapsed_milliseconds: u128,
}

#[derive(Clone, Copy)]
struct XorShift64(u64);

impl XorShift64 {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

fn point_key(point: &BinaryPoint) -> PointKey {
    match point {
        BinaryPoint::Infinity => PointKey {
            infinity: true,
            x: 0,
            y: 0,
        },
        BinaryPoint::Affine { x, y } => PointKey {
            infinity: false,
            x: x.to_biguint().to_u16().expect("n=9 x coordinate"),
            y: y.to_biguint().to_u16().expect("n=9 y coordinate"),
        },
    }
}

fn mod_add(left: u16, right: u16) -> u16 {
    (left + right) % R
}

fn gf512_mul(mut left: u16, mut right: u16) -> u16 {
    let mut product = 0u16;
    while right != 0 {
        if right & 1 != 0 {
            product ^= left;
        }
        right >>= 1;
        left <<= 1;
        if left & 0x200 != 0 {
            // z^9 + z + 1.
            left ^= 0x203;
        }
    }
    product & 0x1ff
}

fn build_subgroup(
    cover: &OrdinaryBinaryCover,
    irreducible: &IrreduciblePoly,
) -> Result<(Subgroup, usize), String> {
    let placeholder = BinaryCurve {
        m: M,
        irreducible: irreducible.clone(),
        a: F2mElement::zero(M),
        b: F2mElement::one(M),
        generator: BinaryPoint::Infinity,
        order: BigUint::from(R),
        cofactor: BigUint::from(COFACTOR),
    };
    let mut target_points = 1usize;
    let mut generator = None;
    for x_value in 0..Q {
        let x = F2mElement::from_biguint(&BigUint::from(x_value), M);
        for y_value in 0..Q {
            let y = F2mElement::from_biguint(&BigUint::from(y_value), M);
            let point = BinaryPoint::Affine { x: x.clone(), y };
            if !cover.target_is_on_curve(&point) {
                continue;
            }
            target_points += 1;
            if generator.is_none()
                && scalar_mul(&placeholder, &point, &BigUint::from(R)) == BinaryPoint::Infinity
            {
                generator = Some(point);
            }
        }
    }
    if target_points != 508 {
        return Err(format!(
            "target point enumeration found {target_points}, expected 508"
        ));
    }
    let generator = generator.ok_or_else(|| "no order-127 point found".to_string())?;
    let curve = BinaryCurve {
        generator: generator.clone(),
        ..placeholder
    };
    let mut multiples = Vec::with_capacity(R as usize);
    let mut log_by_key = HashMap::new();
    for scalar in 0..R {
        let point = scalar_mul(&curve, &generator, &BigUint::from(scalar));
        if log_by_key.insert(point_key(&point), scalar).is_some() {
            return Err("subgroup multiples are not unique".into());
        }
        multiples.push(point);
    }
    Ok((
        Subgroup {
            curve,
            multiples,
            log_by_key,
        },
        target_points,
    ))
}

fn projected_log(subgroup: &Subgroup, point: &BinaryPoint) -> Result<u16, String> {
    let projected = scalar_mul(&subgroup.curve, point, &BigUint::from(COFACTOR));
    subgroup
        .log_by_key
        .get(&point_key(&projected))
        .copied()
        .ok_or_else(|| "cofactor-projected norm is outside E[127]".into())
}

fn component_key(poly: &F2mPoly) -> Vec<u16> {
    poly.coeffs
        .iter()
        .map(|coefficient| {
            coefficient
                .to_biguint()
                .to_u16()
                .expect("n=9 support coefficient")
        })
        .collect()
}

fn quadratic_norm_formula(
    curve: &crypto_lib::binary_ecc::HyperellipticCurve,
    support: &F2mPoly,
    source_v: &F2mPoly,
) -> Result<Option<BinaryPoint>, String> {
    if support.degree() != Some(2) || support.lead() != F2mElement::one(M) {
        return Err("quadratic norm formula requires monic degree-two support".into());
    }
    let t = support.coeff(0);
    let s = support.coeff(1);
    let reduced_v = source_v.rem(support, &curve.irr);
    let b = reduced_v.coeff(0);
    let a = reduced_v.coeff(1);
    let s_squared = s.square(&curve.irr);
    let d = t.add(&s_squared);
    if d.is_zero() {
        // The conjugate image points have equal x-coordinate; the generic
        // addition formula below becomes a doubling/opposite exceptional.
        return Ok(None);
    }
    let d_inverse = d
        .flt_inverse(&curve.irr)
        .ok_or_else(|| "nonzero quadratic norm denominator is not invertible".to_string())?;
    let c = a.mul(&s, &curve.irr).add(&b);
    let lambda = c.mul(&d_inverse, &curve.irr);
    let x = lambda
        .square(&curve.irr)
        .add(&lambda)
        .add(&s.mul(&d, &curve.irr));
    let y = lambda
        .mul(&s.mul(&t, &curve.irr).add(&x), &curve.irr)
        .add(&x)
        .add(&a.mul(&t, &curve.irr))
        .add(&F2mElement::one(M));
    Ok(Some(BinaryPoint::Affine { x, y }))
}

fn factorization_signature(components: &[(usize, Vec<u16>, u16)]) -> String {
    let mut sorted = components.to_vec();
    sorted.sort_unstable_by(|left, right| (left.0, &left.1).cmp(&(right.0, &right.1)));
    let mut factor_kinds = Vec::new();
    let mut index = 0usize;
    while index < sorted.len() {
        let mut multiplicity = 1usize;
        while index + multiplicity < sorted.len()
            && sorted[index].0 == sorted[index + multiplicity].0
            && sorted[index].1 == sorted[index + multiplicity].1
        {
            multiplicity += 1;
        }
        factor_kinds.push((sorted[index].0, multiplicity));
        index += multiplicity;
    }
    factor_kinds.sort_unstable();
    factor_kinds
        .into_iter()
        .map(|(degree, multiplicity)| {
            if multiplicity == 1 {
                degree.to_string()
            } else {
                format!("{degree}^{multiplicity}")
            }
        })
        .collect::<Vec<_>>()
        .join("+")
}

#[derive(Default)]
struct FiberAccumulator {
    points: Vec<Vec<FiberPoint>>,
}

#[derive(Clone, Copy)]
struct FiberPoint {
    k0: u16,
    k1: u16,
    quadratic_trace: u16,
    quadratic_norm: u16,
    scan_index: u64,
}

impl FiberAccumulator {
    fn new() -> Self {
        Self {
            points: vec![Vec::new(); R as usize],
        }
    }

    fn add(
        &mut self,
        label: u16,
        k0: u16,
        k1: u16,
        quadratic_trace: u16,
        quadratic_norm: u16,
        scan_index: u64,
    ) {
        self.points[label as usize].push(FiberPoint {
            k0,
            k1,
            quadratic_trace,
            quadratic_norm,
            scan_index,
        });
    }

    fn summarize(self) -> FiberStatistics {
        let mut counts = vec![0u64; R as usize];
        let mut first = vec![None; R as usize];
        let mut occupied = vec![0usize; R as usize];
        let mut maximum_slice = vec![0u32; R as usize];
        let mut occupied_trace = vec![0usize; R as usize];
        let mut maximum_trace_slice = vec![0u32; R as usize];
        let mut distinct_supports = vec![0usize; R as usize];
        let mut maximum_support = vec![0u32; R as usize];
        let mut affine = Vec::new();
        let mut histogram = BTreeMap::new();
        let mut missing = Vec::new();
        let mut total = 0u64;

        for (label, points) in self.points.into_iter().enumerate() {
            counts[label] = points.len() as u64;
            total += points.len() as u64;
            *histogram.entry(points.len() as u64).or_insert(0usize) += 1;
            if let Some(point) = points.first().copied() {
                first[label] = Some(Witness {
                    k0: point.k0,
                    k1: point.k1,
                    scan_index: point.scan_index,
                });
            } else {
                missing.push(label as u16);
            }

            let mut slices = [0u32; Q as usize];
            let mut trace_slices = [0u32; Q as usize];
            let mut support_counts = HashMap::<(u16, u16), u32>::new();
            for point in &points {
                slices[point.k1 as usize] += 1;
                trace_slices[point.quadratic_trace as usize] += 1;
                *support_counts
                    .entry((point.quadratic_trace, point.quadratic_norm))
                    .or_insert(0) += 1;
            }
            occupied[label] = slices.iter().filter(|count| **count != 0).count();
            maximum_slice[label] = slices.iter().copied().max().unwrap_or(0);
            occupied_trace[label] = trace_slices.iter().filter(|count| **count != 0).count();
            maximum_trace_slice[label] = trace_slices.iter().copied().max().unwrap_or(0);
            distinct_supports[label] = support_counts.len();
            maximum_support[label] = support_counts.values().copied().max().unwrap_or(0);

            let is_affine_line = if points.len() <= 2 {
                !points.is_empty()
            } else {
                let x0 = points[0].k0;
                let y0 = points[0].k1;
                let x1 = points[1].k0;
                let y1 = points[1].k1;
                let dx = x0 ^ x1;
                let dy = y0 ^ y1;
                points
                    .iter()
                    .all(|point| gf512_mul(point.k0 ^ x0, dy) == gf512_mul(point.k1 ^ y0, dx))
            };
            if is_affine_line {
                affine.push(label as u16);
            }
        }

        FiberStatistics {
            total_candidates: total,
            distinct_labels: R as usize - missing.len(),
            missing_labels: missing,
            counts_by_degree_two_label: counts,
            first_witness_by_degree_two_label: first,
            occupied_k1_slices_by_label: occupied,
            maximum_points_in_one_k1_slice_by_label: maximum_slice,
            occupied_quadratic_trace_slices_by_label: occupied_trace,
            maximum_points_in_one_quadratic_trace_slice_by_label: maximum_trace_slice,
            distinct_quadratic_supports_by_label: distinct_supports,
            maximum_points_on_one_quadratic_support_by_label: maximum_support,
            affine_line_labels: affine,
            fiber_size_histogram: histogram,
        }
    }
}

fn audit_class(
    scalar: u16,
    k1_count: u16,
    cover: &OrdinaryBinaryCover,
    subgroup: &Subgroup,
) -> Result<ClassResult, String> {
    let started = Instant::now();
    let input = cover
        .pullback_point_class(&subgroup.multiples[scalar as usize])
        .map_err(|error| error.to_string())?;
    if input.u.degree() != Some(3) {
        return Err(format!(
            "transported scalar {scalar} has reduced support degree {:?}, expected 3",
            input.u.degree()
        ));
    }
    let direct = cover
        .pushforward_arbitrary_jacobian_class(&input)
        .map_err(|error| error.to_string())?;
    let rhs_log = projected_log(subgroup, &direct)?;
    let expected_rhs = ((12u32 * scalar as u32) % R as u32) as u16;
    if rhs_log != expected_rhs {
        return Err(format!(
            "transported scalar {scalar} has RHS {rhs_log}, expected {expected_rhs}"
        ));
    }

    let curve = cover.source_curve();
    let mut candidates = 0u64;
    let mut admitted = 0u64;
    let mut rejection_counts = BTreeMap::new();
    let mut factorization_counts = BTreeMap::new();
    let mut reconstruction_failures = 0u64;
    let mut norm_sum_failures = 0u64;
    let mut projected_sum_failures = 0u64;
    let mut quadratic_norm_formula_checks = 0u64;
    let mut quadratic_norm_formula_exceptional_d_zero = 0u64;
    let mut quadratic_norm_formula_failures = 0u64;
    let mut fibers = FiberAccumulator::new();
    let mut random_fibers = FiberAccumulator::new();
    let mut random = XorShift64(RANDOM_CONTROL_SEED ^ scalar as u64);
    let mut digest = Sha256::new();

    for k1_value in 1..=k1_count {
        let k1 = F2mElement::from_biguint(&BigUint::from(k1_value), M);
        for k0_value in 0..Q {
            let scan_index = candidates;
            candidates += 1;
            let k0 = F2mElement::from_biguint(&BigUint::from(k0_value), M);
            let k = F2mPoly::from_coeffs(vec![k0, k1.clone()], M);
            let v_lift = curve.h.add(&input.v).add(&input.u.mul(&k, &curve.irr));
            let numerator = curve
                .f
                .add(&curve.h.mul(&v_lift, &curve.irr))
                .add(&v_lift.mul(&v_lift, &curve.irr));
            let (mut support, remainder) = numerator.divrem(&input.u, &curve.irr);
            if !remainder.is_zero() {
                *rejection_counts
                    .entry("nonexact_quotient".to_string())
                    .or_insert(0) += 1;
                continue;
            }
            if support.degree() != Some(5) {
                *rejection_counts
                    .entry("degree_not_five".to_string())
                    .or_insert(0) += 1;
                continue;
            }
            let inverse_lead = support
                .lead()
                .flt_inverse(&curve.irr)
                .ok_or_else(|| "degree-five support has zero leading coefficient".to_string())?;
            support = support.scalar_mul(&inverse_lead, &curve.irr);
            let reconstructed =
                MumfordDivisor::try_from_unreduced(curve, support.clone(), v_lift.clone())
                    .map_err(|error| error.to_string())?;
            if reconstructed != input {
                reconstruction_failures += 1;
                continue;
            }
            admitted += 1;

            let certificate = cover
                .effective_support_pushforward_certificate(&support, &v_lift)
                .map_err(|error| error.to_string())?;
            let mut components = Vec::with_capacity(certificate.components.len());
            let mut projected_sum = 0u16;
            for component in &certificate.components {
                let label = projected_log(subgroup, &component.image)?;
                projected_sum = mod_add(projected_sum, label);
                components.push((component.degree, component_key(&component.support), label));
            }
            if certificate.component_image_sum != direct {
                norm_sum_failures += 1;
                continue;
            }
            if projected_sum != rhs_log {
                projected_sum_failures += 1;
                continue;
            }

            let signature = factorization_signature(&components);
            *factorization_counts.entry(signature.clone()).or_insert(0) += 1;
            digest.update(scalar.to_le_bytes());
            digest.update(k0_value.to_le_bytes());
            digest.update(k1_value.to_le_bytes());
            digest.update((signature.len() as u16).to_le_bytes());
            digest.update(signature.as_bytes());
            for (degree, key, label) in &components {
                digest.update((*degree as u16).to_le_bytes());
                digest.update((*label).to_le_bytes());
                for coefficient in key {
                    digest.update(coefficient.to_le_bytes());
                }
            }

            if signature == "2+3" {
                let (_, quadratic_key, degree_two_label) = components
                    .iter()
                    .find(|(degree, _, _)| *degree == 2)
                    .expect("2+3 signature has a quadratic factor");
                let quadratic_norm = quadratic_key[0];
                let quadratic_trace = quadratic_key[1];
                let quadratic_component = certificate
                    .components
                    .iter()
                    .find(|component| component.degree == 2)
                    .expect("2+3 certificate has a quadratic component");
                match quadratic_norm_formula(curve, &quadratic_component.support, &v_lift)? {
                    Some(formula_image) => {
                        quadratic_norm_formula_checks += 1;
                        if formula_image != quadratic_component.image {
                            quadratic_norm_formula_failures += 1;
                        }
                    }
                    None => quadratic_norm_formula_exceptional_d_zero += 1,
                }
                fibers.add(
                    *degree_two_label,
                    k0_value,
                    k1_value,
                    quadratic_trace,
                    quadratic_norm,
                    scan_index,
                );
                let random_label = (random.next() % R as u64) as u16;
                random_fibers.add(
                    random_label,
                    k0_value,
                    k1_value,
                    quadratic_trace,
                    quadratic_norm,
                    scan_index,
                );
            }
        }
    }

    Ok(ClassResult {
        scalar,
        rhs_log,
        candidates,
        admitted_degree_five: admitted,
        rejection_counts,
        factorization_type_counts: factorization_counts,
        reconstruction_failures,
        norm_sum_failures,
        projected_sum_failures,
        quadratic_norm_formula_checks,
        quadratic_norm_formula_exceptional_d_zero,
        quadratic_norm_formula_failures,
        two_plus_three: fibers.summarize(),
        matched_random_control: random_fibers.summarize(),
        candidate_digest_sha256: hex::encode(digest.finalize()),
        elapsed_milliseconds: started.elapsed().as_millis(),
    })
}

fn execute(args: &Args) -> Result<Certificate, String> {
    let started = Instant::now();
    let (class_start, class_count, k1_count, mode_name) = match args.mode {
        Mode::Development => {
            if args.class_start == 0
                || args.class_start >= R
                || args.class_count == 0
                || args.class_start as u32 + args.class_count as u32 > R as u32
                || args.k1_count == 0
                || args.k1_count >= Q
            {
                return Err("invalid development class or k1 range".into());
            }
            (
                args.class_start,
                args.class_count,
                args.k1_count,
                "development_only",
            )
        }
        Mode::Primary => (1, R - 1, Q - 1, "registered_primary"),
    };

    let irreducible = find_irreducible_sparse(M)
        .ok_or_else(|| "no deterministic sparse modulus for n=9".to_string())?;
    if irreducible.low_terms.as_slice() != [0, 1] {
        return Err("registered n=9 modulus is not z^9+z+1".into());
    }
    let cover = OrdinaryBinaryCover::new(
        M,
        irreducible.clone(),
        F2mElement::zero(M),
        F2mElement::one(M),
    )
    .map_err(|error| error.to_string())?;
    cover
        .verify_certificate()
        .map_err(|error| error.to_string())?;
    let (subgroup, target_group_order) = build_subgroup(&cover, &irreducible)?;

    let class_results: Vec<Result<ClassResult, String>> = (class_start..class_start + class_count)
        .into_par_iter()
        .map(|scalar| {
            let result = audit_class(scalar, k1_count, &cover, &subgroup);
            if let Ok(result) = &result {
                eprintln!(
                    "class {scalar}: {} candidates, {} 2+3, {} labels, {} ms",
                    result.candidates,
                    result.two_plus_three.total_candidates,
                    result.two_plus_three.distinct_labels,
                    result.elapsed_milliseconds
                );
            }
            result
        })
        .collect();
    let mut classes: Vec<ClassResult> = class_results.into_iter().collect::<Result<_, _>>()?;
    classes.sort_unstable_by_key(|result| result.scalar);

    let mut aggregate_types = BTreeMap::new();
    let mut aggregate_digest = Sha256::new();
    for class in &classes {
        for (signature, count) in &class.factorization_type_counts {
            *aggregate_types.entry(signature.clone()).or_insert(0u64) += count;
        }
        aggregate_digest.update(class.scalar.to_le_bytes());
        aggregate_digest.update(class.candidate_digest_sha256.as_bytes());
    }
    let actual_candidates = classes.iter().map(|class| class.candidates).sum();
    let aggregate_two_plus_three_candidates = classes
        .iter()
        .map(|class| class.two_plus_three.total_candidates)
        .sum();
    let aggregate_random_two_plus_three_candidates = classes
        .iter()
        .map(|class| class.matched_random_control.total_candidates)
        .sum();
    let all_reconstruction_checks_pass = classes
        .iter()
        .all(|class| class.reconstruction_failures == 0);
    let all_norm_sum_checks_pass = classes.iter().all(|class| class.norm_sum_failures == 0);
    let all_projected_sum_checks_pass = classes
        .iter()
        .all(|class| class.projected_sum_failures == 0);
    let all_quadratic_norm_formula_checks_pass = classes
        .iter()
        .all(|class| class.quadratic_norm_formula_failures == 0);
    let expected_primary_candidates = (R as u64 - 1) * Q as u64 * (Q as u64 - 1);
    let exhaustive_primary_completed = matches!(args.mode, Mode::Primary)
        && actual_candidates == expected_primary_candidates
        && all_reconstruction_checks_pass
        && all_norm_sum_checks_pass
        && all_projected_sum_checks_pass
        && all_quadratic_norm_formula_checks_pass;

    let mut protocol_registration = BTreeMap::new();
    protocol_registration.insert(
        "PROTOCOL.md",
        "9d7497b473fde02ce20a1dad5629dff5a7154181dbaa57dc05a2224b34fce88a",
    );
    protocol_registration.insert(
        "REQUIREMENTS.md",
        "8c5d0d38486f162fde6572b4682b31528232184bd761cc110fb94cb1dbf3c4d3",
    );

    Ok(Certificate {
        schema: "crypto.n83-degree5-structured-fiber-audit/v2",
        status: if all_reconstruction_checks_pass
            && all_norm_sum_checks_pass
            && all_projected_sum_checks_pass
            && all_quadratic_norm_formula_checks_pass
        {
            "pass"
        } else {
            "fail"
        },
        claim_scope: "producer_local_structured_n9_map; not_inverse_solver; not_n83_speedup_or_rejection; pcc_unverified",
        mode: mode_name,
        protocol_registration,
        field_degree: M,
        field_cardinality: Q,
        modulus_nonleading_terms: irreducible.low_terms,
        target_group_order,
        subgroup_order: R,
        cofactor: COFACTOR,
        unique_subgroup_multiples: subgroup.log_by_key.len(),
        class_start,
        class_count,
        k1_count,
        expected_primary_candidates,
        actual_candidates,
        classes,
        aggregate_factorization_type_counts: aggregate_types,
        aggregate_two_plus_three_candidates,
        aggregate_random_two_plus_three_candidates,
        aggregate_class_digest_sha256: hex::encode(aggregate_digest.finalize()),
        all_reconstruction_checks_pass,
        all_norm_sum_checks_pass,
        all_projected_sum_checks_pass,
        all_quadratic_norm_formula_checks_pass,
        exhaustive_primary_completed,
        advancement_decision: if exhaustive_primary_completed {
            "structural census complete; inverse-fiber and complete cost obligations remain open"
        } else {
            "development-only or failed run; no advancement or rejection decision"
        },
        elapsed_milliseconds: started.elapsed().as_millis(),
    })
}

fn main() {
    let args = Args::parse();
    match execute(&args) {
        Ok(certificate) => {
            let encoded = serde_json::to_string_pretty(&certificate)
                .expect("certificate serialization must succeed");
            if let Some(path) = args.output {
                if let Err(error) = fs::write(&path, format!("{encoded}\n")) {
                    eprintln!("failed to write {}: {error}", path.display());
                    std::process::exit(1);
                }
            } else {
                println!("{encoded}");
            }
        }
        Err(error) => {
            eprintln!("structured degree-five fiber audit failed: {error}");
            std::process::exit(1);
        }
    }
}
