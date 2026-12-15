#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

const PROTOCOL: &str = "H116-CHIRAL-FROBENIUS-RETURN-COHOMOLOGY-OOS-007";
const COHORT_SHA256: &str = "29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99";
const OOS_SHA256: &str = "bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d";
const LEVELS: [u32; 8] = [1, 2, 3, 4, 5, 6, 7, 8];
const CONTROL_PRIMES: [u64; 4] = [5, 7, 11, 13];

#[derive(Clone, Copy)]
struct Spec {
    slug: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
}

const PANEL: [Spec; 4] = [
    Spec {
        slug: "fp211-r197-oos",
        p: 211,
        a: 2,
        b: 24,
        r: 197,
    },
    Spec {
        slug: "fp241-r257-oos",
        p: 241,
        a: 2,
        b: 4,
        r: 257,
    },
    Spec {
        slug: "fp431-r397-oos",
        p: 431,
        a: 1,
        b: 225,
        r: 397,
    },
    Spec {
        slug: "fp587-r547-oos",
        p: 587,
        a: 1,
        b: 342,
        r: 547,
    },
];

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Default)]
struct Counter {
    field_additions: u64,
    field_multiplications: u64,
    field_inversions: u64,
    point_additions: u64,
    scalar_bits: u64,
    enumerated_pairs: u64,
}

impl Counter {
    fn add_assign(&mut self, other: Self) {
        self.field_additions += other.field_additions;
        self.field_multiplications += other.field_multiplications;
        self.field_inversions += other.field_inversions;
        self.point_additions += other.point_additions;
        self.scalar_bits += other.scalar_bits;
        self.enumerated_pairs += other.enumerated_pairs;
    }

    fn json(self) -> String {
        format!(
            "{{\"field_additions\":{},\"field_multiplications\":{},\"field_inversions\":{},\"point_additions\":{},\"scalar_bits\":{},\"enumerated_pairs\":{}}}",
            self.field_additions,
            self.field_multiplications,
            self.field_inversions,
            self.point_additions,
            self.scalar_bits,
            self.enumerated_pairs
        )
    }
}

#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn add_mod(self, left: u64, right: u64, count: &mut Counter) -> u64 {
        count.field_additions += 1;
        (left + right) % self.p
    }

    fn sub_mod(self, left: u64, right: u64, count: &mut Counter) -> u64 {
        count.field_additions += 1;
        (left + self.p - right) % self.p
    }

    fn mul_mod(self, left: u64, right: u64, count: &mut Counter) -> u64 {
        count.field_multiplications += 1;
        ((left as u128 * right as u128) % self.p as u128) as u64
    }

    fn pow_mod(self, mut base: u64, mut exponent: u64, count: &mut Counter) -> u64 {
        let mut out = 1_u64;
        while exponent > 0 {
            if exponent & 1 == 1 {
                out = self.mul_mod(out, base, count);
            }
            exponent >>= 1;
            if exponent > 0 {
                base = self.mul_mod(base, base, count);
            }
        }
        out
    }

    fn inverse(self, value: u64, count: &mut Counter) -> Result<u64, String> {
        if value == 0 {
            return Err("attempted zero field inverse".to_string());
        }
        count.field_inversions += 1;
        Ok(self.pow_mod(value, self.p - 2, count))
    }

    fn is_on_curve(self, point: Point, count: &mut Counter) -> bool {
        let Point::Affine { x, y } = point else {
            return true;
        };
        let y2 = self.mul_mod(y, y, count);
        let x2 = self.mul_mod(x, x, count);
        let x3 = self.mul_mod(x2, x, count);
        let ax = self.mul_mod(self.a, x, count);
        y2 == self.add_mod(self.add_mod(x3, ax, count), self.b, count)
    }

    fn neg(self, point: Point) -> Point {
        match point {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: (self.p - y) % self.p,
            },
        }
    }

    fn add(self, left: Point, right: Point, count: &mut Counter) -> Result<Point, String> {
        count.point_additions += 1;
        let (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) = (left, right) else {
            return Ok(if left == Point::Infinity { right } else { left });
        };
        if x1 == x2 && self.add_mod(y1, y2, count) == 0 {
            return Ok(Point::Infinity);
        }
        let slope = if left == right {
            let x1_sq = self.mul_mod(x1, x1, count);
            let numerator = self.add_mod(self.mul_mod(3, x1_sq, count), self.a, count);
            let denominator = self.mul_mod(2, y1, count);
            self.mul_mod(numerator, self.inverse(denominator, count)?, count)
        } else {
            let numerator = self.sub_mod(y2, y1, count);
            let denominator = self.sub_mod(x2, x1, count);
            self.mul_mod(numerator, self.inverse(denominator, count)?, count)
        };
        let x3 = self.sub_mod(
            self.sub_mod(self.mul_mod(slope, slope, count), x1, count),
            x2,
            count,
        );
        let y3 = self.sub_mod(
            self.mul_mod(slope, self.sub_mod(x1, x3, count), count),
            y1,
            count,
        );
        Ok(Point::Affine { x: x3, y: y3 })
    }

    fn scalar_mul(
        self,
        mut scalar: u64,
        mut point: Point,
        count: &mut Counter,
    ) -> Result<Point, String> {
        let mut out = Point::Infinity;
        while scalar > 0 {
            count.scalar_bits += 1;
            if scalar & 1 == 1 {
                out = self.add(out, point, count)?;
            }
            scalar >>= 1;
            if scalar > 0 {
                point = self.add(point, point, count)?;
            }
        }
        Ok(out)
    }

    fn enumerate(self, count: &mut Counter) -> Vec<Point> {
        let mut points = vec![Point::Infinity];
        for x in 0..self.p {
            let x2 = self.mul_mod(x, x, count);
            let x3 = self.mul_mod(x2, x, count);
            let ax = self.mul_mod(self.a, x, count);
            let rhs = self.add_mod(self.add_mod(x3, ax, count), self.b, count);
            for y in 0..self.p {
                count.enumerated_pairs += 1;
                if self.mul_mod(y, y, count) == rhs {
                    points.push(Point::Affine { x, y });
                }
            }
        }
        points
    }
}

#[derive(Clone, Copy)]
struct Evaluation {
    preimage: Point,
    return_class_zero: bool,
}

fn evaluate(
    curve: Curve,
    order: u64,
    q: Point,
    level: u32,
    inverse: u64,
    count: &mut Counter,
) -> Result<Evaluation, String> {
    if curve.scalar_mul(order, q, count)? != Point::Infinity {
        return Err("coordinate input escaped frozen subgroup".to_string());
    }
    let m = 1_u64 << level;
    let preimage = curve.scalar_mul(inverse, q, count)?;
    if curve.scalar_mul(m, preimage, count)? != q {
        return Err("coordinate evaluator division identity failed".to_string());
    }
    Ok(Evaluation {
        preimage,
        return_class_zero: true,
    })
}

fn sha256_hex(bytes: &[u8]) -> String {
    sha256_impl::sha256(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn file_hash(path: &Path) -> Result<String, String> {
    Ok(sha256_hex(
        &fs::read(path).map_err(|error| format!("{}: {error}", path.display()))?,
    ))
}

fn pow_mod_scalar(
    mut base: u64,
    mut exponent: u64,
    modulus: u64,
    multiplication_count: &mut u64,
) -> u64 {
    let mut out = 1_u64;
    while exponent > 0 {
        if exponent & 1 == 1 {
            *multiplication_count += 1;
            out = ((out as u128 * base as u128) % modulus as u128) as u64;
        }
        exponent >>= 1;
        if exponent > 0 {
            *multiplication_count += 1;
            base = ((base as u128 * base as u128) % modulus as u128) as u64;
        }
    }
    out
}

fn extended_gcd(left: i128, right: i128) -> (i128, i128, i128) {
    if right == 0 {
        (left, 1, 0)
    } else {
        let (gcd, x, y) = extended_gcd(right, left.rem_euclid(right));
        (gcd, y, x - (left / right) * y)
    }
}

fn inverse_scalar(value: u64, modulus: u64, multiplication_count: &mut u64) -> Result<u64, String> {
    let (gcd, coefficient, _) = extended_gcd(value as i128, modulus as i128);
    if gcd != 1 {
        return Err(format!("{value} is not invertible modulo {modulus}"));
    }
    let euclid = coefficient.rem_euclid(modulus as i128) as u64;
    let fermat = pow_mod_scalar(value, modulus - 2, modulus, multiplication_count);
    if euclid != fermat {
        return Err("Euclid/Fermat scalar inverse disagreement".to_string());
    }
    Ok(euclid)
}

fn point_text(point: Point) -> String {
    match point {
        Point::Infinity => "O".to_string(),
        Point::Affine { x, y } => format!("{x},{y}"),
    }
}

fn parse_point_text(text: &str) -> Result<Point, String> {
    if text == "O" {
        return Ok(Point::Infinity);
    }
    let (x, y) = text.split_once(',').ok_or("serialized point lacks comma")?;
    let x = x
        .parse::<u64>()
        .map_err(|error| format!("serialized x: {error}"))?;
    let y = y
        .parse::<u64>()
        .map_err(|error| format!("serialized y: {error}"))?;
    Ok(Point::Affine { x, y })
}

fn control_probe(p: u64, a: u64, b: u64, q: Point, level: u32, preimages: usize) -> String {
    format!(
        "{{\"p\":{p},\"a\":{a},\"b\":{b},\"q\":\"{}\",\"level\":{level},\"preimages\":{preimages},\"class\":\"{}\"}}",
        point_text(q),
        if preimages > 0 { "zero" } else { "nonzero" }
    )
}

fn nonsingular(p: u64, a: u64, b: u64) -> bool {
    let a3 = ((a as u128 * a as u128 % p as u128) * a as u128 % p as u128) as u64;
    let b2 = (b as u128 * b as u128 % p as u128) as u64;
    (4 * a3 + 27 * b2) % p != 0
}

fn affine_fixed_count(matrix: [[u64; 2]; 2], translation: [u64; 2]) -> usize {
    let mut fixed = 0;
    for x in 0..4 {
        for y in 0..4 {
            let out = [
                (matrix[0][0] * x + matrix[0][1] * y + translation[0]) % 4,
                (matrix[1][0] * x + matrix[1][1] * y + translation[1]) % 4,
            ];
            fixed += usize::from(out == [x, y]);
        }
    }
    fixed
}

fn scientific_result(cohort_path: &Path, oos_path: &Path) -> Result<(String, Counter), String> {
    if file_hash(cohort_path)? != COHORT_SHA256 || file_hash(oos_path)? != OOS_SHA256 {
        return Err("frozen input hash mismatch".to_string());
    }

    let mut setup_cost = Counter::default();
    let mut input_generation_cost = Counter::default();
    let mut evaluator_cost = Counter::default();
    let mut independent_cost = Counter::default();
    let mut control_cost = Counter::default();
    let mut scalar_mod_multiplications = 0_u64;
    let mut curve_rows = Vec::new();
    let mut total_targets = 0_usize;
    let mut total_cells = 0_usize;
    let mut total_zero = 0_usize;
    let mut total_unique = 0_usize;
    let mut decoder_zero_matches = 0_usize;
    let mut decoder_one_matches = 0_usize;

    for spec in PANEL {
        let curve = Curve {
            p: spec.p,
            a: spec.a,
            b: spec.b,
        };
        if !nonsingular(spec.p, spec.a, spec.b) {
            return Err(format!("{} is singular", spec.slug));
        }
        let points = curve.enumerate(&mut setup_cost);
        if points.len() as u64 != spec.r {
            return Err(format!(
                "{} order mismatch: {} != {}",
                spec.slug,
                points.len(),
                spec.r
            ));
        }
        for &point in &points {
            if !curve.is_on_curve(point, &mut setup_cost) {
                return Err(format!("{} enumeration escaped curve", spec.slug));
            }
        }
        let generator = points
            .iter()
            .copied()
            .filter(|point| *point != Point::Infinity)
            .min()
            .ok_or_else(|| format!("{} has no affine point", spec.slug))?;
        if curve.scalar_mul(spec.r, generator, &mut setup_cost)? != Point::Infinity {
            return Err(format!(
                "{} least point does not have frozen order",
                spec.slug
            ));
        }
        let indices: BTreeMap<Point, usize> = points
            .iter()
            .copied()
            .enumerate()
            .map(|(index, point)| (point, index))
            .collect();
        total_targets += spec.r as usize - 1;

        for level in LEVELS {
            let m = 1_u64 << level;
            let inverse = inverse_scalar(m % spec.r, spec.r, &mut scalar_mod_multiplications)?;
            if ((m as u128 * inverse as u128) % spec.r as u128) as u64 != 1 {
                return Err("scalar inverse certificate failed".to_string());
            }

            let mut preimage_counts = vec![0_usize; points.len()];
            for &source in &points {
                let target = curve.scalar_mul(m, source, &mut independent_cost)?;
                let index = *indices
                    .get(&target)
                    .ok_or("division map target escaped enumeration")?;
                preimage_counts[index] += 1;
            }

            let mut digest_input = format!(
                "{PROTOCOL}\0{}\0{}\0{}\0{}\0{}\0{}\n",
                spec.slug, spec.p, spec.a, spec.b, spec.r, level
            );
            let mut level_zero = 0_usize;
            let mut level_unique = 0_usize;
            let mut level_decoder_zero = 0_usize;
            let mut level_decoder_one = 0_usize;
            for scalar in 1..spec.r {
                let q = curve.scalar_mul(scalar, generator, &mut input_generation_cost)?;
                if parse_point_text(&point_text(q))? != q {
                    return Err("coordinate input serialization round-trip failed".to_string());
                }
                let evaluation = evaluate(curve, spec.r, q, level, inverse, &mut evaluator_cost)?;
                if parse_point_text(&point_text(evaluation.preimage))? != evaluation.preimage {
                    return Err("preimage serialization round-trip failed".to_string());
                }
                let q_index = *indices
                    .get(&q)
                    .ok_or("coordinate input escaped enumeration")?;
                let preimage_count = preimage_counts[q_index];
                if preimage_count != 1 || evaluation.preimage == Point::Infinity {
                    return Err(format!(
                        "{} level {level} non-unique rational preimage",
                        spec.slug
                    ));
                }
                level_zero += usize::from(evaluation.return_class_zero);
                level_unique += usize::from(preimage_count == 1);
                level_decoder_zero += usize::from(scalar % 2 == 0);
                level_decoder_one += usize::from(scalar % 2 == 1);
                digest_input.push_str(&format!(
                    "{}|{}|{}|{}|{}\n",
                    point_text(q),
                    point_text(evaluation.preimage),
                    preimage_count,
                    u8::from(evaluation.return_class_zero),
                    level
                ));
            }
            let cells = spec.r as usize - 1;
            total_cells += cells;
            total_zero += level_zero;
            total_unique += level_unique;
            decoder_zero_matches += level_decoder_zero;
            decoder_one_matches += level_decoder_one;
            let Point::Affine { x: gx, y: gy } = generator else {
                unreachable!()
            };
            curve_rows.push(format!(
                "{{\"slug\":\"{}\",\"p\":{},\"a\":{},\"b\":{},\"r\":{},\"generator\":[{},{}],\"level\":{},\"m\":{},\"inverse\":{},\"cells\":{},\"zero_classes\":{},\"unique_preimages\":{},\"decoder_zero_matches\":{},\"decoder_one_matches\":{},\"coordinate_digest\":\"{}\"}}",
                spec.slug, spec.p, spec.a, spec.b, spec.r, gx, gy, level, m, inverse, cells,
                level_zero, level_unique, level_decoder_zero, level_decoder_one,
                sha256_hex(digest_input.as_bytes())
            ));
        }
    }

    if total_targets != 1394
        || total_cells != 11152
        || total_zero != total_cells
        || total_unique != total_cells
    {
        return Err("frozen candidate census mismatch".to_string());
    }

    let mut histogram = BTreeMap::<(u64, u32, usize), usize>::new();
    let mut control_models = 0_usize;
    let mut control_cells = 0_usize;
    let mut control_zero = 0_usize;
    let mut control_nonzero = 0_usize;
    let mut first_zero_probe = None::<String>;
    let mut first_nonzero_probe = None::<String>;
    for p in CONTROL_PRIMES {
        for a in 0..p {
            for b in 0..p {
                if !nonsingular(p, a, b) {
                    continue;
                }
                control_models += 1;
                let curve = Curve { p, a, b };
                let points = curve.enumerate(&mut control_cost);
                let indices: BTreeMap<Point, usize> = points
                    .iter()
                    .copied()
                    .enumerate()
                    .map(|(index, point)| (point, index))
                    .collect();
                for level in 1_u32..=4 {
                    let m = 1_u64 << level;
                    let mut counts = vec![0_usize; points.len()];
                    for &source in &points {
                        let target = curve.scalar_mul(m, source, &mut control_cost)?;
                        counts[*indices
                            .get(&target)
                            .ok_or("control target escaped enumeration")?] += 1;
                    }
                    for (&q, count) in points.iter().zip(counts) {
                        control_cells += 1;
                        control_zero += usize::from(count > 0);
                        control_nonzero += usize::from(count == 0);
                        *histogram.entry((p, level, count)).or_default() += 1;
                        if count > 0 && first_zero_probe.is_none() {
                            first_zero_probe = Some(control_probe(p, a, b, q, level, count));
                        }
                        if count == 0 && first_nonzero_probe.is_none() {
                            first_nonzero_probe = Some(control_probe(p, a, b, q, level, count));
                        }
                    }
                }
            }
        }
    }
    if control_zero == 0 || control_nonzero == 0 {
        return Err("even-order control did not discriminate".to_string());
    }
    let control_probes = [
        first_zero_probe.ok_or("missing zero-class control probe")?,
        first_nonzero_probe.ok_or("missing nonzero-class control probe")?,
    ];
    let histogram_rows: Vec<String> = histogram
        .into_iter()
        .map(|((p, level, preimages), cells)| {
            format!("{{\"p\":{p},\"level\":{level},\"preimages\":{preimages},\"cells\":{cells}}}")
        })
        .collect();

    let class23_fixed = affine_fixed_count([[1, 0], [2, 1]], [0, 1]);
    let class27_fixed = affine_fixed_count([[1, 2], [2, 1]], [0, 1]);
    if class23_fixed != 0 || class27_fixed != 0 {
        return Err("affine no-fixed-point fixture failed".to_string());
    }

    let mut producer_total = setup_cost;
    producer_total.add_assign(input_generation_cost);
    producer_total.add_assign(evaluator_cost);
    producer_total.add_assign(independent_cost);
    producer_total.add_assign(control_cost);
    let result = format!(
        concat!(
            "{{\n",
            "  \"schema\":\"h116-return-cohomology-oos/v1\",\n",
            "  \"protocol_id\":\"{}\",\n",
            "  \"cohort_sha256\":\"{}\",\n",
            "  \"formal_scalar_oos_sha256\":\"{}\",\n",
            "  \"verdict\":\"RATIONAL_SUBGROUP_RETURN_CLASS_TRIVIAL\",\n",
            "  \"candidate\":{{\"curves\":4,\"targets\":{},\"levels\":8,\"cells\":{},\"zero_classes\":{},\"unique_preimages\":{},\"decoder_zero_matches\":{},\"decoder_one_matches\":{},\"exact_decoders\":0}},\n",
            "  \"curve_levels\":[{}],\n",
            "  \"even_order_control\":{{\"primes\":4,\"models\":{},\"cells\":{},\"zero_classes\":{},\"nonzero_classes\":{},\"probes\":[{}],\"histogram\":[{}]}},\n",
            "  \"affine_control\":{{\"class23_fixed_points\":{},\"class27_fixed_points\":{}}},\n",
            "  \"cost\":{{\"setup\":{},\"input_generation\":{},\"coordinate_evaluator\":{},\"independent_division_maps\":{},\"even_order_control\":{},\"scalar_mod_multiplications\":{},\"producer_total\":{}}}\n",
            "}}\n"
        ),
        PROTOCOL,
        COHORT_SHA256,
        OOS_SHA256,
        total_targets,
        total_cells,
        total_zero,
        total_unique,
        decoder_zero_matches,
        decoder_one_matches,
        curve_rows.join(","),
        control_models,
        control_cells,
        control_zero,
        control_nonzero,
        control_probes.join(","),
        histogram_rows.join(","),
        class23_fixed,
        class27_fixed,
        setup_cost.json(),
        input_generation_cost.json(),
        evaluator_cost.json(),
        independent_cost.json(),
        control_cost.json(),
        scalar_mod_multiplications,
        producer_total.json()
    );
    Ok((result, producer_total))
}

fn selftest() -> Result<(), String> {
    if sha256_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("SHA-256 self-test failed".to_string());
    }
    let curve = Curve { p: 5, a: 1, b: 1 };
    let mut count = Counter::default();
    let points = curve.enumerate(&mut count);
    let set: BTreeSet<Point> = points.iter().copied().collect();
    for &left in &points {
        if curve.add(left, curve.neg(left), &mut count)? != Point::Infinity {
            return Err("point inverse self-test failed".to_string());
        }
        for &right in &points {
            if !set.contains(&curve.add(left, right, &mut count)?) {
                return Err("point closure self-test failed".to_string());
            }
        }
    }
    let mut scalar_cost = 0;
    if inverse_scalar(4, 7, &mut scalar_cost)? != 2 {
        return Err("scalar inverse self-test failed".to_string());
    }
    if affine_fixed_count([[1, 0], [2, 1]], [0, 1]) != 0
        || affine_fixed_count([[1, 2], [2, 1]], [0, 1]) != 0
    {
        return Err("affine fixture self-test failed".to_string());
    }
    println!(
        "h116 return-cohomology OOS selftest: pass points={} closure_checks={}",
        points.len(),
        points.len() * points.len()
    );
    Ok(())
}

fn real_main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, command, cohort, oos, output] if command == "run" => {
            let (result, _) = scientific_result(Path::new(cohort), Path::new(oos))?;
            fs::write(output, result.as_bytes()).map_err(|error| format!("{output}: {error}"))?;
            println!("h116 return-cohomology OOS: wrote {output} sha256={}", sha256_hex(result.as_bytes()));
            Ok(())
        }
        _ => Err("usage: h116_return_cohomology_oos --selftest | run COHORT_V2.json FORMAL_SCALAR_OOS_RESULT.json RESULT.json".to_string()),
    }
}

fn main() {
    if let Err(error) = real_main() {
        eprintln!("h116 return-cohomology OOS error: {error}");
        std::process::exit(1);
    }
}
