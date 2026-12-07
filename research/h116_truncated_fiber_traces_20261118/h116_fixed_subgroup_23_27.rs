#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

const FEATURES: usize = 8;
const TARGETS: usize = 1520;
const MODELS: usize = 11984;
const REPLICATES: usize = 4096;
const MASTER: [u8; 32] = [
    0xc7, 0x10, 0x0b, 0x39, 0xe7, 0x59, 0x0f, 0xf5, 0x63, 0x7d, 0x19, 0x8c, 0x8d, 0x96, 0x3c, 0xce,
    0xeb, 0x2a, 0xde, 0xda, 0x4b, 0x95, 0x43, 0x8f, 0x2c, 0xa6, 0x2a, 0x17, 0xeb, 0xdb, 0xfd, 0x8e,
];
const SHUFFLE_DOMAIN: &[u8] = b"h116-fixed-subgroup-23-27/shuffle/v1";
const PLACEBO_DOMAIN: &[u8] = b"h116-fixed-subgroup-23-27/placebo/v1";

#[derive(Clone, Copy)]
struct CurveDef {
    slug: &'static str,
    p: u64,
    order: u64,
}

const CURVES: [CurveDef; 5] = [
    CurveDef {
        slug: "h116-fp107-a1-b25-r127-d3",
        p: 107,
        order: 127,
    },
    CurveDef {
        slug: "h116-fp211-a1-b148-r197-d4",
        p: 211,
        order: 197,
    },
    CurveDef {
        slug: "h116-fp241-a1-b57-r257-d4",
        p: 241,
        order: 257,
    },
    CurveDef {
        slug: "h116-fp431-a1-b111-r397-d3",
        p: 431,
        order: 397,
    },
    CurveDef {
        slug: "h116-fp587-a1-b204-r547-d3",
        p: 587,
        order: 547,
    },
];

#[derive(Clone)]
struct Target {
    parity: u8,
    bits: [i8; FEATURES],
    placebo: [i8; FEATURES],
}

#[derive(Clone, Copy)]
struct Rule {
    feature: usize,
    polarity: u8,
    coverage: usize,
    matches: usize,
    statistic: (u128, u128),
}

#[derive(Clone, Copy)]
enum Arm {
    Candidate,
    Signature,
    Placebo,
}

#[derive(Default)]
struct Counts {
    admitted_models: usize,
    point_enumerations: usize,
    twist_point_enumerations: usize,
    twist_sign_checks: usize,
    class23: usize,
    class27: usize,
    class30_control: usize,
}

fn number(field: &str, name: &str, line: usize) -> Result<u64, String> {
    field
        .parse::<u64>()
        .map_err(|error| format!("line {line} invalid {name}: {error}"))
}

fn signed(field: &str, name: &str, line: usize) -> Result<i64, String> {
    field
        .parse::<i64>()
        .map_err(|error| format!("line {line} invalid {name}: {error}"))
}

fn sha256_hex(bytes: &[u8]) -> String {
    sha256_impl::sha256(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn curve_index(slug: &str) -> Option<usize> {
    CURVES.iter().position(|curve| curve.slug == slug)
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

fn prediction(target: &Target, feature: usize, polarity: u8, arm: Arm) -> Option<u8> {
    let bit = match arm {
        Arm::Candidate | Arm::Signature => target.bits[feature],
        Arm::Placebo => target.placebo[feature],
    };
    if bit < 0 {
        None
    } else if matches!(arm, Arm::Signature) {
        Some(polarity)
    } else {
        Some((bit as u8) ^ polarity)
    }
}

fn score(targets: &[Target], labels: &[u8], feature: usize, polarity: u8, arm: Arm) -> Rule {
    let mut coverage = 0;
    let mut matches = 0;
    for (target, &label) in targets.iter().zip(labels) {
        if let Some(bit) = prediction(target, feature, polarity, arm) {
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

fn select(targets: &[Target], labels: &[u8], arm: Arm) -> Rule {
    let mut best = score(targets, labels, 0, 0, arm);
    for feature in 0..FEATURES {
        for polarity in 0..=1 {
            let rule = score(targets, labels, feature, polarity, arm);
            let order = compare_ratio(rule.statistic, best.statistic)
                .then_with(|| rule.coverage.cmp(&best.coverage))
                .then_with(|| best.feature.cmp(&rule.feature))
                .then_with(|| best.polarity.cmp(&rule.polarity));
            if order == Ordering::Greater {
                best = rule;
            }
        }
    }
    best
}

fn child_seed(domain: &[u8], slug: &str, replicate: Option<u32>, feature: Option<u8>) -> u64 {
    let mut bytes = Vec::new();
    bytes.extend_from_slice(domain);
    bytes.push(0);
    bytes.extend_from_slice(&MASTER);
    if let Some(value) = replicate {
        bytes.extend_from_slice(&value.to_be_bytes());
    }
    bytes.extend_from_slice(&(slug.len() as u16).to_be_bytes());
    bytes.extend_from_slice(slug.as_bytes());
    if let Some(value) = feature {
        bytes.push(value);
    }
    let digest = sha256_impl::sha256(&bytes);
    u64::from_be_bytes(digest[..8].try_into().expect("eight digest bytes"))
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

fn affine_fixture(matrix: [[u8; 2]; 2], translation: [u8; 2]) -> (usize, Vec<usize>) {
    let mut fixed = 0;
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
    let mut cycles = Vec::new();
    let mut seen = [false; 16];
    for start in 0..16 {
        if seen[start] {
            continue;
        }
        let mut length = 0;
        let mut point = start;
        while !seen[point] {
            seen[point] = true;
            point = permutation[point];
            length += 1;
        }
        cycles.push(length);
    }
    cycles.sort_unstable();
    (fixed, cycles)
}

fn kernel_count(matrix: [[u8; 2]; 2], sign: i8) -> usize {
    let mut count = 0;
    for x in 0..4_u8 {
        for y in 0..4_u8 {
            let image = [
                (matrix[0][0] * x + matrix[0][1] * y) % 4,
                (matrix[1][0] * x + matrix[1][1] * y) % 4,
            ];
            let target = if sign == 1 {
                [x, y]
            } else {
                [(4 - x) % 4, (4 - y) % 4]
            };
            count += usize::from(image == target);
        }
    }
    count
}

fn build_target_index() -> (Vec<Target>, Vec<Vec<usize>>, BTreeMap<(usize, u64), usize>) {
    let mut targets = Vec::with_capacity(TARGETS);
    let mut groups = vec![Vec::new(); CURVES.len()];
    let mut lookup = BTreeMap::new();
    for (curve_index, curve) in CURVES.iter().enumerate() {
        for scalar in 1..curve.order {
            let index = targets.len();
            lookup.insert((curve_index, scalar), index);
            groups[curve_index].push(index);
            targets.push(Target {
                parity: (scalar % 2) as u8,
                bits: [-1; FEATURES],
                placebo: [-1; FEATURES],
            });
        }
    }
    (targets, groups, lookup)
}

fn load_ledger(path: &Path) -> Result<(Vec<Target>, Vec<Vec<usize>>, Counts), String> {
    let text = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines = text.lines();
    if lines.next() != Some("schema=h116-twist-anti-fixed-model-ledger/v1") {
        return Err("wrong geometry-ledger schema".to_string());
    }
    let expected_header = "slug\tscalar\tfeature\tp\ta\tb\ttrace\tpoints\te2\te4\thalves\tquarters\tchildren\tall_quadratic\td\ttwist_a\ttwist_b\ttwist_trace\ttwist_points\ttwist_e2\ttwist_e4\ttwist_sign_checks\tcandidate_class\tpredecessor_class\tfirst_pair_class";
    if lines.next() != Some(expected_header) {
        return Err("wrong geometry-ledger header".to_string());
    }
    let (mut targets, groups, lookup) = build_target_index();
    let mut seen = BTreeSet::new();
    let mut counts = Counts::default();
    for (offset, line) in lines.enumerate() {
        let line_number = offset + 3;
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 25 {
            return Err(format!("line {line_number} has {} fields", fields.len()));
        }
        let curve_index =
            curve_index(fields[0]).ok_or_else(|| format!("line {line_number} unknown slug"))?;
        let curve = CURVES[curve_index];
        let scalar = number(fields[1], "scalar", line_number)?;
        let feature = number(fields[2], "feature", line_number)? as usize;
        let p = number(fields[3], "p", line_number)?;
        let trace = signed(fields[6], "trace", line_number)?;
        let points = number(fields[7], "points", line_number)? as usize;
        let e2 = number(fields[8], "e2", line_number)? as usize;
        let e4 = number(fields[9], "e4", line_number)? as usize;
        let halves = number(fields[10], "halves", line_number)? as usize;
        let quarters = number(fields[11], "quarters", line_number)? as usize;
        let children = fields[12];
        let all_quadratic = number(fields[13], "all_quadratic", line_number)?;
        let twist_trace = signed(fields[17], "twist_trace", line_number)?;
        let twist_points = number(fields[18], "twist_points", line_number)? as usize;
        let twist_e2 = number(fields[19], "twist_e2", line_number)? as usize;
        let twist_e4 = number(fields[20], "twist_e4", line_number)? as usize;
        let sign_checks = number(fields[21], "twist_sign_checks", line_number)? as usize;
        if p != curve.p || scalar == 0 || scalar >= curve.order || feature >= FEATURES {
            return Err(format!("line {line_number} target identity mismatch"));
        }
        if !seen.insert((curve_index, scalar, feature)) {
            return Err(format!("line {line_number} duplicate model"));
        }
        if all_quadratic > 1
            || trace != p as i64 + 1 - points as i64
            || twist_trace != p as i64 + 1 - twist_points as i64
            || points + twist_points != 2 * (p as usize + 1)
            || trace + twist_trace != 0
            || e2 != twist_e2
            || sign_checks != twist_e4
        {
            return Err(format!(
                "line {line_number} ordinary/twist control mismatch"
            ));
        }
        let signature = all_quadratic == 0 && halves == 0 && quarters == 0 && children.is_empty();
        let target_index = *lookup
            .get(&(curve_index, scalar))
            .ok_or("target lookup failed")?;
        if signature && p % 4 == 1 && trace.rem_euclid(4) == 2 {
            if e2 != 4 || twist_e2 != 4 {
                return Err(format!(
                    "line {line_number} candidate lacks full rational E[2]"
                ));
            }
            let class = match (e4, twist_e4) {
                (8, 4) => 23,
                (4, 8) => 27,
                pair => {
                    return Err(format!(
                        "line {line_number} invalid reciprocal E[4] pair {pair:?}"
                    ))
                }
            };
            targets[target_index].bits[feature] = if class == 23 { 0 } else { 1 };
            counts.class23 += usize::from(class == 23);
            counts.class27 += usize::from(class == 27);
        } else if signature && p % 4 == 3 && trace.rem_euclid(4) == 0 && (e4, twist_e4) == (4, 4) {
            counts.class30_control += 1;
        }
        counts.admitted_models += 1;
        counts.point_enumerations += points;
        counts.twist_point_enumerations += twist_points;
        counts.twist_sign_checks += sign_checks;
    }
    if counts.admitted_models != MODELS
        || targets.len() != TARGETS
        || groups.iter().map(Vec::len).sum::<usize>() != TARGETS
    {
        return Err("frozen model/target census mismatch".to_string());
    }
    Ok((targets, groups, counts))
}

fn prepare_placebo_and_receipt(
    targets: &mut [Target],
    groups: &[Vec<usize>],
    path: &Path,
) -> Result<(String, usize), String> {
    let mut writer = BufWriter::new(File::create(path).map_err(|error| error.to_string())?);
    writeln!(writer, "schema=h116-fixed-subgroup-23-27-seed-streams/v1")
        .map_err(|error| error.to_string())?;
    writeln!(
        writer,
        "kind\treplicate\tslug\tfeature\tchild_seed_u64\tcovered_count\toffset"
    )
    .map_err(|error| error.to_string())?;
    let mut rows = 0;
    for replicate in 0..REPLICATES as u32 {
        for (curve_index, curve) in CURVES.iter().enumerate() {
            let seed = child_seed(SHUFFLE_DOMAIN, curve.slug, Some(replicate), None);
            writeln!(
                writer,
                "shuffle\t{replicate}\t{}\t-1\t{seed}\t{}\t0",
                curve.slug,
                groups[curve_index].len()
            )
            .map_err(|error| error.to_string())?;
            rows += 1;
        }
    }
    for (curve_index, curve) in CURVES.iter().enumerate() {
        for feature in 0..FEATURES {
            let covered: Vec<usize> = groups[curve_index]
                .iter()
                .copied()
                .filter(|&index| targets[index].bits[feature] >= 0)
                .collect();
            let seed = child_seed(PLACEBO_DOMAIN, curve.slug, None, Some(feature as u8));
            let offset = if covered.len() < 2 {
                0
            } else {
                1 + seed as usize % (covered.len() - 1)
            };
            let bits: Vec<i8> = covered
                .iter()
                .map(|&index| targets[index].bits[feature])
                .collect();
            for (position, &index) in covered.iter().enumerate() {
                targets[index].placebo[feature] = bits[(position + offset) % bits.len()];
            }
            writeln!(
                writer,
                "placebo\t-1\t{}\t{feature}\t{seed}\t{}\t{offset}",
                curve.slug,
                covered.len()
            )
            .map_err(|error| error.to_string())?;
            rows += 1;
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    let digest = sha256_hex(&fs::read(path).map_err(|error| error.to_string())?);
    Ok((digest, rows))
}

fn rule_json(rule: Rule, exceedances: usize) -> String {
    let p = (exceedances + 1) as f64 / (REPLICATES + 1) as f64;
    format!(
        "{{\"feature\":{},\"polarity\":{},\"coverage\":{},\"matches\":{},\"statistic_numerator\":{},\"statistic_denominator\":{},\"shuffle_exceedances\":{},\"familywise_empirical_p\":{p:.12}}}",
        rule.feature, rule.polarity, rule.coverage, rule.matches, rule.statistic.0, rule.statistic.1, exceedances
    )
}

fn feature_json(targets: &[Target], labels: &[u8], arm: Arm) -> String {
    (0..FEATURES)
        .map(|feature| {
            let p0 = score(targets, labels, feature, 0, arm);
            let p1 = score(targets, labels, feature, 1, arm);
            format!(
                "{{\"feature\":{feature},\"coverage\":{},\"matches_p0\":{},\"matches_p1\":{}}}",
                p0.coverage, p0.matches, p1.matches
            )
        })
        .collect::<Vec<_>>()
        .join(",")
}

fn run(output: &Path, ledger: &Path, seed_receipt: &Path) -> Result<(), String> {
    let (mut targets, groups, counts) = load_ledger(ledger)?;
    let (seed_sha, seed_rows) = prepare_placebo_and_receipt(&mut targets, &groups, seed_receipt)?;
    if seed_rows != CURVES.len() * REPLICATES + CURVES.len() * FEATURES {
        return Err("seed-stream row count mismatch".to_string());
    }
    let labels: Vec<u8> = targets.iter().map(|target| target.parity).collect();
    let selected = select(&targets, &labels, Arm::Candidate);
    let signature = select(&targets, &labels, Arm::Signature);
    let placebo = select(&targets, &labels, Arm::Placebo);
    let exact_rules = (0..FEATURES)
        .flat_map(|feature| (0..=1).map(move |polarity| (feature, polarity)))
        .filter(|&(feature, polarity)| {
            let rule = score(&targets, &labels, feature, polarity, Arm::Candidate);
            rule.coverage == TARGETS && rule.matches == TARGETS
        })
        .count();
    let covered_exact_rules = (0..FEATURES)
        .flat_map(|feature| (0..=1).map(move |polarity| (feature, polarity)))
        .filter(|&(feature, polarity)| {
            let rule = score(&targets, &labels, feature, polarity, Arm::Candidate);
            rule.coverage > 0 && rule.matches == rule.coverage
        })
        .count();
    let mut exceed = [0_usize; 3];
    for replicate in 0..REPLICATES as u32 {
        let mut shuffled = vec![0_u8; TARGETS];
        for (curve_index, curve) in CURVES.iter().enumerate() {
            let mut values: Vec<u8> = groups[curve_index]
                .iter()
                .map(|&index| labels[index])
                .collect();
            let mut state = child_seed(SHUFFLE_DOMAIN, curve.slug, Some(replicate), None);
            shuffle(&mut values, &mut state);
            for (&index, value) in groups[curve_index].iter().zip(values) {
                shuffled[index] = value;
            }
        }
        for (slot, (arm, observed)) in [
            (Arm::Candidate, selected),
            (Arm::Signature, signature),
            (Arm::Placebo, placebo),
        ]
        .into_iter()
        .enumerate()
        {
            exceed[slot] += usize::from(
                compare_ratio(
                    select(&targets, &shuffled, arm).statistic,
                    observed.statistic,
                ) != Ordering::Less,
            );
        }
    }
    let mut per_curve = Vec::new();
    for (curve_index, curve) in CURVES.iter().enumerate() {
        let mut coverage = 0;
        let mut matches = 0;
        for &index in &groups[curve_index] {
            if let Some(bit) = prediction(
                &targets[index],
                selected.feature,
                selected.polarity,
                Arm::Candidate,
            ) {
                coverage += 1;
                matches += usize::from(bit == labels[index]);
            }
        }
        per_curve.push(format!(
            "{{\"slug\":\"{}\",\"targets\":{},\"coverage\":{coverage},\"matches\":{matches}}}",
            curve.slug,
            groups[curve_index].len()
        ));
    }
    let outcome = if exact_rules > 0 {
        "TOTAL_EXACT"
    } else if covered_exact_rules > 0 {
        "COVERED_EXACT"
    } else {
        "CALIBRATED_NONEXACT"
    };
    let selected_json = rule_json(selected, exceed[0]);
    let signature_json = rule_json(signature, exceed[1]);
    let placebo_json = rule_json(placebo, exceed[2]);
    let candidate_features = feature_json(&targets, &labels, Arm::Candidate);
    let signature_features = feature_json(&targets, &labels, Arm::Signature);
    let placebo_features = feature_json(&targets, &labels, Arm::Placebo);
    let json = format!(
        concat!(
            "{{\n  \"schema\":\"h116-fixed-subgroup-23-27/v1\",\n",
            "  \"protocol_id\":\"H116-CHIRAL-FROBENIUS-FIXED-SUBGROUP-23-27-006\",\n",
            "  \"targets\":{},\n  \"curves\":5,\n  \"ordered_features\":{},\n",
            "  \"admitted_models\":{},\n  \"point_enumerations\":{},\n  \"twist_point_enumerations\":{},\n  \"twist_sign_checks\":{},\n",
            "  \"ordinary_e4_checks\":{},\n  \"twist_e4_checks\":{},\n  \"shuffle_replicates\":{},\n",
            "  \"seed_stream_rows\":{},\n  \"seed_stream_sha256\":\"{}\",\n",
            "  \"class_counts\":{{\"23\":{},\"27\":{},\"30_control\":{}}},\n",
            "  \"selected\":{},\n  \"signature_control\":{},\n  \"cyclic_placebo\":{},\n",
            "  \"exact_rules\":{},\n  \"covered_exact_rules\":{},\n",
            "  \"outcome\":\"{}\",\n",
            "  \"features\":[{}],\n  \"signature_features\":[{}],\n",
            "  \"placebo_features\":[{}],\n  \"per_curve\":[{}]\n}}\n"
        ),
        TARGETS,
        FEATURES,
        counts.admitted_models,
        counts.point_enumerations,
        counts.twist_point_enumerations,
        counts.twist_sign_checks,
        counts.admitted_models,
        counts.admitted_models,
        REPLICATES,
        seed_rows,
        seed_sha,
        counts.class23,
        counts.class27,
        counts.class30_control,
        selected_json,
        signature_json,
        placebo_json,
        exact_rules,
        covered_exact_rules,
        outcome,
        candidate_features,
        signature_features,
        placebo_features,
        per_curve.join(",")
    );
    fs::write(output, json).map_err(|error| error.to_string())?;
    println!(
        "h116 fixed-subgroup 23/27: feature={} polarity={} coverage={} matches={}",
        selected.feature, selected.polarity, selected.coverage, selected.matches
    );
    Ok(())
}

fn selftest() -> Result<(), String> {
    let class23 = [[1, 0], [2, 1]];
    let class27 = [[1, 2], [2, 1]];
    if kernel_count(class23, 1) != 8
        || kernel_count(class23, -1) != 4
        || kernel_count(class27, 1) != 4
        || kernel_count(class27, -1) != 8
    {
        return Err("reciprocal finite-module fixture failed".to_string());
    }
    let fixture23 = affine_fixture(class23, [0, 1]);
    let fixture27 = affine_fixture(class27, [0, 1]);
    if fixture23 != (0, vec![4; 4]) || fixture27 != (0, vec![4; 4]) {
        return Err("affine class-23/27 signature fixture failed".to_string());
    }
    if sha256_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("SHA-256 fixture failed".to_string());
    }
    let mut targets = Vec::new();
    for (index, bit) in [0_i8, 1, 0, 1].into_iter().enumerate() {
        let mut bits = [-1; FEATURES];
        bits[0] = bit;
        targets.push(Target {
            parity: (index % 2) as u8,
            bits,
            placebo: bits,
        });
    }
    let labels: Vec<u8> = targets.iter().map(|target| target.parity).collect();
    let planted = select(&targets, &labels, Arm::Candidate);
    let control = select(&targets, &labels, Arm::Signature);
    if planted.coverage != 4
        || planted.matches != 4
        || control.coverage != 4
        || control.matches != 2
    {
        return Err("planted scorer/signature control fixture failed".to_string());
    }
    let shuffle_a = child_seed(SHUFFLE_DOMAIN, CURVES[0].slug, Some(0), None);
    let shuffle_b = child_seed(SHUFFLE_DOMAIN, CURVES[0].slug, Some(1), None);
    let placebo = child_seed(PLACEBO_DOMAIN, CURVES[0].slug, None, Some(0));
    if shuffle_a == shuffle_b || shuffle_a == placebo {
        return Err("domain-separated seed fixture failed".to_string());
    }
    println!("h116 fixed-subgroup 23/27 selftest: pass fixed=8,4 anti=4,8 cycles=4x4");
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, output, ledger, seeds] if flag == "--run" => {
            run(Path::new(output), Path::new(ledger), Path::new(seeds))
        }
        _ => Err("usage: h116_fixed_subgroup_23_27 --selftest | --run OUTPUT.json GEOMETRY.tsv SEEDS.tsv".to_string()),
    };
    if let Err(error) = result {
        eprintln!("h116 fixed-subgroup 23/27 error: {error}");
        std::process::exit(1);
    }
}
