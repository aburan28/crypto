#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod digest;

use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

const FEATURE_COUNT: usize = 8;
const TARGET_COUNT: usize = 1520;
const MODEL_COUNT: usize = 11984;
const SHUFFLES: usize = 4096;
const ROOT_SEED: [u8; 32] = [
    0xc7, 0x10, 0x0b, 0x39, 0xe7, 0x59, 0x0f, 0xf5, 0x63, 0x7d, 0x19, 0x8c, 0x8d, 0x96, 0x3c, 0xce,
    0xeb, 0x2a, 0xde, 0xda, 0x4b, 0x95, 0x43, 0x8f, 0x2c, 0xa6, 0x2a, 0x17, 0xeb, 0xdb, 0xfd, 0x8e,
];

#[derive(Clone, Copy)]
struct Curve {
    name: &'static str,
    p: u64,
    r: u64,
    start: usize,
}

const PANEL: [Curve; 5] = [
    Curve {
        name: "h116-fp107-a1-b25-r127-d3",
        p: 107,
        r: 127,
        start: 0,
    },
    Curve {
        name: "h116-fp211-a1-b148-r197-d4",
        p: 211,
        r: 197,
        start: 126,
    },
    Curve {
        name: "h116-fp241-a1-b57-r257-d4",
        p: 241,
        r: 257,
        start: 322,
    },
    Curve {
        name: "h116-fp431-a1-b111-r397-d3",
        p: 431,
        r: 397,
        start: 578,
    },
    Curve {
        name: "h116-fp587-a1-b204-r547-d3",
        p: 587,
        r: 547,
        start: 974,
    },
];

#[derive(Clone)]
struct Case {
    label: u8,
    candidate: [i8; FEATURE_COUNT],
    placebo: [i8; FEATURE_COUNT],
}

#[derive(Clone, Copy)]
struct Measure {
    feature: usize,
    polarity: u8,
    covered: usize,
    correct: usize,
    ratio: (u128, u128),
}

#[derive(Clone, Copy)]
enum Channel {
    Candidate,
    Constant,
    Placebo,
}

#[derive(Default)]
struct Totals {
    rows: usize,
    points: usize,
    twist_points: usize,
    sign_checks: usize,
    class23: usize,
    class27: usize,
    class30: usize,
}

fn hex_hash(data: &[u8]) -> String {
    digest::sha256(data)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn parse_u64(value: &str, field: &str, line: usize) -> Result<u64, String> {
    value
        .parse()
        .map_err(|error| format!("line {line}: bad {field}: {error}"))
}

fn parse_i64(value: &str, field: &str, line: usize) -> Result<i64, String> {
    value
        .parse()
        .map_err(|error| format!("line {line}: bad {field}: {error}"))
}

fn panel_index(name: &str) -> Option<usize> {
    PANEL.iter().position(|curve| curve.name == name)
}

fn target_slot(curve: usize, scalar: u64) -> Result<usize, String> {
    let spec = PANEL[curve];
    if scalar == 0 || scalar >= spec.r {
        return Err("scalar outside frozen target range".to_string());
    }
    Ok(spec.start + scalar as usize - 1)
}

fn empty_cases() -> Vec<Case> {
    let mut cases = Vec::with_capacity(TARGET_COUNT);
    for curve in PANEL {
        for scalar in 1..curve.r {
            cases.push(Case {
                label: (scalar % 2) as u8,
                candidate: [-1; FEATURE_COUNT],
                placebo: [-1; FEATURE_COUNT],
            });
        }
    }
    cases
}

fn read_geometry(path: &Path) -> Result<(Vec<Case>, Totals), String> {
    let source = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut iterator = source.lines();
    if iterator.next() != Some("schema=h116-twist-anti-fixed-model-ledger/v1") {
        return Err("geometry schema rejected".to_string());
    }
    let header = "slug\tscalar\tfeature\tp\ta\tb\ttrace\tpoints\te2\te4\thalves\tquarters\tchildren\tall_quadratic\td\ttwist_a\ttwist_b\ttwist_trace\ttwist_points\ttwist_e2\ttwist_e4\ttwist_sign_checks\tcandidate_class\tpredecessor_class\tfirst_pair_class";
    if iterator.next() != Some(header) {
        return Err("geometry columns rejected".to_string());
    }
    let mut cases = empty_cases();
    let mut identities = BTreeSet::new();
    let mut totals = Totals::default();
    for (row_number, record) in iterator.enumerate() {
        let line = row_number + 3;
        let columns: Vec<&str> = record.split('\t').collect();
        if columns.len() != 25 {
            return Err(format!("line {line}: expected 25 columns"));
        }
        let curve = panel_index(columns[0]).ok_or_else(|| format!("line {line}: unknown curve"))?;
        let scalar = parse_u64(columns[1], "scalar", line)?;
        let feature = parse_u64(columns[2], "feature", line)? as usize;
        let prime = parse_u64(columns[3], "prime", line)?;
        let trace = parse_i64(columns[6], "trace", line)?;
        let points = parse_u64(columns[7], "points", line)? as usize;
        let e2 = parse_u64(columns[8], "e2", line)? as usize;
        let e4 = parse_u64(columns[9], "e4", line)? as usize;
        let halves = parse_u64(columns[10], "halves", line)? as usize;
        let quarters = parse_u64(columns[11], "quarters", line)? as usize;
        let children_empty = columns[12].is_empty();
        let quadratic = parse_u64(columns[13], "all_quadratic", line)?;
        let twist_trace = parse_i64(columns[17], "twist_trace", line)?;
        let twist_points = parse_u64(columns[18], "twist_points", line)? as usize;
        let twist_e2 = parse_u64(columns[19], "twist_e2", line)? as usize;
        let twist_e4 = parse_u64(columns[20], "twist_e4", line)? as usize;
        let sign_checks = parse_u64(columns[21], "twist_sign_checks", line)? as usize;
        if feature >= FEATURE_COUNT || prime != PANEL[curve].p {
            return Err(format!("line {line}: identity fields rejected"));
        }
        let slot = target_slot(curve, scalar)?;
        if !identities.insert((slot, feature)) {
            return Err(format!("line {line}: duplicate curve/scalar/feature"));
        }
        if quadratic > 1
            || trace != prime as i64 + 1 - points as i64
            || twist_trace != prime as i64 + 1 - twist_points as i64
            || points + twist_points != 2 * (prime as usize + 1)
            || trace != -twist_trace
            || e2 != twist_e2
            || sign_checks != twist_e4
        {
            return Err(format!("line {line}: twist invariant rejected"));
        }
        let four_cycle_signature = quadratic == 0 && halves == 0 && quarters == 0 && children_empty;
        if four_cycle_signature && prime % 4 == 1 && trace.rem_euclid(4) == 2 {
            if e2 != 4 || twist_e2 != 4 {
                return Err(format!("line {line}: two-torsion gate rejected"));
            }
            match (e4, twist_e4) {
                (8, 4) => {
                    cases[slot].candidate[feature] = 0;
                    totals.class23 += 1;
                }
                (4, 8) => {
                    cases[slot].candidate[feature] = 1;
                    totals.class27 += 1;
                }
                pair => return Err(format!("line {line}: reciprocal pair rejected: {pair:?}")),
            }
        } else if four_cycle_signature
            && prime % 4 == 3
            && trace.rem_euclid(4) == 0
            && (e4, twist_e4) == (4, 4)
        {
            totals.class30 += 1;
        }
        totals.rows += 1;
        totals.points += points;
        totals.twist_points += twist_points;
        totals.sign_checks += sign_checks;
    }
    if cases.len() != TARGET_COUNT || totals.rows != MODEL_COUNT {
        return Err("complete frozen census rejected".to_string());
    }
    Ok((cases, totals))
}

fn stream_seed(domain: &[u8], curve: Curve, replicate: Option<u32>, feature: Option<u8>) -> u64 {
    let mut input = domain.to_vec();
    input.push(0);
    input.extend_from_slice(&ROOT_SEED);
    if let Some(index) = replicate {
        input.extend_from_slice(&index.to_be_bytes());
    }
    input.extend_from_slice(&(curve.name.len() as u16).to_be_bytes());
    input.extend_from_slice(curve.name.as_bytes());
    if let Some(index) = feature {
        input.push(index);
    }
    let hash = digest::sha256(&input);
    u64::from_be_bytes(hash[0..8].try_into().expect("eight bytes"))
}

fn make_seed_receipt(cases: &mut [Case]) -> String {
    let mut receipt = String::from(
        "schema=h116-fixed-subgroup-23-27-seed-streams/v1\nkind\treplicate\tslug\tfeature\tchild_seed_u64\tcovered_count\toffset\n",
    );
    for replicate in 0..SHUFFLES as u32 {
        for curve in PANEL {
            let seed = stream_seed(
                b"h116-fixed-subgroup-23-27/shuffle/v1",
                curve,
                Some(replicate),
                None,
            );
            let count = (curve.r - 1) as usize;
            receipt.push_str(&format!(
                "shuffle\t{replicate}\t{}\t-1\t{seed}\t{count}\t0\n",
                curve.name
            ));
        }
    }
    for curve in PANEL {
        let target_range = curve.start..curve.start + (curve.r - 1) as usize;
        for feature in 0..FEATURE_COUNT {
            let locations: Vec<usize> = target_range
                .clone()
                .filter(|&slot| cases[slot].candidate[feature] >= 0)
                .collect();
            let seed = stream_seed(
                b"h116-fixed-subgroup-23-27/placebo/v1",
                curve,
                None,
                Some(feature as u8),
            );
            let rotation = if locations.len() < 2 {
                0
            } else {
                1 + seed as usize % (locations.len() - 1)
            };
            let values: Vec<i8> = locations
                .iter()
                .map(|&slot| cases[slot].candidate[feature])
                .collect();
            for (position, &slot) in locations.iter().enumerate() {
                cases[slot].placebo[feature] = values[(position + rotation) % values.len()];
            }
            receipt.push_str(&format!(
                "placebo\t-1\t{}\t{feature}\t{seed}\t{}\t{rotation}\n",
                curve.name,
                locations.len()
            ));
        }
    }
    receipt
}

fn strength(correct: usize, covered: usize) -> (u128, u128) {
    let excess = 2_i128 * correct as i128 - covered as i128;
    if excess <= 0 || covered == 0 {
        (0, 1)
    } else {
        ((excess as u128).pow(2), covered as u128)
    }
}

fn fraction_order(left: (u128, u128), right: (u128, u128)) -> Ordering {
    (left.0 * right.1).cmp(&(right.0 * left.1))
}

fn predict(case: &Case, feature: usize, polarity: u8, channel: Channel) -> Option<u8> {
    let raw = match channel {
        Channel::Candidate | Channel::Constant => case.candidate[feature],
        Channel::Placebo => case.placebo[feature],
    };
    if raw < 0 {
        None
    } else if matches!(channel, Channel::Constant) {
        Some(polarity)
    } else {
        Some(raw as u8 ^ polarity)
    }
}

fn measure(
    cases: &[Case],
    labels: &[u8],
    feature: usize,
    polarity: u8,
    channel: Channel,
) -> Measure {
    let mut covered = 0;
    let mut correct = 0;
    for (case, &label) in cases.iter().zip(labels) {
        if let Some(value) = predict(case, feature, polarity, channel) {
            covered += 1;
            correct += usize::from(value == label);
        }
    }
    Measure {
        feature,
        polarity,
        covered,
        correct,
        ratio: strength(correct, covered),
    }
}

fn best(cases: &[Case], labels: &[u8], channel: Channel) -> Measure {
    let mut winner = measure(cases, labels, 0, 0, channel);
    for feature in 0..FEATURE_COUNT {
        for polarity in 0..=1 {
            let challenger = measure(cases, labels, feature, polarity, channel);
            let better = fraction_order(challenger.ratio, winner.ratio)
                .then_with(|| challenger.covered.cmp(&winner.covered))
                .then_with(|| winner.feature.cmp(&challenger.feature))
                .then_with(|| winner.polarity.cmp(&challenger.polarity));
            if better == Ordering::Greater {
                winner = challenger;
            }
        }
    }
    winner
}

fn next_random(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d049bb133111eb);
    value ^ (value >> 31)
}

fn permute(values: &mut [u8], state: &mut u64) {
    let mut end = values.len();
    while end > 1 {
        end -= 1;
        let other = (next_random(state) % (end as u64 + 1)) as usize;
        values.swap(end, other);
    }
}

fn measure_json(value: Measure, exceedances: usize) -> String {
    let probability = (exceedances + 1) as f64 / (SHUFFLES + 1) as f64;
    format!(
        "{{\"feature\":{},\"polarity\":{},\"coverage\":{},\"matches\":{},\"statistic_numerator\":{},\"statistic_denominator\":{},\"shuffle_exceedances\":{},\"familywise_empirical_p\":{probability:.12}}}",
        value.feature, value.polarity, value.covered, value.correct, value.ratio.0, value.ratio.1, exceedances
    )
}

fn cells_json(cases: &[Case], labels: &[u8], channel: Channel) -> String {
    let mut rows = Vec::new();
    for feature in 0..FEATURE_COUNT {
        let zero = measure(cases, labels, feature, 0, channel);
        let one = measure(cases, labels, feature, 1, channel);
        rows.push(format!(
            "{{\"feature\":{feature},\"coverage\":{},\"matches_p0\":{},\"matches_p1\":{}}}",
            zero.covered, zero.correct, one.correct
        ));
    }
    rows.join(",")
}

fn recompute(ledger: &Path, seed_path: &Path) -> Result<String, String> {
    let (mut cases, totals) = read_geometry(ledger)?;
    let expected_receipt = make_seed_receipt(&mut cases);
    let supplied_receipt = fs::read_to_string(seed_path).map_err(|error| error.to_string())?;
    if supplied_receipt != expected_receipt {
        return Err("seed stream receipt mismatch".to_string());
    }
    let receipt_hash = hex_hash(expected_receipt.as_bytes());
    let labels: Vec<u8> = cases.iter().map(|case| case.label).collect();
    let observed = [
        best(&cases, &labels, Channel::Candidate),
        best(&cases, &labels, Channel::Constant),
        best(&cases, &labels, Channel::Placebo),
    ];
    let mut exceedances = [0_usize; 3];
    for replicate in 0..SHUFFLES as u32 {
        let mut shuffled = vec![0_u8; TARGET_COUNT];
        for curve in PANEL {
            let begin = curve.start;
            let end = begin + (curve.r - 1) as usize;
            let mut values = labels[begin..end].to_vec();
            let mut state = stream_seed(
                b"h116-fixed-subgroup-23-27/shuffle/v1",
                curve,
                Some(replicate),
                None,
            );
            permute(&mut values, &mut state);
            shuffled[begin..end].copy_from_slice(&values);
        }
        for (slot, channel) in [Channel::Candidate, Channel::Constant, Channel::Placebo]
            .into_iter()
            .enumerate()
        {
            exceedances[slot] += usize::from(
                fraction_order(best(&cases, &shuffled, channel).ratio, observed[slot].ratio)
                    != Ordering::Less,
            );
        }
    }
    let mut exact = 0;
    let mut covered_exact = 0;
    for feature in 0..FEATURE_COUNT {
        for polarity in 0..=1 {
            let value = measure(&cases, &labels, feature, polarity, Channel::Candidate);
            exact += usize::from(value.covered == TARGET_COUNT && value.correct == TARGET_COUNT);
            covered_exact += usize::from(value.covered > 0 && value.correct == value.covered);
        }
    }
    let mut curves_json = Vec::new();
    for curve in PANEL {
        let begin = curve.start;
        let end = begin + (curve.r - 1) as usize;
        let mut covered = 0;
        let mut correct = 0;
        for slot in begin..end {
            if let Some(value) = predict(
                &cases[slot],
                observed[0].feature,
                observed[0].polarity,
                Channel::Candidate,
            ) {
                covered += 1;
                correct += usize::from(value == labels[slot]);
            }
        }
        curves_json.push(format!(
            "{{\"slug\":\"{}\",\"targets\":{},\"coverage\":{covered},\"matches\":{correct}}}",
            curve.name,
            end - begin
        ));
    }
    let outcome = if exact > 0 {
        "TOTAL_EXACT"
    } else if covered_exact > 0 {
        "COVERED_EXACT"
    } else {
        "CALIBRATED_NONEXACT"
    };
    Ok(format!(
        concat!(
            "{{\n  \"schema\":\"h116-fixed-subgroup-23-27/v1\",\n",
            "  \"protocol_id\":\"H116-CHIRAL-FROBENIUS-FIXED-SUBGROUP-23-27-006\",\n",
            "  \"targets\":{},\n  \"curves\":5,\n  \"ordered_features\":{},\n",
            "  \"admitted_models\":{},\n  \"point_enumerations\":{},\n  \"twist_point_enumerations\":{},\n  \"twist_sign_checks\":{},\n",
            "  \"ordinary_e4_checks\":{},\n  \"twist_e4_checks\":{},\n  \"shuffle_replicates\":{},\n",
            "  \"seed_stream_rows\":{},\n  \"seed_stream_sha256\":\"{}\",\n",
            "  \"class_counts\":{{\"23\":{},\"27\":{},\"30_control\":{}}},\n",
            "  \"selected\":{},\n  \"signature_control\":{},\n  \"cyclic_placebo\":{},\n",
            "  \"exact_rules\":{},\n  \"covered_exact_rules\":{},\n  \"outcome\":\"{}\",\n",
            "  \"features\":[{}],\n  \"signature_features\":[{}],\n",
            "  \"placebo_features\":[{}],\n  \"per_curve\":[{}]\n}}\n"
        ),
        TARGET_COUNT,
        FEATURE_COUNT,
        totals.rows,
        totals.points,
        totals.twist_points,
        totals.sign_checks,
        totals.rows,
        totals.rows,
        SHUFFLES,
        PANEL.len() * SHUFFLES + PANEL.len() * FEATURE_COUNT,
        receipt_hash,
        totals.class23,
        totals.class27,
        totals.class30,
        measure_json(observed[0], exceedances[0]),
        measure_json(observed[1], exceedances[1]),
        measure_json(observed[2], exceedances[2]),
        exact,
        covered_exact,
        outcome,
        cells_json(&cases, &labels, Channel::Candidate),
        cells_json(&cases, &labels, Channel::Constant),
        cells_json(&cases, &labels, Channel::Placebo),
        curves_json.join(",")
    ))
}

fn verify(result: &Path, ledger: &Path, seeds: &Path) -> Result<(), String> {
    let expected = recompute(ledger, seeds)?;
    let supplied = fs::read_to_string(result).map_err(|error| error.to_string())?;
    if supplied != expected {
        return Err("result recomputation mismatch".to_string());
    }
    println!("h116 fixed-subgroup 23/27 verifier: pass complete result and seed recomputation");
    Ok(())
}

fn selftest() -> Result<(), String> {
    if hex_hash(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("independent digest fixture failed".to_string());
    }
    let a = stream_seed(
        b"h116-fixed-subgroup-23-27/shuffle/v1",
        PANEL[0],
        Some(0),
        None,
    );
    let b = stream_seed(
        b"h116-fixed-subgroup-23-27/shuffle/v1",
        PANEL[0],
        Some(1),
        None,
    );
    let c = stream_seed(
        b"h116-fixed-subgroup-23-27/placebo/v1",
        PANEL[0],
        None,
        Some(0),
    );
    if a == b || a == c || b == c {
        return Err("independent stream separation fixture failed".to_string());
    }
    let cases = empty_cases();
    if cases.len() != TARGET_COUNT || cases[0].label != 1 || cases[125].label != 0 {
        return Err("independent target-order fixture failed".to_string());
    }
    println!("h116 fixed-subgroup 23/27 verifier selftest: pass streams and target order");
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, result, ledger, seeds] if flag == "--verify" => {
            verify(Path::new(result), Path::new(ledger), Path::new(seeds))
        }
        _ => Err("usage: h116_fixed_subgroup_23_27_verify --selftest | --verify RESULT.json GEOMETRY.tsv SEEDS.tsv".to_string()),
    };
    if let Err(error) = result {
        eprintln!("h116 fixed-subgroup 23/27 verifier error: {error}");
        std::process::exit(1);
    }
}
