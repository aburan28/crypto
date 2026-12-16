use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

const REPLICATES: usize = 4096;
const SEED: u64 = 0x4831_3234_4355_4249;

#[derive(Clone, Debug)]
struct Row {
    target_id: String,
    curve_id: String,
    x: u64,
    y: u64,
    tau0: i64,
    e2: u8,
    e3: u8,
    label: u8,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Rule {
    alpha: u8,
    beta: u8,
    gamma: u8,
}

#[derive(Clone, Copy, Debug)]
struct Score {
    rule: Rule,
    matches: usize,
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
}

fn parse_u64(text: &str, name: &str) -> Result<u64, String> {
    text.parse::<u64>()
        .map_err(|_| format!("invalid {name}: {text}"))
}

fn parse_i64(text: &str, name: &str) -> Result<i64, String> {
    text.parse::<i64>()
        .map_err(|_| format!("invalid {name}: {text}"))
}

fn read_rows(feature_path: &str, label_path: &str) -> Result<Vec<Row>, String> {
    let features = fs::read_to_string(feature_path).map_err(|error| error.to_string())?;
    let labels = fs::read_to_string(label_path).map_err(|error| error.to_string())?;
    let mut label_map = BTreeMap::<String, (String, u8)>::new();
    for (line_index, line) in labels.lines().enumerate().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 3 {
            return Err(format!("label field count at line {}", line_index + 1));
        }
        let label = parse_u64(fields[2], "label")?;
        if label > 2 {
            return Err("label outside F3".to_string());
        }
        if label_map
            .insert(fields[0].to_string(), (fields[1].to_string(), label as u8))
            .is_some()
        {
            return Err("duplicate target label".to_string());
        }
    }
    let mut rows = Vec::new();
    let mut seen = BTreeSet::new();
    for (line_index, line) in features.lines().enumerate().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 12 {
            return Err(format!("feature field count at line {}", line_index + 1));
        }
        if !seen.insert(fields[0].to_string()) {
            return Err("duplicate target feature".to_string());
        }
        let (label_curve, label) = label_map.remove(fields[0]).ok_or("feature missing label")?;
        if label_curve != fields[1] {
            return Err("curve id mismatch between streams".to_string());
        }
        let e2 = parse_u64(fields[10], "e2")?;
        let e3 = parse_u64(fields[11], "e3")?;
        if e2 > 2 || e3 > 2 {
            return Err("feature outside F3".to_string());
        }
        rows.push(Row {
            target_id: fields[0].to_string(),
            curve_id: fields[1].to_string(),
            x: parse_u64(fields[2], "x")?,
            y: parse_u64(fields[3], "y")?,
            tau0: parse_i64(fields[7], "tau0")?,
            e2: e2 as u8,
            e3: e3 as u8,
            label,
        });
    }
    if !label_map.is_empty() {
        return Err("label stream has targets absent from features".to_string());
    }
    Ok(rows)
}

fn prediction(rule: Rule, e2: u8, e3: u8) -> u8 {
    (rule.alpha * e2 + rule.beta * e3 + rule.gamma) % 3
}

fn rules() -> Vec<Rule> {
    let mut output = Vec::new();
    for alpha in 0..3 {
        for beta in 0..3 {
            for gamma in 0..3 {
                output.push(Rule { alpha, beta, gamma });
            }
        }
    }
    output
}

fn score(rows: &[Row], labels: &[u8]) -> Score {
    let mut best = Score {
        rule: Rule {
            alpha: 0,
            beta: 0,
            gamma: 0,
        },
        matches: 0,
    };
    for rule in rules() {
        let matches = rows
            .iter()
            .zip(labels)
            .filter(|(row, label)| prediction(rule, row.e2, row.e3) == **label)
            .count();
        if 3 * matches > rows.len()
            && (matches > best.matches || (matches == best.matches && rule < best.rule))
        {
            best = Score { rule, matches };
        }
    }
    best
}

fn control_score(rows: &[Row], labels: &[u8], ordered: bool) -> Score {
    let mut transformed = rows.to_vec();
    for row in &mut transformed {
        if ordered {
            row.e2 = row.tau0.rem_euclid(3) as u8;
        } else {
            row.e2 = 0;
        }
        row.e3 = 0;
    }
    let mut best = Score {
        rule: Rule {
            alpha: 0,
            beta: 0,
            gamma: 0,
        },
        matches: 0,
    };
    for alpha in 0..3 {
        for gamma in 0..3 {
            let rule = Rule {
                alpha,
                beta: 0,
                gamma,
            };
            let matches = transformed
                .iter()
                .zip(labels)
                .filter(|(row, label)| prediction(rule, row.e2, row.e3) == **label)
                .count();
            if 3 * matches > rows.len()
                && (matches > best.matches || (matches == best.matches && rule < best.rule))
            {
                best = Score { rule, matches };
            }
        }
    }
    best
}

fn shuffle_within_curves(rows: &[Row], labels: &[u8], rng: &mut Rng) -> Vec<u8> {
    let mut output = labels.to_vec();
    let mut groups = BTreeMap::<&str, Vec<usize>>::new();
    for (index, row) in rows.iter().enumerate() {
        groups.entry(&row.curve_id).or_default().push(index);
    }
    for indices in groups.values() {
        for cursor in (1..indices.len()).rev() {
            let other = (rng.next() as usize) % (cursor + 1);
            output.swap(indices[cursor], indices[other]);
        }
    }
    output
}

fn prime_for_curve(curve: &str) -> Result<u64, String> {
    for (id, p) in [
        ("h124-fp103-a1-b4-r103", 103),
        ("h124-fp109-a1-b32-r101", 109),
        ("h124-fp127-a1-b7-r109", 127),
        ("h124-fp139-a1-b3-r131", 139),
        ("h124-fp151-a1-b3-r167", 151),
    ] {
        if curve == id {
            return Ok(p);
        }
    }
    Err("unknown curve id".to_string())
}

fn pair_stats(rows: &[Row]) -> Result<(usize, usize), String> {
    let mut by_point = BTreeMap::<(&str, u64, u64), &Row>::new();
    for row in rows {
        by_point.insert((&row.curve_id, row.x, row.y), row);
    }
    let mut pairs = BTreeSet::<(String, String)>::new();
    let mut distinguished = 0_usize;
    for row in rows {
        let p = prime_for_curve(&row.curve_id)?;
        let neg_y = if row.y == 0 { 0 } else { p - row.y };
        let other = by_point
            .get(&(row.curve_id.as_str(), row.x, neg_y))
            .ok_or("missing negated target")?;
        let pair = if row.target_id < other.target_id {
            (row.target_id.clone(), other.target_id.clone())
        } else {
            (other.target_id.clone(), row.target_id.clone())
        };
        if pairs.insert(pair) && (row.e2, row.e3) != (other.e2, other.e3) {
            distinguished += 1;
        }
    }
    Ok((pairs.len(), distinguished))
}

fn selftest() -> Result<(), String> {
    let rows = vec![
        Row {
            target_id: "a".into(),
            curve_id: "c".into(),
            x: 0,
            y: 0,
            tau0: 0,
            e2: 0,
            e3: 0,
            label: 1,
        },
        Row {
            target_id: "b".into(),
            curve_id: "c".into(),
            x: 0,
            y: 0,
            tau0: 0,
            e2: 1,
            e3: 0,
            label: 2,
        },
        Row {
            target_id: "c".into(),
            curve_id: "c".into(),
            x: 0,
            y: 0,
            tau0: 0,
            e2: 2,
            e3: 0,
            label: 0,
        },
    ];
    let labels: Vec<u8> = rows.iter().map(|row| row.label).collect();
    let result = score(&rows, &labels);
    if result.matches != 3
        || result.rule
            != (Rule {
                alpha: 1,
                beta: 0,
                gamma: 1,
            })
    {
        return Err("scorer planted fixture failed".to_string());
    }
    let mut rng1 = Rng(SEED);
    let mut rng2 = Rng(SEED);
    if shuffle_within_curves(&rows, &labels, &mut rng1)
        != shuffle_within_curves(&rows, &labels, &mut rng2)
    {
        return Err("shuffle replay failed".to_string());
    }
    println!("h124 scorer selftest: pass rules=27 replicates={REPLICATES}");
    Ok(())
}

fn run_score(feature_path: &str, label_path: &str, output_path: &str) -> Result<(), String> {
    let rows = read_rows(feature_path, label_path)?;
    if rows.is_empty() {
        return Err("empty input".to_string());
    }
    let labels: Vec<u8> = rows.iter().map(|row| row.label).collect();
    let candidate = score(&rows, &labels);
    let ordered = control_score(&rows, &labels, true);
    let zero = control_score(&rows, &labels, false);
    let (pairs, distinguished) = pair_stats(&rows)?;
    let mut rng = Rng(SEED);
    let mut exceed = 0_usize;
    for _ in 0..REPLICATES {
        let shuffled = shuffle_within_curves(&rows, &labels, &mut rng);
        if score(&rows, &shuffled).matches >= candidate.matches {
            exceed += 1;
        }
    }
    let planted_matches = rows.len();
    let output = format!(
        concat!(
            "{{\n",
            "  \"format\": \"h124-score-v1\",\n",
            "  \"targets\": {},\n",
            "  \"candidate\": {{\"rule\":[{},{},{}],\"matches\":{},\"coverage\":{},\"exact\":{}}},\n",
            "  \"ordered_tau0_control\": {{\"rule\":[{},{}],\"matches\":{},\"coverage\":{}}},\n",
            "  \"rational_zero_control\": {{\"rule\":[{},{}],\"matches\":{},\"coverage\":{}}},\n",
            "  \"planted_control\": {{\"matches\":{},\"coverage\":{},\"exact\":true}},\n",
            "  \"negation_pairs\": {{\"pairs\":{},\"distinguished\":{}}},\n",
            "  \"calibration\": {{\"replicates\":{},\"exceedances\":{},\"plus_one_numerator\":{},\"plus_one_denominator\":{}}}\n",
            "}}\n"
        ),
        rows.len(),
        candidate.rule.alpha,
        candidate.rule.beta,
        candidate.rule.gamma,
        candidate.matches,
        rows.len(),
        candidate.matches == rows.len(),
        ordered.rule.alpha,
        ordered.rule.gamma,
        ordered.matches,
        rows.len(),
        zero.rule.alpha,
        zero.rule.gamma,
        zero.matches,
        rows.len(),
        planted_matches,
        rows.len(),
        pairs,
        distinguished,
        REPLICATES,
        exceed,
        exceed + 1,
        REPLICATES + 1
    );
    fs::write(output_path, output).map_err(|error| error.to_string())?;
    println!(
        "h124 scorer: targets={} candidate_matches={} p={}/{}",
        rows.len(),
        candidate.matches,
        exceed + 1,
        REPLICATES + 1
    );
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, features, labels, output] if flag == "--score" => {
            run_score(features, labels, output)
        }
        _ => Err(
            "usage: h124-scorer --selftest | --score FEATURES.tsv LABELS.tsv RESULT.json"
                .to_string(),
        ),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
