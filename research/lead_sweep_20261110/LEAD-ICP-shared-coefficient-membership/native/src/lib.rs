pub mod m3;
pub mod report;

use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::error::Error;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

pub const SCHEMA: &str = "shared-coefficient-membership.native-census/v1";
pub const EXPECTED_MANIFEST_SCHEMA: &str = "shared-coefficient-membership.seed-manifest/v1";

#[derive(Debug, Clone, Deserialize)]
pub struct Manifest {
    pub schema: String,
    pub frozen_at: String,
    pub protocol: String,
    pub pr: u64,
    pub scientific_retries: u64,
    pub arms: Vec<ArmSpec>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ArmSpec {
    pub name: String,
    pub p: u64,
    pub seed: u64,
    pub trials: u64,
    pub historical: Historical,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Historical {
    pub a: u64,
    pub b: u64,
    pub affine_points: usize,
    pub split: u64,
    pub chart_violations: u64,
    pub abel_violations: u64,
    pub negative_control_hits: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct Point {
    pub x: u64,
    pub y: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GroupPoint {
    Infinity,
    Affine(Point),
}

#[derive(Debug, Clone)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub points: Vec<Point>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct TrialRow {
    pub arm: String,
    pub trial: u64,
    pub a: [u64; 4],
    pub b: [u64; 2],
    pub nondegenerate_roots: usize,
    pub nondegenerate_zeros: usize,
    pub degenerate_trial: bool,
    pub degenerate_roots: usize,
    pub degenerate_zero_points: usize,
    pub fully_split: bool,
    pub chart_violation: bool,
    pub abel_violation: bool,
    pub negative_control_hit: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub witness: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ArmSummary {
    pub name: String,
    pub p: u64,
    pub seed: u64,
    pub trials: u64,
    pub a: u64,
    pub b: u64,
    pub affine_points: usize,
    pub nondegenerate_roots: u64,
    pub nondegenerate_zeros: u64,
    pub degenerate_trials: u64,
    pub degenerate_roots: u64,
    pub degenerate_zero_points: u64,
    pub split: u64,
    pub split_rate: f64,
    pub expected_rate: f64,
    pub split_z: f64,
    pub chart_violations: u64,
    pub abel_violations: u64,
    pub negative_control_hits: u64,
    pub historical_match: bool,
    pub historical_mismatches: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct CensusSummary {
    pub schema: String,
    pub manifest_frozen_at: String,
    pub manifest_protocol: String,
    pub pr: u64,
    pub arms: Vec<ArmSummary>,
    pub total_trials: u64,
    pub total_split: u64,
    pub total_nondegenerate_roots: u64,
    pub total_nondegenerate_zeros: u64,
    pub total_degenerate_trials: u64,
    pub total_degenerate_roots: u64,
    pub total_degenerate_zero_points: u64,
    pub chart_violations: u64,
    pub abel_sum_violations: u64,
    pub negative_control_false_sums: u64,
    pub split_rate_z_vs_1_over_720: f64,
    pub aa_z: f64,
    pub historical_replay_match: bool,
    pub verdict: String,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ReplayComparison {
    pub schema: String,
    pub trials_byte_equal: bool,
    pub summary_semantically_equal: bool,
    pub left_trial_rows: u64,
    pub right_trial_rows: u64,
    pub verdict: String,
}

#[derive(Clone)]
struct Mt19937 {
    state: [u32; 624],
    index: usize,
}

impl Mt19937 {
    fn from_u64_seed(seed: u64) -> Self {
        assert_eq!(seed >> 32, 0, "frozen seeds fit one u32 word");
        Self::from_u32_words(&[seed as u32])
    }

    fn from_u32_words(words: &[u32]) -> Self {
        assert!(!words.is_empty());
        let mut rng = Self::init_genrand(19_650_218);
        let mut i = 1usize;
        let mut j = 0usize;
        for _ in 0..624usize.max(words.len()) {
            let previous = rng.state[i - 1];
            let mixed = (previous ^ (previous >> 30)).wrapping_mul(1_664_525);
            rng.state[i] = (rng.state[i] ^ mixed)
                .wrapping_add(words[j])
                .wrapping_add(j as u32);
            i += 1;
            j += 1;
            if i >= 624 {
                rng.state[0] = rng.state[623];
                i = 1;
            }
            if j >= words.len() {
                j = 0;
            }
        }
        for _ in 0..623 {
            let previous = rng.state[i - 1];
            let mixed = (previous ^ (previous >> 30)).wrapping_mul(1_566_083_941);
            rng.state[i] = (rng.state[i] ^ mixed).wrapping_sub(i as u32);
            i += 1;
            if i >= 624 {
                rng.state[0] = rng.state[623];
                i = 1;
            }
        }
        rng.state[0] = 0x8000_0000;
        rng.index = 624;
        rng
    }

    fn init_genrand(seed: u32) -> Self {
        let mut state = [0u32; 624];
        state[0] = seed;
        for i in 1..624 {
            let previous = state[i - 1];
            state[i] = (previous ^ (previous >> 30))
                .wrapping_mul(1_812_433_253)
                .wrapping_add(i as u32);
        }
        Self { state, index: 624 }
    }

    fn next_u32(&mut self) -> u32 {
        if self.index >= 624 {
            self.twist();
        }
        let mut value = self.state[self.index];
        self.index += 1;
        value ^= value >> 11;
        value ^= (value << 7) & 0x9d2c_5680;
        value ^= (value << 15) & 0xefc6_0000;
        value ^= value >> 18;
        value
    }

    fn twist(&mut self) {
        for i in 0..624 {
            let value = (self.state[i] & 0x8000_0000) | (self.state[(i + 1) % 624] & 0x7fff_ffff);
            let mut next = self.state[(i + 397) % 624] ^ (value >> 1);
            if value & 1 != 0 {
                next ^= 0x9908_b0df;
            }
            self.state[i] = next;
        }
        self.index = 0;
    }

    fn getrandbits(&mut self, bits: u32) -> u64 {
        assert!((1..=32).contains(&bits));
        u64::from(self.next_u32() >> (32 - bits))
    }

    fn randbelow(&mut self, n: u64) -> u64 {
        assert!(n > 0);
        let bits = u64::BITS - n.leading_zeros();
        loop {
            let value = self.getrandbits(bits);
            if value < n {
                return value;
            }
        }
    }
}

fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(p)) as u64
}

fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

fn pow_mod(mut base: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1u64;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul_mod(result, base, p);
        }
        base = mul_mod(base, base, p);
        exponent >>= 1;
    }
    result
}

fn inv_mod(value: u64, p: u64) -> Option<u64> {
    if value == 0 {
        None
    } else {
        Some(pow_mod(value, p - 2, p))
    }
}

fn eval_poly(coefficients: &[u64], x: u64, p: u64) -> u64 {
    coefficients.iter().rev().fold(0u64, |acc, coefficient| {
        add_mod(mul_mod(acc, x, p), *coefficient, p)
    })
}

impl Curve {
    pub fn generate(p: u64, seed: u64) -> Self {
        let mut rng = Mt19937::from_u64_seed(seed);
        Self::generate_with_rng(p, &mut rng)
    }

    fn generate_with_rng(p: u64, rng: &mut Mt19937) -> Self {
        loop {
            let a = rng.randbelow(p);
            let b = rng.randbelow(p);
            let discriminant = add_mod(
                mul_mod(4, pow_mod(a, 3, p), p),
                mul_mod(27, pow_mod(b, 2, p), p),
                p,
            );
            if discriminant != 0 {
                let points = enumerate_points(p, a, b);
                return Self { p, a, b, points };
            }
        }
    }

    pub fn f(&self, x: u64) -> u64 {
        add_mod(
            add_mod(pow_mod(x, 3, self.p), mul_mod(self.a, x, self.p), self.p),
            self.b,
            self.p,
        )
    }

    pub fn add(&self, left: GroupPoint, right: GroupPoint) -> GroupPoint {
        let (left, right) = match (left, right) {
            (GroupPoint::Infinity, point) | (point, GroupPoint::Infinity) => return point,
            (GroupPoint::Affine(left), GroupPoint::Affine(right)) => (left, right),
        };
        if left.x == right.x && add_mod(left.y, right.y, self.p) == 0 {
            return GroupPoint::Infinity;
        }
        let slope = if left.x == right.x {
            let numerator = add_mod(
                mul_mod(3, pow_mod(left.x, 2, self.p), self.p),
                self.a,
                self.p,
            );
            let denominator =
                inv_mod(mul_mod(2, left.y, self.p), self.p).expect("nonzero doubling slope");
            mul_mod(numerator, denominator, self.p)
        } else {
            let numerator = sub_mod(right.y, left.y, self.p);
            let denominator =
                inv_mod(sub_mod(right.x, left.x, self.p), self.p).expect("distinct x slope");
            mul_mod(numerator, denominator, self.p)
        };
        let x = sub_mod(
            sub_mod(pow_mod(slope, 2, self.p), left.x, self.p),
            right.x,
            self.p,
        );
        let y = sub_mod(
            mul_mod(slope, sub_mod(left.x, x, self.p), self.p),
            left.y,
            self.p,
        );
        GroupPoint::Affine(Point { x, y })
    }

    pub fn sum(&self, points: &[Point]) -> GroupPoint {
        points.iter().fold(GroupPoint::Infinity, |acc, point| {
            self.add(acc, GroupPoint::Affine(*point))
        })
    }
}

fn enumerate_points(p: u64, a: u64, b: u64) -> Vec<Point> {
    let curve = Curve {
        p,
        a,
        b,
        points: Vec::new(),
    };
    let mut points = Vec::new();
    for x in 0..p {
        let rhs = curve.f(x);
        for y in 0..p {
            if pow_mod(y, 2, p) == rhs {
                points.push(Point { x, y });
            }
        }
    }
    points
}

fn fully_split_points(root_points: &[Point], zero_points: &[Point], chart_violation: bool) -> bool {
    if chart_violation || root_points.len() != 6 || zero_points.len() != 6 {
        return false;
    }
    let distinct = root_points
        .iter()
        .map(|point| point.x)
        .collect::<BTreeSet<_>>();
    distinct.len() == 6
}

fn extend_witness(witness: &mut Option<String>, message: String) {
    if let Some(existing) = witness {
        existing.push_str("; ");
        existing.push_str(&message);
    } else {
        *witness = Some(message);
    }
}

pub fn run_trial(arm: &str, trial: u64, curve: &Curve, a: [u64; 4], b: [u64; 2]) -> TrialRow {
    let p = curve.p;
    let mut root_points = Vec::new();
    let mut degenerate_roots = 0usize;
    let mut degenerate_zero_points = 0usize;
    let mut off_curve_recovery = false;
    for x in 0..p {
        let av = eval_poly(&a, x, p);
        let bv = eval_poly(&b, x, p);
        let nv = sub_mod(
            pow_mod(av, 2, p),
            mul_mod(pow_mod(bv, 2, p), curve.f(x), p),
            p,
        );
        if nv != 0 {
            continue;
        }
        if bv == 0 {
            if av == 0 {
                degenerate_roots += 1;
                degenerate_zero_points += curve
                    .points
                    .iter()
                    .filter(|point| point.x == x && add_mod(av, mul_mod(bv, point.y, p), p) == 0)
                    .count();
            }
            continue;
        }
        let y = sub_mod(
            0,
            mul_mod(av, inv_mod(bv, p).expect("nonzero chart denominator"), p),
            p,
        );
        if pow_mod(y, 2, p) != curve.f(x) {
            off_curve_recovery = true;
        }
        root_points.push(Point { x, y });
    }
    let mut zero_points = curve
        .points
        .iter()
        .copied()
        .filter(|point| {
            let bv = eval_poly(&b, point.x, p);
            bv != 0 && add_mod(eval_poly(&a, point.x, p), mul_mod(bv, point.y, p), p) == 0
        })
        .collect::<Vec<_>>();
    root_points.sort();
    zero_points.sort();
    let chart_violation = off_curve_recovery || root_points != zero_points;
    let fully_split = fully_split_points(&root_points, &zero_points, chart_violation);
    let mut abel_violation = false;
    let mut negative_control_hit = false;
    let mut witness = None;
    if chart_violation {
        extend_witness(
            &mut witness,
            format!(
                "chart mismatch: roots={root_points:?} zeros={zero_points:?} off_curve_recovery={off_curve_recovery}"
            ),
        );
    }
    if fully_split {
        if curve.sum(&zero_points) != GroupPoint::Infinity {
            abel_violation = true;
            extend_witness(
                &mut witness,
                format!("Abel sum is not infinity: zeros={zero_points:?}"),
            );
        }
        let mut negative = zero_points.clone();
        negative[0].y = sub_mod(0, negative[0].y, p);
        negative_control_hit = curve.sum(&negative) == GroupPoint::Infinity;
        if negative_control_hit {
            extend_witness(
                &mut witness,
                format!("negative control sum is infinity: zeros={zero_points:?}"),
            );
        }
    }
    TrialRow {
        arm: arm.to_owned(),
        trial,
        a,
        b,
        nondegenerate_roots: root_points.len(),
        nondegenerate_zeros: zero_points.len(),
        degenerate_trial: degenerate_roots != 0,
        degenerate_roots,
        degenerate_zero_points,
        fully_split,
        chart_violation,
        abel_violation,
        negative_control_hit,
        witness,
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct CliSelftest {
    pub schema: String,
    pub historical_curve_identities: usize,
    pub degenerate_roots: usize,
    pub degenerate_zero_points: usize,
    pub split_control_trial: u64,
    pub split_control_a: [u64; 4],
    pub split_control_b: [u64; 2],
    pub negative_control_rejected: bool,
    pub verdict: String,
}

pub fn cli_selftest() -> Result<CliSelftest, Box<dyn Error>> {
    let identities = [
        (521, 11, 463, 476, 514),
        (521, 12, 485, 275, 535),
        (1031, 13, 530, 595, 1004),
    ];
    for (p, seed, a, b, count) in identities {
        let curve = Curve::generate(p, seed);
        if (curve.a, curve.b, curve.points.len()) != (a, b, count) {
            return Err("historical curve identity mismatch".into());
        }
    }
    let curve = Curve::generate(521, 11);
    let r = curve.points[0].x;
    let degenerate = run_trial(
        "cli-degenerate",
        0,
        &curve,
        [sub_mod(0, r, curve.p), 1, sub_mod(0, r, curve.p), 1],
        [0, 0],
    );
    if !degenerate.degenerate_trial
        || degenerate.degenerate_roots == 0
        || degenerate.degenerate_zero_points == 0
        || degenerate.chart_violation
        || degenerate.fully_split
    {
        return Err("degenerate chart selftest failed".into());
    }
    let mut rng = Mt19937::from_u64_seed(11);
    let curve = Curve::generate_with_rng(521, &mut rng);
    for trial in 0..20_000 {
        let a = [
            rng.randbelow(521),
            rng.randbelow(521),
            rng.randbelow(521),
            1 + rng.randbelow(520),
        ];
        let b = [rng.randbelow(521), rng.randbelow(521)];
        let row = run_trial("cli-split", trial, &curve, a, b);
        if row.fully_split {
            if row.chart_violation || row.abel_violation || row.negative_control_hit {
                return Err("split/Abel/negative selftest failed".into());
            }
            return Ok(CliSelftest {
                schema: "shared-coefficient-membership.cli-selftest/v1".to_owned(),
                historical_curve_identities: identities.len(),
                degenerate_roots: degenerate.degenerate_roots,
                degenerate_zero_points: degenerate.degenerate_zero_points,
                split_control_trial: trial,
                split_control_a: a,
                split_control_b: b,
                negative_control_rejected: true,
                verdict: "cli_selftest_ok".to_owned(),
            });
        }
    }
    Err("no split divisor in frozen CLI control bound".into())
}

fn create_new(path: &Path) -> Result<File, Box<dyn Error>> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    Ok(OpenOptions::new().write(true).create_new(true).open(path)?)
}

pub fn load_manifest(path: &Path) -> Result<Manifest, Box<dyn Error>> {
    let manifest: Manifest = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if manifest.schema != EXPECTED_MANIFEST_SCHEMA {
        return Err(format!("unexpected manifest schema {}", manifest.schema).into());
    }
    if manifest.pr != 7797 || manifest.scientific_retries != 0 || manifest.arms.len() != 3 {
        return Err("manifest PR/retry/arm contract mismatch".into());
    }
    if manifest.arms.iter().map(|arm| arm.trials).sum::<u64>() != 140_000 {
        return Err("manifest must contain exactly 140000 trials".into());
    }
    Ok(manifest)
}

pub fn census(
    manifest_path: &Path,
    trials_out: &Path,
    summary_out: &Path,
) -> Result<CensusSummary, Box<dyn Error>> {
    let manifest = load_manifest(manifest_path)?;
    let mut trial_writer = BufWriter::new(create_new(trials_out)?);
    let mut summaries = Vec::new();
    for spec in &manifest.arms {
        let mut rng = Mt19937::from_u64_seed(spec.seed);
        let curve = Curve::generate_with_rng(spec.p, &mut rng);
        let mut summary = ArmSummary {
            name: spec.name.clone(),
            p: spec.p,
            seed: spec.seed,
            trials: spec.trials,
            a: curve.a,
            b: curve.b,
            affine_points: curve.points.len(),
            nondegenerate_roots: 0,
            nondegenerate_zeros: 0,
            degenerate_trials: 0,
            degenerate_roots: 0,
            degenerate_zero_points: 0,
            split: 0,
            split_rate: 0.0,
            expected_rate: 1.0 / 720.0,
            split_z: 0.0,
            chart_violations: 0,
            abel_violations: 0,
            negative_control_hits: 0,
            historical_match: true,
            historical_mismatches: Vec::new(),
        };
        for trial in 0..spec.trials {
            let a = [
                rng.randbelow(spec.p),
                rng.randbelow(spec.p),
                rng.randbelow(spec.p),
                1 + rng.randbelow(spec.p - 1),
            ];
            let b = [rng.randbelow(spec.p), rng.randbelow(spec.p)];
            let row = run_trial(&spec.name, trial, &curve, a, b);
            summary.nondegenerate_roots += row.nondegenerate_roots as u64;
            summary.nondegenerate_zeros += row.nondegenerate_zeros as u64;
            summary.degenerate_trials += u64::from(row.degenerate_trial);
            summary.degenerate_roots += row.degenerate_roots as u64;
            summary.degenerate_zero_points += row.degenerate_zero_points as u64;
            summary.split += u64::from(row.fully_split);
            summary.chart_violations += u64::from(row.chart_violation);
            summary.abel_violations += u64::from(row.abel_violation);
            summary.negative_control_hits += u64::from(row.negative_control_hit);
            serde_json::to_writer(&mut trial_writer, &row)?;
            trial_writer.write_all(b"\n")?;
        }
        summary.split_rate = summary.split as f64 / summary.trials as f64;
        let expected = summary.trials as f64 / 720.0;
        summary.split_z =
            (summary.split as f64 - expected) / (expected * (1.0 - 1.0 / 720.0)).sqrt();
        let comparisons = [
            ("a", summary.a, spec.historical.a),
            ("b", summary.b, spec.historical.b),
            (
                "affine_points",
                summary.affine_points as u64,
                spec.historical.affine_points as u64,
            ),
            ("split", summary.split, spec.historical.split),
            (
                "chart_violations",
                summary.chart_violations,
                spec.historical.chart_violations,
            ),
            (
                "abel_violations",
                summary.abel_violations,
                spec.historical.abel_violations,
            ),
            (
                "negative_control_hits",
                summary.negative_control_hits,
                spec.historical.negative_control_hits,
            ),
        ];
        for (name, actual, expected) in comparisons {
            if actual != expected {
                summary.historical_match = false;
                summary
                    .historical_mismatches
                    .push(format!("{name}: actual={actual} historical={expected}"));
            }
        }
        summaries.push(summary);
    }
    trial_writer.flush()?;
    let total_trials = summaries.iter().map(|arm| arm.trials).sum::<u64>();
    let total_split = summaries.iter().map(|arm| arm.split).sum::<u64>();
    let chart_violations = summaries
        .iter()
        .map(|arm| arm.chart_violations)
        .sum::<u64>();
    let abel_sum_violations = summaries.iter().map(|arm| arm.abel_violations).sum::<u64>();
    let negative_control_false_sums = summaries
        .iter()
        .map(|arm| arm.negative_control_hits)
        .sum::<u64>();
    let expected = total_trials as f64 / 720.0;
    let z = (total_split as f64 - expected) / (expected * (1.0 - 1.0 / 720.0)).sqrt();
    let aa_z = (summaries[0].split as f64 - summaries[1].split as f64)
        / ((summaries[0].split + summaries[1].split).max(1) as f64).sqrt();
    let historical_replay_match = summaries.iter().all(|arm| arm.historical_match);
    let verdict = if chart_violations != 0 || abel_sum_violations != 0 || !historical_replay_match {
        "falsified"
    } else if total_split < 30 {
        "inconclusive"
    } else if z.abs() < 4.0
        && aa_z.abs() < 4.0
        && 100 * negative_control_false_sums <= 2 * total_split
    {
        "consistent_with_prediction"
    } else {
        "falsified"
    };
    let summary = CensusSummary {
        schema: SCHEMA.to_owned(),
        manifest_frozen_at: manifest.frozen_at,
        manifest_protocol: manifest.protocol,
        pr: manifest.pr,
        total_nondegenerate_roots: summaries.iter().map(|arm| arm.nondegenerate_roots).sum(),
        total_nondegenerate_zeros: summaries.iter().map(|arm| arm.nondegenerate_zeros).sum(),
        total_degenerate_trials: summaries.iter().map(|arm| arm.degenerate_trials).sum(),
        total_degenerate_roots: summaries.iter().map(|arm| arm.degenerate_roots).sum(),
        total_degenerate_zero_points: summaries.iter().map(|arm| arm.degenerate_zero_points).sum(),
        arms: summaries,
        total_trials,
        total_split,
        chart_violations,
        abel_sum_violations,
        negative_control_false_sums,
        split_rate_z_vs_1_over_720: z,
        aa_z,
        historical_replay_match,
        verdict: verdict.to_owned(),
    };
    let mut summary_writer = BufWriter::new(create_new(summary_out)?);
    serde_json::to_writer_pretty(&mut summary_writer, &summary)?;
    summary_writer.write_all(b"\n")?;
    summary_writer.flush()?;
    Ok(summary)
}

fn count_jsonl_rows(path: &Path) -> Result<u64, Box<dyn Error>> {
    let reader = BufReader::new(File::open(path)?);
    let mut count = 0u64;
    for line in reader.lines() {
        let line = line?;
        if !line.trim().is_empty() {
            let _: TrialRow = serde_json::from_str(&line)?;
            count += 1;
        }
    }
    Ok(count)
}

pub fn compare_replay(
    left_trials: &Path,
    right_trials: &Path,
    left_summary: &Path,
    right_summary: &Path,
    out: &Path,
) -> Result<ReplayComparison, Box<dyn Error>> {
    let trials_byte_equal = std::fs::read(left_trials)? == std::fs::read(right_trials)?;
    let left: CensusSummary = serde_json::from_reader(BufReader::new(File::open(left_summary)?))?;
    let right: CensusSummary = serde_json::from_reader(BufReader::new(File::open(right_summary)?))?;
    let summary_semantically_equal = left == right;
    let left_trial_rows = count_jsonl_rows(left_trials)?;
    let right_trial_rows = count_jsonl_rows(right_trials)?;
    let matches = trials_byte_equal
        && summary_semantically_equal
        && left_trial_rows == 140_000
        && right_trial_rows == 140_000;
    let comparison = ReplayComparison {
        schema: "shared-coefficient-membership.replay-comparison/v1".to_owned(),
        trials_byte_equal,
        summary_semantically_equal,
        left_trial_rows,
        right_trial_rows,
        verdict: if matches {
            "replay_match"
        } else {
            "replay_mismatch"
        }
        .to_owned(),
    };
    let mut writer = BufWriter::new(create_new(out)?);
    serde_json::to_writer_pretty(&mut writer, &comparison)?;
    writer.write_all(b"\n")?;
    writer.flush()?;
    if !matches {
        return Err("deterministic replay mismatch".into());
    }
    Ok(comparison)
}

pub fn compare_points(left: &[Point], right: &[Point]) -> Ordering {
    left.cmp(right)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt19937_standard_reference_vector() {
        let mut rng = Mt19937::init_genrand(5489);
        let expected = [
            3_499_211_612,
            581_869_302,
            3_890_346_734,
            3_586_334_585,
            545_404_204,
            4_161_255_391,
            3_922_919_429,
            949_333_985,
            2_715_962_298,
            1_323_567_403,
        ];
        for value in expected {
            assert_eq!(rng.next_u32(), value);
        }
    }

    #[test]
    fn historical_curve_identities_validate_seed_and_randbelow() {
        for (p, seed, a, b, count) in [
            (521, 11, 463, 476, 514),
            (521, 12, 485, 275, 535),
            (1031, 13, 530, 595, 1004),
        ] {
            let curve = Curve::generate(p, seed);
            assert_eq!((curve.a, curve.b, curve.points.len()), (a, b, count));
        }
    }

    #[test]
    fn modular_inverse_and_group_law_edge_cases() {
        for p in [521u64, 1031] {
            for value in 1..p {
                assert_eq!(mul_mod(value, inv_mod(value, p).unwrap(), p), 1);
            }
        }
        let curve = Curve::generate(521, 11);
        let point = curve.points[0];
        assert_eq!(curve.sum(&[point]), GroupPoint::Affine(point));
        let negative = Point {
            x: point.x,
            y: sub_mod(0, point.y, curve.p),
        };
        assert_eq!(curve.sum(&[point, negative]), GroupPoint::Infinity);
        let doubled = curve.add(GroupPoint::Affine(point), GroupPoint::Affine(point));
        if let GroupPoint::Affine(value) = doubled {
            assert_eq!(pow_mod(value.y, 2, curve.p), curve.f(value.x));
        }
        let second = curve.points[curve.points.len() - 1];
        assert_eq!(
            curve.add(GroupPoint::Affine(point), GroupPoint::Affine(second)),
            curve.add(GroupPoint::Affine(second), GroupPoint::Affine(point))
        );
    }

    #[test]
    fn degenerate_chart_is_counted_and_excluded() {
        let curve = Curve::generate(521, 11);
        let r = curve.points[0].x;
        let a = [sub_mod(0, r, curve.p), 1, sub_mod(0, r, curve.p), 1];
        let row = run_trial("degenerate-test", 0, &curve, a, [0, 0]);
        assert!(row.degenerate_trial);
        assert!(row.degenerate_roots >= 1);
        assert!(row.degenerate_zero_points >= 1);
        assert_eq!(row.nondegenerate_roots, 0);
        assert_eq!(row.nondegenerate_zeros, 0);
        assert!(!row.chart_violation);
        assert!(!row.fully_split);
    }

    #[test]
    fn repeated_root_synthetic_chart_is_not_fully_split() {
        let points = (0..5).map(|x| Point { x, y: 1 }).collect::<Vec<_>>();
        let mut repeated = points.clone();
        repeated.push(points[0]);
        assert!(!fully_split_points(&repeated, &repeated, false));
    }

    #[test]
    fn planted_split_divisor_and_negative_control() {
        let mut rng = Mt19937::from_u64_seed(11);
        let curve = Curve::generate_with_rng(521, &mut rng);
        let mut saw_split = false;
        for trial in 0..20_000 {
            let a = [
                rng.randbelow(521),
                rng.randbelow(521),
                rng.randbelow(521),
                1 + rng.randbelow(520),
            ];
            let b = [rng.randbelow(521), rng.randbelow(521)];
            let row = run_trial("split-test", trial, &curve, a, b);
            if row.fully_split {
                assert!(!row.chart_violation);
                assert!(!row.abel_violation);
                assert!(!row.negative_control_hit);
                saw_split = true;
                break;
            }
        }
        assert!(saw_split, "frozen stream should contain a split divisor");
    }

    #[test]
    fn failure_witnesses_are_additive() {
        let mut witness = None;
        extend_witness(&mut witness, "chart".to_owned());
        extend_witness(&mut witness, "Abel".to_owned());
        extend_witness(&mut witness, "negative".to_owned());
        assert_eq!(witness.as_deref(), Some("chart; Abel; negative"));
    }

    #[test]
    fn point_order_comparison_is_lexicographic() {
        let left = [Point { x: 1, y: 2 }];
        let right = [Point { x: 1, y: 3 }];
        assert_eq!(compare_points(&left, &right), Ordering::Less);
    }
}
