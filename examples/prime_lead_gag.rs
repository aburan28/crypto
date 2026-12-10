//! Prime-field GAG presentation discriminator using real msolve calls.
#[path = "pkm_oracle_program/algebra.rs"]
mod algebra;

use algebra::{Arithmetic, Instance, Pol};
use crypto_lib::cryptanalysis::jv_cover::{linear_stage_from_basis, LinMode, ZeroDimStats};
use rand::{rngs::StdRng, SeedableRng};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::io::BufRead;
use std::path::{Path, PathBuf};
use std::process::Command;

#[derive(Clone, Copy, Debug, Serialize, PartialEq, Eq)]
enum Arm {
    Monolithic,
    Chain,
    Balanced,
    MonolithicAa,
}

impl Arm {
    fn name(self) -> &'static str {
        match self {
            Arm::Monolithic => "monolithic",
            Arm::Chain => "chain",
            Arm::Balanced => "balanced-tree",
            Arm::MonolithicAa => "monolithic-aa",
        }
    }
}

#[derive(Clone, Debug, Default, Serialize)]
struct SolverMetrics {
    max_degree: u64,
    widest_rows: u64,
    widest_cols: u64,
    sum_cells: u64,
    max_cells: u64,
    rounds: u64,
    quotient_dim: Option<u64>,
    exit_code: Option<i32>,
}

#[derive(Clone, Debug, Default, Serialize)]
struct CohortMetadata {
    split: String,
    replicate: u64,
    case: u64,
    zeta: u64,
    fixture_seed: u64,
    target_seed: u64,
    solver_seed: u64,
    base_candidates: u64,
    setup_arithmetic: Arithmetic,
}

#[derive(Debug, Serialize)]
struct ArmReport {
    arm: String,
    p: u64,
    a: u64,
    b: u64,
    g: u64,
    t: usize,
    m: usize,
    target: (u64, u64),
    target_kind: String,
    status: String,
    metrics: SolverMetrics,
    input_file: String,
    basis_file: String,
    log_file: String,
    solutions: usize,
    valid_relations: usize,
    witnesses: BTreeSet<Vec<Point>>,
    arithmetic: Arithmetic,
    readout_stats: Option<ZeroDimStats>,
    separating_attempts: u64,
    error: Option<String>,
    cohort: Option<CohortMetadata>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize)]
struct Point {
    x: u64,
    y: u64,
}

fn rhs(inst: &Instance, x: u64) -> u64 {
    algebra::addm(
        algebra::addm(
            algebra::mulm(algebra::mulm(x, x, inst.p), x, inst.p),
            algebra::mulm(inst.a, x, inst.p),
            inst.p,
        ),
        inst.b,
        inst.p,
    )
}

fn point_add(inst: &Instance, left: Option<Point>, right: Option<Point>) -> Option<Point> {
    let (Some(p), Some(q)) = (left, right) else {
        return left.or(right);
    };
    if p.x == q.x && algebra::addm(p.y, q.y, inst.p) == 0 {
        return None;
    }
    let (num, den) = if p.x == q.x {
        (
            algebra::addm(
                algebra::mulm(3, algebra::mulm(p.x, p.x, inst.p), inst.p),
                inst.a,
                inst.p,
            ),
            algebra::mulm(2, p.y, inst.p),
        )
    } else {
        (
            algebra::subm(q.y, p.y, inst.p),
            algebra::subm(q.x, p.x, inst.p),
        )
    };
    let slope = algebra::mulm(num, algebra::invm(den, inst.p), inst.p);
    let x = algebra::subm(
        algebra::subm(algebra::mulm(slope, slope, inst.p), p.x, inst.p),
        q.x,
        inst.p,
    );
    let y = algebra::subm(
        algebra::mulm(slope, algebra::subm(p.x, x, inst.p), inst.p),
        p.y,
        inst.p,
    );
    Some(Point { x, y })
}

fn base_points(inst: &Instance) -> Vec<Point> {
    (0..1usize << inst.t)
        .map(|k| {
            let x = algebra::mulm(inst.g, algebra::powm(inst.zeta, k as u64, inst.p), inst.p);
            let y = algebra::sqrtm(rhs(inst, x), inst.p).expect("base abscissa has no curve point");
            Point { x, y }
        })
        .collect()
}

fn target_present(inst: &Instance, m: usize) -> Point {
    let base = base_points(inst);
    (0..m)
        .fold(None, |sum, i| {
            point_add(inst, sum, Some(base[i % base.len()]))
        })
        .expect("nonidentity target")
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

fn target_absent_seeded(inst: &Instance, seed: u64) -> Option<Point> {
    let base = base_points(inst);
    let mut covered = BTreeSet::new();
    for mask in 0..(1usize << (2 * base.len())) {
        let mut sum = None;
        for (i, point) in base.iter().enumerate() {
            if mask & (1 << i) != 0 {
                let point = if mask & (1 << (base.len() + i)) == 0 {
                    *point
                } else {
                    Point {
                        x: point.x,
                        y: algebra::subm(0, point.y, inst.p),
                    }
                };
                sum = point_add(inst, sum, Some(point));
            }
        }
        if let Some(point) = sum {
            covered.insert(point);
            covered.insert(Point {
                x: point.x,
                y: algebra::subm(0, point.y, inst.p),
            });
        }
    }
    let curve_points = (0..inst.p)
        .map(|x| {
            let value = rhs(inst, x);
            if value == 0 {
                1
            } else if algebra::powm(value, (inst.p - 1) / 2, inst.p) == 1 {
                2
            } else {
                0
            }
        })
        .sum::<usize>();
    if covered.len() == curve_points {
        return None;
    }
    let (start_x, start_y) = if seed == 0 {
        (0, 0)
    } else {
        let mut state = seed;
        (
            splitmix64(&mut state) % inst.p,
            splitmix64(&mut state) % inst.p,
        )
    };
    for x_offset in 0..inst.p {
        let x = (start_x + x_offset) % inst.p;
        for y_offset in 0..inst.p {
            let y = (start_y + y_offset) % inst.p;
            if algebra::mulm(y, y, inst.p) == rhs(inst, x) {
                let point = Point { x, y };
                if covered.contains(&point) {
                    continue;
                }
                return Some(point);
            }
        }
    }
    None
}

fn target_absent(inst: &Instance, _m: usize) -> Option<Point> {
    target_absent_seeded(inst, 0)
}

fn balanced_system(inst: &Instance, x_r: u64) -> (Vec<Pol>, usize) {
    let t = inst.t;
    let n = 4 * t + 2;
    let p = inst.p;
    let x = |i: usize| Pol::var(n, i * t).scale(inst.g, p);
    let u = Pol::var(n, 4 * t);
    let v = Pol::var(n, 4 * t + 1);
    let mut eqs = vec![
        algebra::s3(&x(0), &x(1), &u, inst.a, inst.b, p),
        algebra::s3(&x(2), &x(3), &v, inst.a, inst.b, p),
        algebra::s3(&u, &v, &Pol::c(n, x_r, p), inst.a, inst.b, p),
    ];
    for i in 0..4 {
        for j in 0..t {
            let y = Pol::var(n, i * t + j);
            let next = if j + 1 < t {
                Pol::var(n, i * t + j + 1)
            } else {
                Pol::c(n, 1, p)
            };
            eqs.push(next.sub(&y.mul(&y, p), p));
        }
    }
    (eqs, n)
}

fn system(inst: &Instance, m: usize, x_r: u64, arm: Arm) -> (Vec<Pol>, usize) {
    match arm {
        Arm::Monolithic | Arm::MonolithicAa => algebra::plain_system(inst, m, x_r, false),
        Arm::Chain => algebra::plain_system(inst, m, x_r, true),
        Arm::Balanced if m == 4 => balanced_system(inst, x_r),
        // At m=3 this is deliberately the chain topology under an A/A label.
        Arm::Balanced => algebra::plain_system(inst, m, x_r, true),
    }
}

fn msolve_input(polys: &[Pol], n: usize, p: u64) -> String {
    let variables = (1..=n)
        .map(|i| format!("x{i}"))
        .collect::<Vec<_>>()
        .join(",");
    let mut equations = Vec::new();
    for poly in polys {
        let mut f = poly.to_poly(p);
        if matches!(f.len(), 0) {
            equations.push("0".into());
            continue;
        }
        let mut terms = Vec::new();
        for (powers, coefficient) in f.drain(..) {
            if coefficient == 0 {
                continue;
            }
            let mut factors = vec![coefficient.to_string()];
            for (i, exponent) in powers.iter().enumerate() {
                if *exponent == 1 {
                    factors.push(format!("x{}", i + 1));
                } else if *exponent > 1 {
                    factors.push(format!("x{}^{exponent}", i + 1));
                }
            }
            terms.push(factors.join("*"));
        }
        equations.push(terms.join("+"));
    }
    format!("{variables}\n{p}\n{}\n", equations.join(",\n"))
}

fn numeric(line: &str) -> bool {
    !line.is_empty() && line.bytes().all(|b| b.is_ascii_digit())
}

fn parse_metrics(log: &str, exit_code: Option<i32>) -> SolverMetrics {
    let mut out = SolverMetrics {
        exit_code,
        ..SolverMetrics::default()
    };
    for line in log.lines() {
        let fields: Vec<&str> = line.split_whitespace().collect();
        if fields.len() >= 11
            && numeric(fields[0])
            && numeric(fields[1])
            && numeric(fields[2])
            && numeric(fields[3])
            && fields[4] == "x"
            && numeric(fields[5])
            && fields[6].ends_with('%')
            && numeric(fields[7])
            && fields[8] == "new"
            && numeric(fields[9])
            && fields[10] == "zero"
        {
            let degree = fields[0].parse().unwrap();
            let rows = fields[3].parse().unwrap();
            let cols = fields[5].parse().unwrap();
            out.max_degree = out.max_degree.max(degree);
            out.rounds += 1;
            out.sum_cells += rows * cols;
            if rows * cols > out.max_cells {
                out.max_cells = rows * cols;
                out.widest_rows = rows;
                out.widest_cols = cols;
            }
        }
        if let Some(rest) = line.strip_prefix("Dimension of quotient:") {
            let digits: String = rest
                .trim_start()
                .chars()
                .take_while(char::is_ascii_digit)
                .collect();
            if !digits.is_empty() {
                out.quotient_dim = digits.parse().ok();
            }
        }
    }
    out
}

fn parse_basis(text: &str, n: usize, p: u64) -> Result<Option<Vec<Pol>>, String> {
    if text.contains("[-1]:") || text.contains("[1]:") {
        return Ok(None);
    }
    let start = text.find('[').ok_or("basis has no opening bracket")?;
    let end = text.rfind("]:").ok_or("basis has no closing bracket")?;
    let body = &text[start + 1..end];
    let mut basis = Vec::new();
    for polynomial in body.split(",\n") {
        let polynomial = polynomial.trim();
        if polynomial.is_empty() {
            continue;
        }
        let mut result = Pol::zero(n);
        let mut sign = 1i128;
        let mut term = String::new();
        let mut terms = Vec::new();
        for ch in polynomial.chars() {
            if ch == '+' || ch == '-' {
                terms.push((sign, std::mem::take(&mut term)));
                sign = if ch == '+' { 1 } else { -1 };
            } else if !ch.is_whitespace() {
                term.push(ch);
            }
        }
        terms.push((sign, term));
        for (sign, term) in terms {
            if term.is_empty() {
                continue;
            }
            let mut exponents = vec![0u32; n];
            let mut coefficient: i128 = 1;
            for (index, factor) in term.split('*').enumerate() {
                if index == 0 && factor.bytes().all(|b| b.is_ascii_digit() || b == b'-') {
                    coefficient = factor
                        .parse()
                        .map_err(|_| format!("bad coefficient {factor}"))?;
                    continue;
                }
                let (variable, exponent) = factor
                    .split_once('^')
                    .map(|(v, e)| (v, e.parse::<u32>().unwrap_or(0)))
                    .unwrap_or((factor, 1));
                let index = variable
                    .strip_prefix('x')
                    .ok_or_else(|| format!("bad variable {variable}"))?
                    .parse::<usize>()
                    .map_err(|_| format!("bad variable {variable}"))?;
                if index == 0 || index > n || exponent == 0 {
                    return Err(format!("bad monomial {factor}"));
                }
                exponents[index - 1] = exponent;
            }
            coefficient *= sign;
            let reduced = coefficient.rem_euclid(i128::from(p)) as u64;
            result.t.insert(exponents, reduced);
        }
        basis.push(result);
    }
    Ok(Some(basis))
}

fn solution_witnesses(
    inst: &Instance,
    m: usize,
    target: Point,
    solutions: &[Vec<u64>],
) -> BTreeSet<Vec<Point>> {
    let negated = Point {
        x: target.x,
        y: algebra::subm(0, target.y, inst.p),
    };
    let mut witnesses = BTreeSet::new();
    for solution in solutions {
        let mut unsigned = Vec::with_capacity(m);
        let mut on_curve = true;
        for i in 0..m {
            let x = algebra::mulm(inst.g, solution[i * inst.t], inst.p);
            let Some(y) = algebra::sqrtm(rhs(inst, x), inst.p) else {
                on_curve = false;
                break;
            };
            unsigned.push(Point { x, y });
        }
        if !on_curve {
            continue;
        }
        for sign_mask in 0..(1usize << m) {
            let points = unsigned
                .iter()
                .enumerate()
                .map(|(i, point)| Point {
                    x: point.x,
                    y: if sign_mask & (1 << i) == 0 {
                        point.y
                    } else {
                        algebra::subm(0, point.y, inst.p)
                    },
                })
                .collect::<Vec<_>>();
            let sum = points
                .iter()
                .fold(None, |sum, point| point_add(inst, sum, Some(*point)));
            if sum == Some(target) || sum == Some(negated) {
                witnesses.insert(points);
            }
        }
    }
    witnesses
}

fn run_arm(
    inst: &Instance,
    m: usize,
    target: Point,
    target_kind: &str,
    arm: Arm,
    output: &Path,
    seed: u64,
) -> Result<ArmReport, String> {
    let before = algebra::counts();
    let (polys, n) = system(inst, m, target.x, arm);
    let input = msolve_input(&polys, n, inst.p);
    let stem = format!("p{}-m{}-{}-{}", inst.p, m, target_kind, arm.name());
    let input_file = output.join(format!("{stem}.ms"));
    let basis_file = output.join(format!("{stem}.out"));
    let log_file = output.join(format!("{stem}.log"));
    std::fs::write(&input_file, input).map_err(|e| e.to_string())?;
    let log = Command::new("msolve")
        .args(["-t", "1", "-v", "2", "-g", "2", "-f"])
        .arg(&input_file)
        .arg("-o")
        .arg(&basis_file)
        .output()
        .map_err(|e| format!("msolve launch failed: {e}"))?;
    let mut log_bytes = log.stdout.clone();
    log_bytes.extend_from_slice(&log.stderr);
    std::fs::write(&log_file, &log_bytes).map_err(|e| e.to_string())?;
    let exit_code = log.status.code();
    let metrics = parse_metrics(&String::from_utf8_lossy(&log_bytes), exit_code);
    let mut report = ArmReport {
        arm: arm.name().into(),
        p: inst.p,
        a: inst.a,
        b: inst.b,
        g: inst.g,
        t: inst.t,
        m,
        target: (target.x, target.y),
        target_kind: target_kind.into(),
        status: "solver_failed".into(),
        metrics,
        input_file: input_file.display().to_string(),
        basis_file: basis_file.display().to_string(),
        log_file: log_file.display().to_string(),
        solutions: 0,
        valid_relations: 0,
        witnesses: BTreeSet::new(),
        arithmetic: algebra::counts().since(before),
        readout_stats: None,
        separating_attempts: 0,
        error: None,
        cohort: None,
    };
    if exit_code != Some(0) {
        report.error = Some(format!("msolve exit {exit_code:?}"));
        report.arithmetic = algebra::counts().since(before);
        return Ok(report);
    }
    let basis_text = std::fs::read_to_string(&basis_file).map_err(|e| e.to_string())?;
    let Some(basis) = parse_basis(&basis_text, n, inst.p)? else {
        report.status = "unit_ideal".into();
        report.arithmetic = algebra::counts().since(before);
        return Ok(report);
    };
    let basis_polys: Vec<_> = basis.iter().map(|p| p.to_poly(inst.p)).collect();
    let input_polys: Vec<_> = polys.iter().map(|p| p.to_poly(inst.p)).collect();
    let mut stats = ZeroDimStats::default();
    let mut solutions = Vec::new();
    for attempt in 0..16u64 {
        stats = ZeroDimStats::default();
        let mut rng = StdRng::seed_from_u64(seed.wrapping_add(attempt));
        solutions = linear_stage_from_basis(
            &basis_polys,
            &input_polys,
            n,
            inst.p,
            &mut rng,
            LinMode::Fast,
            &mut stats,
            std::time::Instant::now(),
        );
        report.separating_attempts = attempt + 1;
        if !stats.incomplete && !stats.inconsistent {
            break;
        }
    }
    if stats.incomplete || stats.inconsistent {
        report.status = "unresolved".into();
        report.error =
            Some("zero-dimensional shape/readout failed after 16 separating attempts".into());
        report.readout_stats = Some(stats);
        report.arithmetic = algebra::counts().since(before);
        return Ok(report);
    }
    report.solutions = solutions.len();
    report.witnesses = solution_witnesses(inst, m, target, &solutions);
    report.valid_relations = report.witnesses.len();
    report.readout_stats = Some(stats);
    let valid_original = solutions
        .iter()
        .all(|solution| polys.iter().all(|poly| poly.eval(solution, inst.p) == 0));
    if !valid_original {
        report.status = "invalid_original_system".into();
        report.error =
            Some("a readout assignment does not satisfy the original polynomials".into());
        report.arithmetic = algebra::counts().since(before);
        return Ok(report);
    }
    report.status = if report.valid_relations > 0 {
        "relations"
    } else {
        "no_relations"
    }
    .into();
    report.arithmetic = algebra::counts().since(before);
    Ok(report)
}

fn valid_instance(p: u64, a: u64, b: u64, g: u64, zeta: u64, t: usize) -> Instance {
    assert!((4 * a * a * a + 27 * b * b) % p != 0);
    let valid_base = |g, z| {
        (0..1usize << t).all(|k| {
            let x = algebra::mulm(g, algebra::powm(z, k as u64, p), p);
            algebra::sqrtm(
                rhs(
                    &Instance {
                        p,
                        a,
                        b,
                        g,
                        zeta: z,
                        t,
                    },
                    x,
                ),
                p,
            )
            .is_some()
        })
    };
    let (selected, selected_zeta) = [zeta, 4, 13, 9, 6, 16]
        .into_iter()
        .filter(|candidate| *candidate != 0)
        .find_map(|candidate_zeta| {
            (g..p)
                .find(|&candidate| {
                    if !valid_base(candidate, candidate_zeta) {
                        return false;
                    }
                    let inst = Instance {
                        p,
                        a,
                        b,
                        g: candidate,
                        zeta: candidate_zeta,
                        t,
                    };
                    target_absent(&inst, 3).is_some()
                })
                .map(|selected| (selected, candidate_zeta))
        })
        .expect("no lifted Kummer base with an absent target");
    let inst = Instance {
        p,
        a,
        b,
        g: selected,
        zeta: selected_zeta,
        t,
    };
    let _ = base_points(&inst);
    inst
}

struct SetupInfo {
    instance: Instance,
    base_candidates: u64,
    arithmetic: Arithmetic,
}

fn seeded_instance(p: u64, fixture_seed: u64) -> Result<SetupInfo, String> {
    let before = algebra::counts();
    let mut state = fixture_seed;
    let a = 1 + splitmix64(&mut state) % (p - 1);
    let mut b = 1 + splitmix64(&mut state) % (p - 1);
    if (4 * a * a * a + 27 * b * b) % p == 0 {
        b = b % (p - 1) + 1;
    }
    if (4 * a * a * a + 27 * b * b) % p == 0 {
        return Err("seeded curve is singular after its deterministic b adjustment".into());
    }
    let start_g = 1 + splitmix64(&mut state) % (p - 1);
    let mut base_candidates = 0;
    for candidate_zeta in [4, 13, 9, 6, 16, 2, 3, 5, 7, 11] {
        for offset in 0..p - 1 {
            let candidate = 1 + (start_g - 1 + offset) % (p - 1);
            base_candidates += 1;
            let inst = Instance {
                p,
                a,
                b,
                g: candidate,
                zeta: candidate_zeta,
                t: 2,
            };
            let valid_base = (0..4).all(|k| {
                let x = algebra::mulm(candidate, algebra::powm(candidate_zeta, k, p), p);
                algebra::sqrtm(rhs(&inst, x), p).is_some()
            });
            if valid_base && target_absent(&inst, 3).is_some() {
                return Ok(SetupInfo {
                    instance: inst,
                    base_candidates,
                    arithmetic: algebra::counts().since(before),
                });
            }
        }
    }
    Err("no seeded lifted Kummer base with an absent target".into())
}

fn selftest(output: &Path) -> Result<Vec<ArmReport>, String> {
    let inst = valid_instance(17, 2, 2, 3, 4, 2);
    let present = Point { x: 13, y: 7 };
    let absent_inst = valid_instance(83, 2, 2, 3, 4, 2);
    let absent = target_absent(&absent_inst, 3).expect("selected absent target");
    let mut reports = Vec::new();
    for arm in [
        Arm::Monolithic,
        Arm::Chain,
        Arm::Balanced,
        Arm::MonolithicAa,
    ] {
        reports.push(run_arm(&inst, 3, present, "present", arm, output, 17)?);
        reports.push(run_arm(&absent_inst, 3, absent, "absent", arm, output, 17)?);
    }
    let valid_m3 = reports.iter().all(semantic_ok);
    assert!(
        valid_m3,
        "planted m=3 present/absent controls failed: {reports:#?}"
    );
    assert!(
        witness_sets_agree(&reports),
        "m=3 witness sets differ: {reports:#?}"
    );
    let inst4 = valid_instance(17, 2, 2, 3, 16, 1);
    let m4_present = target_present(&inst4, 4);
    let m4_start = reports.len();
    for arm in [Arm::Monolithic, Arm::Chain, Arm::Balanced] {
        let report = run_arm(&inst4, 4, m4_present, "present", arm, output, 19)?;
        assert!(
            report.valid_relations > 0,
            "m=4 balanced control failed: {report:#?}"
        );
        reports.push(report);
    }
    let first_m4 = &reports[m4_start].witnesses;
    assert!(
        reports[m4_start..]
            .iter()
            .all(|report| &report.witnesses == first_m4),
        "m=4 witness sets differ"
    );
    Ok(reports)
}

#[derive(Debug, Deserialize)]
struct DerivedSeed {
    lane: u8,
    split: u8,
    replicate: u16,
    case: u32,
    stream: u16,
    seed_u64: u64,
}

#[derive(Debug, Default)]
struct CaseSeeds {
    fixture: Option<u64>,
    target: Option<u64>,
    solver: Option<u64>,
    schedule: Option<u64>,
}

fn load_cohort(path: &Path) -> Result<Vec<(u8, u16, u32, CaseSeeds)>, String> {
    let file = std::fs::File::open(path).map_err(|error| error.to_string())?;
    let mut cases: BTreeMap<(u8, u16, u32), CaseSeeds> = BTreeMap::new();
    for line in std::io::BufReader::new(file).lines() {
        let line = line.map_err(|error| error.to_string())?;
        let seed: DerivedSeed = serde_json::from_str(&line).map_err(|error| error.to_string())?;
        if seed.lane != 2 || ![1, 2, 4, 5].contains(&seed.stream) {
            continue;
        }
        let entry = cases
            .entry((seed.split, seed.replicate, seed.case))
            .or_default();
        match seed.stream {
            1 => entry.fixture = Some(seed.seed_u64),
            2 => entry.target = Some(seed.seed_u64),
            4 => entry.solver = Some(seed.seed_u64),
            5 => entry.schedule = Some(seed.seed_u64),
            _ => unreachable!(),
        }
    }
    let out = cases
        .into_iter()
        .map(|((split, replicate, case), seeds)| (split, replicate, case, seeds))
        .collect::<Vec<_>>();
    if out.len() != 16 {
        return Err(format!(
            "expected 16 frozen GAG cases including replay, found {}",
            out.len()
        ));
    }
    for (_, _, _, seeds) in &out {
        if seeds.fixture.is_none()
            || seeds.target.is_none()
            || seeds.solver.is_none()
            || seeds.schedule.is_none()
        {
            return Err("incomplete GAG logical seed row".into());
        }
    }
    Ok(out)
}

fn split_name(split: u8) -> Result<&'static str, String> {
    match split {
        0 => Ok("development"),
        1 => Ok("holdout"),
        2 => Ok("replay"),
        _ => Err("unknown GAG split".into()),
    }
}

fn semantic_ok(report: &ArmReport) -> bool {
    report.error.is_none()
        && match report.target_kind.as_str() {
            "present" => report.status == "relations" && report.valid_relations > 0,
            "absent" => {
                report.valid_relations == 0
                    && matches!(report.status.as_str(), "no_relations" | "unit_ideal")
            }
            _ => false,
        }
}

fn witness_sets_agree(reports: &[ArmReport]) -> bool {
    for kind in ["present", "absent"] {
        let mut sets = reports
            .iter()
            .filter(|report| report.target_kind == kind)
            .map(|report| &report.witnesses);
        let Some(first) = sets.next() else {
            return false;
        };
        if !sets.all(|set| set == first) {
            return false;
        }
    }
    true
}

fn run_cohort(output: &Path, seed_path: &Path) -> Result<Vec<ArmReport>, String> {
    let primes = [8191u64, 131071, 524287];
    let cases = load_cohort(seed_path)?;
    let mut reports = Vec::new();
    for (split, replicate, case, seeds) in cases {
        let p = primes[case as usize];
        let setup = seeded_instance(p, seeds.fixture.unwrap())?;
        let inst = setup.instance;
        let target_seed = seeds.target.unwrap();
        let before_targets = algebra::counts();
        let mut present = target_present(&inst, 3);
        if target_seed & 1 == 1 {
            present.y = algebra::subm(0, present.y, p);
        }
        let absent = target_absent_seeded(&inst, target_seed).expect("selected absent target");
        let target_arithmetic = algebra::counts().since(before_targets);
        let setup_arithmetic = setup
            .arithmetic
            .checked_add(target_arithmetic)
            .ok_or("setup arithmetic overflow")?;
        let split_label = split_name(split)?;
        let case_output = output.join(format!("{split_label}-r{replicate}-c{case}"));
        std::fs::create_dir_all(&case_output).map_err(|error| error.to_string())?;
        let make_metadata = |solver_seed: u64| CohortMetadata {
            split: split_label.into(),
            replicate: replicate as u64,
            case: case as u64,
            zeta: inst.zeta,
            fixture_seed: seeds.fixture.unwrap(),
            target_seed,
            solver_seed,
            base_candidates: setup.base_candidates,
            setup_arithmetic,
        };
        let m3_start = reports.len();
        for arm in [
            Arm::Monolithic,
            Arm::Chain,
            Arm::Balanced,
            Arm::MonolithicAa,
        ] {
            let solver_seed =
                splitmix64(&mut (seeds.solver.unwrap() ^ seeds.schedule.unwrap() ^ arm as u64));
            for (target, kind) in [(present, "present"), (absent, "absent")] {
                let mut report = run_arm(&inst, 3, target, kind, arm, &case_output, solver_seed)?;
                report.cohort = Some(make_metadata(solver_seed));
                reports.push(report);
            }
        }
        if !reports[m3_start..].iter().all(semantic_ok) || !witness_sets_agree(&reports[m3_start..])
        {
            continue;
        }
        // m=4 is attempted only after every m=3 semantic/resource gate passed.
        let mut present4 = target_present(&inst, 4);
        if target_seed & 1 == 1 {
            present4.y = algebra::subm(0, present4.y, p);
        }
        for arm in [Arm::Monolithic, Arm::Chain, Arm::Balanced] {
            let solver_seed = splitmix64(
                &mut (seeds.solver.unwrap() ^ seeds.schedule.unwrap() ^ 0x40 ^ arm as u64),
            );
            for (target, kind) in [(present4, "present"), (absent, "absent")] {
                let mut report = run_arm(&inst, 4, target, kind, arm, &case_output, solver_seed)?;
                report.cohort = Some(make_metadata(solver_seed));
                reports.push(report);
            }
        }
    }
    Ok(reports)
}

#[derive(Debug, Serialize)]
struct PreflightReport {
    split: String,
    replicate: u64,
    case: u64,
    p: u64,
    a: u64,
    b: u64,
    g: u64,
    zeta: u64,
    base_candidates: u64,
    setup_arithmetic: Arithmetic,
    present: Point,
    absent: Point,
}

fn preflight_cohort(seed_path: &Path) -> Result<Vec<PreflightReport>, String> {
    let primes = [8191u64, 131071, 524287];
    let mut out = Vec::new();
    for (split, replicate, case, seeds) in load_cohort(seed_path)? {
        let p = primes[case as usize];
        let setup = seeded_instance(p, seeds.fixture.unwrap())?;
        let inst = setup.instance;
        let mut present = target_present(&inst, 3);
        if seeds.target.unwrap() & 1 == 1 {
            present.y = algebra::subm(0, present.y, p);
        }
        let absent = target_absent_seeded(&inst, seeds.target.unwrap())
            .ok_or("frozen cohort has no absent target")?;
        out.push(PreflightReport {
            split: split_name(split)?.into(),
            replicate: replicate as u64,
            case: case as u64,
            p,
            a: inst.a,
            b: inst.b,
            g: inst.g,
            zeta: inst.zeta,
            base_candidates: setup.base_candidates,
            setup_arithmetic: setup.arithmetic,
            present,
            absent,
        });
    }
    Ok(out)
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(String::as_str).unwrap_or("selftest");
    let output = PathBuf::from(args.get(2).map(String::as_str).unwrap_or("gag-out"));
    std::fs::create_dir_all(&output).map_err(|e| e.to_string())?;
    if mode == "preflight" {
        let seeds = args.get(3).map(PathBuf::from).unwrap_or_else(|| {
            PathBuf::from("research/prime_field_new_leads_execution_20261210/derived-seeds.jsonl")
        });
        let reports = preflight_cohort(&seeds)?;
        let path = output.join("preflight-reports.json");
        std::fs::write(
            &path,
            serde_json::to_string_pretty(&reports).map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string())?;
        println!(
            "wrote {} preflight reports to {}",
            reports.len(),
            path.display()
        );
        return Ok(());
    }
    let reports = match mode {
        "selftest" => selftest(&output)?,
        "run" => {
            let seeds = args.get(3).map(PathBuf::from).unwrap_or_else(|| {
                PathBuf::from(
                    "research/prime_field_new_leads_execution_20261210/derived-seeds.jsonl",
                )
            });
            run_cohort(&output, &seeds)?
        }
        _ => {
            return Err(
                "usage: prime_lead_gag selftest|preflight|run OUTDIR [DERIVED_SEEDS]".into(),
            )
        }
    };
    let path = output.join(format!("{mode}-reports.json"));
    std::fs::write(
        &path,
        serde_json::to_string_pretty(&reports).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    println!("wrote {} reports to {}", reports.len(), path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unit_ideal_is_not_a_zero_dimensional_basis() {
        assert!(parse_basis("[1]:\n", 2, 17).unwrap().is_none());
        assert!(parse_basis("[-1]:\n", 2, 17).unwrap().is_none());
    }

    #[test]
    fn frozen_cohort_has_development_holdout_and_replay() {
        let cases = load_cohort(Path::new(
            "research/prime_field_new_leads_execution_20261210/derived-seeds.jsonl",
        ))
        .unwrap();
        assert_eq!(cases.len(), 16);
        for (split, expected) in [(0, 9), (1, 6), (2, 1)] {
            assert_eq!(
                cases.iter().filter(|case| case.0 == split).count(),
                expected
            );
        }
        assert!(cases.iter().all(|case| case.2 < 3));
    }
}
