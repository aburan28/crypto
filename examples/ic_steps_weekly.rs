//! `ic_steps_weekly`: one timing of every index-calculus step on one shared
//! Koblitz curve panel, for the weekly speed-over-time history.
//!
//! ```bash
//! cargo build --release --example ic_steps_weekly
//! target/release/examples/ic_steps_weekly run --panel docs/perf/ic-steps-panel.json > run.json
//! target/release/examples/ic_steps_weekly bases --n 17 --m 2   # admissible ell for a new cell
//! python3 scripts/perf/ic_steps_weekly.py --help              # record + render the history
//! ```
//!
//! Every cell of the panel (`docs/perf/ic-steps-panel.json`) fixes a Koblitz
//! curve `E_a / F_{2^n}`, a Frobenius-invariant factor base of dimension `ell`
//! (chosen by the rule of `examples/pdp_bench.rs::choose_base`), a summand
//! count `m` and a seeded target set (planted sums of `m` base points, plus
//! random `[k]G`).  The same cell and the same targets go to each step:
//!
//! | step | entry point |
//! |:--|:--|
//! | `relation_finding` | `RelationCollector::collect` (the production pair-table oracle), a fixed probe range |
//! | `f4` | `groebner_decompose` with `SolverEngine::MatrixF4` |
//! | `f5` | `groebner_decompose` with `SolverEngine::MatrixF5` |
//! | `decomposer` | `enumerate_decompose`, the exhaustive `|F|^(m-1)` brute force |
//! | `sat` | `sat_decompose` (native XOR CDCL, degree-2 Macaulay preprocessing) |
//!
//! Each step is warmed up once (filling the per-thread template memo the
//! index runner also pays once) and then timed `repeats` times on one thread;
//! the median is the headline.  A step faster than 0.25 s a pass repeats its
//! pass inside each sample until the sample reaches 0.25 s, and reports the
//! time per pass, so sub-millisecond steps are not timer noise.  Setup (curve, base, targets) is untimed.
//! Every returned decomposition is re-checked in the curve group, and the
//! verdicts of the four decomposers are compared target by target, so a step
//! that got faster by answering differently shows up as a disagreement, not a
//! speedup.  These are engineering (stage) timings in the sense of AGENTS.md
//! §3: they make no end-to-end ECDLP claim.

use crypto_lib::binary_ecc::BinaryPoint;
use crypto_lib::cryptanalysis::koblitz_groebner::{FieldStructure, SolverEngine};
use crypto_lib::cryptanalysis::koblitz_index_calculus::{
    build_frobenius_factor_base_from_divisor, enumerate_decompose, groebner_decompose,
    invariant_factors, sat_decompose, FrobeniusFactorBase, KoblitzCurve, KoblitzIcOptions,
    RelationCollector, RelationWorkUnit,
};
use num_bigint::BigUint;
use rand::{rngs::StdRng, Rng, SeedableRng};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::time::Instant;

#[derive(Deserialize)]
struct Panel {
    schema: String,
    repeats: usize,
    f4_f5_max_degree: u32,
    node_budget: usize,
    sat_max_models: usize,
    sat_macaulay_degree: Option<u32>,
    cells: Vec<CellSpec>,
}

#[derive(Deserialize, Clone)]
struct CellSpec {
    name: String,
    n: u32,
    ell: u32,
    m: usize,
    planted: usize,
    random: usize,
    seed: u64,
    relation_trials: u64,
    /// Steps to skip on this cell (e.g. the brute force where `|F|^(m-1)`
    /// is out of reach); a skipped step is recorded as skipped.
    #[serde(default)]
    skip: Vec<String>,
}

#[derive(Serialize)]
struct StepResult {
    cell: String,
    step: &'static str,
    skipped: bool,
    repeats: usize,
    median_s: f64,
    min_s: f64,
    max_s: f64,
    /// Targets the step decided (found a decomposition or refuted one).
    decided: usize,
    /// Targets it decomposed.
    found: usize,
    targets: usize,
    /// Returned decompositions that failed the group re-check.
    bad_witnesses: usize,
    /// Passes per timed sample (fast steps repeat to reach a measurable
    /// sample); `median_s` etc. are always seconds per single pass.
    inner_passes: usize,
    /// `relation_finding` only: probes drawn and relations found.
    #[serde(skip_serializing_if = "Option::is_none")]
    trials: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    relations: Option<usize>,
}

#[derive(Serialize)]
struct CellInfo {
    name: String,
    a: u8,
    n: u32,
    ell: u32,
    m: usize,
    factor_base_points: usize,
    subgroup_bits: u64,
    planted: usize,
    random: usize,
}

#[derive(Serialize)]
struct Run {
    schema: &'static str,
    panel_schema: String,
    threads: usize,
    cells: Vec<CellInfo>,
    results: Vec<StepResult>,
    /// `(cell, target index, step a, step b)` where two decomposers both
    /// decided a target and disagree on whether it decomposes.
    disagreements: Vec<(String, usize, &'static str, &'static str)>,
}

struct Cell {
    spec: CellSpec,
    kc: KoblitzCurve,
    fb: FrobeniusFactorBase,
    index_of: HashMap<(BigUint, BigUint), usize>,
    st: FieldStructure,
    targets: Vec<BinaryPoint>,
}

/// `examples/pdp_bench.rs::choose_base`: over `a = 0, 1`, every subset of
/// the invariant factors of total degree `ell` whose base reaches every
/// cofactor class with `m` summands; keep the one with the most points.
fn choose_base(n: u32, ell: u32, m: usize) -> Option<(KoblitzCurve, FrobeniusFactorBase)> {
    let mut best: Option<(KoblitzCurve, FrobeniusFactorBase)> = None;
    for a in 0u8..=1 {
        let Some(kc) = KoblitzCurve::new(a, n) else {
            continue;
        };
        let degs: Vec<usize> = invariant_factors(&kc)
            .iter()
            .map(|f| f.degree().unwrap_or(0))
            .collect();
        let k = degs.len().min(16);
        for mask in 1u32..1 << k {
            let idx: Vec<usize> = (0..k).filter(|&i| mask >> i & 1 == 1).collect();
            if idx.iter().map(|&i| degs[i]).sum::<usize>() != ell as usize {
                continue;
            }
            let Some(fb) = build_frobenius_factor_base_from_divisor(&kc, &idx) else {
                continue;
            };
            if !fb.m_can_decompose(&kc, m) {
                continue;
            }
            if best
                .as_ref()
                .is_none_or(|b| fb.points.len() > b.1.points.len())
            {
                best = Some((kc.clone(), fb));
            }
        }
    }
    best
}

fn build_cell(spec: &CellSpec) -> Cell {
    let (kc, fb) = choose_base(spec.n, spec.ell, spec.m).unwrap_or_else(|| {
        panic!(
            "cell {}: no admissible base for n = {}, ell = {}, m = {} (run `bases`)",
            spec.name, spec.n, spec.ell, spec.m
        )
    });
    let st = FieldStructure::new(kc.n, &kc.curve.irreducible);
    let index_of = fb.index_map();
    let mut rng = StdRng::seed_from_u64(spec.seed);
    let mut targets = Vec::new();
    while targets.len() < spec.planted {
        let t = (0..spec.m).fold(BinaryPoint::Infinity, |acc, _| {
            kc.add(&acc, &fb.points[rng.gen_range(0..fb.points.len())])
        });
        if matches!(t, BinaryPoint::Affine { .. }) {
            targets.push(t);
        }
    }
    while targets.len() < spec.planted + spec.random {
        let k = BigUint::from(rng.gen_range(1u64..u64::MAX));
        let t = kc.mul(kc.generator(), &k);
        if matches!(t, BinaryPoint::Affine { .. }) {
            targets.push(t);
        }
    }
    Cell {
        spec: spec.clone(),
        kc,
        fb,
        index_of,
        st,
        targets,
    }
}

/// Re-check `R = Σ points[i]` in the curve group.
fn witness_ok(c: &Cell, target: &BinaryPoint, idx: &[usize]) -> bool {
    idx.len() == c.spec.m
        && idx.iter().all(|&i| i < c.fb.points.len())
        && idx
            .iter()
            .fold(BinaryPoint::Infinity, |acc, &i| c.kc.add(&acc, &c.fb.points[i]))
            == *target
}

fn median(xs: &mut [f64]) -> f64 {
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let k = xs.len();
    if k % 2 == 1 {
        xs[k / 2]
    } else {
        (xs[k / 2 - 1] + xs[k / 2]) / 2.0
    }
}

/// Outcome of one decomposer on one target: `None` = undecided (budget
/// exhausted or unsupported), `Some(None)` = refuted, `Some(Some(w))` = found.
type Verdict = Option<Option<Vec<usize>>>;

/// A timed sample shorter than this is mostly timer and scheduler noise, so
/// a fast step repeats its pass inside one sample until the sample is at
/// least this long and reports the time per pass.
const MIN_SAMPLE_S: f64 = 0.25;

/// Passes per sample so one sample takes at least [`MIN_SAMPLE_S`], from the
/// warm-up pass's time.
fn inner_passes(warmup_s: f64) -> usize {
    if warmup_s >= MIN_SAMPLE_S {
        1
    } else {
        ((MIN_SAMPLE_S / warmup_s.max(1e-7)).ceil() as usize).clamp(1, 1_000_000)
    }
}

/// Time `f` over every target (one warm-up pass, then `repeats` samples of
/// `inner` passes each) and return the seconds per pass of each sample and
/// the verdicts of the last pass.
fn time_decomposer(
    repeats: usize,
    c: &Cell,
    f: &dyn Fn(&BinaryPoint) -> Verdict,
) -> (Vec<f64>, Vec<Verdict>, usize) {
    let t0 = Instant::now();
    for t in &c.targets {
        std::hint::black_box(f(t));
    }
    let inner = inner_passes(t0.elapsed().as_secs_f64());
    let mut times = Vec::with_capacity(repeats);
    let mut verdicts = Vec::new();
    for _ in 0..repeats {
        let t0 = Instant::now();
        for _ in 1..inner {
            for t in &c.targets {
                std::hint::black_box(f(t));
            }
        }
        let v: Vec<Verdict> = c.targets.iter().map(f).collect();
        times.push(t0.elapsed().as_secs_f64() / inner as f64);
        verdicts = v;
    }
    (times, verdicts, inner)
}

fn summarize(
    c: &Cell,
    step: &'static str,
    mut times: Vec<f64>,
    verdicts: &[Verdict],
    inner: usize,
) -> StepResult {
    let min_s = times.iter().cloned().fold(f64::INFINITY, f64::min);
    let max_s = times.iter().cloned().fold(0.0, f64::max);
    let repeats = times.len();
    let median_s = median(&mut times);
    let decided = verdicts.iter().filter(|v| v.is_some()).count();
    let mut found = 0;
    let mut bad = 0;
    for (t, v) in c.targets.iter().zip(verdicts) {
        if let Some(Some(w)) = v {
            found += 1;
            if !witness_ok(c, t, w) {
                bad += 1;
            }
        }
    }
    StepResult {
        cell: c.spec.name.clone(),
        step,
        skipped: false,
        repeats,
        median_s,
        min_s,
        max_s,
        decided,
        found,
        targets: c.targets.len(),
        bad_witnesses: bad,
        inner_passes: inner,
        trials: None,
        relations: None,
    }
}

fn skipped(c: &Cell, step: &'static str) -> StepResult {
    StepResult {
        cell: c.spec.name.clone(),
        step,
        skipped: true,
        repeats: 0,
        median_s: 0.0,
        min_s: 0.0,
        max_s: 0.0,
        decided: 0,
        found: 0,
        targets: c.targets.len(),
        bad_witnesses: 0,
        inner_passes: 0,
        trials: None,
        relations: None,
    }
}

fn run_cell(panel: &Panel, c: &Cell, out: &mut Run) {
    let skip = |s: &str| c.spec.skip.iter().any(|x| x == s);
    let r = panel.repeats;

    // Relation finding: the production collector over a fixed probe range.
    if skip("relation_finding") {
        out.results.push(skipped(c, "relation_finding"));
    } else {
        let opts = KoblitzIcOptions {
            m: c.spec.m,
            seed: c.spec.seed,
            ..KoblitzIcOptions::default()
        };
        let collector = RelationCollector::new(&c.kc, &c.fb, &opts).unwrap_or_else(|| {
            panic!("cell {}: relation collector unavailable", c.spec.name)
        });
        let unit = RelationWorkUnit {
            seed: c.spec.seed,
            start: 0,
            count: c.spec.relation_trials,
        };
        let t0 = Instant::now();
        std::hint::black_box(collector.collect(unit));
        let inner = inner_passes(t0.elapsed().as_secs_f64());
        let mut times = Vec::with_capacity(r);
        let mut last = None;
        for _ in 0..r {
            let t0 = Instant::now();
            for _ in 1..inner {
                std::hint::black_box(collector.collect(unit));
            }
            let (rels, rep) = collector.collect(unit);
            times.push(t0.elapsed().as_secs_f64() / inner as f64);
            last = Some((rels, rep));
        }
        let (rels, rep) = last.expect("repeats >= 1");
        let min_s = times.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_s = times.iter().cloned().fold(0.0, f64::max);
        let bad = rels
            .iter()
            .filter(|rel| {
                let probe = c.kc.mul(c.kc.generator(), &BigUint::from(rel.a));
                rel.points
                    .iter()
                    .fold(BinaryPoint::Infinity, |acc, &i| c.kc.add(&acc, &c.fb.points[i]))
                    != probe
            })
            .count();
        out.results.push(StepResult {
            cell: c.spec.name.clone(),
            step: "relation_finding",
            skipped: false,
            repeats: r,
            median_s: median(&mut times),
            min_s,
            max_s,
            decided: rep.trials,
            found: rep.relations,
            targets: rep.trials,
            bad_witnesses: bad,
            inner_passes: inner,
            trials: Some(rep.trials),
            relations: Some(rep.relations),
        });
    }

    let deg = panel.f4_f5_max_degree;
    let budget = panel.node_budget;
    let gb = |engine: SolverEngine| {
        move |t: &BinaryPoint| -> Verdict {
            let (d, s) = groebner_decompose(
                &c.kc, &c.fb, &c.index_of, &c.st, t, c.spec.m, engine, budget,
            );
            if d.is_none() && (s.exhausted || s.unsupported) {
                None
            } else {
                Some(d)
            }
        }
    };
    let f4 = gb(SolverEngine::MatrixF4 { max_degree: deg });
    let f5 = gb(SolverEngine::MatrixF5 { max_degree: deg });
    let brute = |t: &BinaryPoint| -> Verdict {
        Some(enumerate_decompose(&c.kc, &c.fb, &c.index_of, t, c.spec.m))
    };
    let sat = |t: &BinaryPoint| -> Verdict {
        let (d, s) = sat_decompose(
            &c.kc,
            &c.fb,
            &c.index_of,
            &c.st,
            t,
            c.spec.m,
            panel.sat_max_models,
            panel.sat_macaulay_degree,
        );
        if d.is_none() && (s.exhausted || s.unsupported) {
            None
        } else {
            Some(d)
        }
    };
    let steps: [(&'static str, &dyn Fn(&BinaryPoint) -> Verdict); 4] =
        [("f4", &f4), ("f5", &f5), ("decomposer", &brute), ("sat", &sat)];
    let mut verdicts: Vec<(&'static str, Vec<Verdict>)> = Vec::new();
    for (name, f) in steps {
        if skip(name) {
            out.results.push(skipped(c, name));
            continue;
        }
        let (times, v, inner) = time_decomposer(r, c, f);
        out.results.push(summarize(c, name, times, &v, inner));
        eprintln!(
            "  {:<12} {:<16} median {:.4}s",
            c.spec.name,
            name,
            out.results.last().unwrap().median_s
        );
        verdicts.push((name, v));
    }
    for i in 0..verdicts.len() {
        for j in i + 1..verdicts.len() {
            for t in 0..c.targets.len() {
                if let (Some(a), Some(b)) = (&verdicts[i].1[t], &verdicts[j].1[t]) {
                    if a.is_some() != b.is_some() {
                        out.disagreements.push((
                            c.spec.name.clone(),
                            t,
                            verdicts[i].0,
                            verdicts[j].0,
                        ));
                    }
                }
            }
        }
    }
}

fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter()
        .position(|a| a == key)
        .and_then(|i| args.get(i + 1).cloned())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("run") => {
            let path = arg(&args, "--panel").unwrap_or_else(|| "docs/perf/ic-steps-panel.json".into());
            let panel: Panel = serde_json::from_str(
                &std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}")),
            )
            .expect("panel parses");
            assert_eq!(panel.schema, "ic-steps-panel/v1", "unknown panel schema");
            assert!(panel.repeats >= 1);
            let threads: usize = arg(&args, "--threads")
                .map(|s| s.parse().expect("--threads N"))
                .unwrap_or(1);
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build_global()
                .expect("rayon pool");
            let only = arg(&args, "--cell");
            let mut out = Run {
                schema: "ic-steps-run/v1",
                panel_schema: panel.schema.clone(),
                threads,
                cells: Vec::new(),
                results: Vec::new(),
                disagreements: Vec::new(),
            };
            for spec in &panel.cells {
                if only.as_deref().is_some_and(|o| o != spec.name) {
                    continue;
                }
                let t0 = Instant::now();
                let c = build_cell(spec);
                eprintln!(
                    "cell {}: a = {}, n = {}, ell = {}, m = {}, |F| = {} (setup {:.2}s)",
                    spec.name,
                    c.kc.a,
                    c.kc.n,
                    spec.ell,
                    spec.m,
                    c.fb.points.len(),
                    t0.elapsed().as_secs_f64()
                );
                out.cells.push(CellInfo {
                    name: spec.name.clone(),
                    a: c.kc.a,
                    n: c.kc.n,
                    ell: spec.ell,
                    m: spec.m,
                    factor_base_points: c.fb.points.len(),
                    subgroup_bits: c.kc.subgroup_order.bits(),
                    planted: spec.planted,
                    random: spec.random,
                });
                run_cell(&panel, &c, &mut out);
            }
            println!("{}", serde_json::to_string_pretty(&out).expect("serialize"));
            if !out.disagreements.is_empty()
                || out.results.iter().any(|r| r.bad_witnesses > 0)
            {
                eprintln!("verdict check FAILED: see `disagreements` / `bad_witnesses`");
                std::process::exit(2);
            }
        }
        Some("bases") => {
            let n: u32 = arg(&args, "--n").expect("--n").parse().unwrap();
            let m: usize = arg(&args, "--m").expect("--m").parse().unwrap();
            for ell in 1..n {
                if let Some((kc, fb)) = choose_base(n, ell, m) {
                    println!(
                        "n = {n}, m = {m}: ell = {ell}, a = {}, |F| = {}",
                        kc.a,
                        fb.points.len()
                    );
                }
            }
        }
        _ => {
            eprintln!("usage: ic_steps_weekly run [--panel P] [--threads N] [--cell NAME]");
            eprintln!("       ic_steps_weekly bases --n N --m M");
            std::process::exit(1);
        }
    }
}
