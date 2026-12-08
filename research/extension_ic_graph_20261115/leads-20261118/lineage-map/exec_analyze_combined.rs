#!/usr/bin/env rust
// exec_analyze_combined.rs — the lineage-map combined-round analysis
// (PROTOCOL.md §4: the combined arm carries all passing flags; the combined
// verdict governs). Std-only Rust, overflow checks on, compiled by
// run_combined.sh with `rustc -O -C overflow-checks=on`.
//
// Usage: exec_analyze_combined <results.tsv> <targets.tsv (l1c1-cost run 1)> <analysis.json> <bootstrap seed>
//
// results.tsv columns (one row per target, written by run_combined.sh):
//   0 i
//   1 rel_B 2 front_B 3 desc_B 4 la_B 5 wall_B 6 cpu_B
//   7 rel_X 8 front_X 9 desc_X 10 la_X 11 wall_X 12 cpu_X
//   13 public_sha256
//   14 rel_delta = rel_X - rel_B
//   15 w8_certified (true|false)
//   16 small8_share (the W8-STRUCTURE gate statistic, per target)
//
// B = control (the frozen arm_bc binary, the pre-cut baseline recipe),
// X = candidate (the combined recipe: STICK=1 + W8=1 + SHAREDBFAST=1 when
// the C3 primary passed, else STICK=1 + W8=1). Primaries (frozen rule each):
// R_relations = Σ rel_X / Σ rel_B and R_linear_algebra = Σ la_X / Σ la_B,
// ratios of sums over targets, paired cluster bootstrap 95% intervals
// (20,000 resamples, the seed from argv). Verdict rule (frozen):
// MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if
// L > 1.0; else INCONCLUSIVE.
//
// Built-in control: the descent sums must be exactly equal (no cut touches
// the descent phase). E2E_with_l1c1_descent follows the frozen C1
// convention (PROTOCOL.md §4): front + run 1's counted C_l1c1.

use std::collections::HashMap;
use std::process::exit;

struct Row {
    i: u64,
    rel_b: f64,
    front_b: f64,
    desc_b: f64,
    la_b: f64,
    rel_x: f64,
    front_x: f64,
    desc_x: f64,
    la_x: f64,
    cpu_b: f64,
    cpu_x: f64,
    sha: String,
    rel_delta: f64,
    w8_certified: bool,
    small8_share: f64,
}

// xorshift64* — deterministic, documented in analysis.json.
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed | 1)
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
}

fn f(s: &str) -> f64 {
    s.parse::<f64>().unwrap_or_else(|e| panic!("bad float {:?}: {}", s, e))
}

fn percentile(sorted: &mut [f64], q: f64) -> f64 {
    let idx = (q * (sorted.len() as f64 - 1.0)).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 5 {
        eprintln!("usage: exec_analyze_combined <results.tsv> <targets.tsv> <analysis.json> <seed>");
        exit(2);
    }
    let seed: u64 = args[4].parse().expect("seed");

    // results.tsv
    let text = std::fs::read_to_string(&args[1]).expect("read results.tsv");
    let mut rows: Vec<Row> = Vec::new();
    for (n, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() != 17 {
            eprintln!("line {}: {} columns, expected 17", n + 1, c.len());
            exit(3);
        }
        rows.push(Row {
            i: c[0].parse().expect("i"),
            rel_b: f(c[1]),
            front_b: f(c[2]),
            desc_b: f(c[3]),
            la_b: f(c[4]),
            rel_x: f(c[7]),
            front_x: f(c[8]),
            desc_x: f(c[9]),
            la_x: f(c[10]),
            cpu_b: f(c[6]),
            cpu_x: f(c[12]),
            sha: c[13].to_string(),
            rel_delta: f(c[14]),
            w8_certified: c[15] == "true",
            small8_share: f(c[16]),
        });
    }
    if rows.len() != 128 {
        eprintln!("{} rows, expected 128", rows.len());
        exit(3);
    }

    let sum = |pick: fn(&Row) -> f64| rows.iter().map(pick).sum::<f64>();
    let rel_b = sum(|r| r.rel_b);
    let rel_x = sum(|r| r.rel_x);
    let la_b = sum(|r| r.la_b);
    let la_x = sum(|r| r.la_x);
    let desc_b = sum(|r| r.desc_b);
    let desc_x = sum(|r| r.desc_x);

    // Built-in control: no cut touches the descent phase.
    if desc_b != desc_x {
        eprintln!("descent control failed: Σ desc_X = {desc_x} != Σ desc_B = {desc_b}");
        exit(4);
    }

    // targets.tsv: C_l1c1 per public sha (col 1 = public_sha256, col 26 = C_l1c1)
    let tt = std::fs::read_to_string(&args[2]).expect("read targets.tsv");
    let mut d_map: HashMap<String, f64> = HashMap::new();
    for line in tt.lines() {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() > 26 && c[0] == "primary" {
            d_map.insert(c[1].to_string(), f(c[26]));
        }
    }
    let mut missing = 0;
    for r in &rows {
        if !d_map.contains_key(&r.sha) {
            missing += 1;
        }
    }
    if missing != 0 {
        eprintln!("{} targets missing C_l1c1 in targets.tsv", missing);
        exit(3);
    }

    let front_b = sum(|r| r.front_b);
    let front_x = sum(|r| r.front_x);
    let rel_delta = sum(|r| r.rel_delta);
    // E2E: the frozen C1 convention (front + C_l1c1).
    let e2e_b: f64 = rows.iter().map(|r| r.front_b + d_map[&r.sha]).sum();
    let e2e_x: f64 = rows.iter().map(|r| r.front_x + d_map[&r.sha]).sum();
    let cpu_b: f64 = sum(|r| r.cpu_b);
    let cpu_x: f64 = sum(|r| r.cpu_x);
    let certified = rows.iter().filter(|r| r.w8_certified).count();
    let min_share = rows.iter().map(|r| r.small8_share).fold(f64::INFINITY, f64::min);

    // paired cluster bootstrap over targets
    fn boot<F, G>(rows: &[Row], num: F, den: G, seed: u64) -> (f64, f64, f64)
    where
        F: Fn(&Row) -> f64,
        G: Fn(&Row) -> f64,
    {
        let n = rows.len();
        let mut rng = Rng::new(seed);
        let mut samples = Vec::with_capacity(20_000);
        for _ in 0..20_000 {
            let mut sn = 0.0f64;
            let mut sd = 0.0f64;
            for _ in 0..n {
                let r = &rows[rng.below(n as u64) as usize];
                sn += num(r);
                sd += den(r);
            }
            samples.push(sn / sd);
        }
        samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
        (percentile(&mut samples, 0.025), samples[10_000], percentile(&mut samples, 0.975))
    }
    let (rel_l, rel_m, rel_u) = boot(&rows, |r| r.rel_x, |r| r.rel_b, seed);
    let (la_l, la_m, la_u) = boot(&rows, |r| r.la_x, |r| r.la_b, seed.wrapping_add(2));
    let (e2e_l, e2e_m, e2e_u) = boot(
        &rows,
        |r| r.front_x + d_map[&r.sha],
        |r| r.front_b + d_map[&r.sha],
        seed.wrapping_add(3),
    );

    fn verdict(u: f64, l: f64) -> &'static str {
        if u < 0.8 {
            "MATERIAL-REDUCTION"
        } else if u < 1.0 {
            "REDUCES"
        } else if l > 1.0 {
            "INCREASES"
        } else {
            "INCONCLUSIVE"
        }
    }
    let rel_verdict = verdict(rel_u, rel_l);
    let la_verdict = verdict(la_u, la_l);

    let mut out = String::new();
    out.push_str("{\n");
    out.push_str(&format!("  \"schema\": \"lineage-map.combined/v1\",\n"));
    out.push_str(&format!("  \"targets\": {},\n", rows.len()));
    out.push_str(&format!("  \"bootstrap\": {{\"resamples\": 20000, \"seed\": {seed}, \"rng\": \"xorshift64*, paired cluster over targets\", \"interval\": \"percentile 2.5/97.5\"}},\n"));
    out.push_str(&format!("  \"sums\": {{\"relations_B\": {rel_b:.0}, \"relations_X\": {rel_x:.0}, \"front_B\": {front_b:.0}, \"front_X\": {front_x:.0}, \"descent\": {desc_b:.0}, \"la_B\": {la_b:.0}, \"la_X\": {la_x:.0}}},\n"));
    out.push_str(&format!("  \"R_relations\": {{\"point\": {:.6}, \"ci95\": [{rel_l:.6}, {rel_u:.6}], \"median\": {rel_m:.6}}},\n", rel_x / rel_b));
    out.push_str(&format!("  \"R_relations_verdict\": \"{rel_verdict}\",\n"));
    out.push_str(&format!("  \"R_linear_algebra\": {{\"point\": {:.6}, \"ci95\": [{la_l:.6}, {la_u:.6}], \"median\": {la_m:.6}}},\n", la_x / la_b));
    out.push_str(&format!("  \"R_linear_algebra_verdict\": \"{la_verdict}\",\n"));
    out.push_str(&format!("  \"R_descent\": {{\"point\": {:.6}, \"expected\": 1.0, \"control\": \"exact equality of the sums (built-in control)\"}},\n", desc_x / desc_b));
    out.push_str(&format!("  \"R_front\": {{\"point\": {:.6}}},\n", front_x / front_b));
    out.push_str(&format!("  \"R_pipeline\": {{\"point\": {:.6}}},\n", (front_x + desc_x) / (front_b + desc_b)));
    out.push_str(&format!("  \"E2E_with_l1c1_descent\": {{\"point\": {:.6}, \"ci95\": [{e2e_l:.6}, {e2e_u:.6}], \"median\": {e2e_m:.6}, \"descent_source\": \"l1c1-cost run 1 targets.tsv C_l1c1\", \"convention\": \"front + C_l1c1 (frozen C1 convention, PROTOCOL.md §4)\"}},\n", e2e_x / e2e_b));
    out.push_str(&format!("  \"W8\": {{\"certified_targets\": {certified}, \"fallback_targets\": {}, \"small8_share_min\": {min_share:.6}}},\n", rows.len() - certified));
    out.push_str(&format!("  \"Combined_effect\": {{\"rel_delta_sum\": {rel_delta:.0}, \"note\": \"relations(X) - relations(B); the C1+C3 relations effect\"}},\n"));
    out.push_str(&format!("  \"CPU_indicative\": {{\"sum_B\": {cpu_b:.1}, \"sum_X\": {cpu_x:.1}, \"ratio\": {:.4}, \"isolation\": \"none (shared host, one process at a time)\"}},\n", cpu_x / cpu_b));
    out.push_str(&format!("  \"standing\": \"[pcc:unverified]\"\n"));
    out.push_str("}\n");
    std::fs::write(&args[3], &out).expect("write analysis.json");
    println!("R_relations = {:.6} [{rel_l:.6}, {rel_u:.6}] -> {rel_verdict}", rel_x / rel_b);
    println!("R_linear_algebra = {:.6} [{la_l:.6}, {la_u:.6}] -> {la_verdict}", la_x / la_b);
    println!("R_descent = {:.6} (control: exact) | R_front = {:.6} | R_pipeline = {:.6} | E2E_l1c1 = {:.6} [{e2e_l:.6}, {e2e_u:.6}]", desc_x / desc_b, front_x / front_b, (front_x + desc_x) / (front_b + desc_b), e2e_x / e2e_b);
    println!("W8: certified {}/{} | rel_delta sum = {rel_delta:.0}", certified, rows.len());
}