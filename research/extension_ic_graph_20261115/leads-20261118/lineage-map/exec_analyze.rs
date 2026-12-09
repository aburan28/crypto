#!/usr/bin/env rust
// exec_analyze.rs — the lineage-map composition analysis (PROTOCOL.md §4 +
// AMENDMENT_1.md A1/A5/A7). Std-only Rust, overflow checks on, compiled by
// run.sh with `rustc -O -C overflow-checks=on` (the l1c1_analyze.rs pattern).
//
// Usage: exec_analyze <results.tsv> <targets.tsv (l1c1-cost run 1)> <analysis.json> <bootstrap seed>
//
// results.tsv columns (one row per target, written by run.sh):
//   0 i
//   1 rel_A 2 front_A 3 desc_A 4 la_A 5 wall_A 6 cpu_A
//   7 rel_B 8 front_B 9 desc_B 10 la_B 11 wall_B 12 cpu_B
//   13 rel_C 14 front_C 15 desc_C 16 la_C 17 wall_C 18 cpu_C
//   19 public_sha256
//   20 inc_delta = rel_B - rel_A   (the F-acc charge; accounting)
//   21 stick_delta = rel_C - rel_B (the C1 effect)
//
// Endpoints: ratios of sums over targets, paired cluster bootstrap 95%
// interval (20,000 resamples, the seed from argv). Verdict rule (frozen):
// MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if
// L > 1.0; else INCONCLUSIVE.

use std::collections::HashMap;
use std::process::exit;

struct Row {
    i: u64,
    rel_a: f64,
    front_a: f64,
    rel_b: f64,
    front_b: f64,
    desc_b: f64,
    rel_c: f64,
    front_c: f64,
    desc_c: f64,
    la_b: f64,
    la_c: f64,
    cpu_b: f64,
    cpu_c: f64,
    sha: String,
    inc_delta: f64,
    stick_delta: f64,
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
        eprintln!("usage: exec_analyze <results.tsv> <targets.tsv> <analysis.json> <seed>");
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
        if c.len() != 22 {
            eprintln!("line {}: {} columns, expected 22", n + 1, c.len());
            exit(3);
        }
        rows.push(Row {
            i: c[0].parse().expect("i"),
            rel_a: f(c[1]),
            front_a: f(c[2]),
            rel_b: f(c[7]),
            front_b: f(c[8]),
            desc_b: f(c[9]),
            rel_c: f(c[13]),
            front_c: f(c[14]),
            desc_c: f(c[15]),
            la_b: f(c[10]),
            la_c: f(c[16]),
            cpu_b: f(c[12]),
            cpu_c: f(c[18]),
            sha: c[19].to_string(),
            inc_delta: f(c[20]),
            stick_delta: f(c[21]),
        });
    }
    if rows.len() != 128 {
        eprintln!("{} rows, expected 128", rows.len());
        exit(3);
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

    let n = rows.len();
    // sums
    let sum = |pick: fn(&Row) -> f64| rows.iter().map(pick).sum::<f64>();
    let rel_a = sum(|r| r.rel_a);
    let rel_b = sum(|r| r.rel_b);
    let rel_c = sum(|r| r.rel_c);
    let front_b = sum(|r| r.front_b);
    let front_c = sum(|r| r.front_c);
    let desc_b = sum(|r| r.desc_b);
    let desc_c = sum(|r| r.desc_c);
    let la_b = sum(|r| r.la_b);
    let la_c = sum(|r| r.la_c);
    let inc_delta = sum(|r| r.inc_delta);
    let stick_delta = sum(|r| r.stick_delta);
    let e2e_b: f64 = rows.iter().map(|r| r.front_b + d_map[&r.sha]).sum();
    let e2e_c: f64 = rows.iter().map(|r| r.front_c + d_map[&r.sha]).sum();
    let pipe_b: f64 = rows.iter().map(|r| r.front_b + r.desc_b).sum();
    let pipe_c: f64 = rows.iter().map(|r| r.front_c + r.desc_c).sum();
    let cpu_b: f64 = sum(|r| r.cpu_b);
    let cpu_c: f64 = sum(|r| r.cpu_c);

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
    let (rel_l, rel_m, rel_u) = boot(&rows, |r| r.rel_c, |r| r.rel_b, seed);
    let (e2e_l, e2e_m, e2e_u) = boot(&rows, |r| r.front_c + d_map[&r.sha], |r| r.front_b + d_map[&r.sha], seed.wrapping_add(1));
    let (pipe_l, pipe_m, pipe_u) = boot(&rows, |r| r.front_c + r.desc_c, |r| r.front_b + r.desc_b, seed.wrapping_add(2));

    let verdict = if rel_u < 0.8 {
        "MATERIAL-REDUCTION"
    } else if rel_u < 1.0 {
        "REDUCES"
    } else if rel_l > 1.0 {
        "INCREASES"
    } else {
        "INCONCLUSIVE"
    };

    let mut out = String::new();
    out.push_str("{\n");
    out.push_str(&format!("  \"schema\": \"lineage-map.composition/v1\",\n"));
    out.push_str(&format!("  \"targets\": {n},\n"));
    out.push_str(&format!("  \"bootstrap\": {{\"resamples\": 20000, \"seed\": {seed}, \"rng\": \"xorshift64*, paired cluster over targets\", \"interval\": \"percentile 2.5/97.5\"}},\n"));
    out.push_str(&format!("  \"sums\": {{\"relations_A\": {rel_a:.0}, \"relations_B\": {rel_b:.0}, \"relations_C\": {rel_c:.0}, \"front_B\": {front_b:.0}, \"front_C\": {front_c:.0}, \"descent_B\": {desc_b:.0}, \"descent_C\": {desc_c:.0}, \"la_B\": {la_b:.0}, \"la_C\": {la_c:.0}}},\n"));
    out.push_str(&format!("  \"R_relations\": {{\"point\": {:.6}, \"ci95\": [{rel_l:.6}, {rel_u:.6}], \"median\": {rel_m:.6}}},\n", rel_c / rel_b));
    out.push_str(&format!("  \"R_relations_verdict\": \"{verdict}\",\n"));
    out.push_str(&format!("  \"R_front\": {{\"point\": {:.6}}},\n", front_c / front_b));
    out.push_str(&format!("  \"R_pipeline\": {{\"point\": {:.6}, \"ci95\": [{pipe_l:.6}, {pipe_u:.6}], \"median\": {pipe_m:.6}}},\n", pipe_c / pipe_b));
    out.push_str(&format!("  \"E2E_with_l1c1_descent\": {{\"point\": {:.6}, \"ci95\": [{e2e_l:.6}, {e2e_u:.6}], \"median\": {e2e_m:.6}, \"descent_source\": \"l1c1-cost run 1 targets.tsv C_l1c1\"}},\n", e2e_c / e2e_b));
    out.push_str(&format!("  \"R_linear_algebra\": {{\"point\": {:.6}, \"expected\": 1.0}},\n", la_c / la_b));
    out.push_str(&format!("  \"F_acc\": {{\"inc_delta_sum\": {inc_delta:.0}, \"class\": \"accounting\", \"note\": \"relations(B) - relations(A); the incidence charge the frozen callers dropped\"}},\n"));
    out.push_str(&format!("  \"C1_effect\": {{\"stick_delta_sum\": {stick_delta:.0}}},\n"));
    out.push_str(&format!("  \"CPU_indicative\": {{\"sum_B\": {cpu_b:.1}, \"sum_C\": {cpu_c:.1}, \"ratio\": {:.4}, \"isolation\": \"none (shared host, one process at a time)\"}},\n", cpu_c / cpu_b));
    out.push_str(&format!("  \"standing\": \"[pcc:unverified]\"\n"));
    out.push_str("}\n");
    std::fs::write(&args[3], &out).expect("write analysis.json");
    println!("R_relations = {:.6} [{rel_l:.6}, {rel_u:.6}] -> {verdict}", rel_c / rel_b);
    println!("R_front = {:.6} | R_pipeline = {:.6} [{pipe_l:.6}, {pipe_u:.6}] | E2E_l1c1 = {:.6} [{e2e_l:.6}, {e2e_u:.6}]", front_c / front_b, pipe_c / pipe_b, e2e_c / e2e_b);
    println!("F-acc inc_delta sum = {inc_delta:.0} | C1 stick_delta sum = {stick_delta:.0}");
}
