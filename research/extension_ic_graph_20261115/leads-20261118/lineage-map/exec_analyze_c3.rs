#!/usr/bin/env rust
// exec_analyze_c3.rs — the lineage-map C3 (SharedBFast) analysis
// (PROTOCOL.md §4 + H3). Std-only Rust, overflow checks on, compiled by
// run_c3.sh with `rustc -O -C overflow-checks=on` (the exec_analyze.rs
// pattern).
//
// Usage: exec_analyze_c3 <results.tsv> <targets.tsv (l1c1-cost run 1)> <analysis.json> <bootstrap seed>
//
// results.tsv columns (one row per target, written by run_c3.sh):
//   0 i
//   1 rel_K 2 front_K 3 desc_K 4 la_K 5 wall_K 6 cpu_K
//   7 rel_W 8 front_W 9 desc_W 10 la_W 11 wall_W 12 cpu_W
//   13 public_sha256
//   14 rel_delta = rel_W - rel_K   (the C3 effect)
//
// K = control (the frozen arm_bc binary, C recipe), W = candidate (C recipe
// + SHAREDBFAST=1, batched with C1 per H3). Primary: R_relations = Σ rel_W /
// Σ rel_K, ratios of sums over targets, paired cluster bootstrap 95%
// interval (20,000 resamples, the seed from argv). Verdict rule (frozen):
// MATERIAL-REDUCTION if U < 0.8; else REDUCES if U < 1.0; else INCREASES if
// L > 1.0; else INCONCLUSIVE.
//
// Built-in controls (C3 touches neither phase): Σ la_W must equal Σ la_K
// exactly and Σ desc_W must equal Σ desc_K exactly; any deviation invalidates
// the run. E2E_with_l1c1_descent follows the frozen C1 convention
// (PROTOCOL.md §4, exec_analyze.rs): front + run 1's counted C_l1c1 — front
// already contains the LA phase and C_l1c1 stands in for the descent phase.

use std::collections::HashMap;
use std::process::exit;

struct Row {
    i: u64,
    rel_k: f64,
    front_k: f64,
    desc_k: f64,
    la_k: f64,
    rel_w: f64,
    front_w: f64,
    desc_w: f64,
    la_w: f64,
    cpu_k: f64,
    cpu_w: f64,
    sha: String,
    rel_delta: f64,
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
        eprintln!("usage: exec_analyze_c3 <results.tsv> <targets.tsv> <analysis.json> <seed>");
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
        if c.len() != 15 {
            eprintln!("line {}: {} columns, expected 15", n + 1, c.len());
            exit(3);
        }
        rows.push(Row {
            i: c[0].parse().expect("i"),
            rel_k: f(c[1]),
            front_k: f(c[2]),
            desc_k: f(c[3]),
            la_k: f(c[4]),
            rel_w: f(c[7]),
            front_w: f(c[8]),
            desc_w: f(c[9]),
            la_w: f(c[10]),
            cpu_k: f(c[6]),
            cpu_w: f(c[12]),
            sha: c[13].to_string(),
            rel_delta: f(c[14]),
        });
    }
    if rows.len() != 128 {
        eprintln!("{} rows, expected 128", rows.len());
        exit(3);
    }

    let sum = |pick: fn(&Row) -> f64| rows.iter().map(pick).sum::<f64>();
    let rel_k = sum(|r| r.rel_k);
    let rel_w = sum(|r| r.rel_w);
    let la_k = sum(|r| r.la_k);
    let la_w = sum(|r| r.la_w);
    let desc_k = sum(|r| r.desc_k);
    let desc_w = sum(|r| r.desc_w);

    // Built-in controls: C3 touches neither the LA phase nor the descent.
    if la_k != la_w {
        eprintln!("LA control failed: Σ la_W = {la_w} != Σ la_K = {la_k}");
        exit(4);
    }
    if desc_k != desc_w {
        eprintln!("descent control failed: Σ desc_W = {desc_w} != Σ desc_K = {desc_k}");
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

    let front_k = sum(|r| r.front_k);
    let front_w = sum(|r| r.front_w);
    let rel_delta = sum(|r| r.rel_delta);
    // E2E: the frozen C1 convention (front + C_l1c1).
    let e2e_k: f64 = rows.iter().map(|r| r.front_k + d_map[&r.sha]).sum();
    let e2e_w: f64 = rows.iter().map(|r| r.front_w + d_map[&r.sha]).sum();
    let cpu_k: f64 = sum(|r| r.cpu_k);
    let cpu_w: f64 = sum(|r| r.cpu_w);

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
    let (rel_l, rel_m, rel_u) = boot(&rows, |r| r.rel_w, |r| r.rel_k, seed);
    let (e2e_l, e2e_m, e2e_u) = boot(
        &rows,
        |r| r.front_w + d_map[&r.sha],
        |r| r.front_k + d_map[&r.sha],
        seed.wrapping_add(1),
    );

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
    out.push_str(&format!("  \"schema\": \"lineage-map.c3-sharedbfast/v1\",\n"));
    out.push_str(&format!("  \"targets\": {},\n", rows.len()));
    out.push_str(&format!("  \"bootstrap\": {{\"resamples\": 20000, \"seed\": {seed}, \"rng\": \"xorshift64*, paired cluster over targets\", \"interval\": \"percentile 2.5/97.5\"}},\n"));
    out.push_str(&format!("  \"sums\": {{\"relations_K\": {rel_k:.0}, \"relations_W\": {rel_w:.0}, \"front_K\": {front_k:.0}, \"front_W\": {front_w:.0}, \"descent\": {desc_k:.0}, \"linear_algebra\": {la_k:.0}}},\n"));
    out.push_str(&format!("  \"R_relations\": {{\"point\": {:.6}, \"ci95\": [{rel_l:.6}, {rel_u:.6}], \"median\": {rel_m:.6}}},\n", rel_w / rel_k));
    out.push_str(&format!("  \"R_relations_verdict\": \"{verdict}\",\n"));
    out.push_str(&format!("  \"R_linear_algebra\": {{\"point\": {:.6}, \"expected\": 1.0, \"control\": \"exact equality of the sums (built-in control)\"}},\n", la_w / la_k));
    out.push_str(&format!("  \"R_descent\": {{\"point\": {:.6}, \"expected\": 1.0, \"control\": \"exact equality of the sums (built-in control)\"}},\n", desc_w / desc_k));
    out.push_str(&format!("  \"R_front\": {{\"point\": {:.6}}},\n", front_w / front_k));
    out.push_str(&format!("  \"R_pipeline\": {{\"point\": {:.6}}},\n", (front_w + desc_w) / (front_k + desc_k)));
    out.push_str(&format!("  \"E2E_with_l1c1_descent\": {{\"point\": {:.6}, \"ci95\": [{e2e_l:.6}, {e2e_u:.6}], \"median\": {e2e_m:.6}, \"descent_source\": \"l1c1-cost run 1 targets.tsv C_l1c1\", \"convention\": \"front + C_l1c1 (frozen C1 convention, PROTOCOL.md §4)\"}},\n", e2e_w / e2e_k));
    out.push_str(&format!("  \"C3_effect\": {{\"rel_delta_sum\": {rel_delta:.0}, \"note\": \"relations(W) - relations(K); the SharedBFast hoist\"}},\n"));
    out.push_str(&format!("  \"CPU_indicative\": {{\"sum_K\": {cpu_k:.1}, \"sum_W\": {cpu_w:.1}, \"ratio\": {:.4}, \"isolation\": \"none (shared host, one process at a time)\"}},\n", cpu_w / cpu_k));
    out.push_str(&format!("  \"standing\": \"[pcc:unverified]\"\n"));
    out.push_str("}\n");
    std::fs::write(&args[3], &out).expect("write analysis.json");
    println!("R_relations = {:.6} [{rel_l:.6}, {rel_u:.6}] -> {verdict}", rel_w / rel_k);
    println!("R_linear_algebra = {:.6} (control: exact) | R_descent = {:.6} (control: exact) | R_front = {:.6} | R_pipeline = {:.6} | E2E_l1c1 = {:.6} [{e2e_l:.6}, {e2e_u:.6}]", la_w / la_k, desc_w / desc_k, front_w / front_k, (front_w + desc_w) / (front_k + desc_k), e2e_w / e2e_k);
    println!("C3 rel_delta sum = {rel_delta:.0}");
}