use correlated_la::{figure, json, run};
use std::fs;

fn arg(args: &[String], k: &str) -> Option<String> {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1).cloned())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.iter().any(|a| a == "--derive-instances") {
        let ps: Vec<u64> = arg(&args, "--derive-instances").unwrap().split(',').map(|x| x.parse().unwrap()).collect();
        println!("{}", run::derive_instances(&ps).to_string());
        return;
    }
    let mpath = arg(&args, "--manifest").expect("--manifest SEEDS.json");
    let out = arg(&args, "--out").expect("--out results-summary.json");
    let panel = arg(&args, "--panel").unwrap_or_else(|| "primary".to_string());
    let text = fs::read_to_string(&mpath).expect("read manifest");
    let man = run::load_manifest(&text).unwrap_or_else(|e| panic!("manifest: {}", e));
    if args.iter().any(|a| a == "--diag-components") {
        fs::write(&out, correlated_la::diag::run(&man, &panel)).unwrap();
        println!("wrote {}", out);
        return;
    }
    let o = run::execute(&man, &panel).unwrap_or_else(|e| panic!("run: {}", e));
    let base = out.trim_end_matches(".json").to_string();
    fs::write(&out, &o.summary).unwrap();
    fs::write(format!("{}.cells.jsonl", base), &o.cells_jsonl).unwrap();
    fs::write(format!("{}.timings.json", base), &o.timings).unwrap();
    fs::write(format!("{}.figure-stats.svg", base), figure::stats_svg(&o.cells)).unwrap();
    fs::write(format!("{}.figure-controls.svg", base), figure::controls_svg(&o.cells)).unwrap();
    println!("wrote {} ({} bytes), cells.jsonl ({} bytes)", out, o.summary.len(), o.cells_jsonl.len());
    if args.iter().any(|a| a == "--replay-check") {
        let o2 = run::execute(&man, &panel).unwrap_or_else(|e| panic!("replay: {}", e));
        let same = o.summary == o2.summary && o.cells_jsonl == o2.cells_jsonl;
        let rep = json::J::obj(vec![
            ("replay_identical_bytes", json::J::Bool(same)),
            ("summary_bytes", json::J::num(o.summary.len() as f64)),
            ("cells_bytes", json::J::num(o.cells_jsonl.len() as f64)),
            ("summary_sha256", json::J::s(&correlated_la::sha256::hex(&correlated_la::sha256::sha256(o.summary.as_bytes())))),
            ("cells_sha256", json::J::s(&correlated_la::sha256::hex(&correlated_la::sha256::sha256(o.cells_jsonl.as_bytes())))),
        ]);
        fs::write(format!("{}.replay.json", base), rep.to_string()).unwrap();
        println!("replay: {}", rep.to_string());
        if !same {
            std::process::exit(2);
        }
    }
}
