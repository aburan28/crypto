use prime_field_new_leads_execution::{manifest, split_graph};
use std::path::PathBuf;

fn main() {
    let mut args = std::env::args().skip(1);
    let Some(command) = args.next() else {
        eprintln!("usage: lead-experiments manifest-only OUT.jsonl | split-f17 OUT.json");
        std::process::exit(2);
    };
    let output = PathBuf::from(args.next().expect("output path"));
    match command.as_str() {
        "manifest-only" => manifest::emit_panel(&output).expect("write seed panel"),
        "split-f17" => {
            let report = split_graph::run_f17();
            let json = serde_json::to_string_pretty(&report).expect("serialize split report");
            std::fs::write(output, format!("{json}\n")).expect("write split report");
        }
        _ => {
            eprintln!("unknown command: {command}");
            std::process::exit(2);
        }
    }
}
