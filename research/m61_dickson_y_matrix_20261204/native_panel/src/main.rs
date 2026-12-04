//! Native transport, custody, and analysis for the frozen coordinate panel.

mod analyzer;
mod runner;
mod shared;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.split_first() {
        Some((command, tail)) if command == "run" => runner::run_cli(tail),
        Some((command, tail)) if command == "analyze" => analyzer::run_cli(tail),
        _ => Err("usage: m61-dickson-y-native-panel run PRODUCER VERIFIER OUTPUT | analyze PANEL [--format json|tsv]".to_owned()),
    };
    if let Err(error) = result {
        eprintln!("PANEL_ERROR {error}");
        std::process::exit(1);
    }
}
