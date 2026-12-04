#[path = "../cryptanalysis/ic_matrix_fiber_slope_tree.rs"]
mod ic_matrix_fiber_slope_tree;

use std::{env, fs, process};

fn main() {
    let arguments: Vec<_> = env::args().collect();
    if arguments.len() != 3 || arguments[1] != "--output" {
        eprintln!("usage: ic_matrix_fiber_slope_tree --output <path>");
        process::exit(2);
    }
    let report = ic_matrix_fiber_slope_tree::run_structural_experiment();
    if let Err(error) = ic_matrix_fiber_slope_tree::verify_report(&report) {
        eprintln!("verification failed: {error}");
        process::exit(1);
    }
    if let Err(error) = fs::write(&arguments[2], report.to_json()) {
        eprintln!("could not write {}: {error}", arguments[2]);
        process::exit(1);
    }
    println!("{}", report.semantic_receipt());
}
