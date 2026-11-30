//! Width lower bound of the Toom-3 evaluation subgraph (not a full multiplier).
use hashed_ecdl_tensor::encoding::{Encoder, Multiplier};
use hashed_ecdl_tensor::treewidth::{analyse, PrimalGraph};
use hashed_ecdl_tensor::{Limits, Meter};
use serde_json::json;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut bits = 16usize;
    let mut multiplier = Multiplier::Karatsuba;
    let mut min_fill = true;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--bits" => bits = args[i + 1].parse().unwrap(),
            "--multiplier" => {
                multiplier = match args[i + 1].as_str() {
                    "fourier" => Multiplier::Fourier,
                    "schoolbook" => Multiplier::Schoolbook,
                    "karatsuba" => Multiplier::Karatsuba,
                    other => panic!("unknown multiplier {other}"),
                }
            }
            "--minfill" => min_fill = args[i + 1] == "1",
            other => panic!("unknown option {other}"),
        }
        i += 2;
    }
    let meter = Meter::new(Limits {
        steps: u64::MAX / 4,
        vector: 1 << 34,
        bits: 1 << 30,
    });
    let network = Encoder::toom3_evaluation_network(bits, multiplier, &meter).unwrap();
    let graph = PrimalGraph::from_network(&network);
    let analysis = analyse(&graph, 1, min_fill, min_fill);
    println!(
        "{}",
        json!({
            "bits": bits,
            "multiplier": format!("{multiplier:?}"),
            "variables": graph.variable_count(),
            "edges": graph.edge_count(),
            "max_arity": graph.maximum_arity(),
            "lower_bound": analysis.lower_bound,
            "min_degree_upper": analysis.min_degree.width,
            "min_fill_upper": analysis.min_fill.as_ref().map(|e| e.width),
            "exact": analysis.exact,
        })
    );
}
