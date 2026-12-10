//! Study-local entry point for the existing counted split-graph engine and the
//! new all-four-sign E3 eliminant. Modules are included, not copied.
#[path = "../../../../split_graph_secant_cost_20261107/native/sgsecant_alg.rs"]
mod alg;
#[path = "../../../../split_graph_secant_cost_20261107/native/sgsecant_ec.rs"]
mod ec;
#[path = "../../../../split_graph_secant_cost_20261107/native/sgsecant_ops.rs"]
mod ops;
#[path = "../../../../split_graph_secant_cost_20261107/native/sgsecant_run.rs"]
mod run;
#[path = "../../../../split_graph_secant_cost_20261107/native/sgsecant_sys.rs"]
mod sys;
#[path = "../../../../split_graph_secant_cost_20261107/native/sgsecant_panel.rs"]
mod panel;
#[path = "../../../../split_graph_secant_cost_20261107/native/sgsecant_check.rs"]
mod check;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str).unwrap_or("help") {
        "check" => check::check_f17(),
        "check-legacy" => check::check_legacy(
            args.get(2).map(String::as_str).unwrap_or("83"),
            args.get(3).map(String::as_str).unwrap_or("3"),
        ),
        "check-cap" => check::check_cap(),
        "check-unit" => check::check_unit(),
        "panel" => panel::panel_main(&args[2..]),
        _ => eprintln!("usage: sgsecant check | check-unit | check-legacy <p> <d> | check-cap | panel <args>"),
    }
}
