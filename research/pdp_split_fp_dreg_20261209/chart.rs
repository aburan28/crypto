// Standalone SVG renderer for the split-PDP solving-degree panel.
//
// Build:  rustc --edition=2021 -O research/pdp_split_fp_dreg_20261209/chart.rs -o /tmp/pdp-split-chart
// Run:    /tmp/pdp-split-chart research/pdp_split_fp_dreg_20261209/results.tsv \
//             research/pdp_split_fp_dreg_20261209/figures/solving_degree.svg
//
// Input TSV columns (tab separated, one row per arm):
//   plan  m  n_vars  n_equations  input_degree  solving_degree_max  field_ops  solutions
//
// No external crates: the panel is small and the chart is a bar chart of
// solving_degree_max per plan, with the arm's shape printed underneath.

use std::env;
use std::fs;

#[derive(Debug)]
struct Row {
    plan: String,
    m: usize,
    n_vars: usize,
    n_equations: usize,
    input_degree: u32,
    sd_max: u32,
    field_ops: u64,
    solutions: usize,
}

fn parse(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).expect("read results tsv");
    let mut rows = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("plan") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 {
            continue;
        }
        rows.push(Row {
            plan: f[0].to_string(),
            m: f[1].parse().unwrap_or(0),
            n_vars: f[2].parse().unwrap_or(0),
            n_equations: f[3].parse().unwrap_or(0),
            input_degree: f[4].parse().unwrap_or(0),
            sd_max: f[5].parse().unwrap_or(0),
            field_ops: f[6].parse().unwrap_or(0),
            solutions: f[7].parse().unwrap_or(0),
        });
    }
    rows
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: chart <results.tsv> <out.svg>");
        std::process::exit(2);
    }
    let rows = parse(&args[1]);
    assert!(!rows.is_empty(), "no rows parsed");

    let width = 140.0 + 110.0 * rows.len() as f64;
    let height = 430.0;
    let base_y = 330.0;
    let max_sd = rows.iter().map(|r| r.sd_max).max().unwrap_or(1).max(1) as f64;
    let top_sd = rows.iter().map(|r| r.sd_max).max().unwrap_or(1);

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" \
         viewBox=\"0 0 {width} {height}\" font-family=\"DejaVu Sans, sans-serif\" font-size=\"12\">"
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>");
    svg.push_str(
        "<text x=\"20\" y=\"28\" font-size=\"15\" font-weight=\"bold\">\
         Split-PDP F4 solving degree (solving_degree_max) by plan</text>",
    );
    svg.push_str(
        "<text x=\"20\" y=\"48\" fill=\"#555555\">\
         same target, same linear slices, grevlex; toy prime field</text>",
    );
    svg.push_str(&format!(
        "<line x1=\"110\" y1=\"{base_y}\" x2=\"{}\" y2=\"{base_y}\" stroke=\"#333333\"/>",
        width - 20.0
    ));
    svg.push_str("<text x=\"20\" y=\"334\" fill=\"#333333\">0</text>");
    svg.push_str(&format!(
        "<text x=\"20\" y=\"{}\" fill=\"#333333\">{top_sd}</text>",
        base_y - 240.0 + 4.0
    ));

    for (i, r) in rows.iter().enumerate() {
        let x = 130.0 + 110.0 * i as f64;
        let h = (r.sd_max as f64 / max_sd) * 240.0;
        let y = base_y - h;
        let colour = if r.plan.contains('+') { "#4c78a8" } else { "#e45756" };
        svg.push_str(&format!(
            "<rect x=\"{x}\" y=\"{y}\" width=\"60\" height=\"{h}\" fill=\"{colour}\"/>"
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-weight=\"bold\">{}</text>",
            x + 30.0,
            y - 6.0,
            r.sd_max
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\">[{}]</text>",
            x + 30.0,
            base_y + 18.0,
            r.plan
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" fill=\"#555555\">m={} vars={} eqs={}</text>",
            x + 30.0,
            base_y + 34.0,
            r.m,
            r.n_vars,
            r.n_equations
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" fill=\"#555555\">in-deg {} ops {}</text>",
            x + 30.0,
            base_y + 50.0,
            r.input_degree,
            r.field_ops
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" fill=\"#555555\">solutions {}</text>",
            x + 30.0,
            base_y + 66.0,
            r.solutions
        ));
    }

    svg.push_str(
        "<text x=\"20\" y=\"412\" fill=\"#555555\">\
         red: unsplit plan; blue: split plan with auxiliary abscissae</text>",
    );
    svg.push_str("</svg>");

    fs::write(&args[2], svg).expect("write svg");
    println!("wrote {} ({} rows)", args[2], rows.len());
}
