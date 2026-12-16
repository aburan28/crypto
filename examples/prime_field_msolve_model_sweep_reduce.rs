//! Reduce the msolve logs of `research/prime_field_msolve_model_sweep_20261215/`
//! into one JSON line per system and the report's table.
//!
//! ```text
//! cargo run --release --example prime_field_msolve_model_sweep_reduce -- <run-dir> <table.md>
//! ```
//!
//! Per system it reads `<instance>/status.tsv` and the
//! `<name>.sweep_t1.{log,out}` files beside it and reports the exit status,
//! the largest degree step among all F4 round lines (signature-based F4
//! rounds and plain F4 rounds), the largest matrix msolve names, the number
//! of round lines, msolve's answer (unit ideal, or the degree of the ideal)
//! and the wall seconds.  It reads logs only; it solves nothing.
//!
//! A log carries two round tables: the signature-based F4 rounds, then, after
//! the line "hands over to F4", the plain F4 rounds.  Round lines are the
//! lines of the form `deg sel pairs R x C density ... new ... zero ...`.

use serde::Serialize;
use serde_json::json;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// One F4 round line of msolve's `-v 2` output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Round {
    degree: u64,
    rows: u64,
    cols: u64,
}

/// Parse a round line (`" 16   2   2   78 x 81 ..."`) if it is one.
fn parse_round(line: &str) -> Option<Round> {
    let fields: Vec<&str> = line.split_whitespace().collect();
    if fields.len() < 5 || !line.starts_with(' ') || !fields[0].bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let degree = fields[0].parse().ok()?;
    let rows = fields[3].parse().ok()?;
    if fields[4] != "x" {
        return None;
    }
    let cols = fields[5].parse().ok()?;
    Some(Round { degree, rows, cols })
}

/// All round lines of a log, in order.
fn rounds(log: &str) -> Vec<Round> {
    log.lines().filter_map(parse_round).collect()
}

/// `"78 x 81"` from the `max. matrix data` line of msolve's computational data.
fn max_matrix(log: &str) -> Option<(u64, u64)> {
    let line = log
        .lines()
        .find(|l| l.trim_start().starts_with("max. matrix data"))?;
    let fields: Vec<&str> = line.split_whitespace().collect();
    let rows = fields[3].parse().ok()?;
    let cols = fields[5].parse().ok()?;
    (fields[4] == "x").then_some((rows, cols))
}

/// msolve's answer: the unit ideal (`[-1]`), or the number of points of the
/// variety as msolve states it in the first line of the output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Answer {
    UnitIdeal,
    Variety { dimension: Option<u64>, degree: Option<u64> },
}

fn answer(out: &str) -> Answer {
    if out.trim_start().starts_with("[-1]") {
        return Answer::UnitIdeal;
    }
    // "[0, [1019, 7, 2, [vars], ..." : dimension, nvars, #equations of the
    // parametrization are the first three integers.
    let digits: Vec<&str> = out.split(|c: char| !c.is_ascii_digit()).filter(|s| !s.is_empty()).take(3).collect();
    Answer::Variety {
        dimension: digits.first().and_then(|s| s.parse().ok()),
        degree: out
            .lines()
            .find(|l| l.trim_start().starts_with("degree of ideal"))
            .and_then(|l| l.split_whitespace().last())
            .and_then(|s| s.parse().ok()),
    }
}

#[derive(Serialize)]
struct Reduced {
    instance: String,
    system: String,
    exit_status: i64,
    finished: bool,
    largest_degree_step: Option<u64>,
    f4_rounds: usize,
    largest_matrix: Option<(u64, u64)>,
    answer: &'static str,
    degree_of_ideal: Option<u64>,
    wall_s: f64,
}

fn reduce(run_dir: &Path, instance: &str) -> Vec<Reduced> {
    let dir = run_dir.join("msolve").join(instance);
    let mut status = BTreeMap::new();
    let status_text = std::fs::read_to_string(dir.join("status.tsv")).expect("status.tsv");
    for line in status_text.lines() {
        let mut fields = line.split('\t');
        let name = fields.next().expect("name").to_owned();
        let code: i64 = fields.next().expect("status").parse().expect("status code");
        let wall: f64 = fields.next().expect("wall").trim().parse().expect("wall");
        status.insert(name, (code, wall));
    }
    let mut out = Vec::new();
    for (name, (code, wall)) in status {
        let log = std::fs::read_to_string(dir.join(format!("{name}.sweep_t1.log"))).expect("log");
        let output = std::fs::read_to_string(dir.join(format!("{name}.sweep_t1.out"))).expect("out");
        let rs = rounds(&log);
        let ans = answer(&output);
        out.push(Reduced {
            instance: instance.to_owned(),
            system: name.clone(),
            exit_status: code,
            finished: code == 0,
            largest_degree_step: rs.iter().map(|r| r.degree).max(),
            f4_rounds: rs.len(),
            largest_matrix: max_matrix(&log),
            answer: match ans {
                Answer::UnitIdeal => "unit_ideal",
                Answer::Variety { .. } => "variety",
            },
            degree_of_ideal: match ans {
                Answer::UnitIdeal => None,
                Answer::Variety { degree, .. } => degree,
            },
            wall_s: wall,
        });
    }
    out
}

/// One line per model: largest degree step against base size, at
/// `p = 1019` (steps B2, B3, B4, B6, B8).  Data only; every value is a
/// row of the reduced records.
fn figure(rows: &[Reduced]) -> String {
    let steps = [("B2", "P1"), ("B3", "B3"), ("B4", "B4"), ("B6", "B6"), ("B8", "B8")];
    let models = [
        "montgomery-u-semaev",
        "weierstrass-x-semaev",
        "edwards-y-semaev",
        "quotient-w-squarefree",
        "montgomery-affine-slope",
        "edwards-affine-bilinear",
        "quotient-w-raw-norm",
        "montgomery-u-unsatisfiable-control",
    ];
    let (w, h) = (900_u32, 520_u32);
    let (left, top, right, bottom) = (70_u32, 30_u32, 30_u32, 60_u32);
    let max_degree = rows.iter().filter_map(|r| r.largest_degree_step).max().unwrap_or(1).max(2);
    let x = |i: usize| left + (w - left - right) * i as u32 / (steps.len() - 1) as u32;
    let y = |d: u64| h - bottom - (h - top - bottom) * d as u32 / max_degree as u32;
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n<title>Largest msolve degree step against base size, p = 1019</title>\n"
    );
    for d in (0..=max_degree).step_by(2) {
        svg += &format!(
            "<line x1=\"{left}\" x2=\"{}\" y1=\"{}\" y2=\"{}\" stroke=\"#ddd\"/><text x=\"{}\" y=\"{}\" font-size=\"12\" text-anchor=\"end\">{d}</text>\n",
            w - right,
            y(d),
            y(d),
            left - 8,
            y(d) + 4
        );
    }
    for (i, (label, _)) in steps.iter().enumerate() {
        svg += &format!(
            "<text x=\"{}\" y=\"{}\" font-size=\"12\" text-anchor=\"middle\">base size {}</text>\n",
            x(i),
            h - bottom + 20,
            [2, 3, 4, 6, 8][i]
        );
        let _ = label;
    }
    for (m, model) in models.iter().enumerate() {
        let hue = m * 360 / models.len();
        let mut points = Vec::new();
        for (i, (_, instance)) in steps.iter().enumerate() {
            if let Some(d) = rows
                .iter()
                .find(|r| r.instance == *instance && r.system == *model)
                .and_then(|r| r.largest_degree_step)
            {
                points.push(format!("{},{}", x(i), y(d)));
            }
        }
        if points.is_empty() {
            continue;
        }
        let dash = if *model == "montgomery-u-unsatisfiable-control" { " stroke-dasharray=\"6,4\"" } else { "" };
        svg += &format!(
            "<polyline points=\"{}\" fill=\"none\" stroke=\"hsl({hue},70%,45%)\" stroke-width=\"2\"{dash}/>\n",
            points.join(" ")
        );
        for point in &points {
            let (px, py) = point.split_once(',').expect("point");
            svg += &format!("<circle cx=\"{px}\" cy=\"{py}\" r=\"3\" fill=\"hsl({hue},70%,45%)\"/>\n");
        }
        svg += &format!(
            "<text x=\"{}\" y=\"{}\" font-size=\"12\" fill=\"hsl({hue},70%,30%)\">{}</text>\n",
            left + 10,
            top + 36 + 15 * m as u32,
            model
        );
    }
    svg += "<text x=\"450\" y=\"510\" font-size=\"12\" text-anchor=\"middle\">Largest msolve degree step (all F4 round lines) per model, two-term relation over F_1019; [pcc:unverified]</text>\n</svg>\n";
    svg
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let run_dir = PathBuf::from(args.get(1).expect("run directory"));
    let table_path = PathBuf::from(args.get(2).expect("table.md output"));
    let instances = ["P1", "B3", "B4", "B6", "B8", "P2", "P3", "P4", "P5", "fixture"];
    let rows: Vec<Reduced> = instances.iter().flat_map(|i| reduce(&run_dir, i)).collect();
    let mut jsonl = String::new();
    for row in &rows {
        writeln!(jsonl, "{}", serde_json::to_string(row).expect("row")).expect("write");
    }
    std::fs::write(run_dir.join("reduced.jsonl"), jsonl).expect("write reduced.jsonl");

    let mut table = String::new();
    writeln!(table, "| Instance | System | Finished | Largest degree step | F4 round lines | Largest matrix | msolve's answer | Wall s |").expect("write");
    writeln!(table, "|:--|:--|:--|--:|--:|:--|:--|--:|").expect("write");
    for row in &rows {
        writeln!(
            table,
            "| {} | `{}` | {} | {} | {} | {} | {} | {:.2} |",
            row.instance,
            row.system,
            if row.finished { "yes" } else { "no" },
            row.largest_degree_step.map_or("-".into(), |d| d.to_string()),
            row.f4_rounds,
            row.largest_matrix.map_or("-".into(), |(r, c)| format!("{r} x {c}")),
            match (row.answer, row.degree_of_ideal) {
                ("unit_ideal", _) => "no solution (unit ideal)".to_owned(),
                (_, Some(d)) => format!("variety, degree of ideal {d}"),
                _ => "variety".to_owned(),
            },
            row.wall_s,
        )
        .expect("write");
    }
    std::fs::write(&table_path, table).expect("write table");
    std::fs::write(run_dir.join("sweep.svg"), figure(&rows)).expect("write sweep.svg");
    println!("{}", json!({"rows": rows.len(), "unfinished": rows.iter().filter(|r| !r.finished).count()}));
}

#[cfg(test)]
mod tests {
    use super::*;

    const LOG: &str = "Legend\n deg     sel   pairs        mat\n----\n 16       2       2      78 x 81          4.91%        1 new       0 zero         0.00 | 0.00\n\nsignature-based F4 hands over to F4 (gap round)\n\n  3       2       2       7 x 8          42.86%        1 new       1 zero\n  2       2       2       6 x 6          52.78%\nreduce final basis        2 x 4          75.00%        2 new\n---------- COMPUTATIONAL DATA -----------\nmax. matrix data                 78 x 81 (4.938%)\n";

    #[test]
    fn round_lines_exclude_headers_summaries_and_input_lines() {
        assert_eq!(
            rounds(LOG),
            vec![
                Round { degree: 16, rows: 78, cols: 81 },
                Round { degree: 3, rows: 7, cols: 8 },
                Round { degree: 2, rows: 6, cols: 6 },
            ]
        );
        assert_eq!(max_matrix(LOG), Some((78, 81)));
    }

    #[test]
    fn figure_plots_every_model_with_a_step() {
        let rows: Vec<Reduced> = ["P1", "B3", "B8"]
            .iter()
            .map(|i| Reduced {
                instance: i.to_string(),
                system: "montgomery-u-semaev".into(),
                exit_status: 0,
                finished: true,
                largest_degree_step: Some(5),
                f4_rounds: 4,
                largest_matrix: Some((3, 9)),
                answer: "variety",
                degree_of_ideal: Some(2),
                wall_s: 0.0,
            })
            .collect();
        let svg = figure(&rows);
        assert!(svg.starts_with("<svg") && svg.ends_with("</svg>\n"));
        assert_eq!(svg.matches("<polyline").count(), 1);
        assert_eq!(svg.matches("<circle").count(), 3);
    }

    #[test]
    fn unit_ideal_and_variety_outputs_are_told_apart() {
        assert_eq!(answer("[-1]:\n\n\n"), Answer::UnitIdeal);
        assert_eq!(
            answer("[0, [1019, \n2,\n2,\n['w1', 'w2'],\n[0,1],\n[basis]]:\n"),
            Answer::Variety { dimension: Some(0), degree: None }
        );
        assert_eq!(
            answer("[0, [1019, \n2,\n2,\n['u1', 'u2'],\n[0,1],\n[basis]]:\n degree of ideal                   2\n"),
            Answer::Variety { dimension: Some(0), degree: Some(2) }
        );
    }
}
