//! Render the frozen local GHS IC/rho ratios as a dependency-free SVG.

use serde_json::Value;
use std::{env, fmt::Write as _, fs, process};

const WIDTH: f64 = 1_100.0;
const HEIGHT: f64 = 680.0;
const LEFT: f64 = 105.0;
const RIGHT: f64 = 45.0;
const TOP: f64 = 75.0;
const BOTTOM: f64 = 105.0;

fn refuse(message: impl AsRef<str>) -> ! {
    eprintln!("ghs-local-figure: refused: {}", message.as_ref());
    process::exit(2);
}

fn number(value: &Value, field: &str) -> f64 {
    value
        .get(field)
        .and_then(Value::as_f64)
        .filter(|number| number.is_finite())
        .unwrap_or_else(|| refuse(format!("missing/non-finite field {field}")))
}

fn x_position(q: f64, x_min: f64, x_max: f64) -> f64 {
    LEFT + (q.log2() - x_min) / (x_max - x_min) * (WIDTH - LEFT - RIGHT)
}

fn y_position(ratio: f64, y_min: f64) -> f64 {
    TOP + (0.0 - ratio.log10()) / (0.0 - y_min) * (HEIGHT - TOP - BOTTOM)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 {
        refuse("usage: ghs-local-figure RESULT.json");
    }
    let result: Value = serde_json::from_slice(
        &fs::read(&args[1]).unwrap_or_else(|error| refuse(format!("cannot read input: {error}"))),
    )
    .unwrap_or_else(|error| refuse(format!("invalid result JSON: {error}")));
    let sizes = result
        .get("sizes")
        .and_then(Value::as_array)
        .filter(|rows| rows.len() == 11)
        .unwrap_or_else(|| refuse("figure requires the complete 11-size result"));
    let x_min = number(&sizes[0], "q").log2();
    let x_max = number(&sizes[10], "q").log2();
    let minimum_ratio = sizes
        .iter()
        .flat_map(|size| {
            size.get("weights")
                .and_then(Value::as_array)
                .unwrap_or_else(|| refuse("weights missing"))
        })
        .flat_map(|weight| {
            weight
                .get("ci95")
                .and_then(Value::as_array)
                .unwrap_or_else(|| refuse("ci95 missing"))
        })
        .map(|value| {
            value
                .as_f64()
                .filter(|ratio| *ratio > 0.0)
                .unwrap_or_else(|| refuse("CI ratio is not positive"))
        })
        .fold(1.0_f64, f64::min);
    let y_min = minimum_ratio.log10().floor().min(-1.0);
    let plot_bottom = HEIGHT - BOTTOM;
    let plot_right = WIDTH - RIGHT;
    let series = [
        (0_usize, "w = 0", "#0f766e"),
        (1_usize, "w = 0.1", "#2563eb"),
        (2_usize, "w = 1", "#c2410c"),
    ];

    let mut svg = String::new();
    writeln!(
        svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="680" viewBox="0 0 1100 680">"##
    )
    .unwrap();
    writeln!(svg, r##"<rect width="1100" height="680" fill="#ffffff"/>"##).unwrap();
    writeln!(svg, r##"<style>text{{font-family:'DejaVu Sans',sans-serif;fill:#172033}} .title{{font-size:24px;font-weight:700}} .subtitle{{font-size:14px;fill:#475569}} .axis{{font-size:13px}} .legend{{font-size:14px}} .note{{font-size:12px;fill:#64748b}}</style>"##).unwrap();
    writeln!(svg, r##"<text x="105" y="35" class="title">Restricted GHS-weak frontier: matched IC / optimized strong rho</text>"##).unwrap();
    writeln!(svg, r##"<text x="105" y="59" class="subtitle">Counted cold M-eq; 95% seed-cluster intervals; open crossed points fail the frozen rho trajectory gate</text>"##).unwrap();

    for exponent in (y_min as i32)..=0 {
        let ratio = 10_f64.powi(exponent);
        let y = y_position(ratio, y_min);
        let stroke = if exponent == 0 { "#9f1239" } else { "#dbe3ec" };
        let width = if exponent == 0 { 2 } else { 1 };
        writeln!(svg, r##"<line x1="{LEFT}" y1="{y:.2}" x2="{plot_right}" y2="{y:.2}" stroke="{stroke}" stroke-width="{width}"/>"##).unwrap();
        writeln!(svg, r##"<text x="95" y="{:.2}" text-anchor="end" dominant-baseline="middle" class="axis">10^{}</text>"##, y, exponent).unwrap();
    }
    for size in sizes {
        let q = number(size, "q");
        let x = x_position(q, x_min, x_max);
        writeln!(svg, r##"<line x1="{x:.2}" y1="{TOP}" x2="{x:.2}" y2="{plot_bottom}" stroke="#edf2f7" stroke-width="1"/>"##).unwrap();
        writeln!(svg, r##"<text x="{x:.2}" y="{:.2}" transform="rotate(45 {x:.2} {:.2})" text-anchor="start" class="axis">{}</text>"##, plot_bottom + 20.0, plot_bottom + 20.0, q as u64).unwrap();
    }

    for (weight_index, label, color) in series {
        let mut points = Vec::new();
        for size in sizes {
            let q = number(size, "q");
            let weights = size["weights"]
                .as_array()
                .unwrap_or_else(|| refuse("weights missing"));
            let row = weights
                .get(weight_index)
                .unwrap_or_else(|| refuse("weight index missing"));
            let ratio = number(row, "ic_over_rho");
            points.push(format!(
                "{:.2},{:.2}",
                x_position(q, x_min, x_max),
                y_position(ratio, y_min)
            ));
        }
        writeln!(svg, r##"<polyline points="{}" fill="none" stroke="{color}" stroke-width="2.5" stroke-linejoin="round"/>"##, points.join(" ")).unwrap();

        for size in sizes {
            let q = number(size, "q");
            let x = x_position(q, x_min, x_max);
            let row = &size["weights"].as_array().unwrap()[weight_index];
            let ratio = number(row, "ic_over_rho");
            let ci = row["ci95"]
                .as_array()
                .unwrap_or_else(|| refuse("ci95 missing"));
            let upper = ci[1].as_f64().unwrap();
            let lower = ci[0].as_f64().unwrap();
            let y = y_position(ratio, y_min);
            let y_upper = y_position(upper, y_min);
            let y_lower = y_position(lower, y_min);
            writeln!(svg, r##"<line x1="{x:.2}" y1="{y_upper:.2}" x2="{x:.2}" y2="{y_lower:.2}" stroke="{color}" stroke-width="1.2"/>"##).unwrap();
            writeln!(svg, r##"<line x1="{:.2}" y1="{y_upper:.2}" x2="{:.2}" y2="{y_upper:.2}" stroke="{color}"/>"##, x - 3.0, x + 3.0).unwrap();
            writeln!(svg, r##"<line x1="{:.2}" y1="{y_lower:.2}" x2="{:.2}" y2="{y_lower:.2}" stroke="{color}"/>"##, x - 3.0, x + 3.0).unwrap();
            let admitted = size["rho_step_interval_pass"].as_bool().unwrap_or(false);
            if admitted {
                writeln!(svg, r##"<circle cx="{x:.2}" cy="{y:.2}" r="4.5" fill="{color}" stroke="#ffffff" stroke-width="1.2"/>"##).unwrap();
            } else {
                writeln!(svg, r##"<circle cx="{x:.2}" cy="{y:.2}" r="5.5" fill="#ffffff" stroke="{color}" stroke-width="1.8"/>"##).unwrap();
                writeln!(svg, r##"<path d="M {:.2} {:.2} L {:.2} {:.2} M {:.2} {:.2} L {:.2} {:.2}" stroke="{color}" stroke-width="1.5"/>"##, x-4.0,y-4.0,x+4.0,y+4.0,x-4.0,y+4.0,x+4.0,y-4.0).unwrap();
            }
        }
        let legend_x = 690.0 + weight_index as f64 * 125.0;
        writeln!(svg, r##"<line x1="{legend_x}" y1="38" x2="{:.2}" y2="38" stroke="{color}" stroke-width="3"/><circle cx="{:.2}" cy="38" r="4" fill="{color}"/><text x="{:.2}" y="43" class="legend">{label}</text>"##, legend_x+25.0, legend_x+12.5, legend_x+32.0).unwrap();
    }

    writeln!(svg, r##"<line x1="{LEFT}" y1="{plot_bottom}" x2="{plot_right}" y2="{plot_bottom}" stroke="#334155" stroke-width="1.5"/>"##).unwrap();
    writeln!(svg, r##"<line x1="{LEFT}" y1="{TOP}" x2="{LEFT}" y2="{plot_bottom}" stroke="#334155" stroke-width="1.5"/>"##).unwrap();
    writeln!(svg, r##"<text x="{:.2}" y="665" text-anchor="middle" class="axis">base-field size q (log₂-spaced frozen grid)</text>"##, (LEFT+plot_right)/2.0).unwrap();
    writeln!(svg, r##"<text x="24" y="{:.2}" transform="rotate(-90 24 {:.2})" text-anchor="middle" class="axis">IC / rho counted cost (log₁₀ scale; lower is better)</text>"##, (TOP+plot_bottom)/2.0, (TOP+plot_bottom)/2.0).unwrap();
    writeln!(
        svg,
        r##"<text x="{:.2}" y="{:.2}" text-anchor="end" class="note">ratio = 1 boundary</text>"##,
        plot_right - 8.0,
        TOP + 16.0
    )
    .unwrap();
    writeln!(svg, "</svg>").unwrap();
    print!("{svg}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axes_map_endpoints() {
        let x_min = 4_051_f64.log2();
        let x_max = 4_194_271_f64.log2();
        assert!((x_position(4_051.0, x_min, x_max) - LEFT).abs() < 1e-9);
        assert!((x_position(4_194_271.0, x_min, x_max) - (WIDTH - RIGHT)).abs() < 1e-9);
        assert!((y_position(1.0, -4.0) - TOP).abs() < 1e-9);
        assert!((y_position(1e-4, -4.0) - (HEIGHT - BOTTOM)).abs() < 1e-9);
    }
}
