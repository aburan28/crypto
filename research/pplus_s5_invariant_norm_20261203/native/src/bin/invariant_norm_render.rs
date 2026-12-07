//! Render a quantitative SVG directly from the native producer transcript.

use std::fs::{self, OpenOptions};
use std::io::Write as _;

#[derive(Clone, Copy)]
struct Row {
    n: u128,
    u: u128,
    u2: u128,
    n2: u128,
}

fn rows(input: &str) -> Result<Vec<Row>, String> {
    if !input.starts_with("schema=pplus-s5-invariant-norm-certificate/v1\n") {
        return Err("wrong schema".to_string());
    }
    if !input.ends_with("result=STRUCTURAL_COUNTS_EMITTED\n") {
        return Err("missing structural result line".to_string());
    }
    let mut out = Vec::new();
    for line in input.lines() {
        let first = line.as_bytes().first().copied();
        if !matches!(first, Some(b'0'..=b'9')) {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 12 {
            return Err("data row has wrong width".to_string());
        }
        out.push(Row {
            n: fields[0].parse().map_err(|_| "invalid n")?,
            u: fields[4].parse().map_err(|_| "invalid U")?,
            u2: fields[5].parse().map_err(|_| "invalid U(2n)")?,
            n2: fields[9].parse().map_err(|_| "invalid n^2")?,
        });
    }
    if out.len() != 9 {
        return Err(format!("expected 9 rows, found {}", out.len()));
    }
    Ok(out)
}

fn map_y(value: f64, low: f64, high: f64, top: f64, height: f64) -> f64 {
    top + height * (high - value) / (high - low)
}

fn render(data: &[Row]) -> String {
    let mut ratio_points = String::new();
    let mut density_points = String::new();
    let mut labels = String::new();
    for (index, row) in data.iter().enumerate() {
        let x = 90.0 + index as f64 * 100.0;
        let ratio = row.u2 as f64 / row.u as f64;
        let density = row.u as f64 / row.n2 as f64;
        let y_ratio = map_y(ratio, 2.8, 4.0, 70.0, 180.0);
        let y_density = map_y(density, 0.45, 1.05, 340.0, 170.0);
        ratio_points.push_str(&format!("{x:.1},{y_ratio:.1} "));
        density_points.push_str(&format!("{x:.1},{y_density:.1} "));
        labels.push_str(&format!(
            "<text x='{x:.1}' y='272' text-anchor='middle' class='tick'>{}</text>\n",
            row.n
        ));
        labels.push_str(&format!(
            "<text x='{x:.1}' y='535' text-anchor='middle' class='tick'>{}/{}</text>\n",
            row.u, row.n2
        ));
    }
    format!(
        "<svg xmlns='http://www.w3.org/2000/svg' width='1000' height='620' viewBox='0 0 1000 620'>\n\
<style>text{{font-family:system-ui,sans-serif;fill:#172033}} .title{{font-size:22px;font-weight:700}} .label{{font-size:15px}} .tick{{font-size:12px}} .axis{{stroke:#6b7280;stroke-width:1}} .grid{{stroke:#d7dce5;stroke-width:1}} .ratio{{fill:none;stroke:#b42318;stroke-width:3}} .density{{fill:none;stroke:#175cd3;stroke-width:3}} .point-r{{fill:#b42318}} .point-d{{fill:#175cd3}}</style>\n\
<rect width='1000' height='620' fill='#ffffff'/>\n\
<text x='40' y='34' class='title'>Explicit symmetric-pair state remains quadratic</text>\n\
<text x='40' y='58' class='label'>Exact native certificate; n=1..256; no target or pair spectrum materialized</text>\n\
<line x1='70' y1='70' x2='930' y2='70' class='grid'/><line x1='70' y1='250' x2='930' y2='250' class='axis'/>\n\
<text x='62' y='76' text-anchor='end' class='tick'>4.0</text><text x='62' y='166' text-anchor='end' class='tick'>3.4</text><text x='62' y='254' text-anchor='end' class='tick'>2.8</text>\n\
<text x='70' y='92' class='label' fill='#b42318'>U(2n)/U(n) = 4 - 2/(n+1)</text>\n\
<polyline points='{ratio_points}' class='ratio'/>\n\
{}\n\
<line x1='70' y1='340' x2='930' y2='340' class='grid'/><line x1='70' y1='510' x2='930' y2='510' class='axis'/>\n\
<text x='62' y='346' text-anchor='end' class='tick'>1.05</text><text x='62' y='431' text-anchor='end' class='tick'>0.75</text><text x='62' y='514' text-anchor='end' class='tick'>0.45</text>\n\
<text x='70' y='362' class='label' fill='#175cd3'>U(n)/n^2 approaches 1/2, not zero</text>\n\
<polyline points='{density_points}' class='density'/>\n\
{labels}\
<text x='500' y='578' text-anchor='middle' class='label'>n (top labels); exact U(n)/n^2 fractions (bottom labels)</text>\n\
<text x='500' y='603' text-anchor='middle' class='tick'>Source: producer.tsv; structural counts only; [pcc:unverified]</text>\n\
</svg>\n",
        data.iter()
            .enumerate()
            .map(|(index, row)| {
                let x = 90.0 + index as f64 * 100.0;
                let ratio = row.u2 as f64 / row.u as f64;
                let density = row.u as f64 / row.n2 as f64;
                format!(
                    "<circle cx='{x:.1}' cy='{:.1}' r='4' class='point-r'/><circle cx='{x:.1}' cy='{:.1}' r='4' class='point-d'/>",
                    map_y(ratio, 2.8, 4.0, 70.0, 180.0),
                    map_y(density, 0.45, 1.05, 340.0, 170.0)
                )
            })
            .collect::<Vec<_>>()
            .join("\n")
    )
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [input_path, output_path] = args.as_slice() else {
        return Err("usage: invariant_norm_render TRANSCRIPT OUTPUT.svg".into());
    };
    let input = fs::read_to_string(input_path)?;
    let data = rows(&input)?;
    let svg = render(&data);
    let mut output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output_path)?;
    output.write_all(svg.as_bytes())?;
    println!("rendered_rows={}", data.len());
    println!("output={output_path}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn y_mapping_preserves_endpoints() {
        assert!((map_y(4.0, 2.8, 4.0, 70.0, 180.0) - 70.0).abs() < 1e-9);
        assert!((map_y(2.8, 2.8, 4.0, 70.0, 180.0) - 250.0).abs() < 1e-9);
    }
}
