//! Render only independently analyzed v2 Rust panel receipts.

use serde_json::Value;
use std::fmt::Write as _;
use std::fs::{self, OpenOptions};
use std::io::Write as _;
use std::path::Path;

const IDS: [(&str, u64, u64); 13] = [
    ("p367_b4_pos", 367, 4),
    ("p367_b4_miss", 367, 4),
    ("p8191_b4_miss", 8191, 4),
    ("p131071_b4_miss", 131071, 4),
    ("p8191_b8_pos", 8191, 8),
    ("p8191_b8_miss", 8191, 8),
    ("p8191_b8_legacy", 8191, 8),
    ("p131071_b8_pos", 131071, 8),
    ("p131071_b8_miss", 131071, 8),
    ("p8191_b16_pos", 8191, 16),
    ("p8191_b16_miss", 8191, 16),
    ("p131071_b16_pos", 131071, 16),
    ("p131071_b16_miss", 131071, 16),
];

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Outcome {
    Relation,
    Miss,
    Geometry,
    Undetermined,
    Gated,
}

impl Outcome {
    fn from_case(row: &Value) -> Result<Self, String> {
        let verdict = row["y_verdict"].as_str().ok_or("y_verdict missing")?;
        let complete = row["y_complete"].as_bool().ok_or("y_complete missing")?;
        let candidates = row["y_candidate_count"]
            .as_u64()
            .ok_or("y_candidate_count missing")?;
        let censor = &row["y_censor_reason"];
        let outcome = match (verdict, complete) {
            ("solutions", true) if candidates > 0 && censor.is_null() => Self::Relation,
            ("miss", true) if candidates == 0 && censor.is_null() => Self::Miss,
            ("geometric_refusal", true) if candidates == 0 && censor.is_null() => Self::Geometry,
            ("undetermined", false) if censor.as_str().is_some_and(|s| !s.is_empty()) => {
                Self::Undetermined
            }
            ("construction_only", false)
                if candidates == 0 && censor.as_str().is_some_and(|s| !s.is_empty()) =>
            {
                Self::Gated
            }
            _ => {
                return Err(format!(
                    "invalid verdict/complete/censor combination: {verdict}"
                ))
            }
        };
        Ok(outcome)
    }

    fn label(self) -> &'static str {
        match self {
            Self::Relation => "relation",
            Self::Miss => "certified miss",
            Self::Geometry => "geometric refusal",
            Self::Undetermined => "undetermined",
            Self::Gated => "construction only",
        }
    }

    fn color(self) -> &'static str {
        match self {
            Self::Relation => "#0f766e",
            Self::Miss => "#2563eb",
            Self::Geometry => "#6366f1",
            Self::Undetermined => "#c2410c",
            Self::Gated => "#64748b",
        }
    }

    fn tint(self) -> &'static str {
        match self {
            Self::Relation => "#ccfbf1",
            Self::Miss => "#dbeafe",
            Self::Geometry => "#e0e7ff",
            Self::Undetermined => "#ffedd5",
            Self::Gated => "#e2e8f0",
        }
    }
}

struct Case {
    id: String,
    p: u64,
    b: u64,
    outcome: Outcome,
    wall_ns: u64,
    peak_rss_kib: Option<u64>,
    censor_reason: Option<String>,
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(c),
        }
    }
    out
}

fn read_cases(path: &Path) -> Result<(Vec<Case>, String), String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let doc: Value = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    if doc["schema"] != "m61-dickson-y-receipt-analysis/v2" {
        return Err("native v2 analysis schema required".into());
    }
    if doc["status"] != "verified_with_censors" && doc["status"] != "verified_complete" {
        return Err("only independently verified panels may be charted".into());
    }
    let source_head = doc["source_head"].as_str().ok_or("source_head missing")?;
    if source_head.len() != 40 || !source_head.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("source_head is not a 40-digit commit".into());
    }
    let listed = doc["cases"].as_array().ok_or("cases array missing")?;
    if listed.len() != IDS.len() {
        return Err("13 fixed cells required".into());
    }
    let mut cases = Vec::with_capacity(IDS.len());
    let mut incomplete = 0;
    for (row, (id, p, b)) in listed.iter().zip(IDS) {
        if row["id"] != id || row["p"] != p || row["B"] != b {
            return Err(format!(
                "manifest order or coordinate identity changed at {id}"
            ));
        }
        let outcome = Outcome::from_case(row).map_err(|e| format!("{id}: {e}"))?;
        if matches!(outcome, Outcome::Undetermined | Outcome::Gated) {
            incomplete += 1;
        }
        let wall_ns = row["y_external_wall_ns"]
            .as_u64()
            .ok_or(format!("{id}: wall time missing"))?;
        let peak_rss_kib = if row["y_external_peak_rss_kib"].is_null() {
            None
        } else {
            Some(
                row["y_external_peak_rss_kib"]
                    .as_u64()
                    .ok_or(format!("{id}: RSS malformed"))?,
            )
        };
        let censor_reason = row["y_censor_reason"].as_str().map(str::to_owned);
        cases.push(Case {
            id: id.into(),
            p,
            b,
            outcome,
            wall_ns,
            peak_rss_kib,
            censor_reason,
        });
    }
    if doc["censored_cases"] != incomplete {
        return Err("censor total differs from case status".into());
    }
    if (incomplete == 0) != (doc["status"] == "verified_complete") {
        return Err("verified status differs from censored cases".into());
    }
    Ok((cases, source_head.into()))
}

fn text(svg: &mut String, x: u32, y: u32, size: u32, weight: u32, color: &str, value: &str) {
    writeln!(svg, "<text x=\"{x}\" y=\"{y}\" font-size=\"{size}\" font-weight=\"{weight}\" fill=\"{color}\">{}</text>",
        xml_escape(value)).unwrap();
}

fn render(cases: &[Case], source_head: &str) -> String {
    let mut svg = String::new();
    let completed = cases
        .iter()
        .filter(|c| {
            matches!(
                c.outcome,
                Outcome::Relation | Outcome::Miss | Outcome::Geometry
            )
        })
        .count();
    let undetermined = cases
        .iter()
        .filter(|c| c.outcome == Outcome::Undetermined)
        .count();
    let gated = cases.iter().filter(|c| c.outcome == Outcome::Gated).count();
    writeln!(svg, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1120\" height=\"870\" viewBox=\"0 0 1120 870\" role=\"img\" aria-labelledby=\"chart-title chart-desc\">").unwrap();
    svg.push_str("<title id=\"chart-title\">Native Dickson y panel statuses</title>\n");
    svg.push_str("<desc id=\"chart-desc\">Thirteen frozen coordinate cells; wall bars show a fraction of each cell's process cap, not complete ECDLP cost.</desc>\n");
    svg.push_str("<rect width=\"1120\" height=\"870\" fill=\"#f8fafc\"/>\n");
    svg.push_str("<style>text{font-family:DejaVu Sans,Arial,sans-serif} .mono{font-family:DejaVu Sans Mono,monospace}</style>\n");
    text(
        &mut svg,
        48,
        60,
        27,
        700,
        "#0f172a",
        "E40 Dickson y-chart: native coordinate panel",
    );
    text(
        &mut svg,
        48,
        88,
        15,
        400,
        "#475569",
        "Frozen cells · per-process wall and RSS diagnostics · no algorithmic cost claim",
    );
    let stats = format!("{completed} complete decisions     {undetermined} undetermined     {gated} gated constructions");
    text(&mut svg, 48, 124, 17, 650, "#1e293b", &stats);

    svg.push_str("<rect x=\"38\" y=\"150\" width=\"1044\" height=\"632\" rx=\"13\" fill=\"#ffffff\" stroke=\"#cbd5e1\"/>\n");
    text(&mut svg, 58, 181, 13, 700, "#475569", "COORDINATE CELL");
    text(&mut svg, 345, 181, 13, 700, "#475569", "VERDICT");
    text(&mut svg, 570, 181, 13, 700, "#475569", "WALL / CAP");
    text(&mut svg, 900, 181, 13, 700, "#475569", "PEAK RSS");
    svg.push_str("<line x1=\"58\" y1=\"192\" x2=\"1062\" y2=\"192\" stroke=\"#cbd5e1\"/>\n");
    for (i, c) in cases.iter().enumerate() {
        let y = 222 + i as u32 * 42;
        if i == 4 || i == 9 {
            let gy = y - 24;
            writeln!(svg, "<line x1=\"58\" y1=\"{gy}\" x2=\"1062\" y2=\"{gy}\" stroke=\"#cbd5e1\" stroke-dasharray=\"4 5\"/>").unwrap();
        }
        svg.push_str("<g>\n");
        if let Some(reason) = &c.censor_reason {
            writeln!(
                svg,
                "<title>{}: {}</title>",
                xml_escape(&c.id),
                xml_escape(reason)
            )
            .unwrap();
        }
        if i % 2 == 1 {
            writeln!(
                svg,
                "<rect x=\"48\" y=\"{}\" width=\"1024\" height=\"39\" rx=\"4\" fill=\"#f8fafc\"/>",
                y - 27
            )
            .unwrap();
        }
        let stem = format!("p{}_b{}_", c.p, c.b);
        let suffix = c.id.strip_prefix(&stem).expect("fixed manifest ID");
        let label = format!("p{} / B{} / {suffix}", c.p, c.b);
        text(&mut svg, 58, y, 14, 600, "#1e293b", &label);
        writeln!(
            svg,
            "<rect x=\"335\" y=\"{}\" width=\"203\" height=\"26\" rx=\"13\" fill=\"{}\"/>",
            y - 19,
            c.outcome.tint()
        )
        .unwrap();
        text(
            &mut svg,
            349,
            y,
            13,
            650,
            c.outcome.color(),
            c.outcome.label(),
        );
        let cap = if c.b == 16 { 180.0 } else { 120.0 };
        let secs = c.wall_ns as f64 / 1e9;
        let frac = (secs / cap).clamp(0.0, 1.0);
        writeln!(
            svg,
            "<rect x=\"570\" y=\"{}\" width=\"206\" height=\"14\" rx=\"7\" fill=\"#e2e8f0\"/>",
            y - 14
        )
        .unwrap();
        if frac > 0.0 {
            writeln!(
                svg,
                "<rect x=\"570\" y=\"{}\" width=\"{:.2}\" height=\"14\" rx=\"7\" fill=\"{}\"/>",
                y - 14,
                (206.0 * frac).max(1.0),
                c.outcome.color()
            )
            .unwrap();
        }
        text(
            &mut svg,
            790,
            y,
            13,
            500,
            "#334155",
            &format!("{secs:.1} / {} s", cap as u32),
        );
        let rss = c
            .peak_rss_kib
            .map(|k| format!("{:.1} MiB", k as f64 / 1024.0))
            .unwrap_or_else(|| "unavailable".into());
        text(&mut svg, 900, y, 13, 500, "#334155", &rss);
        svg.push_str("</g>\n");
    }
    text(&mut svg, 48, 813, 13, 400, "#475569",
        "Wall bars are fractions of each row's frozen 120/180 s cap; shared-host timing is diagnostic.");
    text(&mut svg, 48, 834, 13, 400, "#475569",
        "Incomplete rows cannot certify a relation or miss. F4 partial counters, setup, rank and descent are separate.");
    text(
        &mut svg,
        48,
        855,
        11,
        400,
        "#64748b",
        &format!("Native analyzed source commit: {source_head}"),
    );
    svg.push_str("</svg>\n");
    svg
}

fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 2 {
        return Err("usage: m61-dickson-y-native-chart ANALYSIS_JSON NEW_SVG".into());
    }
    let input = Path::new(&args[0]);
    let output = Path::new(&args[1]);
    let (cases, head) = read_cases(input)?;
    let svg = render(&cases, &head);
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .map_err(|e| format!("{}: {e}", output.display()))?;
    file.write_all(svg.as_bytes())
        .map_err(|e| format!("{}: {e}", output.display()))?;
    Ok(())
}

fn main() {
    if let Err(error) = run(&std::env::args().skip(1).collect::<Vec<_>>()) {
        eprintln!("CHART_REJECT {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn escaped_dynamic_text_cannot_inject_svg_markup() {
        assert_eq!(xml_escape("A&B<\"'"), "A&amp;B&lt;&quot;&apos;");
    }

    #[test]
    fn incomplete_cannot_be_painted_as_certified_miss() {
        assert!(Outcome::from_case(&serde_json::json!({
            "y_verdict":"miss", "y_complete":false,
            "y_candidate_count":0, "y_censor_reason":"timeout"
        }))
        .is_err());
        assert_eq!(
            Outcome::from_case(&serde_json::json!({
                "y_verdict":"undetermined", "y_complete":false,
                "y_candidate_count":0, "y_censor_reason":"timeout"
            }))
            .unwrap(),
            Outcome::Undetermined
        );
    }

    #[test]
    fn fixed_manifest_order_is_enforced() {
        let rows: Vec<_> = IDS
            .iter()
            .map(|(id, p, b)| {
                serde_json::json!({
                    "id":id,"p":p,"B":b,"y_verdict":"undetermined",
                    "y_complete":false,"y_candidate_count":0,
                    "y_censor_reason":"developer_fixture",
                    "y_external_wall_ns":1,"y_external_peak_rss_kib":1,
                })
            })
            .collect();
        let mut doc = serde_json::json!({
            "schema":"m61-dickson-y-receipt-analysis/v2",
            "status":"verified_with_censors","source_head":"0000000000000000000000000000000000000000",
            "censored_cases":13,"cases":rows,
        });
        let path = std::env::temp_dir().join(format!("m61-y-chart-{}.json", std::process::id()));
        fs::write(&path, serde_json::to_vec(&doc).unwrap()).unwrap();
        assert_eq!(read_cases(&path).unwrap().0.len(), 13);
        doc["cases"].as_array_mut().unwrap().swap(0, 1);
        fs::write(&path, serde_json::to_vec(&doc).unwrap()).unwrap();
        assert!(read_cases(&path).is_err());
        fs::remove_file(path).unwrap();
    }
}
