//! Post-run visualization only. This crate does not call the relation producer
//! or verifier, and its source is separate from their frozen scientific hash.

use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};

const CENSUS_SCHEMA: &str = "m61-dickson-m8-census/v1";
const PANEL_SCHEMA: &str = "m61-dickson-m8-panel/v1";
const COMPILED_MAIN: &[u8] = include_bytes!("main.rs");
const COMPILED_TOML: &[u8] = include_bytes!("../Cargo.toml");
const COMPILED_LOCK: &[u8] = include_bytes!("../Cargo.lock");

fn sha256(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn source_hash() -> Result<String, String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut hash = Sha256::new();
    for (i, (path, embedded)) in [
        ("src/main.rs", COMPILED_MAIN),
        ("Cargo.toml", COMPILED_TOML),
        ("Cargo.lock", COMPILED_LOCK),
    ]
    .iter()
    .enumerate()
    {
        if i > 0 {
            hash.update([0]);
        }
        let current = fs::read(root.join(path)).map_err(|e| format!("{path}: {e}"))?;
        if current != *embedded {
            return Err(format!("visual source changed after build: {path}"));
        }
        hash.update(embedded);
    }
    Ok(format!("{:x}", hash.finalize()))
}

fn read_json(path: &Path) -> Result<(Value, String), String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let value: Value =
        serde_json::from_slice(&bytes).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok((value, sha256(&bytes)))
}

fn field(value: &Value, name: &str) -> Result<u64, String> {
    value[name]
        .as_u64()
        .ok_or_else(|| format!("missing unsigned {name}"))
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct Metrics {
    p: u64,
    b: u64,
    columns: u64,
    table: u64,
    lookups: u64,
    raw_matches: u64,
    disjoint: u64,
    rows: u64,
    rank: u64,
    coverage: u64,
    distinct_u: u64,
    max_bin: u64,
    occupancy: Vec<u64>,
}

impl Metrics {
    fn from_census(value: &Value) -> Result<Self, String> {
        if value["schema"] != CENSUS_SCHEMA || value["status"] != "complete" {
            return Err("complete m8 census receipt required".into());
        }
        let p = field(value, "p")?;
        let b = field(value, "b")?;
        let columns = value["base"].as_array().ok_or("base array required")?.len() as u64;
        let rows = field(value, "unique_rows")?;
        let rank = field(value, "rank")?;
        let coverage = field(value, "covered_columns")?;
        let distinct_u = field(value, "u_distinct")?;
        let max_bin = field(value, "u_max_bin")?;
        let histogram = value["u_histogram"]
            .as_object()
            .ok_or("u histogram required")?;
        let row_array = value["rows"].as_array().ok_or("rows array required")?;
        if row_array.len() as u64 != rows || histogram.len() as u64 != distinct_u {
            return Err("row/histogram lengths disagree with census totals".into());
        }
        let observed_max = histogram
            .values()
            .map(|v| v.as_u64().ok_or("u count not unsigned"))
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .max()
            .unwrap_or(0);
        if max_bin != observed_max
            || distinct_u > p
            || rank > columns
            || coverage > columns
            || rows == 0
            || rank == 0
            || columns == 0
            || field(value, "partition_multiplicity")? != 70
        {
            return Err("inconsistent rank, coverage, u histogram, or partition invariant".into());
        }
        let mut occupancy = vec![0u64; (max_bin + 1) as usize];
        occupancy[0] = p - distinct_u;
        for (u, count) in histogram {
            let field_u: u64 = u.parse().map_err(|_| "non-numeric u key")?;
            let count = count.as_u64().ok_or("u count not unsigned")?;
            if field_u >= p || count == 0 || count > max_bin {
                return Err("u histogram key/count outside field range".into());
            }
            occupancy[count as usize] += 1;
        }
        let weighted: u64 = occupancy
            .iter()
            .enumerate()
            .skip(1)
            .map(|(k, count)| k as u64 * count)
            .sum();
        if weighted != rows || occupancy.iter().sum::<u64>() != p {
            return Err("u occupancy does not account for all rows and field values".into());
        }
        let table = field(value, "four_table_entries")?;
        let lookups = field(value, "complement_lookups")?;
        let raw_matches = field(value, "raw_matches")?;
        let disjoint = field(value, "disjoint_matches")?;
        if table == 0
            || lookups != table
            || raw_matches < disjoint
            || disjoint < rows
            || value["subgroup_logs_complete"] != true
        {
            return Err("reference search counts or subgroup replay inconsistent".into());
        }
        Ok(Self {
            p,
            b,
            columns,
            table,
            lookups,
            raw_matches,
            disjoint,
            rows,
            rank,
            coverage,
            distinct_u,
            max_bin,
            occupancy,
        })
    }
}

fn verified_input(path: &Path) -> Result<(Metrics, String, String), String> {
    let input = fs::canonicalize(path).map_err(|e| format!("input: {e}"))?;
    let dir = input.parent().ok_or("input parent absent")?;
    let (census, input_hash) = read_json(&input)?;
    let metrics = Metrics::from_census(&census)?;
    let summary_path = dir.join("panel_summary.json");
    let (panel, summary_hash) = read_json(&summary_path)?;
    let (post, _) = read_json(&dir.join("custody/post_call_manifest.json"))?;
    if panel["schema"] != PANEL_SCHEMA
        || panel["status"] != "verified_complete"
        || panel["finished"] != true
        || !panel["reason"].is_null()
        || panel["producer_receipt_path"] != input.to_string_lossy().as_ref()
        || panel["producer_receipt_sha256"] != input_hash
        || panel["producer_record"] != census
        || panel["verifier_record"]["passed"] != true
        || panel["verifier_record"]["unique_rows"] != metrics.rows
        || panel["verifier_record"]["rank"] != metrics.rank
        || post["status"] != "verified_complete"
        || post["summary_sha256"] != summary_hash
    {
        return Err("census is not bound to a verified completed native panel".into());
    }
    Ok((metrics, input_hash, summary_hash))
}

fn format_count(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

fn render(m: &Metrics, input_hash: &str, summary_hash: &str, visual_hash: &str) -> String {
    let mut svg = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="760" viewBox="0 0 1200 760" role="img" aria-labelledby="title desc">
<title id="title">Exact m8 Dickson toy census: 4+4 cost and u occupancy</title>
<desc id="desc">At p={p}, B={b}, {table} four-sum table entries yielded {rows} distinct relations, rank {rank} of {columns}; the right chart gives u occupancy counts.</desc>
<rect width="1200" height="760" fill="#f7fafc"/>
<text x="44" y="61" font-family="Arial,sans-serif" font-size="31" font-weight="700" fill="#13223a">Exact m8 relation census</text>
<text x="44" y="90" font-family="Arial,sans-serif" font-size="16" fill="#42536b">E: y² = x³ − 3x + 40  ·  F₍{p}₎  ·  Dickson B={b}  ·  one known-log residual</text>
<rect x="40" y="120" width="535" height="550" rx="18" fill="white" stroke="#dce5ed"/>
<rect x="595" y="120" width="565" height="550" rx="18" fill="white" stroke="#dce5ed"/>
<text x="68" y="165" font-family="Arial,sans-serif" font-size="22" font-weight="700" fill="#13223a">Explicit 4+4 reference path</text>
<text x="68" y="190" font-family="Arial,sans-serif" font-size="13" fill="#617187">Counts are from the completed, independently replayed receipt.</text>
"##,
        p = m.p,
        b = m.b,
        table = m.table,
        rows = m.rows,
        rank = m.rank,
        columns = m.columns
    );
    let stages = [
        ("4-column table entries", m.table, "#1b7a9b"),
        ("Complement lookups", m.lookups, "#1b7a9b"),
        ("Distinct 8-point rows", m.rows, "#ca6b28"),
    ];
    for (i, (label, count, color)) in stages.iter().enumerate() {
        let y = 215 + i * 96;
        svg.push_str(&format!(r##"<rect x="68" y="{y}" width="470" height="72" rx="11" fill="{color}"/>
<text x="86" y="{}" font-family="Arial,sans-serif" font-size="15" fill="white">{label}</text>
<text x="520" y="{}" text-anchor="end" font-family="Arial,sans-serif" font-size="27" font-weight="700" fill="white">{}</text>
"##, y+27, y+56, format_count(*count)));
        if i < 2 {
            svg.push_str(&format!(r##"<text x="303" y="{}" text-anchor="middle" font-size="25" fill="#7d8b9b">↓</text>"##, y+91));
        }
    }
    svg.push_str(&format!(r##"<rect x="68" y="505" width="470" height="72" rx="11" fill="#26784d"/>
<text x="86" y="533" font-family="Arial,sans-serif" font-size="15" fill="white">Projected row rank</text>
<text x="520" y="559" text-anchor="end" font-family="Arial,sans-serif" font-size="27" font-weight="700" fill="white">{} / {} columns</text>
<text x="68" y="611" font-family="Arial,sans-serif" font-size="13" fill="#42536b">{} raw matches → {} disjoint matches → {} rows</text>
<text x="68" y="640" font-family="Arial,sans-serif" font-size="13" fill="#8c4e22">Reference table cost Θ(L⁴); no fast extractor is shown.</text>
<text x="623" y="165" font-family="Arial,sans-serif" font-size="22" font-weight="700" fill="#13223a">Section coefficient u occupancy</text>
<text x="623" y="190" font-family="Arial,sans-serif" font-size="13" fill="#617187">Number of field values occurring in exactly k relations</text>
"##,m.rank,m.columns,format_count(m.raw_matches),format_count(m.disjoint),format_count(m.rows)));
    let chart_left = 640.0;
    let chart_right = 1132.0;
    let chart_bottom = 585.0;
    let chart_top = 225.0;
    let n = m.occupancy.len();
    let width = (chart_right - chart_left) / (n as f64);
    let max = m.occupancy.iter().copied().max().unwrap_or(1) as f64;
    svg.push_str(
        r##"<line x1="638" y1="585" x2="1138" y2="585" stroke="#9eafbe" stroke-width="2"/>"##,
    );
    for (k, count) in m.occupancy.iter().enumerate() {
        let h = if *count == 0 {
            0.0
        } else {
            ((1.0 + *count as f64).ln() / (1.0 + max).ln()) * (chart_bottom - chart_top)
        };
        let x = chart_left + width * k as f64 + width * 0.12;
        let bar_width = width * 0.76;
        let y = chart_bottom - h;
        let fill = if k == 0 { "#a4b4c2" } else { "#6c79c9" };
        svg.push_str(&format!(r##"<rect x="{x:.1}" y="{y:.1}" width="{bar_width:.1}" height="{h:.1}" rx="4" fill="{fill}"/>
<text x="{:.1}" y="{:.1}" text-anchor="middle" font-family="Arial,sans-serif" font-size="14" font-weight="700" fill="#23354e">{}</text>
<text x="{:.1}" y="608" text-anchor="middle" font-family="Arial,sans-serif" font-size="14" fill="#42536b">k={k}</text>
"##,x+bar_width/2.0,(y-8.0).max(chart_top-8.0),format_count(*count),x+bar_width/2.0));
    }
    svg.push_str(&format!(r##"<text x="623" y="640" font-family="Arial,sans-serif" font-size="13" fill="#42536b">{} nonempty u values; tallest occupied bin = {} rows.</text>
<text x="623" y="658" font-family="Arial,sans-serif" font-size="12" fill="#617187">Bar height is logarithmic; labels give exact counts.</text>
<line x1="40" y1="691" x2="1160" y2="691" stroke="#dce5ed"/>
<text x="44" y="713" font-family="monospace" font-size="10" fill="#617187">census SHA-256: {input_hash}</text>
<text x="44" y="729" font-family="monospace" font-size="10" fill="#617187">panel SHA-256: {summary_hash}</text>
<text x="44" y="745" font-family="monospace" font-size="10" fill="#617187">visual source SHA-256: {visual_hash}</text>
</svg>
"##,format_count(m.distinct_u),m.max_bin));
    svg
}

fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 2 {
        return Err("usage: m61-dickson-m8-visual INPUT_CENSUS_JSON OUTPUT_SVG".into());
    }
    let input = PathBuf::from(&args[0]);
    let output = PathBuf::from(&args[1]);
    let (metrics, input_hash, summary_hash) = verified_input(&input)?;
    let visual_hash = source_hash()?;
    let svg = render(&metrics, &input_hash, &summary_hash, &visual_hash);
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&output)
        .map_err(|e| format!("refusing SVG overwrite {}: {e}", output.display()))?;
    file.write_all(svg.as_bytes()).map_err(|e| e.to_string())?;
    file.sync_all().map_err(|e| e.to_string())?;
    println!(
        "{}",
        json!({"schema":"m61-dickson-m8-visual/v1",
        "input":input.display().to_string(),"input_sha256":input_hash,
        "panel_summary_sha256":summary_hash,"source_sha256":visual_hash,
        "output":output.display().to_string(),"output_sha256":sha256(svg.as_bytes()),
        "p":metrics.p,"b":metrics.b,"four_table_entries":metrics.table,
        "unique_rows":metrics.rows,"rank":metrics.rank,"columns":metrics.columns,
        "u_occupancy":metrics.occupancy})
    );
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Err(e) = run(&args) {
        eprintln!("M8_VISUAL_ERROR {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Value {
        json!({"schema":CENSUS_SCHEMA,"status":"complete","p":7,"b":4,
            "base":[1,2,3],"unique_rows":3,"rank":3,"covered_columns":3,
            "u_distinct":2,"u_max_bin":2,"u_histogram":{"0":2,"1":1},
            "rows":[1,2,3],"partition_multiplicity":70,
            "four_table_entries":12,"complement_lookups":12,"raw_matches":15,
            "disjoint_matches":4,"subgroup_logs_complete":true})
    }

    #[test]
    fn histogram_accounting_and_render() {
        let m = Metrics::from_census(&fixture()).unwrap();
        assert_eq!(m.occupancy, [5, 1, 1]);
        let svg = render(&m, "input", "panel", "source");
        assert!(svg.contains("12</text>"));
        assert!(svg.contains("3 / 3 columns"));
        assert!(svg.contains("k=2"));
    }

    #[test]
    fn census_mutation_is_rejected() {
        let mut value = fixture();
        value["u_histogram"]["1"] = json!(2);
        assert!(Metrics::from_census(&value).is_err());
        value = fixture();
        value["rank"] = json!(4);
        assert!(Metrics::from_census(&value).is_err());
    }
}
