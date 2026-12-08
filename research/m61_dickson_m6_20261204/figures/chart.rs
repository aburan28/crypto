//! Native, deterministic SVG from the audited producer TSV.
//! rustc --edition=2021 -O -D warnings chart.rs -o chart
//! chart evidence/native_census_20261204T0423Z/producer.stdout > figures/m6-toy-status.svg
use std::collections::BTreeMap;
use std::env;
use std::fs;

#[derive(Clone, Copy)]
struct Row {
    b: u64,
    l: u64,
    total: u64,
    observed: u64,
    rank: u64,
    m: u64,
}
fn parse(raw: &str) -> Vec<Row> {
    let mut rows = Vec::new();
    for line in raw.lines().filter(|line| line.starts_with("summary\t")) {
        let fields: BTreeMap<_, _> = line
            .split('\t')
            .skip(1)
            .map(|part| part.split_once('=').expect("summary key=value"))
            .collect();
        let read = |key: &str| -> u64 { fields[key].parse().expect("summary number") };
        assert_eq!(read("rank37"), read("rank3541"));
        rows.push(Row {
            b: read("B"),
            l: read("L"),
            total: read("total"),
            observed: read("rows"),
            rank: read("rank37"),
            m: read("M"),
        });
    }
    assert_eq!(rows.len(), 2);
    assert_eq!((rows[0].b, rows[1].b), (16, 32));
    rows
}
fn main() {
    let path = env::args().nth(1).expect("raw TSV path");
    let raw = fs::read_to_string(path).expect("raw TSV");
    let rows = parse(&raw);
    let mut svg = String::from(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="580" viewBox="0 0 1000 580">
<rect width="1000" height="580" fill="#f8fafc"/>
<text x="46" y="58" font-family="sans-serif" font-size="28" font-weight="700" fill="#172338">Six-column E40 toy: supply and rank</text>
<text x="46" y="88" font-family="sans-serif" font-size="15" fill="#475569">p = 131071 · 128 known-log coordinate residuals per base · exact independent replay</text>
<rect x="44" y="116" width="430" height="346" rx="12" fill="white" stroke="#cbd5e1"/>
<text x="66" y="150" font-family="sans-serif" font-size="18" font-weight="700" fill="#172338">Relation rows found</text>
<text x="66" y="172" font-family="sans-serif" font-size="13" fill="#64748b">Solid: observed · outline: uniform-sum expectation</text>
<line x1="90" y1="390" x2="438" y2="390" stroke="#64748b"/>
<rect x="510" y="116" width="446" height="346" rx="12" fill="white" stroke="#cbd5e1"/>
<text x="532" y="150" font-family="sans-serif" font-size="18" font-weight="700" fill="#172338">Independent row rank</text>
<text x="532" y="172" font-family="sans-serif" font-size="13" fill="#64748b">Both prime factors 37 and 3541 agreed</text>
"##,
    );
    for (i, row) in rows.iter().enumerate() {
        let expected = 128.0 * row.total as f64 / 131017.0;
        let x = 137 + i * 170;
        let y_obs = 390.0 - row.observed as f64 * 6.4;
        let y_exp = 390.0 - expected * 6.4;
        svg.push_str(&format!(
            "<rect x=\"{}\" y=\"{y_exp:.1}\" width=\"58\" height=\"{:.1}\" fill=\"none\" stroke=\"#94a3b8\" stroke-width=\"3\"/>\n",
            x - 16,
            390.0 - y_exp
        ));
        svg.push_str(&format!(
            "<rect x=\"{x}\" y=\"{y_obs:.1}\" width=\"58\" height=\"{:.1}\" fill=\"#087e8b\"/>\n",
            390.0 - y_obs
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"700\" fill=\"#172338\">{} vs {:.2}</text>\n",
            x + 29,
            y_obs.min(y_exp) - 12.0,
            row.observed,
            expected
        ));
        svg.push_str(&format!(
            "<text x=\"{}\" y=\"420\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\" fill=\"#172338\">B = {}</text>\n",
            x + 29,
            row.b
        ));
        let rank_y = 210 + i * 123;
        let full = 310.0;
        let occupied = full * row.rank as f64 / row.l as f64;
        svg.push_str(&format!(
            "<text x=\"538\" y=\"{}\" font-family=\"sans-serif\" font-size=\"17\" fill=\"#172338\">B = {}: {} / {} columns</text>\n",
            rank_y - 14,
            row.b,
            row.rank,
            row.l
        ));
        svg.push_str(&format!(
            "<rect x=\"538\" y=\"{rank_y}\" width=\"310\" height=\"23\" rx=\"4\" fill=\"#e2e8f0\"/>\n<rect x=\"538\" y=\"{rank_y}\" width=\"{occupied:.1}\" height=\"23\" rx=\"4\" fill=\"#087e8b\"/>\n"
        ));
        svg.push_str(&format!(
            "<text x=\"538\" y=\"{}\" font-family=\"sans-serif\" font-size=\"14\" fill=\"#475569\">3+3 table: {} entries</text>\n",
            rank_y + 49,
            row.m
        ));
    }
    svg.push_str(
        r##"<text x="46" y="502" font-family="sans-serif" font-size="15" fill="#9a3412">The explicit table costs Θ(B³) setup and Θ(B³) per residual query.</text>
<text x="46" y="529" font-family="sans-serif" font-size="14" fill="#475569">The B = 32 toy recovered base logs and a held-out target; it does not provide the needed Õ(B²) extractor.</text>
<text x="46" y="552" font-family="sans-serif" font-size="12" fill="#64748b">Source: native_census_20261204T0423Z/producer.stdout; independently checked by verify.rs. Local diagnostic, no rho comparison.</text>
</svg>
"##,
    );
    print!("{svg}");
}
