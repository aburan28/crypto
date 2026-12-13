// Minimal dependency-free PDF report for the split-PDP measurements.
// Build: rustc --edition=2021 -O research/pdp_split_fp_dreg_20261209/report.rs -o /tmp/pdp-report
// Run:   /tmp/pdp-report research/pdp_split_fp_dreg_20261209/e2e-results.tsv \
//          research/pdp_split_fp_dreg_20261209/REPORT.pdf

use std::env;
use std::fs;

struct Row {
    plan: String,
    sd: u32,
    ops: u64,
}

fn read_rows(path: &str) -> Vec<Row> {
    let mut out = Vec::new();
    for line in fs::read_to_string(path).expect("read results").lines() {
        if line.starts_with("plan") || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() >= 7 {
            out.push(Row {
                plan: f[0].to_string(),
                sd: f[5].parse().unwrap_or(0),
                ops: f[6].parse().unwrap_or(0),
            });
        }
    }
    out
}

fn esc(s: &str) -> String {
    s.replace('\\', "\\\\")
        .replace('(', "\\(")
        .replace(')', "\\)")
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let rows = read_rows(&args[1]);
    let mut c = String::new();
    c.push_str("BT /F1 16 Tf 48 790 Td (Prime-field split PDP: measured stage results) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 772 Td (Producer-run, no independent replay or signed claim. Toy prime-field instances.) Tj ET\n");
    c.push_str("BT /F1 10 Tf 48 744 Td (m=4, corrected E2E session ECBS1h75b3a2e1b0fa) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 728 Td (All five records recovered scalar 280 and checked against the target. Zero affine-balanced budget overflows.) Tj ET\n");
    let mut y = 706;
    for r in &rows {
        c.push_str(&format!(
            "BT /F1 10 Tf 56 {y} Td ({}: solving degree {}, solver ops {}) Tj ET\n",
            esc(&r.plan), r.sd, r.ops
        ));
        y -= 16;
    }
    c.push_str("BT /F1 9 Tf 48 610 Td (Held-out replication ECBS1had3bb1533ecf: 20/20 target checks passed; the ordering persists.) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 594 Td (t=3 session ECBS1h27275f76fbe2: all 10 records verified with zero oversize.) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 578 Td (affine-balanced 43.86B / 40.49B ops; projective-balanced 46.76B / 42.12B;) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 562 Td (pair-lift qquu 116.28B / 106.66B; affine-left 813.51B / 787.33B.) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 534 Td (The band is unresolved at w=0 and every record has lower_bound=true with unpriced native work.) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 518 Td (These are measured stage improvements, not total-cost or matched-rho speedups.) Tj ET\n");
    c.push_str("BT /F1 9 Tf 48 502 Td (The affine balanced tree does not represent identity joins; projective remains the completeness control.) Tj ET\n");

    // A compact bar chart of the corrected E2E solver operations.
    let max_ops = rows.iter().map(|r| r.ops).max().unwrap_or(1) as f64;
    c.push_str("BT /F1 11 Tf 48 458 Td (Corrected E2E solver operations by arm) Tj ET\n");
    let base = 230.0;
    c.push_str(&format!("48 {base} 480 0.8 re f\n"));
    for (i, r) in rows.iter().enumerate() {
        let h = 170.0 * r.ops as f64 / max_ops;
        let x = 58.0 + 115.0 * i as f64;
        let y0 = base + 2.0;
        c.push_str(&format!("{x} {y0} 70 {h} re f\n"));
        c.push_str(&format!("BT /F1 8 Tf {x} {} Td ({}) Tj ET\n", y0 + h + 10.0, r.ops));
        c.push_str(&format!("BT /F1 7 Tf {x} {} Td ({}) Tj ET\n", base - 12.0, esc(&r.plan)));
    }
    c.push_str("BT /F1 8 Tf 48 190 Td (Source: research/pdp_split_fp_dreg_20261209/e2e-results.tsv and sessions/m4-affine-balanced-l0-v2.) Tj ET\n");
    c.push_str("BT /F1 8 Tf 48 176 Td (Study note: research/pdp_split_fp_dreg_20261209/README.md. All values are [pcc:unverified].) Tj ET\n");

    let objects = vec![
        "<< /Type /Catalog /Pages 2 0 R >>".to_string(),
        "<< /Type /Pages /Kids [3 0 R] /Count 1 >>".to_string(),
        "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 595 842] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>".to_string(),
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>".to_string(),
        format!("<< /Length {} >>\nstream\n{}endstream", c.len(), c),
    ];
    let mut pdf = String::from("%PDF-1.4\n");
    let mut offsets = vec![0usize];
    for (i, obj) in objects.iter().enumerate() {
        offsets.push(pdf.len());
        pdf.push_str(&format!("{} 0 obj\n{}\nendobj\n", i + 1, obj));
    }
    let xref = pdf.len();
    pdf.push_str(&format!("xref\n0 {}\n", objects.len() + 1));
    pdf.push_str("0000000000 65535 f \n");
    for offset in offsets.iter().skip(1) {
        pdf.push_str(&format!("{offset:010} 00000 n \n"));
    }
    pdf.push_str(&format!(
        "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{}\n%%EOF\n",
        objects.len() + 1,
        xref
    ));
    fs::write(&args[2], pdf).expect("write pdf");
    println!("wrote {} ({} rows)", args[2], rows.len());
}
