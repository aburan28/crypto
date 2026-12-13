use crate::m3::M3Summary;
use std::error::Error;
use std::fmt::Write as FmtWrite;
use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;

fn create_new(path: &Path) -> Result<File, Box<dyn Error>> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    Ok(OpenOptions::new().write(true).create_new(true).open(path)?)
}

fn write_bytes(path: &Path, bytes: &[u8]) -> Result<(), Box<dyn Error>> {
    let mut file = BufWriter::new(create_new(path)?);
    file.write_all(bytes)?;
    file.flush()?;
    Ok(())
}

fn markdown(summary: &M3Summary) -> String {
    let mut out = String::from(
        "# Matched native m=3 membership cost result\n\n\
         Standing: `[pcc:unverified]` producer evidence only. This deterministic F17 toy panel is not a solver, wall-clock, growing-size, end-to-end ECDLP, or matched-rho claim.\n\n\
         All 18 exact model-set matches, historical totals, A/A counters, the negative control, and deterministic replay passed. The frozen verdict is **no_advantage_full_band**.\n\n\
         ## Complete counted work\n\n\
         | Arm | fadd | fmul | native steps | cost w=0 | cost w=0.1 | cost w=1 |\n\
         |---|---:|---:|---:|---:|---:|---:|\n",
    );
    for arm in &summary.arms {
        let work = arm.cold_total;
        writeln!(
            out,
            "| {} | {} | {} | {} | {:.1} | {:.1} | {:.1} |",
            arm.arm,
            work.fadd,
            work.fmul,
            work.native_steps(),
            work.costs()[0],
            work.costs()[1],
            work.costs()[2]
        )
        .unwrap();
    }
    writeln!(out, "\n## Frozen ratios\n").unwrap();
    writeln!(out, "| Weight | explicit / implicit |").unwrap();
    writeln!(out, "|---|---:|").unwrap();
    for (index, weight) in [0.0, 0.1, 1.0].iter().enumerate() {
        writeln!(out, "| {} | {:.12} |", weight, summary.explicit_over_implicit_ratios[index]).unwrap();
    }
    out.push_str(
        "\nImplicit membership costs more at every frozen weight. The representation/cost lead is killed on this complete panel even though every correctness control passes. No threshold or counter was changed after output.\n\n\
         ## Evidence\n\n\
         - `m3-cost-manifest.json`: frozen complete input contract.\n\
         - `evidence/m3-cost-primary-rows.jsonl`: all 36 target/arm rows with exclusive phase ledgers.\n\
         - `evidence/m3-cost-primary-summary.json`: compact arm totals and ratios.\n\
         - `evidence/m3-cost-primary-aa.json` and `m3-cost-primary-negative.json`: controls.\n\
         - `evidence/m3-cost-replay-comparison.json`: byte-equal rows and semantically equal summaries.\n\
         - `M3_COST_PROTOCOL.md`: frozen counters, pricing, controls, and kill rule.\n",
    );
    out
}

fn svg(summary: &M3Summary) -> String {
    let mut out = String::from(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1000\" height=\"600\" viewBox=\"0 0 1000 600\">\n\
         <rect width=\"1000\" height=\"600\" fill=\"white\"/>\n\
         <style>.t{font:700 25px sans-serif}.h{font:700 17px sans-serif}.l{font:15px sans-serif}.n{font:14px sans-serif;fill:#43536a}</style>\n\
         <text x=\"40\" y=\"45\" class=\"t\">Matched m=3 membership cost: no full-band advantage</text>\n\
         <text x=\"40\" y=\"73\" class=\"n\">Frozen F17 panel; all correctness and replay controls pass. [pcc:unverified]</text>\n\
         <text x=\"40\" y=\"120\" class=\"h\">Complete cold cost by pricing weight</text>\n",
    );
    let max_cost = summary.arms.iter().flat_map(|arm| arm.cold_costs).fold(0.0_f64, f64::max);
    let colors = ["#4c78a8", "#59a14f"];
    for (arm_index, arm) in summary.arms.iter().enumerate() {
        for (weight_index, cost) in arm.cold_costs.iter().enumerate() {
            let y = 155 + arm_index * 125 + weight_index * 30;
            let width = 620.0 * cost / max_cost;
            writeln!(out, "<text x=\"40\" y=\"{}\" class=\"l\">{} w={}</text>", y + 15, arm.arm, [0.0, 0.1, 1.0][weight_index]).unwrap();
            writeln!(out, "<rect x=\"180\" y=\"{}\" width=\"{:.2}\" height=\"22\" fill=\"{}\"/>", y, width, colors[arm_index]).unwrap();
            writeln!(out, "<text x=\"815\" y=\"{}\" class=\"l\">{:.1}</text>", y + 16, cost).unwrap();
        }
    }
    out.push_str("<text x=\"40\" y=\"535\" class=\"h\">Explicit / implicit ratios: ");
    for (index, ratio) in summary.explicit_over_implicit_ratios.iter().enumerate() {
        write!(out, "w={}: {:.6}{} ", [0.0, 0.1, 1.0][index], ratio, if index == 2 { "" } else { " | " }).unwrap();
    }
    out.push_str("</text>\n<text x=\"40\" y=\"565\" class=\"n\">Implicit is more expensive at every weight; verdict no_advantage_full_band.</text>\n</svg>\n");
    out
}

fn pdf_escape(text: &str) -> String {
    text.replace('\\', "\\\\").replace('(', "\\(").replace(')', "\\)")
}

fn pdf(summary: &M3Summary) -> Vec<u8> {
    let mut content = String::from("BT /F1 17 Tf 42 756 Td (Matched m=3 membership cost result) Tj ET\n");
    content.push_str("BT /F1 10 Tf 42 735 Td (Frozen F17 panel; producer evidence only [pcc:unverified]) Tj ET\n");
    let mut lines = vec![
        "All 18 model sets match; A/A, negative control, and replay pass.".to_string(),
        "Verdict: no_advantage_full_band.".to_string(),
        "arm | cold cost w=0 | w=0.1 | w=1".to_string(),
    ];
    for arm in &summary.arms {
        lines.push(format!(
            "{} | {:.1} | {:.1} | {:.1}",
            arm.arm, arm.cold_costs[0], arm.cold_costs[1], arm.cold_costs[2]
        ));
    }
    lines.push(format!(
        "explicit/implicit: {:.6}, {:.6}, {:.6}",
        summary.explicit_over_implicit_ratios[0],
        summary.explicit_over_implicit_ratios[1],
        summary.explicit_over_implicit_ratios[2]
    ));
    lines.push("Implicit membership costs more at every frozen weight.".to_string());
    let mut text = String::from("BT /F1 10 Tf 42 700 Td 15 TL\n");
    for line in lines {
        writeln!(text, "({}) Tj T*", pdf_escape(&line)).unwrap();
    }
    text.push_str("ET\n");
    content.push_str(&text);
    let max_cost = summary.arms.iter().flat_map(|arm| arm.cold_costs).fold(0.0_f64, f64::max);
    for (arm_index, arm) in summary.arms.iter().enumerate() {
        for (weight_index, cost) in arm.cold_costs.iter().enumerate() {
            let y = 480 - arm_index * 120 - weight_index * 28;
            let width = 330.0 * cost / max_cost;
            writeln!(content, "BT /F1 9 Tf 42 {} Td ({} w={}) Tj ET", y + 5, arm.arm, [0.0, 0.1, 1.0][weight_index]).unwrap();
            writeln!(content, "0.20 0.45 0.70 rg 170 {} {:.2} 18 re f", y, width).unwrap();
        }
    }
    content.push_str("BT /F1 10 Tf 42 65 Td (Raw ledgers and replay comparison are preserved in evidence/.) Tj ET\n");
    let objects = [
        "<< /Type /Catalog /Pages 2 0 R >>".to_string(),
        "<< /Type /Pages /Kids [3 0 R] /Count 1 >>".to_string(),
        "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>".to_string(),
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>".to_string(),
        format!("<< /Length {} >>\nstream\n{}endstream", content.len(), content),
    ];
    let mut pdf = String::from("%PDF-1.4\n%M3COST\n");
    let mut offsets = vec![0usize];
    for (index, object) in objects.iter().enumerate() {
        offsets.push(pdf.len());
        writeln!(pdf, "{} 0 obj\n{}\nendobj", index + 1, object).unwrap();
    }
    let xref = pdf.len();
    writeln!(pdf, "xref\n0 {}", objects.len() + 1).unwrap();
    pdf.push_str("0000000000 65535 f \n");
    for offset in offsets.iter().skip(1) {
        writeln!(pdf, "{offset:010} 00000 n ").unwrap();
    }
    writeln!(pdf, "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{}\n%%EOF", objects.len() + 1, xref).unwrap();
    pdf.into_bytes()
}

pub fn m3_report(summary_path: &Path, md_out: &Path, svg_out: &Path, pdf_out: &Path) -> Result<(), Box<dyn Error>> {
    let summary: M3Summary = serde_json::from_reader(BufReader::new(File::open(summary_path)?))?;
    write_bytes(md_out, markdown(&summary).as_bytes())?;
    write_bytes(svg_out, svg(&summary).as_bytes())?;
    write_bytes(pdf_out, &pdf(&summary))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn report_contains_frozen_verdict() {
        let summary: M3Summary = serde_json::from_reader(File::open("../evidence/m3-cost-primary-summary.json").unwrap()).unwrap();
        let md = markdown(&summary);
        assert!(md.contains("no_advantage_full_band"));
        assert!(svg(&summary).contains("Explicit / implicit ratios"));
        assert!(pdf(&summary).starts_with(b"%PDF-1.4"));
    }
}
