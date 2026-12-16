//! Run the frozen Cosset–Robert `F_{p^6}` census and emit receipt, SVG, PDF.

use hecdlp_cosset_fp6_20261210::*;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::{Path, PathBuf};

fn arg_out() -> PathBuf {
    let mut out = PathBuf::from(".");
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        if a == "--out" {
            if let Some(p) = args.next() {
                out = PathBuf::from(p);
            }
        }
    }
    out
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn write_json(
    path: &Path,
    targets: &[ModelCossetFp6],
    controls: &[ModelCossetFp6],
) -> std::io::Result<()> {
    let mut rows: Vec<ModelCossetFp6> = targets.iter().chain(controls.iter()).cloned().collect();
    rows.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let mut s = String::new();
    s.push_str("{\n");
    s.push_str(&format!(
        "  \"study\": \"{}\",\n  \"protocol\": \"v1\",\n  \"pcc\": \"unverified\",\n",
        json_escape(STUDY)
    ));
    s.push_str(&format!(
        "  \"master_seed_hex\": \"{}\",\n  \"armA_u64\": {},\n  \"armB_u64\": {},\n  \"holdout_u64\": {},\n",
        MASTER_SEED_HEX, ARM_A_U64, ARM_B_U64, HOLDOUT_U64
    ));
    s.push_str(&format!(
        "  \"h_enum\": {},\n  \"h_pos\": {},\n  \"h_neg\": {},\n  \"h_formula\": {},\n  \"h_theta2\": {},\n  \"h_kernel\": {},\n  \"h_gal\": {},\n  \"h_img_attempted\": false,\n  \"h_img\": false,\n",
        h_enum(&rows),
        h_pos(targets),
        h_neg(controls),
        h_formula(&rows),
        h_theta2(targets),
        h_kernel(targets),
        h_gal(targets)
    ));
    s.push_str("  \"models\": [\n");
    for (i, g) in rows.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"role\": \"{}\", \"weil_jac\": {}, \"jac_enum\": {}, \"jac3\": {}, \"rank3\": {}, \"isotropic\": {}, \"jac2_fp\": {}, \"degs\": {:?}, \"k\": {}, \"jac2_pred_fp\": {}, \"jac2_pred_fp6\": {}, \"n_split\": {}, \"theta2\": {}, \"formula_ok\": {}, \"img_attempted\": {}}}",
            g.p,
            g.key.0,
            g.key.1,
            json_escape(g.role),
            g.weil_jac,
            g.jac_enum,
            g.jac3,
            g.rank3,
            g.isotropic,
            g.jac2_fp,
            g.degs,
            g.k,
            g.jac2_pred_fp,
            g.jac2_pred_fp6,
            g.n_split,
            g.theta2,
            g.formula_ok,
            g.img_attempted
        ));
        s.push_str(if i + 1 == rows.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, targets: &[ModelCossetFp6], controls: &[ModelCossetFp6]) -> std::io::Result<()> {
    let mut all: Vec<&ModelCossetFp6> = targets.iter().chain(controls.iter()).collect();
    all.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">Cosset-Robert F_p6 theta2 on p=11 (3,4) versus named models</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_cosset_fp6_20261210 · [pcc:unverified] · blue = F_p6 Richelot splittings · dashed = 15</text>\n");
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let ymax = 15.0_f64;
    let n = all.len().max(1);
    let group_w = 560.0 / n as f64;
    for (i, g) in all.iter().enumerate() {
        let x0 = origin_x + i as f64 * group_w + 8.0;
        let bw = group_w - 16.0;
        let h5 = (g.n_split as f64).min(ymax) / ymax * hmax;
        let fill = if g.theta2 { "#3d8a5a" } else { "#3d6ea8" };
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{fill}\"/>\n",
            x0,
            origin_y - h5,
            bw,
            h5
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\">p={} ({},{})</text>\n",
            x0,
            origin_y + 18.0,
            g.p,
            g.key.0,
            g.key.1
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"9\" fill=\"#555\">n={}</text>\n",
            x0,
            origin_y + 32.0,
            g.n_split
        ));
    }
    let y15 = origin_y - hmax;
    s.push_str(&format!(
        "<line x1=\"{origin_x:.1}\" y1=\"{y15:.1}\" x2=\"640\" y2=\"{y15:.1}\" stroke=\"#3d8a5a\" stroke-width=\"1.5\" stroke-dasharray=\"6 4\"/>\n"
    ));
    s.push_str(&format!(
        "<text x=\"644\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\" fill=\"#3d8a5a\">15</text>\n",
        y15 + 4.0
    ));
    s.push_str("<text x=\"80\" y=\"408\" font-family=\"Georgia, serif\" font-size=\"11\">green = 15 splittings (theta2 opens) · blue = short of 15</text>\n");
    s.push_str("</svg>\n");
    fs::write(path, s)
}

fn pdf_text(out: &mut String, x: f64, y: f64, size: f64, t: &str) {
    let esc = t
        .replace('\\', "\\\\")
        .replace('(', "\\(")
        .replace(')', "\\)");
    writeln!(out, "BT /F1 {size:.1} Tf {x:.1} {y:.1} Td ({esc}) Tj ET").unwrap();
}

fn pdf_wrapped(
    out: &mut String,
    x: f64,
    y: &mut f64,
    size: f64,
    leading: f64,
    text: &str,
    width: usize,
) {
    let mut line = String::new();
    for word in text.split_whitespace() {
        let next = if line.is_empty() {
            word.to_string()
        } else {
            format!("{line} {word}")
        };
        if next.len() > width && !line.is_empty() {
            pdf_text(out, x, *y, size, &line);
            *y -= leading;
            line = word.to_string();
        } else {
            line = next;
        }
    }
    if !line.is_empty() {
        pdf_text(out, x, *y, size, &line);
        *y -= leading;
    }
}

fn emit_pdf(path: &Path, targets: &[ModelCossetFp6], controls: &[ModelCossetFp6]) {
    let mut all: Vec<ModelCossetFp6> = targets.iter().chain(controls.iter()).cloned().collect();
    all.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "Cosset-Robert (3,3) over F_p6",
    );
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_cosset_fp6_20261210  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-pos (isotropic Jac[3] order 9): {}. H-neg (symplectic controls): {}. H-formula (pred 16 at k=6): {}. H-theta2 (15 F_p6 splittings): {}. H-kernel: {}. H-gal (F_p-rational kernel): {}. H-img not attempted. Odd (l,l) unimplemented.",
            if h_pos(targets) { "yes" } else { "FAILED" },
            if h_neg(controls) { "yes" } else { "FAILED" },
            if h_formula(&all) { "yes" } else { "FAILED" },
            if h_theta2(targets) { "yes" } else { "false" },
            if h_kernel(targets) { "yes" } else { "false" },
            if h_gal(targets) { "yes" } else { "false" }
        ),
        92,
    );
    y -= 8.0;
    for g in &all {
        pdf_text(
            &mut p1,
            56.0,
            y,
            9.0,
            &format!(
                "p={:<2} ({:>3},{:<3})  {}  jac3={} iso={}  jac2_fp={}  n_split={}  theta2={}",
                g.p,
                g.key.0,
                g.key.1,
                g.role,
                g.jac3,
                g.isotropic,
                g.jac2_fp,
                g.n_split,
                g.theta2
            ),
        );
        y -= 14.0;
    }
    y -= 8.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        "Odd (l,l) in dimension 2 is not implemented (isogeny_algos SURVEY.md). Honda-Tate split still holds. Genus-3 P2 is a separate lane.",
        92,
    );
    write_pdf(path, vec![(612, 792, p1)]);
}

fn write_pdf(path: &Path, pages: Vec<(u32, u32, String)>) {
    let mut objects: Vec<String> = vec![
        String::new(),
        "<< /Type /Catalog /Pages 2 0 R >>".into(),
        String::new(),
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>".into(),
    ];
    let mut kids = vec![];
    for (w, h, body) in pages {
        let n = objects.len();
        kids.push(format!("{n} 0 R"));
        objects.push(format!(
            "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w} {h}] /Resources << /Font << /F1 3 0 R >> >> /Contents {} 0 R >>",
            n + 1
        ));
        objects.push(format!(
            "<< /Length {} >>\nstream\n{}endstream",
            body.len(),
            body
        ));
    }
    objects[2] = format!(
        "<< /Type /Pages /Count {} /Kids [{}] >>",
        kids.len(),
        kids.join(" ")
    );
    let mut bytes = String::from("%PDF-1.4\n");
    let mut offsets = vec![0];
    for (i, o) in objects.iter().enumerate().skip(1) {
        offsets.push(bytes.len());
        writeln!(bytes, "{i} 0 obj\n{o}\nendobj").unwrap();
    }
    let xref = bytes.len();
    writeln!(bytes, "xref\n0 {}\n0000000000 65535 f ", objects.len()).unwrap();
    for offset in offsets.iter().skip(1) {
        writeln!(bytes, "{offset:010} 00000 n ").unwrap();
    }
    writeln!(
        bytes,
        "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF",
        objects.len()
    )
    .unwrap();
    fs::write(path, bytes).unwrap();
}

fn main() {
    let root = arg_out();
    fs::create_dir_all(root.join("receipts")).unwrap();
    fs::create_dir_all(root.join("figures")).unwrap();

    eprintln!("cosset F_p6 scan...");
    let (targets, controls) = scan_all();
    for g in targets.iter().chain(controls.iter()) {
        eprintln!(
            "  p={} ({},{}) {} jac3={} iso={} jac2_fp={} n_split={} theta2={}",
            g.p,
            g.key.0,
            g.key.1,
            g.role,
            g.jac3,
            g.isotropic,
            g.jac2_fp,
            g.n_split,
            g.theta2
        );
    }

    let mut all = targets.clone();
    all.extend(controls.iter().cloned());
    assert!(h_enum(&all), "H-enum failed");
    assert!(h_formula(&all), "H-formula failed");
    assert!(h_pos(&targets), "H-pos failed");
    assert!(h_neg(&controls), "H-neg failed");

    write_json(&root.join("receipts/cosset_fp6.json"), &targets, &controls).unwrap();
    write_svg(&root.join("figures/cosset_fp6.svg"), &targets, &controls).unwrap();
    emit_pdf(&root.join("REPORT.pdf"), &targets, &controls);
    eprintln!("wrote receipts/cosset_fp6.json figures/cosset_fp6.svg REPORT.pdf");
}
