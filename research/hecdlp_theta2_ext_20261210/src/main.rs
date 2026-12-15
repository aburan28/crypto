//! Run the frozen 2-torsion field census and emit receipt, SVG, PDF.

use hecdlp_cosset_33_20261210::{ISO_TARGETS, SYM_CONTROLS};
use hecdlp_theta2_ext_20261210::*;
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

fn degs_json(d: &[u32]) -> String {
    d.iter()
        .map(|n| n.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn write_json(
    path: &Path,
    targets: &[ModelField],
    controls: &[ModelField],
    pos_ok: bool,
    neg_ok: bool,
) -> std::io::Result<()> {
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
        "  \"h_pos\": {},\n  \"h_neg\": {},\n  \"h_kernel\": {},\n  \"h_formula\": {},\n  \"h_fp2\": {},\n  \"h_k\": {},\n  \"h_5\": {},\n  \"h_img_attempted\": false,\n  \"h_img\": false,\n",
        pos_ok,
        neg_ok,
        h_kernel_all(targets),
        h_formula_all(targets) && h_formula_all(controls),
        h_fp2_all(targets),
        h_k_all(targets),
        h_five_any(targets)
    ));
    s.push_str("  \"models\": [\n");
    let all: Vec<&ModelField> = targets.iter().chain(controls.iter()).collect();
    for (i, g) in all.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"role\": \"{}\", \"weil_jac\": {}, \"jac_enum\": {}, \"jac3\": {}, \"rank3\": {}, \"isotropic\": {}, \"jac2\": {}, \"degs\": [{}], \"k\": {}, \"jac2_d1\": {}, \"jac2_d2\": {}, \"jac2_d3\": {}, \"jac2_dk\": {}, \"formula_ok\": {}, \"five_divides\": {}}}",
            g.p,
            g.key.0,
            g.key.1,
            json_escape(g.role),
            g.weil_jac,
            g.jac_enum,
            g.jac3,
            g.rank3,
            g.isotropic,
            g.jac2,
            degs_json(&g.degs),
            g.k,
            g.jac2_d1,
            g.jac2_d2,
            g.jac2_d3,
            g.jac2_dk,
            g.formula_ok,
            g.five_divides
        ));
        s.push_str(if i + 1 == all.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, targets: &[ModelField], controls: &[ModelField]) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">2-torsion field of isotropic Jac[3] models</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_theta2_ext_20261210 · [pcc:unverified] · tan = pred F_p, blue = pred F_p2, orange = pred F_p^k</text>\n");
    let all: Vec<&ModelField> = targets.iter().chain(controls.iter()).collect();
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let ymax = 16.0_f64;
    let n = all.len().max(1);
    let group_w = 560.0 / n as f64;
    for (i, g) in all.iter().enumerate() {
        let x0 = origin_x + i as f64 * group_w + 6.0;
        let bw = (group_w - 12.0) / 3.0;
        let h1 = g.jac2_d1 as f64 / ymax * hmax;
        let h2 = g.jac2_d2 as f64 / ymax * hmax;
        let hk = g.jac2_dk as f64 / ymax * hmax;
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#c4a574\"/>\n",
            x0,
            origin_y - h1,
            bw,
            h1
        ));
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#3d6ea8\"/>\n",
            x0 + bw,
            origin_y - h2,
            bw,
            h2
        ));
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#c47a3d\"/>\n",
            x0 + 2.0 * bw,
            origin_y - hk,
            bw,
            hk
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\">p={} ({},{}) k={}</text>\n",
            x0,
            origin_y + 18.0,
            g.p,
            g.key.0,
            g.key.1,
            g.k
        ));
    }
    let y16 = origin_y - hmax;
    s.push_str(&format!(
        "<line x1=\"{origin_x:.1}\" y1=\"{y16:.1}\" x2=\"640\" y2=\"{y16:.1}\" stroke=\"#3d8a5a\" stroke-width=\"1.5\" stroke-dasharray=\"6 4\"/>\n"
    ));
    s.push_str(&format!(
        "<text x=\"644\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\" fill=\"#3d8a5a\">16</text>\n",
        y16 + 4.0
    ));
    s.push_str("<text x=\"80\" y=\"400\" font-family=\"Georgia, serif\" font-size=\"11\">tan = #Jac[2] pred at F_p · blue = F_p2 · orange = F_p^k · green dashed = 16</text>\n");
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

fn emit_pdf(
    path: &Path,
    targets: &[ModelField],
    controls: &[ModelField],
    pos_ok: bool,
    neg_ok: bool,
) {
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "2-torsion field of isotropic Jac[3] models",
    );
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_theta2_ext_20261210  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-pos: {}. H-neg: {}. H-formula (jac2 pred at F_p = enumerated): {}. H-fp2 (#Jac[2](F_p2)=16): {}. H-k (k>1 and pred 16 at F_p^k): {}. H-5 (5 divides #Jac): {}. H-img not attempted.",
            if pos_ok { "yes" } else { "FAILED" },
            if neg_ok { "yes" } else { "FAILED" },
            if h_formula_all(targets) && h_formula_all(controls) { "yes" } else { "false" },
            if h_fp2_all(targets) { "yes" } else { "false" },
            if h_k_all(targets) { "yes" } else { "false" },
            if h_five_any(targets) { "yes" } else { "false" }
        ),
        92,
    );
    y -= 8.0;
    for g in targets.iter().chain(controls.iter()) {
        pdf_text(
            &mut p1,
            56.0,
            y,
            10.0,
            &format!(
                "p={:<2} ({:>3},{:<3})  {}  degs=[{}] k={}  jac2={} pred1/2/k={}/{}/{}  5|#Jac={}",
                g.p,
                g.key.0,
                g.key.1,
                g.role,
                degs_json(&g.degs),
                g.k,
                g.jac2,
                g.jac2_d1,
                g.jac2_d2,
                g.jac2_dk,
                g.five_divides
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
        "Odd (l,l) in dimension 2 is not implemented (isogeny_algos SURVEY.md). A miss of H-fp2 means no quadratic theta2. Honda-Tate split still holds. Genus-3 P2 is a separate lane.",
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

    let mut targets = Vec::new();
    for &(p, t, s) in &ISO_TARGETS {
        eprintln!("theta2-ext target p={p} ({t},{s})...");
        let a = scan_target(p, (t, s));
        eprintln!(
            "  degs={:?} k={} jac2={} pred1/2/3/k={}/{}/{}/{} 5|#Jac={}",
            a.degs, a.k, a.jac2, a.jac2_d1, a.jac2_d2, a.jac2_d3, a.jac2_dk, a.five_divides
        );
        targets.push(a);
    }
    let mut controls = Vec::new();
    for &(p, t, s) in &SYM_CONTROLS {
        eprintln!("theta2-ext control p={p} ({t},{s})...");
        let c = scan_control(p, (t, s));
        eprintln!(
            "  degs={:?} k={} jac2={} pred1/2/3/k={}/{}/{}/{} 5|#Jac={}",
            c.degs, c.k, c.jac2, c.jac2_d1, c.jac2_d2, c.jac2_d3, c.jac2_dk, c.five_divides
        );
        controls.push(c);
    }

    let pos_ok = h_pos();
    assert!(pos_ok, "H-pos failed");
    let neg_ok = h_neg_symplectic();
    assert!(neg_ok, "H-neg failed");
    assert!(h_kernel_all(&targets), "H-kernel failed");
    assert!(
        h_formula_all(&targets) && h_formula_all(&controls),
        "H-formula failed"
    );

    write_json(
        &root.join("receipts/theta2_ext.json"),
        &targets,
        &controls,
        pos_ok,
        neg_ok,
    )
    .unwrap();
    write_svg(&root.join("figures/theta2_ext.svg"), &targets, &controls).unwrap();
    emit_pdf(
        &root.join("REPORT.pdf"),
        &targets,
        &controls,
        pos_ok,
        neg_ok,
    );
    eprintln!("wrote receipts/theta2_ext.json figures/theta2_ext.svg REPORT.pdf");
}
