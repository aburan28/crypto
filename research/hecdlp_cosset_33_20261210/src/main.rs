//! Run the frozen Cosset–Robert theta-structure gate and emit receipt, SVG, PDF.

use hecdlp_cosset_33_20261210::*;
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
    targets: &[ModelGate],
    controls: &[ModelGate],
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
    let img_attempted = targets.iter().any(|g| g.img_attempted);
    s.push_str(&format!(
        "  \"h_pos\": {},\n  \"h_neg\": {},\n  \"h_kernel\": {},\n  \"h_theta2\": {},\n  \"h_img_attempted\": {},\n  \"h_img\": {},\n",
        pos_ok,
        neg_ok,
        h_kernel_all(targets),
        h_theta2_all(targets),
        img_attempted,
        img_attempted && h_img_all(targets)
    ));
    s.push_str("  \"models\": [\n");
    let all: Vec<&ModelGate> = targets.iter().chain(controls.iter()).collect();
    for (i, g) in all.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"role\": \"{}\", \"weil_jac\": {}, \"jac_enum\": {}, \"jac3\": {}, \"rank3\": {}, \"isotropic\": {}, \"jac2\": {}, \"rank2\": {}, \"theta2\": {}, \"img_attempted\": {}, \"img_product\": {}}}",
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
            g.rank2,
            g.theta2,
            g.img_attempted,
            g.img_product
        ));
        s.push_str(if i + 1 == all.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, targets: &[ModelGate], controls: &[ModelGate]) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">Cosset-Robert (3,3) theta-structure gate</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_cosset_33_20261210 · [pcc:unverified] · tan = #Jac[3], blue = #Jac[2], green dashed = 16</text>\n");
    let all: Vec<&ModelGate> = targets.iter().chain(controls.iter()).collect();
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let ymax = 16.0_f64.max(all.iter().map(|g| g.jac3.max(g.jac2)).max().unwrap_or(16) as f64);
    let n = all.len().max(1);
    let group_w = 560.0 / n as f64;
    for (i, g) in all.iter().enumerate() {
        let x0 = origin_x + i as f64 * group_w + 8.0;
        let bw = (group_w - 16.0) / 2.0;
        let h3 = g.jac3 as f64 / ymax * hmax;
        let h2 = g.jac2 as f64 / ymax * hmax;
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#c4a574\"/>\n",
            x0,
            origin_y - h3,
            bw,
            h3
        ));
        let fill2 = if g.theta2 { "#3d8a5a" } else { "#3d6ea8" };
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{fill2}\"/>\n",
            x0 + bw,
            origin_y - h2,
            bw,
            h2
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\">p={} ({},{})</text>\n",
            x0,
            origin_y + 18.0,
            g.p,
            g.key.0,
            g.key.1
        ));
    }
    let y16 = origin_y - 16.0 / ymax * hmax;
    s.push_str(&format!(
        "<line x1=\"{origin_x:.1}\" y1=\"{y16:.1}\" x2=\"640\" y2=\"{y16:.1}\" stroke=\"#3d8a5a\" stroke-width=\"1.5\" stroke-dasharray=\"6 4\"/>\n"
    ));
    s.push_str(&format!(
        "<text x=\"644\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\" fill=\"#3d8a5a\">16</text>\n",
        y16 + 4.0
    ));
    s.push_str("<text x=\"80\" y=\"400\" font-family=\"Georgia, serif\" font-size=\"11\">tan = #Jac[3] · blue = #Jac[2] · green dashed = theta2 (#Jac[2]=16)</text>\n");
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
    targets: &[ModelGate],
    controls: &[ModelGate],
    pos_ok: bool,
    neg_ok: bool,
) {
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "Cosset-Robert (3,3) theta-structure gate",
    );
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_cosset_33_20261210  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-pos p=11 (-3,4) isotropic kernel: {}. H-neg symplectic p=13 controls refused as kernels: {}. H-theta2 (#Jac[2]=16, rational level-2 theta): {}. H-img attempted only if H-theta2. Honda-Tate split still holds.",
            if pos_ok { "yes" } else { "FAILED" },
            if neg_ok { "yes" } else { "FAILED" },
            if h_theta2_all(targets) { "yes" } else { "false" }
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
                "p={:<2} ({:>3},{:<3})  {}  jac3={} r3={} iso={}  jac2={} theta2={}  img={}",
                g.p,
                g.key.0,
                g.key.1,
                g.role,
                g.jac3,
                g.rank3,
                g.isotropic,
                g.jac2,
                g.theta2,
                if g.img_attempted {
                    if g.img_product {
                        "product"
                    } else {
                        "not product"
                    }
                } else {
                    "not attempted"
                }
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
        "isogeny_algos SURVEY.md: odd (l,l) in dimension 2 is not implemented. A miss of H-theta2 blocks Cosset-Robert over F_p on that model. Genus-3 P2 is a separate lane.",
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
        eprintln!("cosset target p={p} ({t},{s}) arm A...");
        let a = scan_target(p, (t, s), false);
        eprintln!(
            "  jac3={} r3={} iso={} jac2={} theta2={}",
            a.jac3, a.rank3, a.isotropic, a.jac2, a.theta2
        );
        targets.push(a);
    }
    let mut controls = Vec::new();
    for &(p, t, s) in &SYM_CONTROLS {
        eprintln!("cosset control p={p} ({t},{s})...");
        let c = scan_control(p, (t, s));
        eprintln!(
            "  jac3={} r3={} iso={} jac2={} theta2={}",
            c.jac3, c.rank3, c.isotropic, c.jac2, c.theta2
        );
        controls.push(c);
    }

    let pos_ok = h_pos();
    assert!(pos_ok, "H-pos failed");
    let neg_ok = h_neg_symplectic();
    assert!(neg_ok, "H-neg failed");
    assert!(h_kernel_all(&targets), "H-kernel failed");

    write_json(
        &root.join("receipts/cosset.json"),
        &targets,
        &controls,
        pos_ok,
        neg_ok,
    )
    .unwrap();
    write_svg(&root.join("figures/cosset_gate.svg"), &targets, &controls).unwrap();
    emit_pdf(
        &root.join("REPORT.pdf"),
        &targets,
        &controls,
        pos_ok,
        neg_ok,
    );
    eprintln!("wrote receipts/cosset.json figures/cosset_gate.svg REPORT.pdf");
}
