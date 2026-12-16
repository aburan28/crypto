//! Run the frozen `#Jac(F_{p^4})` 5-valuation census and emit receipt, SVG, PDF.

use hecdlp_jac5_fp4_20261210::*;
use hecdlp_jac5_p11_20261210::NEG_CONTROLS;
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
    target: &Model5Fp4,
    controls: &[Model5Fp4],
    pos_ok: bool,
    neg_ok: bool,
    enum_ok: bool,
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
        "  \"h_enum\": {},\n  \"h_pos\": {},\n  \"h_neg\": {},\n  \"h_val25\": {},\n  \"h_rank2\": {},\n  \"h_iso\": {},\n  \"h_kernel\": {},\n  \"h_mu5\": {},\n  \"h_img_attempted\": false,\n  \"h_img\": false,\n",
        enum_ok,
        pos_ok,
        neg_ok,
        h_val25(target),
        h_rank2(target),
        h_iso(target),
        h_kernel(target),
        target.mu5
    ));
    s.push_str("  \"models\": [\n");
    let all: Vec<&Model5Fp4> = std::iter::once(target).chain(controls.iter()).collect();
    for (i, g) in all.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"role\": \"{}\", \"weil_jac_fp\": {}, \"t1\": {}, \"t2\": {}, \"jac_fp\": {}, \"jac_fp2\": {}, \"jac_fp2_ref\": {}, \"jac_fp4\": {}, \"e1_fp4\": {}, \"e2_fp4\": {}, \"val5_e1\": {}, \"val5_e2\": {}, \"val5_jac\": {}, \"five_divides\": {}, \"val25\": {}, \"mu5\": {}, \"rank5_bound\": {}, \"img_attempted\": {}}}",
            g.p,
            g.key.0,
            g.key.1,
            json_escape(g.role),
            g.weil_jac_fp,
            g.t1,
            g.t2,
            g.jac_fp,
            g.jac_fp2,
            g.jac_fp2_ref,
            g.jac_fp4,
            g.e1_fp4,
            g.e2_fp4,
            g.val5_e1,
            g.val5_e2,
            g.val5_jac,
            g.five_divides,
            g.val25,
            g.mu5,
            g.rank5_bound,
            g.img_attempted
        ));
        s.push_str(if i + 1 == all.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, target: &Model5Fp4, controls: &[Model5Fp4]) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">#Jac(F_p4) 5-valuation on p=11 (3,4) versus named controls</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_jac5_fp4_20261210 · [pcc:unverified] · blue = v_5(#Jac(F_p4)) · dashed = 2 (rank-2 possible)</text>\n");
    let all: Vec<&Model5Fp4> = std::iter::once(target).chain(controls.iter()).collect();
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let ymax = 3.0_f64;
    let n = all.len().max(1);
    let group_w = 560.0 / n as f64;
    for (i, g) in all.iter().enumerate() {
        let x0 = origin_x + i as f64 * group_w + 8.0;
        let bw = group_w - 16.0;
        let h5 = (g.val5_jac as f64).min(ymax) / ymax * hmax;
        let fill = if g.val25 { "#3d8a5a" } else { "#3d6ea8" };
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
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"9\" fill=\"#555\">v5={}</text>\n",
            x0,
            origin_y + 32.0,
            g.val5_jac
        ));
    }
    let y2 = origin_y - (2.0 / ymax) * hmax;
    s.push_str(&format!(
        "<line x1=\"{origin_x:.1}\" y1=\"{y2:.1}\" x2=\"640\" y2=\"{y2:.1}\" stroke=\"#3d8a5a\" stroke-width=\"1.5\" stroke-dasharray=\"6 4\"/>\n"
    ));
    s.push_str(&format!(
        "<text x=\"644\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\" fill=\"#3d8a5a\">v5=2</text>\n",
        y2 + 4.0
    ));
    s.push_str("<text x=\"80\" y=\"408\" font-family=\"Georgia, serif\" font-size=\"11\">blue = v5 &lt; 2 (rank ≤ 1) · green bar = v5 ≥ 2 (rank 2 possible)</text>\n");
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
    target: &Model5Fp4,
    controls: &[Model5Fp4],
    pos_ok: bool,
    neg_ok: bool,
    enum_ok: bool,
) {
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "Jac(F_p4) 5-valuation on p=11 (3,4)",
    );
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_jac5_fp4_20261210  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-enum (k=1 Weil, k=2 PR 7656): {}. H-pos (5|#Jac(F_p4), mu5 in F_p4): {}. H-neg (5-free controls stay 5-free): {}. H-val25 (25|#Jac(F_p4)): {}. H-rank2: {}. H-iso (vacuous if rank <= 1): {}. H-kernel: {}. H-img not attempted. Enumeration out of bound.",
            if enum_ok { "yes" } else { "FAILED" },
            if pos_ok { "yes" } else { "FAILED" },
            if neg_ok { "yes" } else { "FAILED" },
            if h_val25(target) { "yes" } else { "false" },
            if h_rank2(target) { "yes" } else { "false" },
            if h_iso(target) { "yes" } else { "false" },
            if h_kernel(target) { "yes" } else { "false" }
        ),
        92,
    );
    y -= 8.0;
    for g in std::iter::once(target).chain(controls.iter()) {
        pdf_text(
            &mut p1,
            56.0,
            y,
            9.0,
            &format!(
                "p={:<2} ({:>3},{:<3})  {}  #Jac(F_p4)={}  v5={}  25|#Jac={}  E1={} E2={}",
                g.p,
                g.key.0,
                g.key.1,
                g.role,
                g.jac_fp4,
                g.val5_jac,
                g.val25,
                g.e1_fp4,
                g.e2_fp4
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

    eprintln!("jac5 F_p4 target p=11 (3,4)...");
    let target = scan_target();
    eprintln!(
        "  #Jac(F_p)={} #Jac(F_p2)={} #Jac(F_p4)={} v5={} val25={} mu5={}",
        target.jac_fp, target.jac_fp2, target.jac_fp4, target.val5_jac, target.val25, target.mu5
    );
    let mut controls = Vec::new();
    for &(p, t, s) in &NEG_CONTROLS {
        eprintln!("jac5 F_p4 control p={p} ({t},{s})...");
        let c = scan_control(p, (t, s));
        eprintln!(
            "  #Jac(F_p4)={} v5={} 5|#Jac={} val25={} E1={} E2={}",
            c.jac_fp4, c.val5_jac, c.five_divides, c.val25, c.e1_fp4, c.e2_fp4
        );
        controls.push(c);
    }

    let enum_ok = h_enum(&target) && controls.iter().all(h_enum);
    assert!(enum_ok, "H-enum failed");
    let pos_ok = h_pos(&target);
    assert!(pos_ok, "H-pos failed");
    let neg_ok = h_neg(&controls);
    assert!(neg_ok, "H-neg failed");

    write_json(
        &root.join("receipts/jac5_fp4.json"),
        &target,
        &controls,
        pos_ok,
        neg_ok,
        enum_ok,
    )
    .unwrap();
    write_svg(&root.join("figures/jac5_fp4.svg"), &target, &controls).unwrap();
    emit_pdf(
        &root.join("REPORT.pdf"),
        &target,
        &controls,
        pos_ok,
        neg_ok,
        enum_ok,
    );
    eprintln!("wrote receipts/jac5_fp4.json figures/jac5_fp4.svg REPORT.pdf");
}
