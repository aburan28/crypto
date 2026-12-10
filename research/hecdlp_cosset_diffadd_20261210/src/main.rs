//! Receipt, SVG, PDF for Riemann (4) DiffAdd.

use hecdlp_cosset_diffadd_20261210::*;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::{Path, PathBuf};

fn arg_out() -> PathBuf {
    let mut out = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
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

fn th_json(t: Option<[u64; 4]>) -> String {
    match t {
        None => "null".into(),
        Some(v) => format!("[{}, {}, {}, {}]", v[0], v[1], v[2], v[3]),
    }
}

fn write_json(path: &Path, targets: &[ModelDiffAdd], controls: &[ModelDiffAdd]) -> std::io::Result<()> {
    let mut rows: Vec<ModelDiffAdd> = targets.iter().chain(controls.iter()).cloned().collect();
    rows.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let (d, dp, lam, lamp, r4) = double_probe();
    let img = example44_alg43_image();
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
        "  \"h_ctrl\": {},\n  \"h_ctrl_double\": {},\n  \"h_ctrl_identities\": {},\n  \"lab_double_matches_paper\": {},\n",
        h_ctrl(),
        h_ctrl_double(),
        h_ctrl_identities(),
        lab_double_matches_paper()
    ));
    let named = named_double_hits_paper();
    let named_s = named
        .iter()
        .map(|v| v.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    s.push_str(&format!(
        "  \"diffadd_double\": {},\n  \"diffadd_double_paper\": {},\n  \"lambda_cubed\": {},\n  \"lambda_cubed_paper\": {},\n  \"riemann4_double\": {},\n  \"riemann4_hits\": {},\n  \"named_double_hits\": [{}],\n  \"alg43_image\": {},\n",
        th_json(d),
        th_json(dp),
        lam.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
        lamp.map(|v| v.to_string()).unwrap_or_else(|| "null".into()),
        th_json(r4),
        riemann4_hits_paper(),
        named_s,
        th_json(img)
    ));
    s.push_str(&format!(
        "  \"h_enum\": {},\n  \"h_pos\": {},\n  \"h_neg\": {},\n  \"h_theta2\": {},\n  \"h_a4\": {},\n  \"h_img_attempted\": true,\n  \"h_img\": {},\n  \"h_desc\": {},\n",
        h_enum(&rows),
        h_pos(targets),
        h_neg(controls),
        h_theta2(targets),
        h_a4(targets),
        h_img(targets),
        h_desc(targets)
    ));
    s.push_str(&format!(
        "  \"missing\": \"{}\",\n  \"example44_image_null\": [38, 46, 71, 8],\n  \"sample_monomial\": {},\n",
        json_escape(missing_step()),
        sample_monomial_paper(EX44_PRIME)
    ));
    s.push_str("  \"models\": [\n");
    for (i, g) in rows.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"role\": \"{}\", \"weil_jac\": {}, \"jac_enum\": {}, \"jac3\": {}, \"rank3\": {}, \"isotropic\": {}, \"theta2\": {}, \"n_split\": {}, \"img_attempted\": {}, \"img_product\": {}, \"img_descended\": {}, \"a4_attempted\": {}, \"a4_ok\": {}, \"missing\": \"{}\"}}",
            g.p,
            g.key.0,
            g.key.1,
            json_escape(g.role),
            g.weil_jac,
            g.jac_enum,
            g.jac3,
            g.rank3,
            g.isotropic,
            g.theta2,
            g.n_split,
            g.img_attempted,
            g.img_product,
            g.img_descended,
            g.a4_attempted,
            g.a4_ok,
            json_escape(g.missing)
        ));
        s.push_str(if i + 1 == rows.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, targets: &[ModelDiffAdd], controls: &[ModelDiffAdd]) -> std::io::Result<()> {
    let mut all: Vec<&ModelDiffAdd> = targets.iter().chain(controls.iter()).collect();
    all.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">Riemann (4) DiffAdd: Example 4.4 then F_p6</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_cosset_diffadd_20261210 · [pcc:unverified] · gold = (3,3) attempted, not a product image</text>\n");
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let n = all.len().max(1);
    let group_w = 560.0 / n as f64;
    for (i, g) in all.iter().enumerate() {
        let x0 = origin_x + i as f64 * group_w + 8.0;
        let bw = group_w - 16.0;
        let attempted = if g.img_attempted { 1.0 } else { 0.35 };
        let h = attempted * hmax;
        let fill = if g.img_product {
            "#3d8a5a"
        } else if g.img_attempted {
            "#c4a035"
        } else {
            "#888888"
        };
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{fill}\"/>\n",
            x0,
            origin_y - h,
            bw,
            h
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
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"9\" fill=\"#555\">att={} prod={}</text>\n",
            x0,
            origin_y + 32.0,
            g.img_attempted,
            g.img_product
        ));
    }
    let ctrl = if h_ctrl() { "H-ctrl true" } else { "H-ctrl false" };
    s.push_str(&format!(
        "<text x=\"80\" y=\"408\" font-family=\"Georgia, serif\" font-size=\"11\">gold = (3,3) attempted · grey = symplectic · {ctrl}</text>\n"
    ));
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

fn emit_pdf(path: &Path, targets: &[ModelDiffAdd], controls: &[ModelDiffAdd]) {
    let mut all: Vec<ModelDiffAdd> = targets.iter().chain(controls.iter()).cloned().collect();
    all.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let (d, _, lam, _, r4) = double_probe();
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "Cosset-Robert Riemann (4) DiffAdd",
    );
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_cosset_diffadd_20261210  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-ctrl (Example 4.4 affine double and image null): {}. H-ctrl-double: {}. DiffAdd double: {:?}. Riemann4 double: {:?}. lambda^3: {:?}. H-ctrl identities: {}. Lab H-o-S matches paper: {}. H-pos: {}. H-neg: {}. H-theta2: {}. H-a4: {}. H-img attempted, product: {}. H-desc: {}. Missing: {}.",
            if h_ctrl() { "yes" } else { "false" },
            if h_ctrl_double() { "yes" } else { "false" },
            d,
            r4,
            lam,
            if h_ctrl_identities() { "yes" } else { "FAILED" },
            if lab_double_matches_paper() { "yes" } else { "false" },
            if h_pos(targets) { "yes" } else { "FAILED" },
            if h_neg(controls) { "yes" } else { "FAILED" },
            if h_theta2(targets) { "yes" } else { "false" },
            if h_a4(targets) { "yes" } else { "false" },
            if h_img(targets) { "yes" } else { "false" },
            if h_desc(targets) { "yes" } else { "false" },
            missing_step()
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
                "p={:<2} ({:>3},{:<3})  {}  jac3={} iso={}  n_split={}  att={} prod={} a4={}",
                g.p,
                g.key.0,
                g.key.1,
                g.role,
                g.jac3,
                g.isotropic,
                g.n_split,
                g.img_attempted,
                g.img_product,
                g.a4_ok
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
        "Named models keep 15 F_p6 Richelot splittings and an F_p-rational isotropic kernel of order 9. Honda-Tate split still holds. Genus-3 P2 is a separate lane. Not a HECDLP solver.",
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

    assert!(h_ctrl_identities(), "H-ctrl identities failed");
    assert!(!lab_double_matches_paper(), "lab double unexpectedly matched");

    let (d, dp, lam, lamp, r4) = double_probe();
    eprintln!(
        "diffadd double={:?} paper={:?} lam={:?} lam_paper={:?} riemann4={:?} r4_hits={} named_hits={:?} h_ctrl_double={} h_ctrl={}",
        d,
        dp,
        lam,
        lamp,
        r4,
        riemann4_hits_paper(),
        named_double_hits_paper(),
        h_ctrl_double(),
        h_ctrl()
    );
    if let Some(img) = example44_alg43_image() {
        eprintln!("alg43 image={img:?}");
    }

    eprintln!("cosset diffadd scan...");
    let (targets, controls) = scan_all();
    for g in targets.iter().chain(controls.iter()) {
        eprintln!(
            "  p={} ({},{}) {} jac3={} iso={} n_split={} att={} prod={} a4={} missing={}",
            g.p,
            g.key.0,
            g.key.1,
            g.role,
            g.jac3,
            g.isotropic,
            g.n_split,
            g.img_attempted,
            g.img_product,
            g.a4_attempted,
            g.missing
        );
    }

    let mut all = targets.clone();
    all.extend(controls.iter().cloned());
    assert!(h_enum(&all), "H-enum failed");
    assert!(h_pos(&targets), "H-pos failed");
    assert!(h_neg(&controls), "H-neg failed");
    assert!(h_theta2(&targets), "H-theta2 failed");
    assert!(!h_img(&targets), "H-img unexpectedly true");
    assert!(!h_desc(&targets), "H-desc unexpectedly true");
    if h_ctrl() {
        assert!(!h_a4(&targets), "H-a4 unexpectedly true without A.4");
    }

    write_json(&root.join("receipts/cosset_diffadd.json"), &targets, &controls).unwrap();
    write_svg(
        &root.join("figures/cosset_diffadd.svg"),
        &targets,
        &controls,
    )
    .unwrap();
    emit_pdf(&root.join("REPORT.pdf"), &targets, &controls);
    let _ = std::process::Command::new("convert")
        .args([
            "-density",
            "150",
            root.join("figures/cosset_diffadd.svg").to_str().unwrap(),
            root.join("figures/cosset_diffadd.png").to_str().unwrap(),
        ])
        .status();
    eprintln!("wrote receipts/cosset_diffadd.json figures/cosset_diffadd.svg REPORT.pdf");
}
