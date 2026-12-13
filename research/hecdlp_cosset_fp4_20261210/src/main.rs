//! Receipt, SVG, PDF for Thomae fourth roots in F_p4 of a Rosenhain model.

use hecdlp_cosset_fp4_20261210::*;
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

fn write_json(path: &Path, targets: &[ModelFp4], controls: &[ModelFp4]) -> std::io::Result<()> {
    let mut rows: Vec<ModelFp4> = targets.iter().chain(controls.iter()).cloned().collect();
    rows.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let c = thomae_cached();
    let p_hit = c
        .p_hit
        .as_ref()
        .map(|h| format!("\"{}\"", json_escape(h)))
        .unwrap_or_else(|| "null".into());
    let d_hit = c
        .double_hit
        .as_ref()
        .map(|h| format!("\"{}\"", json_escape(h)))
        .unwrap_or_else(|| "null".into());
    let v_hit = c
        .variant_hit
        .map(|v| v.to_string())
        .unwrap_or_else(|| "null".into());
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
        "  \"h_ctrl\": {},\n  \"h_ctrl_double\": {},\n  \"h_ctrl_identities\": {},\n  \"h_ylm\": {},\n  \"h_thomae\": {},\n  \"h_fp4\": {},\n  \"h_rosenhain\": {},\n  \"lab_double_matches_paper\": {},\n  \"h_magma\": {},\n",
        h_ctrl(),
        h_ctrl_double(),
        h_ctrl_identities(),
        h_ylm(),
        h_thomae(),
        h_fp4(),
        h_rosenhain(),
        lab_double_matches_paper(),
        h_magma()
    ));
    s.push_str(&format!(
        "  \"n_roots_fp2\": {},\n  \"n_roots_fp\": {},\n  \"points_ok\": {},\n  \"n_models\": {},\n  \"n_numberings\": {},\n  \"n_twist_fail\": {},\n  \"n_qr\": {},\n  \"n_fp4\": {},\n  \"n_need_fp8\": {},\n  \"n_rosenhain\": {},\n  \"n_null_hits\": {},\n  \"n_p_hits\": {},\n  \"n_double_hits\": {},\n  \"variant_hit\": {v_hit},\n  \"p_hit\": {p_hit},\n  \"double_hit\": {d_hit},\n  \"alg43_image\": null,\n",
        c.n_roots_fp2,
        c.n_roots_fp,
        c.points_ok,
        c.n_models,
        c.n_numberings,
        c.n_twist_fail,
        c.n_qr,
        c.n_fp4,
        c.n_need_fp8,
        c.n_rosenhain,
        c.n_null_hits,
        c.n_p_hits,
        c.n_double_hits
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
            "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"role\": \"{}\", \"weil_jac\": {}, \"jac_enum\": {}, \"jac3\": {}, \"rank3\": {}, \"isotropic\": {}, \"theta2\": {}, \"n_split\": {}, \"img_attempted\": {}, \"img_product\": {}, \"img_descended\": {}, \"a4_attempted\": {}, \"a4_ok\": {}, \"ylm_ok\": {}, \"missing\": \"{}\"}}",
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
            g.ylm_ok,
            json_escape(g.missing)
        ));
        if i + 1 != rows.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, targets: &[ModelFp4], controls: &[ModelFp4]) -> std::io::Result<()> {
    let mut rows: Vec<&ModelFp4> = targets.iter().chain(controls.iter()).collect();
    rows.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let c = thomae_cached();
    let w = 720;
    let h = 280;
    let mut s = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"
    );
    s.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#0f172a\"/>\n");
    s.push_str("<text x=\"24\" y=\"28\" fill=\"#e2e8f0\" font-size=\"16\" font-family=\"sans-serif\">Cosset-Robert Thomae F_p4 fourth roots</text>\n");
    s.push_str(&format!(
        "<text x=\"24\" y=\"50\" fill=\"#94a3b8\" font-size=\"11\" font-family=\"sans-serif\">H-fp4 {}  need_fp8={}  H-rosenhain {}  H-thomae {}  P-hits {}  H-magma {}  [pcc:unverified]</text>\n",
        if h_fp4() { "true" } else { "false" },
        c.n_need_fp8,
        if c.n_rosenhain > 0 { "true" } else { "false" },
        if c.n_null_hits > 0 { "true" } else { "false" },
        c.n_p_hits,
        if h_magma() { "true" } else { "false" }
    ));
    for (i, g) in rows.iter().enumerate() {
        let y = 80 + i * 32;
        let fill = if g.isotropic { "#1d4ed8" } else { "#334155" };
        s.push_str(&format!(
            "<rect x=\"24\" y=\"{y}\" width=\"672\" height=\"28\" rx=\"4\" fill=\"{fill}\"/>\n"
        ));
        s.push_str(&format!(
            "<text x=\"36\" y=\"{}\" fill=\"#e2e8f0\" font-size=\"12\" font-family=\"sans-serif\">p={} ({},{}) {}  jac3={} iso={} n_split={} att={} prod={}</text>\n",
            y + 18,
            g.p,
            g.key.0,
            g.key.1,
            g.role,
            g.jac3,
            g.isotropic,
            g.n_split,
            g.img_attempted,
            g.img_product
        ));
    }
    s.push_str("</svg>\n");
    fs::write(path, s)
}

fn pdf_text(out: &mut String, x: f64, y: f64, size: f64, t: &str) {
    let esc = t.replace('\\', "\\\\").replace('(', "\\(").replace(')', "\\)");
    writeln!(out, "BT /F1 {size} Tf {x} {y} Td ({esc}) Tj ET").unwrap();
}

fn pdf_wrapped(out: &mut String, x: f64, y: &mut f64, size: f64, leading: f64, text: &str, width: usize) {
    let mut line = String::new();
    for w in text.split_whitespace() {
        let next = if line.is_empty() {
            w.to_string()
        } else {
            format!("{line} {w}")
        };
        if next.len() > width {
            pdf_text(out, x, *y, size, &line);
            *y -= leading;
            line = w.to_string();
        } else {
            line = next;
        }
    }
    if !line.is_empty() {
        pdf_text(out, x, *y, size, &line);
        *y -= leading;
    }
}

fn emit_pdf(path: &Path, targets: &[ModelFp4], controls: &[ModelFp4]) {
    let mut all: Vec<ModelFp4> = targets.iter().chain(controls.iter()).cloned().collect();
    all.sort_by_key(|g| (g.p, g.key.0, g.key.1));
    let c = thomae_cached();
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(&mut p1, 48.0, 760.0, 16.0, "Cosset-Robert Thomae F_p4 fourth roots");
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_cosset_fp4_20261210  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-ylm: {}. H-rosenhain: {} (n={}). H-thomae: {} (n_null={}). QR={}, n_fp4={}, need_fp8={}. P-hits: {}. 2P-hits: {}. H-ctrl: {}. H-magma: {}. H-pos: {}. H-neg: {}. H-theta2: {}. H-a4: {}. H-img attempted, product: {}. Missing: {}.",
            if c.ylm_ok { "yes" } else { "false" },
            if c.n_rosenhain > 0 { "yes" } else { "false" },
            c.n_rosenhain,
            if c.n_null_hits > 0 { "yes" } else { "false" },
            c.n_null_hits,
            c.n_qr,
            c.n_fp4,
            c.n_need_fp8,
            c.n_p_hits,
            c.n_double_hits,
            if h_ctrl() { "yes" } else { "false" },
            if h_magma() { "yes" } else { "false" },
            if h_pos(targets) { "yes" } else { "FAILED" },
            if h_neg(controls) { "yes" } else { "FAILED" },
            if h_theta2(targets) { "yes" } else { "false" },
            if h_a4(targets) { "yes" } else { "false" },
            if h_img(targets) { "yes" } else { "false" },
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
    assert!(!h_magma(), "Magma unexpectedly present");

    let c = thomae_cached();
    eprintln!(
        "Thomae-Fp4 ylm={} roots_fp2={} roots_fp={} points={} numberings={} twist_fail={} qr={} n_fp4={} need_fp8={} rosenhain={} null_hits={} P-hits={} 2P-hits={} h_ctrl_double={} h_ctrl={} h_magma={}",
        c.ylm_ok,
        c.n_roots_fp2,
        c.n_roots_fp,
        c.points_ok,
        c.n_numberings,
        c.n_twist_fail,
        c.n_qr,
        c.n_fp4,
        c.n_need_fp8,
        c.n_rosenhain,
        c.n_null_hits,
        c.n_p_hits,
        c.n_double_hits,
        h_ctrl_double(),
        h_ctrl(),
        h_magma()
    );
    if let Some(h) = &c.p_hit {
        eprintln!("  p_hit={h}");
    }
    if let Some(h) = &c.double_hit {
        eprintln!("  double_hit={h}");
    }
    eprintln!("  missing={}", c.missing);

    eprintln!("cosset Thomae F_p4 scan...");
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
        assert!(!h_a4(&targets), "H-a4 unexpectedly true without F_p6 A.4");
    }

    write_json(&root.join("receipts/cosset_fp4.json"), &targets, &controls).unwrap();
    write_svg(&root.join("figures/cosset_fp4.svg"), &targets, &controls).unwrap();
    emit_pdf(&root.join("REPORT.pdf"), &targets, &controls);
    let _ = std::process::Command::new("convert")
        .args([
            "-density",
            "150",
            root.join("figures/cosset_fp4.svg").to_str().unwrap(),
            root.join("figures/cosset_fp4.png").to_str().unwrap(),
        ])
        .status();
    eprintln!("wrote receipts/cosset_fp4.json figures/cosset_fp4.svg REPORT.pdf");
}
