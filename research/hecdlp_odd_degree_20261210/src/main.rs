//! Run the frozen F_p 3-torsion census and emit receipt, SVG, and PDF.

#![allow(clippy::too_many_arguments)]

use hecdlp_odd_degree_20261210::*;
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
    arms: &[(Prime3, Prime3)],
    neg_ok: bool,
    pos_ok: bool,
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
        "  \"h_neg_simple_enum\": {},\n  \"h_pos_even_sextic_any\": {},\n",
        neg_ok, pos_ok
    ));
    s.push_str("  \"primes\": [\n");
    for (i, (a, b)) in arms.iter().enumerate() {
        let hold = holdout_key(a)
            .map(|(t, s)| format!("{{\"t\": {t}, \"s\": {s}}}"))
            .unwrap_or_else(|| "null".into());
        let aa = a.eq_hits == b.eq_hits
            && a.any_hits == b.any_hits
            && a.rank2_hits == b.rank2_hits;
        s.push_str(&format!(
            "    {{\"p\": {}, \"target\": {}, \"eq_hits\": {}, \"any_hits\": {}, \"rank2_hits\": {}, \"miss_eq\": {}, \"extra_eq_classes\": {}, \"extra_any_classes\": {}, \"extra_rank2_classes\": {}, \"extra_models\": {}, \"aa_equal\": {}, \"h_3eq\": {}, \"h_any\": {}, \"h_rank2\": {}, \"holdout\": {}}}",
            a.p,
            a.target,
            a.eq_hits.len(),
            a.any_hits.len(),
            a.rank2_hits.len(),
            a.miss_eq.len(),
            a.extra_eq_classes,
            a.extra_any_classes,
            a.extra_rank2_classes,
            a.extra_models,
            aa,
            a.h_3eq(),
            a.h_any(),
            a.h_rank2(),
            hold
        ));
        s.push_str(if i + 1 == arms.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ],\n  \"classes\": [\n");
    let mut first = true;
    for (a, _) in arms {
        for c in &a.classes {
            if !first {
                s.push_str(",\n");
            }
            first = false;
            s.push_str(&format!(
                "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"t1\": {}, \"t2\": {}, \"weil_jac\": {}, \"jac_enum\": {}, \"jac3\": {}, \"rank\": {}, \"e3_a\": {}, \"e3_b\": {}, \"match_lex\": {}, \"match_any\": {}}}",
                a.p,
                c.key.0,
                c.key.1,
                c.t1,
                c.t2,
                c.weil_jac,
                c.jac_enum,
                c.jac3,
                c.rank,
                c.e3_a.map(|x| x.to_string()).unwrap_or_else(|| "null".into()),
                c.e3_b.map(|x| x.to_string()).unwrap_or_else(|| "null".into()),
                c.match_lex,
                c.match_any
            ));
        }
    }
    s.push_str("\n  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, arms: &[(Prime3, Prime3)]) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">F_p 3-torsion on no-Delta=0 split classes</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_odd_degree_20261210 · [pcc:unverified] · tan = target, blue = H-3eq, green = H-rank2</text>\n");
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let ymax = arms.iter().map(|(a, _)| a.target.max(1)).max().unwrap_or(1) as f64;
    let n = arms.len().max(1);
    let group_w = 560.0 / n as f64;
    for (i, (a, _)) in arms.iter().enumerate() {
        let x0 = origin_x + i as f64 * group_w + 12.0;
        let bw = (group_w - 24.0) / 3.0;
        let ht = a.target as f64 / ymax * hmax;
        let he = a.eq_hits.len() as f64 / ymax * hmax;
        let hr = a.rank2_hits.len() as f64 / ymax * hmax;
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#c4a574\"/>\n",
            x0,
            origin_y - ht,
            bw,
            ht
        ));
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#3d6ea8\"/>\n",
            x0 + bw,
            origin_y - he,
            bw,
            he
        ));
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#3d8a5a\"/>\n",
            x0 + 2.0 * bw,
            origin_y - hr,
            bw,
            hr
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"12\">p={}</text>\n",
            x0 + bw,
            origin_y + 18.0,
            a.p
        ));
    }
    s.push_str("<text x=\"80\" y=\"400\" font-family=\"Georgia, serif\" font-size=\"11\">tan = target classes · blue = lex H-3eq · green = F_3-rank ≥ 2</text>\n");
    s.push_str("</svg>\n");
    fs::write(path, s)
}

fn pdf_text(out: &mut String, x: f64, y: f64, size: f64, t: &str) {
    let esc = t.replace('\\', "\\\\").replace('(', "\\(").replace(')', "\\)");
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

fn emit_pdf(path: &Path, arms: &[(Prime3, Prime3)], neg_ok: bool, pos_ok: bool) {
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "F_p 3-torsion on no-Delta=0 split classes",
    );
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_odd_degree_20261210  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-neg simple p=5 enumerates #Jac: {}. H-pos even-sextic H-any at p=11: {}. A mismatch means every F_p-isogeny to a product of those traces has degree divisible by 3. Honda-Tate split still holds.",
            if neg_ok { "yes" } else { "FAILED" },
            if pos_ok { "yes" } else { "FAILED" }
        ),
        92,
    );
    y -= 8.0;
    pdf_text(
        &mut p1,
        48.0,
        y,
        12.0,
        "Target: split odd quintic, no even-sextic (t,s), no Fp Delta=0 quintic",
    );
    y -= 16.0;
    for (a, b) in arms {
        let aa = a.eq_hits == b.eq_hits
            && a.any_hits == b.any_hits
            && a.rank2_hits == b.rank2_hits;
        pdf_text(
            &mut p1,
            56.0,
            y,
            10.0,
            &format!(
                "p={:<2}  target={:<3}  3eq={:<3}  any={:<3}  rank2={:<3}  miss={:<3}  extra_eq={}  AA={}  h_3eq={}",
                a.p,
                a.target,
                a.eq_hits.len(),
                a.any_hits.len(),
                a.rank2_hits.len(),
                a.miss_eq.len(),
                a.extra_eq_classes,
                aa,
                a.h_3eq()
            ),
        );
        y -= 13.0;
    }
    y -= 10.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        "Jac[3](F_p) is enumerated from reduced Mumford divisors. E_i[3] uses lex-first short Weierstrass models of traces t1, t2. No Cosset-Robert image. Genus-3 P2 is a separate lane.",
        92,
    );

    let mut p2 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(&mut p2, 48.0, 760.0, 14.0, "H-3eq misses (arm A)");
    y = 736.0;
    for (a, _) in arms {
        pdf_text(&mut p2, 48.0, y, 11.0, &format!("p = {}", a.p));
        y -= 14.0;
        if a.miss_eq.is_empty() {
            pdf_text(&mut p2, 56.0, y, 9.0, "(none)");
            y -= 12.0;
        }
        for (t, s) in a.miss_eq.iter().take(22) {
            pdf_text(&mut p2, 56.0, y, 9.0, &format!("(t,s)=({t}, {s})"));
            y -= 11.0;
            if y < 48.0 {
                break;
            }
        }
        y -= 8.0;
        if y < 64.0 {
            break;
        }
    }
    write_pdf(path, vec![(612, 792, p1), (612, 792, p2)]);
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

    let mut arms = Vec::new();
    for &p in &WALK_PRIMES {
        eprintln!("odd-degree p={p} arm A...");
        let a = scan_arm(p, false);
        eprintln!(
            "  target={} eq={} any={} rank2={} miss={} extra_eq={}/{} extra_any={} extra_r2={}",
            a.target,
            a.eq_hits.len(),
            a.any_hits.len(),
            a.rank2_hits.len(),
            a.miss_eq.len(),
            a.extra_eq_classes,
            a.extra_models,
            a.extra_any_classes,
            a.extra_rank2_classes
        );
        eprintln!("odd-degree p={p} arm B...");
        let b = scan_arm(p, true);
        if a.eq_hits != b.eq_hits || a.any_hits != b.any_hits || a.rank2_hits != b.rank2_hits {
            eprintln!(
                "  H-AA false at p={p}: armA eq={:?} any={:?} r2={:?} armB eq={:?} any={:?} r2={:?}",
                a.eq_hits, a.any_hits, a.rank2_hits, b.eq_hits, b.any_hits, b.rank2_hits
            );
        }
        arms.push((a, b));
    }

    let neg_ok = h_neg_simple_p5();
    assert!(neg_ok, "H-neg failed");
    let pos_ok = h_pos_even_sextic_p11();
    assert!(pos_ok, "H-pos failed");

    write_json(&root.join("receipts/odd.json"), &arms, neg_ok, pos_ok).unwrap();
    write_svg(&root.join("figures/odd_hits.svg"), &arms).unwrap();
    emit_pdf(&root.join("REPORT.pdf"), &arms, neg_ok, pos_ok);
    eprintln!("wrote receipts/odd.json figures/odd_hits.svg REPORT.pdf");
}
