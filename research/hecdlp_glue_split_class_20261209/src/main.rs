//! Run the frozen HLP glue census and emit receipt, SVG, and PDF.

#![allow(clippy::too_many_arguments)]

use hecdlp_glue_split_class_20261209::*;
use hecdlp_richelot_split_walk_20261209::simple_first_model;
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
    arms: &[(GluePrime, GluePrime)],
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
        "  \"h_neg_simple_unhit\": {},\n  \"h_pos_even_sextic_hit\": {},\n",
        neg_ok, pos_ok
    ));
    s.push_str("  \"primes\": [\n");
    for (i, (a, b)) in arms.iter().enumerate() {
        let hold = holdout_key(a)
            .map(|(t, s)| format!("{{\"t\": {t}, \"s\": {s}}}"))
            .unwrap_or_else(|| "null".into());
        s.push_str(&format!(
            "    {{\"p\": {}, \"triples\": {}, \"tried\": {}, \"degenerate\": {}, \"not_squarefree\": {}, \"newton_fail\": {}, \"accepted\": {}, \"unique_models\": {}, \"h_l_mismatches\": {}, \"hit_keys\": {}, \"even_keys\": {}, \"split_quintic_keys\": {}, \"delta0_keys\": {}, \"no_d0_no_even\": {}, \"glue_hits_target\": {}, \"glue_miss_target\": {}, \"glue_hits_even\": {}, \"even_form\": {}, \"aa_equal\": {}, \"h_glue\": {}, \"holdout\": {}}}",
            a.p,
            a.triples,
            a.tried,
            a.degenerate,
            a.not_squarefree,
            a.newton_fail,
            a.accepted,
            a.unique_models,
            a.h_l_mismatches,
            a.hit_keys.len(),
            a.even_keys.len(),
            a.split_quintic_keys.len(),
            a.delta0_keys.len(),
            a.no_d0_no_even.len(),
            a.glue_hits_target.len(),
            a.glue_miss_target.len(),
            a.glue_hits_even,
            a.even_form,
            a.hit_keys == b.hit_keys,
            a.h_glue(),
            hold
        ));
        s.push_str(if i + 1 == arms.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ],\n  \"misses\": [\n");
    let mut first = true;
    for (a, _) in arms {
        for (t, ss) in &a.glue_miss_target {
            if !first {
                s.push_str(",\n");
            }
            first = false;
            s.push_str(&format!(
                "    {{\"p\": {}, \"t\": {}, \"s\": {}}}",
                a.p, t, ss
            ));
        }
    }
    s.push_str("\n  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, arms: &[(GluePrime, GluePrime)]) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">HLP glue into no-Delta=0 split classes</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_glue_split_class_20261209 · [pcc:unverified] · tan = target classes, blue = glue hits</text>\n");
    let n = arms.len().max(1);
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let ymax = arms
        .iter()
        .map(|(a, _)| a.no_d0_no_even.len().max(1))
        .max()
        .unwrap_or(1) as f64;
    s.push_str(&format!(
        "<line x1=\"{origin_x}\" y1=\"{origin_y}\" x2=\"680\" y2=\"{origin_y}\" stroke=\"#333\"/>\n"
    ));
    s.push_str(&format!(
        "<line x1=\"{origin_x}\" y1=\"{origin_y}\" x2=\"{origin_x}\" y2=\"100\" stroke=\"#333\"/>\n"
    ));
    for (i, (a, _)) in arms.iter().enumerate() {
        let x = origin_x + 40.0 + (i as f64) * (560.0 / n as f64);
        let t = a.no_d0_no_even.len() as f64;
        let h = a.glue_hits_target.len() as f64;
        let ht = (t / ymax) * hmax;
        let hh = (h / ymax) * hmax;
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"28\" height=\"{:.1}\" fill=\"#c4a574\"/>\n",
            x,
            origin_y - ht,
            ht
        ));
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"28\" height=\"{:.1}\" fill=\"#3d6ea8\"/>\n",
            x + 32.0,
            origin_y - hh,
            hh
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"11\">p={}</text>\n",
            x + 8.0,
            origin_y + 18.0,
            a.p
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"Georgia, serif\" font-size=\"10\">{}/{}</text>\n",
            x + 4.0,
            origin_y - ht - 6.0,
            a.glue_hits_target.len(),
            a.no_d0_no_even.len()
        ));
    }
    s.push_str("<rect x=\"480\" y=\"72\" width=\"14\" height=\"14\" fill=\"#c4a574\"/>\n");
    s.push_str("<text x=\"500\" y=\"84\" font-family=\"Georgia, serif\" font-size=\"11\">no-Δ=0 no-even classes</text>\n");
    s.push_str("<rect x=\"480\" y=\"94\" width=\"14\" height=\"14\" fill=\"#3d6ea8\"/>\n");
    s.push_str("<text x=\"500\" y=\"106\" font-family=\"Georgia, serif\" font-size=\"11\">glue hits on those classes</text>\n");
    s.push_str("</svg>\n");
    fs::write(path, s)
}

fn pdf_text(out: &mut String, x: f64, y: f64, size: f64, text: &str) {
    let esc = text.replace('\\', "\\\\").replace('(', "\\(").replace(')', "\\)");
    writeln!(out, "BT /F1 {size} Tf {x:.1} {y:.1} Td ({esc}) Tj ET").unwrap();
}

fn pdf_wrapped(out: &mut String, x: f64, y: &mut f64, size: f64, leading: f64, text: &str, width: usize) {
    let mut line = String::new();
    for word in text.split_whitespace() {
        if line.len() + word.len() + 1 > width && !line.is_empty() {
            pdf_text(out, x, *y, size, &line);
            *y -= leading;
            line.clear();
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if !line.is_empty() {
        pdf_text(out, x, *y, size, &line);
        *y -= leading;
    }
}

fn emit_pdf(path: &Path, arms: &[(GluePrime, GluePrime)], neg_ok: bool, pos_ok: bool) {
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "HLP glue into no-Delta=0 split classes",
    );
    pdf_text(
        &mut p1,
        48.0,
        740.0,
        10.0,
        "hecdlp_glue_split_class_20261209  [pcc:unverified]  toy primes only",
    );
    let mut y = 710.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-neg simple class at p=5 unhit: {}. H-pos even-sextic (t,s) hit at p=11: {}. H-L mismatches listed per prime. A miss is a 2-torsion restriction, not a claim the class is simple.",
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
        "Target classes: split odd quintic, no even-sextic (t,s), no Delta=0 quintic",
    );
    y -= 16.0;
    for (a, b) in arms {
        pdf_text(
            &mut p1,
            56.0,
            y,
            10.0,
            &format!(
                "p={:<2}  target={:<3}  hit={:<3}  miss={:<3}  even_hit={:<3}  Lmis={}  AA={}  h_glue={}",
                a.p,
                a.no_d0_no_even.len(),
                a.glue_hits_target.len(),
                a.glue_miss_target.len(),
                a.glue_hits_even,
                a.h_l_mismatches,
                a.hit_keys == b.hit_keys,
                a.h_glue()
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
        "Glue uses Howe-Leprevost-Poonen on elliptic curves with full Fp-rational 2-torsion. Honda-Tate split still holds on a miss. Genus-3 P2 is a separate lane. Smith square conditions stay non-invariants.",
        92,
    );

    let mut p2 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(&mut p2, 48.0, 760.0, 14.0, "Missed target classes (arm A)");
    y = 736.0;
    for (a, _) in arms {
        pdf_text(&mut p2, 48.0, y, 11.0, &format!("p = {}", a.p));
        y -= 14.0;
        if a.glue_miss_target.is_empty() {
            pdf_text(&mut p2, 56.0, y, 9.0, "(none)");
            y -= 12.0;
        }
        for (t, s) in a.glue_miss_target.iter().take(22) {
            pdf_text(
                &mut p2,
                56.0,
                y,
                9.0,
                &format!("(t,s)=({t}, {s})"),
            );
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
    let mut pos_ok = false;
    for &p in &GLUE_PRIMES {
        eprintln!("glue p={p} arm A...");
        let a = glue_arm(p, false);
        eprintln!(
            "  target={} hit={} miss={} even_hit={} Lmis={} unique={}",
            a.no_d0_no_even.len(),
            a.glue_hits_target.len(),
            a.glue_miss_target.len(),
            a.glue_hits_even,
            a.h_l_mismatches,
            a.unique_models
        );
        assert_eq!(a.h_l_mismatches, 0, "H-L failed at p={p}");
        eprintln!("glue p={p} arm B...");
        let b = glue_arm(p, true);
        assert_eq!(a.hit_keys, b.hit_keys, "H-AA failed at p={p}");
        if p == 11 && a.glue_hits_even > 0 {
            pos_ok = true;
        }
        arms.push((a, b));
    }

    let (wneg, _) = simple_first_model(5).expect("simple");
    let neg_ok = !arms[0].0.hit_keys.contains(&(wneg.t, wneg.s));
    assert!(neg_ok, "H-neg failed");
    if !pos_ok {
        eprintln!("H-pos: no glue at p=11 landed on an even-sextic (t,s) [recorded, not a stop]");
    }

    write_json(&root.join("receipts/glue.json"), &arms, neg_ok, pos_ok).unwrap();
    write_svg(&root.join("figures/glue_hits.svg"), &arms).unwrap();
    emit_pdf(&root.join("REPORT.pdf"), &arms, neg_ok, pos_ok);
    eprintln!("wrote receipts/glue.json figures/glue_hits.svg REPORT.pdf");
}
