//! Run the frozen Richelot walk and emit receipt, SVG, and PDF.

use hecdlp_bad_isogeny_class_20261209::{nonsquare, squares_table};
use hecdlp_richelot_split_walk_20261209::*;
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

fn hit_tag(h: &WalkHit) -> &'static str {
    match h {
        WalkHit::SplitKernel { .. } => "split_kernel",
        WalkHit::Miss { .. } => "miss",
    }
}

fn write_json(path: &Path, walks: &[PrimeWalk], neg_miss: bool, pos_hits: u64) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str("{\n");
    s.push_str(&format!(
        "  \"study\": \"{}\",\n  \"protocol\": \"v1\",\n  \"pcc\": \"unverified\",\n",
        json_escape(STUDY)
    ));
    s.push_str(&format!(
        "  \"master_seed_hex\": \"{}\",\n  \"max_depth\": {},\n  \"max_nodes\": {},\n",
        MASTER_SEED_HEX, MAX_DEPTH, MAX_NODES
    ));
    s.push_str(&format!(
        "  \"h_neg_simple_miss\": {},\n  \"h_pos_even_sextic_delta0\": {},\n",
        neg_miss, pos_hits
    ));
    s.push_str("  \"primes\": [\n");
    for (i, w) in walks.iter().enumerate() {
        let hold = holdout_key(w)
            .map(|(t, s)| format!("{{\"t\": {t}, \"s\": {s}}}"))
            .unwrap_or_else(|| "null".into());
        s.push_str(&format!(
            "    {{\"p\": {}, \"split_classes\": {}, \"even_keys\": {}, \"no_witness\": {}, \"hits_a\": {}, \"hits_b\": {}, \"aa_disagree\": {}, \"l_mismatches\": {}, \"e_mismatches\": {}, \"delta0_classes\": {}, \"delta0_models\": {}, \"holdout\": {}}}",
            w.p, w.split_classes, w.even_keys, w.no_witness, w.hits_a, w.hits_b, w.aa_disagree, w.l_mismatches, w.e_mismatches, w.delta0_classes, w.delta0_models, hold
        ));
        s.push_str(if i + 1 == walks.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ],\n  \"walks\": [\n");
    let mut first = true;
    for w in walks {
        for (a, b) in &w.reports {
            if !first {
                s.push_str(",\n");
            }
            first = false;
            s.push_str(&format!(
                "    {{\"p\": {}, \"t\": {}, \"s\": {}, \"armA\": \"{}\", \"armB\": \"{}\", \"nodes_a\": {}, \"nodes_b\": {}, \"splittings_a\": {}, \"splittings_b\": {}}}",
                a.p, a.t, a.s, hit_tag(&a.hit), hit_tag(&b.hit), a.nodes, b.nodes, a.start_splittings, b.start_splittings
            ));
        }
    }
    s.push_str("\n  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, walks: &[PrimeWalk]) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" width="720" height="420" viewBox="0 0 720 420">"#);
    s.push('\n');
    s.push_str("<rect width=\"720\" height=\"420\" fill=\"#fbfaf7\"/>\n");
    s.push_str("<text x=\"36\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"16\">Richelot walk: no-witness split classes hitting Δ=0</text>\n");
    s.push_str("<text x=\"36\" y=\"56\" font-family=\"Georgia, serif\" font-size=\"11\">hecdlp_richelot_split_walk_20261209 · [pcc:unverified] · arm A = lex-first, arm B = lex-last</text>\n");
    let n = walks.len().max(1);
    let bar_w = 80.0;
    let gap = 90.0;
    let origin_x = 80.0;
    let origin_y = 360.0;
    let hmax = 240.0;
    let ymax = walks
        .iter()
        .map(|w| w.no_witness.max(1))
        .max()
        .unwrap_or(1) as f64;
    s.push_str(&format!(
        "<line x1=\"{origin_x}\" y1=\"{origin_y}\" x2=\"680\" y2=\"{origin_y}\" stroke=\"#333\"/>\n"
    ));
    s.push_str(&format!(
        "<line x1=\"{origin_x}\" y1=\"{origin_y}\" x2=\"{origin_x}\" y2=\"100\" stroke=\"#333\"/>\n"
    ));
    for (i, w) in walks.iter().enumerate() {
        let x = origin_x + 40.0 + i as f64 * gap;
        let h_all = (w.no_witness as f64 / ymax) * hmax;
        let h_a = (w.hits_a as f64 / ymax) * hmax;
        s.push_str(&format!(
            "<rect x=\"{x}\" y=\"{}\" width=\"{bar_w}\" height=\"{h_all}\" fill=\"#d9cbb3\"/>\n",
            origin_y - h_all
        ));
        s.push_str(&format!(
            "<rect x=\"{x}\" y=\"{}\" width=\"{bar_w}\" height=\"{h_a}\" fill=\"#3b6d8c\"/>\n",
            origin_y - h_a
        ));
        s.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-size=\"11\" font-family=\"Georgia, serif\">p={}</text>\n",
            x + bar_w / 2.0,
            origin_y + 18.0,
            w.p
        ));
        s.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-size=\"10\" font-family=\"Georgia, serif\">{}/{}</text>\n",
            x + bar_w / 2.0,
            origin_y - h_all - 6.0,
            w.hits_a,
            w.no_witness
        ));
        let _ = n;
    }
    s.push_str("<rect x=\"480\" y=\"80\" width=\"14\" height=\"14\" fill=\"#d9cbb3\"/><text x=\"500\" y=\"91\" font-size=\"11\" font-family=\"Georgia, serif\">no-witness classes</text>\n");
    s.push_str("<rect x=\"480\" y=\"102\" width=\"14\" height=\"14\" fill=\"#3b6d8c\"/><text x=\"500\" y=\"113\" font-size=\"11\" font-family=\"Georgia, serif\">arm A hits Δ=0</text>\n");
    s.push_str("</svg>\n");
    fs::write(path, s)
}

fn pdf_text(out: &mut String, x: f64, y: f64, size: f64, t: &str) {
    let esc = t.replace('\\', "\\\\").replace('(', "\\(").replace(')', "\\)");
    writeln!(out, "BT /F1 {size:.1} Tf {x:.1} {y:.1} Td ({esc}) Tj ET").unwrap();
}

fn pdf_wrapped(out: &mut String, x: f64, y: &mut f64, size: f64, lead: f64, t: &str, width: usize) {
    let mut line = String::new();
    for w in t.split_whitespace() {
        if line.len() + w.len() + 1 > width {
            pdf_text(out, x, *y, size, &line);
            *y -= lead;
            line.clear();
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(w);
    }
    if !line.is_empty() {
        pdf_text(out, x, *y, size, &line);
        *y -= lead;
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_pdf(
    path: &Path,
    walks: &[PrimeWalk],
    neg_miss: bool,
    pos_hits: u64,
    pos_tried: u64,
) {
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(
        &mut p1,
        48.0,
        760.0,
        16.0,
        "Richelot walk inside split genus-2 classes",
    );
    pdf_text(
        &mut p1,
        48.0,
        742.0,
        10.0,
        "hecdlp_richelot_split_walk_20261209  |  protocol v1  |  [pcc:unverified]",
    );
    let mut y = 718.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        "Split vs simple is a Honda-Tate invariant. This walk stays inside classes the census already marked split and asks whether an Fp-rational Richelot (2,2) chain reaches a Delta=0 kernel, which exhibits Jac ~ E1 x E2.",
        92,
    );
    y -= 8.0;
    pdf_text(&mut p1, 48.0, y, 12.0, "Controls");
    y -= 16.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        &format!(
            "H-neg simple class at p=5 never hit Delta=0: {}. H-pos even-sextic Delta=0 at p=11: {} of {} scanned. H-L and H-E mismatches are listed per prime.",
            if neg_miss { "yes" } else { "FAILED" },
            pos_hits,
            pos_tried
        ),
        92,
    );
    y -= 10.0;
    pdf_text(&mut p1, 48.0, y, 12.0, "No-witness classes, frozen bound depth=8 nodes=4000");
    y -= 16.0;
    for w in walks {
        pdf_text(
            &mut p1,
            56.0,
            y,
            10.0,
            &format!(
                "p={:<2}  no_witness={:<3}  hitA={:<3}  hitB={:<3}  AA_dis={}  Lmis={}  Emis={}  d0cls={}",
                w.p, w.no_witness, w.hits_a, w.hits_b, w.aa_disagree, w.l_mismatches, w.e_mismatches, w.delta0_classes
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
        "A miss is a bounded statement: the Fp-rational Richelot graph did not exhibit the product. Honda-Tate split still holds. Genus-3 P2 is a separate lane. Smith square conditions stay non-invariants.",
        92,
    );

    let mut p2 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(&mut p2, 48.0, 760.0, 14.0, "Per-class hit/miss (arm A)");
    y = 736.0;
    for w in walks {
        pdf_text(
            &mut p2,
            48.0,
            y,
            11.0,
            &format!("p = {}", w.p),
        );
        y -= 14.0;
        for (a, _) in w.reports.iter().take(18) {
            let tag = match &a.hit {
                WalkHit::SplitKernel { depth, traces, .. } => {
                    format!("HIT depth={depth} traces={traces:?}")
                }
                WalkHit::Miss { reason, nodes, .. } => format!("MISS {reason} nodes={nodes}"),
            };
            pdf_text(
                &mut p2,
                56.0,
                y,
                9.0,
                &format!("(t,s)=({}, {})  {tag}", a.t, a.s),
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

    let p5 = 5u64;
    let is_sq = squares_table(p5);
    let nu = nonsquare(p5, &is_sq);
    let (_, fneg) = simple_first_model(p5).expect("simple quintic");
    let rneg = walk_from(p5, &fneg, &is_sq, nu, MAX_DEPTH, MAX_NODES);
    let neg_miss = matches!(rneg.hit, WalkHit::Miss { .. });
    assert!(neg_miss, "H-neg failed");
    assert_eq!(rneg.l_mismatches, 0, "H-L failed on the simple control");

    let (pos_tried, pos_hits) = even_sextic_delta0_count(11, 80);
    assert!(pos_hits > 0, "H-pos failed");

    let mut walks = Vec::new();
    for &p in &WALK_PRIMES {
        eprintln!("walk p={p}...");
        let w = walk_prime(p);
        eprintln!(
            "  no_witness={} hitA={} hitB={} AAdis={} Lmis={} Emis={} d0cls={} d0mod={}",
            w.no_witness, w.hits_a, w.hits_b, w.aa_disagree, w.l_mismatches, w.e_mismatches, w.delta0_classes, w.delta0_models
        );
        assert_eq!(w.l_mismatches, 0, "H-L failed at p={p}");
        walks.push(w);
    }

    write_json(
        &root.join("receipts/walk.json"),
        &walks,
        neg_miss,
        pos_hits,
    )
    .unwrap();
    write_svg(&root.join("figures/walk_hits.svg"), &walks).unwrap();
    emit_pdf(
        &root.join("REPORT.pdf"),
        &walks,
        neg_miss,
        pos_hits,
        pos_tried,
    );
    eprintln!("wrote receipts/walk.json figures/walk_hits.svg REPORT.pdf");
}
