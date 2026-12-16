//! Run the frozen census and emit receipt, SVG, and a two-page PDF.

use hecdlp_bad_isogeny_class_20261209::*;
use std::collections::BTreeSet;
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

struct SampleRow {
    p: u64,
    a_split: u64,
    a_acc: u64,
    b_split: u64,
    b_acc: u64,
    gap: f64,
}

fn write_census_json(
    path: &Path,
    even: &[PrimeCensus],
    quint: &[PrimeCensus],
    samples: &[SampleRow],
    hold: &PrimeCensus,
    intersect: &[(u64, usize, usize, usize)],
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
    s.push_str("  \"even_sextic\": [\n");
    for (i, c) in even.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"tried\": {}, \"singular\": {}, \"newton_fail\": {}, \"accepted\": {}, \"split_models\": {}, \"simple_models\": {}, \"h1_mismatches\": {}, \"classes\": {}, \"split_classes\": {}, \"mixed_classes\": {}}}",
            c.p, c.tried, c.singular, c.newton_fail, c.accepted, c.split_models, c.simple_models, c.h1_mismatches, c.classes.len(), c.split_classes(), c.mixed_classes()
        ));
        s.push_str(if i + 1 == even.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ],\n  \"quintic_exhaustive\": [\n");
    for (i, c) in quint.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"tried\": {}, \"singular\": {}, \"newton_fail\": {}, \"accepted\": {}, \"split_models\": {}, \"simple_models\": {}, \"alg_models\": {}, \"classes\": {}, \"split_classes\": {}, \"simple_classes\": {}, \"mixed_classes\": {}, \"split_rate\": {:.6}}}",
            c.p, c.tried, c.singular, c.newton_fail, c.accepted, c.split_models, c.simple_models, c.alg_models, c.classes.len(), c.split_classes(), c.simple_classes(), c.mixed_classes(), c.split_rate()
        ));
        s.push_str(if i + 1 == quint.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ],\n  \"quintic_sampled\": [\n");
    for (i, r) in samples.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"armA_split\": {}, \"armA_accepted\": {}, \"armB_split\": {}, \"armB_accepted\": {}, \"rate_gap\": {:.6}}}",
            r.p, r.a_split, r.a_acc, r.b_split, r.b_acc, r.gap
        ));
        s.push_str(if i + 1 == samples.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ],\n");
    s.push_str(&format!(
        "  \"holdout_p31\": {{\"accepted\": {}, \"split_models\": {}, \"simple_models\": {}, \"mixed_classes\": {}}},\n",
        hold.accepted, hold.split_models, hold.simple_models, hold.mixed_classes()
    ));
    s.push_str("  \"intersection\": [\n");
    for (i, (p, q_split, e_split, both)) in intersect.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"p\": {}, \"quintic_split_classes\": {}, \"even_sextic_split_classes\": {}, \"shared_ts\": {}}}",
            p, q_split, e_split, both
        ));
        s.push_str(if i + 1 == intersect.len() { "\n" } else { ",\n" });
    }
    s.push_str("  ]\n}\n");
    fs::write(path, s)
}

fn write_svg(path: &Path, quint: &[PrimeCensus], samples: &[SampleRow]) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"920\" height=\"520\" viewBox=\"0 0 920 520\">\n");
    s.push_str("<rect width=\"920\" height=\"520\" fill=\"#fbfaf6\"/>\n");
    s.push_str("<text x=\"32\" y=\"36\" font-family=\"Georgia, serif\" font-size=\"18\" fill=\"#172637\">Genus-2 split isogeny classes (toy primes)</text>\n");
    s.push_str("<text x=\"32\" y=\"58\" font-family=\"Georgia, serif\" font-size=\"12\" fill=\"#4a5568\">Fraction of odd-quintic models whose Weil polynomial splits as E1 x E2. [pcc:unverified]</text>\n");
    let origin_x = 70.0;
    let origin_y = 430.0;
    let width = 800.0;
    let height = 320.0;
    let _ = writeln!(
        s,
        "<line x1=\"{origin_x}\" y1=\"{origin_y}\" x2=\"{}\" y2=\"{origin_y}\" stroke=\"#172637\" stroke-width=\"1.5\"/>",
        origin_x + width
    );
    let _ = writeln!(
        s,
        "<line x1=\"{origin_x}\" y1=\"{origin_y}\" x2=\"{origin_x}\" y2=\"{}\" stroke=\"#172637\" stroke-width=\"1.5\"/>",
        origin_y - height
    );
    for k in 0..=5 {
        let y = origin_y - height * (k as f64) / 5.0;
        let lab = format!("{:.0}%", k as f64 * 20.0);
        let _ = writeln!(
            s,
            "<line x1=\"{origin_x}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\" stroke=\"#d8d3c8\" stroke-width=\"1\"/>",
            origin_x + width
        );
        let _ = writeln!(
            s,
            "<text x=\"{}\" y=\"{}\" font-family=\"ui-monospace, monospace\" font-size=\"11\" fill=\"#4a5568\" text-anchor=\"end\">{lab}</text>",
            origin_x - 8.0,
            y + 4.0
        );
    }
    let mut bars: Vec<(String, f64, &'static str)> = Vec::new();
    for c in quint {
        bars.push((format!("p={}", c.p), c.split_rate(), "#2c5f7c"));
    }
    for r in samples {
        let rate = r.a_split as f64 / r.a_acc as f64;
        bars.push((format!("p={} A", r.p), rate, "#b85c38"));
    }
    let n = bars.len() as f64;
    let gap = 8.0;
    let bw = (width - gap * (n + 1.0)) / n;
    for (i, (lab, rate, color)) in bars.iter().enumerate() {
        let x = origin_x + gap + i as f64 * (bw + gap);
        let h = height * *rate;
        let y = origin_y - h;
        let _ = writeln!(
            s,
            "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{bw:.1}\" height=\"{h:.1}\" fill=\"{color}\"/>"
        );
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{}\" font-family=\"ui-monospace, monospace\" font-size=\"10\" fill=\"#172637\" text-anchor=\"middle\" transform=\"rotate(-40 {:.1} {})\">{lab}</text>",
            x + bw / 2.0,
            origin_y + 18.0,
            x + bw / 2.0,
            origin_y + 18.0
        );
    }
    s.push_str("<rect x=\"70\" y=\"480\" width=\"14\" height=\"14\" fill=\"#2c5f7c\"/>");
    s.push_str("<text x=\"90\" y=\"491\" font-family=\"Georgia, serif\" font-size=\"12\" fill=\"#172637\">exhaustive quintics</text>\n");
    s.push_str("<rect x=\"260\" y=\"480\" width=\"14\" height=\"14\" fill=\"#b85c38\"/>");
    s.push_str("<text x=\"280\" y=\"491\" font-family=\"Georgia, serif\" font-size=\"12\" fill=\"#172637\">sampled arm A (2000)</text>\n");
    s.push_str("</svg>\n");
    fs::write(path, s)
}

fn pdf_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('(', "\\(").replace(')', "\\)")
}

fn pdf_text(body: &mut String, x: f64, y: f64, size: f64, t: &str) {
    writeln!(
        body,
        "BT /F1 {size} Tf {x} {y} Td ({}) Tj ET",
        pdf_escape(t)
    )
    .unwrap();
}

fn pdf_wrapped(body: &mut String, x: f64, y: &mut f64, size: f64, leading: f64, t: &str, width: usize) {
    let mut line = String::new();
    for word in t.split_whitespace() {
        if !line.is_empty() && line.len() + 1 + word.len() > width {
            pdf_text(body, x, *y, size, &line);
            *y -= leading;
            line.clear();
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if !line.is_empty() {
        pdf_text(body, x, *y, size, &line);
        *y -= leading;
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_pdf(
    path: &Path,
    even: &[PrimeCensus],
    quint: &[PrimeCensus],
    samples: &[SampleRow],
    hold: &PrimeCensus,
    intersect: &[(u64, usize, usize, usize)],
    h1_ok: bool,
    mixed: u64,
) {
    let mut p1 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(&mut p1, 48.0, 760.0, 16.0, "Genus-2 split isogeny classes (HECDLP, toy primes)");
    pdf_text(&mut p1, 48.0, 742.0, 10.0, "hecdlp_bad_isogeny_class_20261209  |  protocol v1  |  [pcc:unverified]");
    let mut y = 718.0;
    pdf_wrapped(
        &mut p1,
        48.0,
        &mut y,
        11.0,
        14.0,
        "A genus-2 Jacobian isogeny class is bad for HECDLP when the abelian surface is Fp-isogenous to E1 x E2: Jac-DLP reduces to two elliptic DLP instances. Split vs simple is a Honda-Tate invariant of the Weil polynomial and cannot be created by walking the class. Genus-3 prime-order Jacobians cannot split (O1); that remaining lead is P2, not this census.",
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
            "H1 even-sextic (2,2) witness: mismatches = {} (must be 0). H2 mixed split/simple classes = {} (must be 0). KB unavailable in this runtime; sources are the cited repository notes.",
            if h1_ok { 0 } else { 1 },
            mixed
        ),
        92,
    );
    y -= 10.0;
    pdf_text(&mut p1, 48.0, y, 12.0, "Even-sextic exhaustive (smooth members)");
    y -= 16.0;
    for c in even {
        pdf_text(
            &mut p1,
            56.0,
            y,
            10.0,
            &format!(
                "p={:<2}  accepted={:<6}  split_models={:<6}  classes={:<4}  H1_mismatch={}",
                c.p, c.accepted, c.split_models, c.classes.len(), c.h1_mismatches
            ),
        );
        y -= 13.0;
    }
    y -= 8.0;
    pdf_text(&mut p1, 48.0, y, 12.0, "Odd quintics, exhaustive");
    y -= 16.0;
    for c in quint {
        pdf_text(
            &mut p1,
            56.0,
            y,
            10.0,
            &format!(
                "p={:<2}  acc={:<6}  split_models={:<5}  split_cls={:<4}  simple_cls={:<4}  mixed={}  rate={:.3}",
                c.p,
                c.accepted,
                c.split_models,
                c.split_classes(),
                c.simple_classes(),
                c.mixed_classes(),
                c.split_rate()
            ),
        );
        y -= 13.0;
    }

    let mut p2 = String::from("0.08 0.14 0.2 rg\n");
    pdf_text(&mut p2, 48.0, 760.0, 14.0, "Intersection, sampled rates, limits");
    y = 736.0;
    pdf_wrapped(
        &mut p2,
        48.0,
        &mut y,
        11.0,
        14.0,
        "Intersection: split (t,s) keys that appear both as an odd quintic class and as an even-sextic (2,2) model. Shared keys are explicit witnesses that a hyperelliptic odd model sits in a split class.",
        92,
    );
    y -= 8.0;
    for (p, q, e, both) in intersect {
        pdf_text(
            &mut p2,
            56.0,
            y,
            10.0,
            &format!(
                "p={p}  quintic split classes={q}  even-sextic split classes={e}  shared (t,s)={both}"
            ),
        );
        y -= 13.0;
    }
    y -= 10.0;
    pdf_text(&mut p2, 48.0, y, 12.0, "Sampled quintics (2000 / arm) and holdout");
    y -= 16.0;
    for r in samples {
        let ra = r.a_split as f64 / r.a_acc as f64;
        let rb = r.b_split as f64 / r.b_acc as f64;
        pdf_text(
            &mut p2,
            56.0,
            y,
            10.0,
            &format!(
                "p={:<2}  rateA={:.3}  rateB={:.3}  |A-B|={:.4}  (limit 0.05)",
                r.p, ra, rb, r.gap
            ),
        );
        y -= 13.0;
    }
    y -= 6.0;
    pdf_text(
        &mut p2,
        56.0,
        y,
        10.0,
        &format!(
            "holdout p=31 n={} split={} rate={:.3}",
            hold.accepted,
            hold.split_models,
            hold.split_rate()
        ),
    );
    y -= 22.0;
    pdf_wrapped(
        &mut p2,
        48.0,
        &mut y,
        11.0,
        14.0,
        "This is a classification, not a solver. It does not evaluate an isogeny on target classes, does not close the genus-3 Smith hyperelliptic walk, and does not move a Jac-vs-rho ratio. Next discriminating step: an explicit Richelot chain from a split odd quintic to an even-sextic model in the same (t,s) class at these primes.",
        92,
    );
    y -= 10.0;
    pdf_text(&mut p2, 48.0, y, 9.0, "Replay: cargo test --release && cargo run --release -- --out <study dir>");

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

    eprintln!("even-sextic exhaustive...");
    let even: Vec<PrimeCensus> = EVEN_SEXTIC_PRIMES
        .iter()
        .map(|&p| {
            let c = census_even_sextic(p);
            eprintln!(
                "  p={p} accepted={} split={} H1={}",
                c.accepted, c.split_models, c.h1_mismatches
            );
            c
        })
        .collect();
    let h1_ok = even.iter().all(|c| c.h1_mismatches == 0);
    assert!(h1_ok, "H1 failed: even-sextic mismatch");

    eprintln!("quintic exhaustive...");
    let quint: Vec<PrimeCensus> = EXHAUSTIVE_QUINTIC
        .iter()
        .map(|&p| {
            let c = census_quintic_exhaustive(p);
            eprintln!(
                "  p={p} accepted={} split_models={} split_cls={} mixed={}",
                c.accepted,
                c.split_models,
                c.split_classes(),
                c.mixed_classes()
            );
            c
        })
        .collect();
    let mixed: u64 = quint.iter().map(|c| c.mixed_classes()).sum();
    assert_eq!(mixed, 0, "H2 failed: mixed class");

    let mut intersect = Vec::new();
    for q in &quint {
        let even_c = even.iter().find(|e| e.p == q.p).unwrap();
        let qs: BTreeSet<(i64, i64)> = split_class_keys(q).into_iter().collect();
        let es: BTreeSet<(i64, i64)> = split_class_keys(even_c).into_iter().collect();
        let both = qs.intersection(&es).count();
        intersect.push((q.p, qs.len(), es.len(), both));
        eprintln!(
            "  intersect p={} quintic_split={} even_split={} shared={}",
            q.p,
            qs.len(),
            es.len(),
            both
        );
    }

    eprintln!("sampled quintics...");
    let mut samples = Vec::new();
    for &p in &SAMPLED_PRIMES {
        let a = census_quintic_sample(p, ARM_A_U64, SAMPLE_N);
        let b = census_quintic_sample(p, ARM_B_U64, SAMPLE_N);
        assert_eq!(a.mixed_classes(), 0);
        assert_eq!(b.mixed_classes(), 0);
        let gap = (a.split_rate() - b.split_rate()).abs();
        eprintln!(
            "  p={p} rateA={:.4} rateB={:.4} gap={:.4}",
            a.split_rate(),
            b.split_rate(),
            gap
        );
        samples.push(SampleRow {
            p,
            a_split: a.split_models,
            a_acc: a.accepted,
            b_split: b.split_models,
            b_acc: b.accepted,
            gap,
        });
    }
    let hold = census_quintic_sample(31, HOLDOUT_U64, HOLDOUT_N);
    eprintln!(
        "holdout p=31 rate={:.4} mixed={}",
        hold.split_rate(),
        hold.mixed_classes()
    );

    write_census_json(
        &root.join("receipts/census.json"),
        &even,
        &quint,
        &samples,
        &hold,
        &intersect,
    )
    .unwrap();
    write_svg(
        &root.join("figures/split_classes.svg"),
        &quint,
        &samples,
    )
    .unwrap();
    emit_pdf(
        &root.join("REPORT.pdf"),
        &even,
        &quint,
        &samples,
        &hold,
        &intersect,
        h1_ok,
        mixed,
    );
    eprintln!("wrote receipts/census.json figures/split_classes.svg REPORT.pdf");
}
