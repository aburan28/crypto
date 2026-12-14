use eds_height::panel::*;
use eds_height::rng::stream_key_hex;
use eds_height::sha256::{hex, sha256};
use std::fmt::Write as _;
use std::time::Instant;

fn field(text: &str, key: &str) -> String {
    let pat = format!("\"{key}\": \"");
    let i = text.find(&pat).unwrap_or_else(|| panic!("manifest lacks {key}")) + pat.len();
    text[i..i + text[i..].find('"').unwrap()].to_string()
}

fn load_streams(manifest: &str) -> Streams {
    let text = std::fs::read_to_string(manifest).expect("read manifest");
    let root = field(&text, "root");
    let mk = |name: &str| {
        let frozen = field(&text, name);
        let derived = stream_key_hex(name, &root);
        assert_eq!(frozen, derived, "stream {name}: manifest key != SHA256(name||root)");
        derived
    };
    Streams { pairs_random: mk("pairs_random"), p2_points: mk("p2_points"), check_points: mk("check_points"), s3_null: mk("s3_null_permutations"), root }
}

fn run_panel(st: &Streams, timing: &mut String) -> (Vec<String>, bool) {
    let mut cells = Vec::new();
    let mut all_ok = true;
    for &p in &PRIMES_A {
        for lift in 0..2u64 {
            let t = Instant::now();
            let (j, ok) = part_a_cell(p, lift, st);
            let _ = writeln!(timing, "A p={p} {} {:.2}s ok={ok}", lift_name(lift), t.elapsed().as_secs_f64());
            eprintln!("A p={p} {} {:.2}s ok={ok}", lift_name(lift), t.elapsed().as_secs_f64());
            all_ok &= ok;
            cells.push(j);
        }
    }
    for &p in &PRIMES_B {
        for lift in 0..2u64 {
            let t = Instant::now();
            let (j, ok) = part_b_cell(p, lift, st);
            let _ = writeln!(timing, "B p={p} {} {:.2}s ok={ok}", lift_name(lift), t.elapsed().as_secs_f64());
            eprintln!("B p={p} {} {:.2}s ok={ok}", lift_name(lift), t.elapsed().as_secs_f64());
            all_ok &= ok;
            cells.push(j);
        }
    }
    (cells, all_ok)
}

fn summary(st: &Streams, cells: &[String], all_ok: bool) -> String {
    format!(
        "{{\"study_id\":\"crypto-prime-eds-height-formal-group-20261213\",\"root\":\"{}\",\"all_frozen_conditions_hold\":{all_ok},\"cells\":[\n{}\n]}}\n",
        st.root,
        cells.join(",\n")
    )
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |flag: &str| args.iter().position(|a| a == flag).map(|i| args[i + 1].clone());
    let manifest = get("--manifest").expect("--manifest SEEDS.json");
    let out = get("--out").expect("--out results-summary.json");
    let replay = args.iter().any(|a| a == "--replay-check");
    let st = load_streams(&manifest);
    let mut timing = String::new();
    let (cells, ok) = run_panel(&st, &mut timing);
    let body = summary(&st, &cells, ok);
    std::fs::write(&out, &body).expect("write out");
    let jsonl = cells.join("\n") + "\n";
    std::fs::write(out.replace(".json", "-cells.jsonl"), &jsonl).expect("write jsonl");
    std::fs::write(out.replace(".json", "-timing.txt"), &timing).expect("write timing");
    if let Some(path) = get("--svg") {
        std::fs::write(path, svg(&cells)).expect("write svg");
    }
    let h = hex(&sha256(body.as_bytes()));
    println!("results sha256 {h}; all_frozen_conditions_hold={ok}");
    if replay {
        let mut t2 = String::new();
        let (cells2, ok2) = run_panel(&st, &mut t2);
        let body2 = summary(&st, &cells2, ok2);
        let identical = body == body2;
        let receipt = format!(
            "{{\"replay_identical\":{identical},\"first_sha256\":\"{h}\",\"second_sha256\":\"{}\",\"bytes\":{}}}\n",
            hex(&sha256(body2.as_bytes())),
            body.len()
        );
        std::fs::write(out.replace(".json", "-replay-receipt.json"), &receipt).expect("write receipt");
        println!("replay byte-identical: {identical}");
        if !identical {
            std::process::exit(2);
        }
    }
}

/// Extract a numeric JSON field from a flat cell string.
fn num(cell: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\":");
    let i = cell.find(&pat).expect("field") + pat.len();
    let rest = &cell[i..];
    let end = rest.find([',', '}']).unwrap();
    rest[..end].parse().expect("number")
}

/// Hand-rolled SVG: Part B ratios (observed / threshold) per (p, lift); a ratio below 1 passes.
pub fn svg(cells: &[String]) -> String {
    let b: Vec<&String> = cells.iter().filter(|c| c.contains("\"part\":\"B\"")).collect();
    let (w, h) = (760.0, 420.0);
    let mut s = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" font-family=\"sans-serif\" font-size=\"11\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
    s += "<text x=\"20\" y=\"20\" font-size=\"14\">Part B (K=3): observed / threshold per (p, lift); below the dashed line = pass</text>\n";
    let series: [(&str, &str, &str, &str, f64); 3] = [
        ("KS all positive-y / 2/sqrt(n)", "ks_all_pos", "ks_all_pos_threshold", "#1f77b4", 0.0),
        ("KS x-interval V_pos / 2/sqrt(|V_pos|)", "ks_V_pos", "ks_V_pos_threshold", "#2ca02c", 1.0),
        ("S_3 MI / permutation-null p99", "MI_bits", "MI_null_p99", "#d62728", 2.0),
    ];
    let (x0, y0, ph) = (60.0, 360.0, 300.0); // ratio axis 0..1.2
    let ys = |r: f64| y0 - r / 1.2 * ph;
    for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
        s += &format!("<line x1=\"{x0}\" x2=\"{}\" y1=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-dasharray=\"{}\"/>\n<text x=\"20\" y=\"{}\">{t:.2}</text>\n", w - 20.0, ys(t), ys(t), if t == 1.0 { "#000" } else { "#ddd" }, if t == 1.0 { "6 4" } else { "0" }, ys(t) + 4.0);
    }
    let gw = (w - x0 - 20.0) / b.len() as f64;
    for (i, c) in b.iter().enumerate() {
        let gx = x0 + gw * i as f64;
        for (sname, num_k, den_k, col, k) in series {
            let r = num(c, num_k) / num(c, den_k);
            let bw = gw / 4.0;
            let bx = gx + gw * 0.1 + bw * k;
            s += &format!("<rect x=\"{bx:.1}\" y=\"{:.1}\" width=\"{bw:.1}\" height=\"{:.1}\"><title>{sname}: {r:.3}</title></rect>\n", ys(r), y0 - ys(r));
            s = s.replace(&format!("<rect x=\"{bx:.1}\" y=\"{:.1}\" width=\"{bw:.1}\" height=\"{:.1}\">", ys(r), y0 - ys(r)), &format!("<rect x=\"{bx:.1}\" y=\"{:.1}\" width=\"{bw:.1}\" height=\"{:.1}\" fill=\"{col}\">", ys(r), y0 - ys(r)));
        }
        let lift = if c.contains("\"lift\":\"naive\"") { "naive" } else { "shifted" };
        s += &format!("<text x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">p={} {lift}</text>\n", gx + gw / 2.0, y0 + 16.0, num(c, "p") as u64);
    }
    for (i, (sname, _, _, col, _)) in series.iter().enumerate() {
        s += &format!("<rect x=\"{}\" y=\"{}\" width=\"10\" height=\"10\" fill=\"{col}\"/><text x=\"{}\" y=\"{}\">{sname}</text>\n", 60, 385 + i * 12 - 8, 76, 394 + i * 12 - 8);
    }
    s += "</svg>\n";
    s
}
