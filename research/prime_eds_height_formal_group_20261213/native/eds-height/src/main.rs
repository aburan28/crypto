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
