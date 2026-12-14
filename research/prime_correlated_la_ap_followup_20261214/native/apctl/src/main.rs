use apctl::ec;
use apctl::figure;
use apctl::json::J;
use apctl::run::{run_panel, PanelOut};
use apctl::sha256::sha256_hex;
use std::io::Write;
use std::path::Path;

fn read(p: &Path) -> Vec<u8> {
    std::fs::read(p).unwrap_or_else(|e| panic!("cannot read {}: {}", p.display(), e))
}

/// sha256 over the crate's own sources, in a fixed order, so the receipt pins the code that ran.
fn sources_sha(dir: &Path) -> String {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .expect("src dir")
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".rs"))
        .collect();
    names.sort();
    let mut acc = String::new();
    for n in &names {
        acc.push_str(n);
        acc.push(':');
        acc.push_str(&sha256_hex(&read(&dir.join(n))));
        acc.push('\n');
    }
    sha256_hex(acc.as_bytes())
}

fn write_file(path: &Path, body: &str) {
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d).expect("mkdir");
    }
    let mut f =
        std::fs::File::create(path).unwrap_or_else(|e| panic!("create {}: {}", path.display(), e));
    f.write_all(body.as_bytes()).expect("write");
    eprintln!("wrote {} ({} bytes)", path.display(), body.len());
}

fn emit(panel_name: &str, out_dir: &Path, p: &PanelOut, proto: &str, seeds: &str, src: &str) {
    write_file(&out_dir.join("results-summary.cells.jsonl"), &p.cells_jsonl());
    let summary = p.summary_json(panel_name, proto, seeds, src);
    write_file(
        &out_dir.join("results-summary.json"),
        &format!("{}\n", summary.to_string_compact()),
    );
    let title = format!(
        "ap_chain m=2 controls, {} panel ({} seeds) - isogeny-labs/crypto#8170 [pcc:unverified]",
        panel_name,
        p.reps.len()
    );
    if panel_name == "density" {
        write_file(&out_dir.join("figure-density.svg"), &figure::figure_density(p, &title));
    } else {
        write_file(&out_dir.join("figure-giant.svg"), &figure::figure_giant(p, &title));
        write_file(&out_dir.join("figure-controls.svg"), &figure::figure_controls(p, &title));
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("curves") => {
            for a in &args[2..] {
                let p: u64 = a.parse().expect("prime");
                assert!(ec::is_prime(p), "p={} is not prime", p);
                let t0 = std::time::Instant::now();
                let (b, r) = ec::find_curve(p);
                let c = ec::ec_curve(p, b, r);
                let g = ec::generator(&c);
                println!(
                    "p={} prime=true b={} r={} r_prime={} generator={:?} search_s={:.2}",
                    p,
                    b,
                    r,
                    ec::is_prime(r),
                    g,
                    t0.elapsed().as_secs_f64()
                );
            }
        }
        Some("run") => {
            let mut panel = "primary".to_string();
            let mut out = String::from("../../results");
            let mut proto = String::from("../../PROTOCOL.md");
            let mut seeds = String::from("../../SEEDS.json");
            let mut reps: Option<usize> = None;
            let mut replay = false;
            let mut with_rho = true;
            let mut max_p: u64 = u64::MAX;
            let mut it = args[2..].iter();
            while let Some(a) = it.next() {
                match a.as_str() {
                    "--panel" => panel = it.next().expect("--panel").clone(),
                    "--out" => out = it.next().expect("--out").clone(),
                    "--protocol" => proto = it.next().expect("--protocol").clone(),
                    "--manifest" => seeds = it.next().expect("--manifest").clone(),
                    "--reps" => reps = Some(it.next().expect("--reps").parse().expect("int")),
                    "--max-p" => max_p = it.next().expect("--max-p").parse().expect("int"),
                    "--replay-check" => replay = true,
                    "--no-rho" => with_rho = false,
                    other => panic!("unknown flag {}", other),
                }
            }
            let proto_sha = sha256_hex(&read(Path::new(&proto)));
            let seeds_sha = sha256_hex(&read(Path::new(&seeds)));
            let src_sha = sources_sha(Path::new("src"));
            eprintln!(
                "panel={} protocol_sha256={} seeds_sha256={} sources_sha256={}",
                panel, proto_sha, seeds_sha, src_sha
            );
            let t0 = std::time::Instant::now();
            let p = run_panel(&panel, reps, with_rho, max_p);
            let out_dir = Path::new(&out);
            emit(&panel, out_dir, &p, &proto_sha, &seeds_sha, &src_sha);
            let first_hash = sha256_hex(p.cells_jsonl().as_bytes());
            let summary_sha = sha256_hex(
                format!(
                    "{}\n",
                    p.summary_json(&panel, &proto_sha, &seeds_sha, &src_sha).to_string_compact()
                )
                .as_bytes(),
            );
            let mut receipt = vec![
                ("schema", J::s("apctl.replay/v1")),
                ("panel", J::s(&panel)),
                ("protocol_sha256", J::s(&proto_sha)),
                ("seeds_sha256", J::s(&seeds_sha)),
                ("sources_sha256", J::s(&src_sha)),
                ("cells_jsonl_sha256", J::s(&first_hash)),
                ("results_summary_sha256", J::s(&summary_sha)),
                ("censored_above_p", J::U(max_p)),
                ("wall_s", J::N(t0.elapsed().as_secs_f64())),
            ];
            if replay {
                eprintln!("replay: re-running the whole panel in a fresh pass");
                let p2 = run_panel(&panel, reps, with_rho, max_p);
                let second = sha256_hex(p2.cells_jsonl().as_bytes());
                let ok = second == first_hash;
                receipt.push(("replay_cells_jsonl_sha256", J::s(&second)));
                receipt.push(("replay_byte_identical", J::B(ok)));
                assert!(ok, "replay mismatch: {} != {}", first_hash, second);
                eprintln!("replay: byte-identical ({})", second);
            }
            write_file(
                &out_dir.join("results-summary.replay.json"),
                &format!("{}\n", J::obj(receipt).to_string_compact()),
            );
            println!("{}", p.decisions().to_string_compact());
        }
        Some("diag") => {
            let reps: usize = args.get(2).map(|s| s.parse().expect("int")).unwrap_or(10);
            let out = args.get(3).cloned().unwrap_or_else(|| "../../results/addendum".to_string());
            let j = apctl::run::run_diag(reps);
            write_file(
                &Path::new(&out).join("components.json"),
                &format!("{}\n", j.to_string_compact()),
            );
            println!("{}", j.to_string_compact());
        }
        other => {
            eprintln!("usage: apctl curves <p>...");
            eprintln!("       apctl run [--panel primary|confirm|density] [--out DIR] [--reps N]");
            eprintln!("                 [--max-p P] [--replay-check] [--no-rho]");
            eprintln!("       apctl diag [REPS] [OUT_DIR]   (post-hoc component geometry)");
            eprintln!("(got {:?})", other);
            std::process::exit(2);
        }
    }
}
